#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <functional>
#include <limits>
#include <type_traits>

#include "ObjectPolicy.h"

// ============================================================
// AxisMapping.h —— 用于数值轴和逐点值的静态映射。
//
// 映射描述「下标 → 坐标」，帧与图的维度只认映射，不看物理含义。
// 线性映射由起点、步长、点数确定；非线性映射由逐点坐标表确定，表由生成器在编译期生成、
// 映射内部静态持有。表映射分为经校验的单调表和取值任意的表。
//
// 禁止前置声明：类型先定义后使用，概念写在定义之后。
// ============================================================

namespace MappingDetail
{
[[nodiscard]] constexpr bool finite(double value) noexcept
{ return value >= std::numeric_limits<double>::lowest() && value <= std::numeric_limits<double>::max(); }

} // namespace MappingDetail

template<std::size_t Count>
class Mapping
{
    static_assert(Count > 0, "点数须为正");

public:
    static constexpr std::size_t count = Count;

    virtual constexpr ~Mapping() = default;
    // 下标 count 对应覆盖终点。
    [[nodiscard]] virtual constexpr double at(std::size_t index) const noexcept = 0;

    // 非有限下标返回 NaN。到达或越过边界时直接取端点，区间内做线性插值。
    [[nodiscard]] constexpr double interpolate(const double index) const noexcept
    {
        if (!MappingDetail::finite(index)) return std::numeric_limits<double>::quiet_NaN();
        if (index <= 0.0) return at(0);
        // 直接使用整数终点，避免将舍入后的浮点终点转回整数。
        if (index >= static_cast<double>(count)) return at(count);
        const auto low = static_cast<std::size_t>(index);
        return std::lerp(at(low), at(low + 1), index - static_cast<double>(low));
    }
};

template<std::size_t Count>
class MonotonicMapping : public Mapping<Count>
{
public:
    [[nodiscard]] virtual constexpr double indexAt(double coordinate) const noexcept = 0;
};

// 线性映射：起点、步长、点数是静态模板值。步长是权威值——用覆盖终点反推步长要做除法，
// 既有舍入也说不清末点边界归谁；覆盖终点由乘加导出，是末点的右边界（不含在点内）。
template<double Start, double Step, std::size_t Count>
struct LinearMapping : public MonotonicMapping<Count>
{
    static_assert(MappingDetail::finite(Start) && MappingDetail::finite(Step),
                  "轴起点与步长须有限");
    static constexpr double start = Start;
    static constexpr double step = Step;
    static_assert(MappingDetail::finite(Start + Step * static_cast<double>(Count)), "轴的覆盖终点须有限");

    [[nodiscard]] constexpr double at(std::size_t index) const noexcept override
    { return Start + Step * static_cast<double>(index); }
    [[nodiscard]] constexpr double indexAt(const double coordinate) const noexcept override
    {
        if constexpr (Step == 0.0) {
            return 0.0;
        } else {
            return std::clamp((coordinate - Start) / Step, 0.0, static_cast<double>(Count));
        }
    }
};

// 表至少包含一个数据点的坐标和覆盖终点。
template<std::size_t N>
    requires (N >= 2)
struct TableGenerator
{
    static constexpr std::size_t size = N;

    virtual constexpr ~TableGenerator() = default;
    [[nodiscard]] virtual constexpr std::array<double, N> operator()() const = 0;
};

template<class G>
concept TableGeneratorLike = std::derived_from<G, TableGenerator<G::size>>
    && std::default_initializable<G>;

namespace MappingDetail
{
// 同一生成器的坐标表由普通表和单调表共用。末项是覆盖终点。
template<TableGeneratorLike Generator>
struct TableEdges
{
    static constexpr std::array<double, Generator::size> edges =
        static_cast<const TableGenerator<Generator::size> &>(Generator{})();
};
}

template<TableGeneratorLike Generator, template<std::size_t> class AxisBase = Mapping>
struct NonLinearMappingBase : public AxisBase<Generator::size - 1>, private MappingDetail::TableEdges<Generator>
{
    using MappingDetail::TableEdges<Generator>::edges;
    [[nodiscard]] constexpr double at(std::size_t index) const noexcept override { return edges[index]; }
};

// 单调非线性映射在编译期校验表，并提供反查。
template<TableGeneratorLike Generator>
struct NonLinearMapping : public NonLinearMappingBase<Generator, MonotonicMapping>
{
private:
    using Base = NonLinearMappingBase<Generator, MonotonicMapping>;
    static constexpr bool finiteEdges = std::ranges::all_of(Base::edges, MappingDetail::finite);
    static constexpr auto compare = std::conditional_t<
        (finiteEdges && Base::edges.front() > Base::edges.back()), std::greater<>, std::less<>>{};

    // 坐标有限，且整条非降或非增。允许相邻坐标相等。
    static_assert(finiteEdges && std::ranges::is_sorted(Base::edges, compare),
                  "非线性映射的坐标须有限且单调（非降或非增）");

public:
    // 只反查本类型已在编译期验证过的单调坐标表。
    [[nodiscard]] constexpr double indexAt(const double coordinate) const noexcept override
    {
        if (!MappingDetail::finite(coordinate)) return std::numeric_limits<double>::quiet_NaN();
        constexpr auto &edges = Base::edges;
        if constexpr (edges.front() == edges.back()) {
            return 0.0;
        } else {
            if (compare(coordinate, edges.front())) return 0.0;
            if (compare(edges.back(), coordinate)) return static_cast<double>(Base::count);

            const auto it = std::lower_bound(edges.begin(), edges.end(), coordinate, compare);
            const auto index = it - edges.begin();
            if (*it == coordinate) return static_cast<double>(index);
            const double lower = *(it - 1);
            return static_cast<double>(index - 1) + (coordinate - lower) / (*it - lower);
        }
    }
};

// 任意表映射允许坐标折返，供逐点值映射使用。
template<TableGeneratorLike Generator>
struct TableMapping : public NonLinearMappingBase<Generator>
{
};

namespace MappingDetail
{
// 通过基类指针的模板推导识别轴的表示方式。
template<double Start, double Step, std::size_t Count>
constexpr std::true_type isLinear(const LinearMapping<Start, Step, Count> *) noexcept { return {}; }

template<TableGeneratorLike Generator, template<std::size_t> class AxisBase>
constexpr std::false_type isLinear(const NonLinearMappingBase<Generator, AxisBase> *) noexcept { return {}; }
}

template<class T>
concept MappingLike = std::same_as<decltype(T::count), const std::size_t>
    && std::derived_from<T, Mapping<T::count>> && std::default_initializable<T>
    && requires(const T *axis) {
        MappingDetail::isLinear(axis);
    };

template<class T>
concept LinearMappingLike = MappingLike<T> && requires(const T *axis) {
    { MappingDetail::isLinear(axis) } -> std::same_as<std::true_type>;
};

template<class T>
concept MonotonicMappingLike = MappingLike<T> && std::derived_from<T, MonotonicMapping<T::count>>;

static_assert(std::is_abstract_v<Mapping<1>> && std::has_virtual_destructor_v<Mapping<1>>);
static_assert(std::is_abstract_v<MonotonicMapping<1>> && std::has_virtual_destructor_v<MonotonicMapping<1>>);
static_assert(std::is_abstract_v<TableGenerator<2>> && std::has_virtual_destructor_v<TableGenerator<2>>);
static_assert(ValueObject<LinearMapping<0.0, 1.0, 1>>);

namespace MappingDetail
{
struct PolicyEdges final : TableGenerator<2>
{
    [[nodiscard]] constexpr std::array<double, size> operator()() const noexcept override { return {0.0, 1.0}; }
};
static_assert(ValueObject<PolicyEdges> && ValueObject<TableEdges<PolicyEdges>>
    && ValueObject<NonLinearMappingBase<PolicyEdges>>
    && ValueObject<NonLinearMapping<PolicyEdges>> && ValueObject<TableMapping<PolicyEdges>>);
}
