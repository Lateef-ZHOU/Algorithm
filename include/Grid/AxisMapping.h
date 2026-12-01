#pragma once
#include <algorithm>
#include <array>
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
// 线性映射由起点、步长、点数确定；非线性映射由逐点坐标表确定，表由 constexpr 函数生成、
// 映射内部静态持有。表映射分为经校验的单调表和取值任意的表。
//
// 禁止前置声明：类型先定义后使用，概念写在定义之后。
// ============================================================

namespace MappingDetail
{
[[nodiscard]] constexpr bool finite(double value) noexcept
{ return value >= std::numeric_limits<double>::lowest() && value <= std::numeric_limits<double>::max(); }
[[nodiscard]] constexpr double abs(const double value) noexcept { return value < 0.0 ? -value : value; }

} // namespace MappingDetail

class Mapping
{
public:
    virtual constexpr ~Mapping() = default;
    [[nodiscard]] virtual constexpr double at(std::size_t index) const noexcept = 0;

    // 分数下标在相邻点间线性插值；越界取端点，非有限输入返回 NaN。
    [[nodiscard]] constexpr double interpolate(const double index) const noexcept
    {
        if (!MappingDetail::finite(index)) return std::numeric_limits<double>::quiet_NaN();
        const auto last = static_cast<std::size_t>(pointCount());
        const double clamped = std::clamp(index, 0.0, static_cast<double>(last));
        const auto low = static_cast<std::size_t>(clamped);
        const auto high = std::min(low + 1, last);
        const double fraction = clamped - static_cast<double>(low);
        const double lower = at(low);
        const double upper = at(high);
        return lower + (upper - lower) * fraction;
    }

protected:
    [[nodiscard]] virtual constexpr int pointCount() const noexcept = 0;
};

// 派生类型提供轴种类 uniform、点数 count、覆盖终点 stop 和整数坐标 at；非均匀映射还提供 edges。
template<class T>
concept MappingLike = std::derived_from<T, Mapping> && std::default_initializable<T>
    && requires(const T &axis, std::size_t index) {
        { T::uniform } -> std::convertible_to<bool>;
        { T::count } -> std::convertible_to<int>;
        { T::stop } -> std::convertible_to<double>;
        { axis.at(index) } -> std::same_as<double>;
    } && (T::uniform || requires { T::edges; });

// 线性映射：起点、步长、点数是静态模板值。步长是权威值——用覆盖终点反推步长要做除法，
// 既有舍入也说不清末点边界归谁；覆盖终点由乘加导出，是末点的右边界（不含在点内）。
template<double Start, double Step, int Count>
struct LinearMapping : public Mapping
{
    static_assert(Count > 0, "点数须为正");
    static_assert(MappingDetail::finite(Start) && MappingDetail::finite(Step),
                  "轴起点与步长须有限");
    static constexpr bool uniform = true;
    static constexpr double start = Start;
    static constexpr double step = Step;
    static constexpr int count = Count;

    static constexpr double stop = Start + Step * static_cast<double>(Count);
    static_assert(MappingDetail::finite(stop), "轴的覆盖终点须有限");

    [[nodiscard]] constexpr double at(std::size_t index) const noexcept override
    { return Start + Step * static_cast<double>(index); }
    [[nodiscard]] static constexpr double indexAt(const double coordinate) noexcept
    {
        if (!MappingDetail::finite(coordinate)) return std::numeric_limits<double>::quiet_NaN();
        const double magnitude = std::max({1.0, MappingDetail::abs(Start), MappingDetail::abs(stop)});
        if (MappingDetail::abs(Step) <= std::numeric_limits<double>::epsilon() * magnitude) return 0.0;
        return std::clamp((coordinate - Start) / Step, 0.0, static_cast<double>(Count));
    }

protected:
    [[nodiscard]] constexpr int pointCount() const noexcept override { return count; }
};

// 非线性表的逐点坐标由模板实参的 constexpr 函数在编译期生成并静态持有。
// std::array<double, N>（N = 点数 + 1，末项是覆盖终点）；坐标不进类型名，大表也不会撑爆 QML 元类型签名。
template<auto Table>
struct NonLinearMappingBase : public Mapping
{
    static constexpr bool uniform = false;
    static constexpr auto edges = Table();
    static_assert(edges.size() > 1, "表映射至少需要首点坐标和覆盖终点");
    static constexpr int count = static_cast<int>(edges.size()) - 1;
    static constexpr double stop = edges.back();

    [[nodiscard]] constexpr double at(std::size_t index) const noexcept override { return edges[index]; }

protected:
    [[nodiscard]] constexpr int pointCount() const noexcept override { return count; }
};

// 单调非线性映射在编译期校验表，并提供反查。
template<auto Edges>
struct NonLinearMapping : public NonLinearMappingBase<Edges>
{
private:
    using Base = NonLinearMappingBase<Edges>;

    // 坐标有限，且整条非降或非增。允许相邻坐标相等。
    [[nodiscard]] static constexpr bool monotonic() noexcept
    {
        const auto &edges = Base::edges;
        if (!std::ranges::all_of(edges, MappingDetail::finite)) return false;
        if (edges.front() <= edges.back()) return std::ranges::is_sorted(edges);
        return std::ranges::is_sorted(edges, std::ranges::greater{});
    }

    static_assert(Base::edges.size() < 2 || monotonic(), "非线性映射的坐标须有限且单调（非降或非增）");

public:
    // 只反查本类型已在编译期验证过的单调坐标表。
    [[nodiscard]] static constexpr double indexAt(const double coordinate) noexcept
    {
        if (!MappingDetail::finite(coordinate)) return std::numeric_limits<double>::quiet_NaN();
        const auto &edges = Base::edges;
        const double first = edges.front(), last = edges.back();
        const double low = std::min(first, last), high = std::max(first, last);
        if (coordinate < low || coordinate > high)
            return MappingDetail::abs(coordinate - first) <= MappingDetail::abs(coordinate - last)
                ? 0.0 : static_cast<double>(edges.size() - 1);
        const bool ascending = first <= last;
        const auto it = ascending ? std::lower_bound(edges.begin(), edges.end(), coordinate)
                                  : std::lower_bound(edges.begin(), edges.end(), coordinate, std::greater<double>{});
        const auto highIndex = static_cast<std::size_t>(it - edges.begin());
        if (*it == coordinate) return static_cast<double>(highIndex);
        const auto lowIndex = highIndex - 1;
        const double lower = edges[lowIndex], upper = edges[highIndex];
        return lowIndex + (coordinate - lower) / (upper - lower);
    }
};

// 任意表映射允许坐标折返，供逐点值映射使用。
template<auto Table>
struct TableMapping : public NonLinearMappingBase<Table>
{
};

namespace MappingDetail
{
template<class T>
inline constexpr bool isMonotonicTable = false;

template<auto Edges>
inline constexpr bool isMonotonicTable<NonLinearMapping<Edges>> = true;
}

// 有反查接口的线性轴，以及已通过表校验的非线性轴。
template<class T>
concept MonotonicMappingLike = MappingLike<T> && (T::uniform || MappingDetail::isMonotonicTable<T>)
    && requires(double coordinate) {
        { T::indexAt(coordinate) } -> std::same_as<double>;
    };

static_assert(std::is_abstract_v<Mapping> && std::has_virtual_destructor_v<Mapping>);
static_assert(ValueObject<LinearMapping<0.0, 1.0, 1>>);

namespace MappingDetail
{
constexpr std::array<double, 2> policyEdges() noexcept { return {0.0, 1.0}; }
static_assert(ValueObject<NonLinearMappingBase<policyEdges>>);
}
