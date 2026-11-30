#pragma once
#include "ObjectPolicy.h"
#include <algorithm>
#include <chrono>
#include <concepts>
#include <cstddef>
#include <functional>
#include <ranges>
#include <type_traits>
#include <utility>
#include <variant>
#include <boost/circular_buffer.hpp>

// 在同一个对象中保存数据及其墙钟时刻；发布只读份额后，两部分一同只读。
template<ValueObject Data>
    requires (!std::is_final_v<Data>)
struct WallClockElement : public Data, public std::chrono::system_clock::time_point
{
    using DataType = Data;
    using TimePoint = std::chrono::system_clock::time_point;
    explicit constexpr WallClockElement(TimePoint time) noexcept(std::is_nothrow_default_constructible_v<Data>)
        requires std::is_default_constructible_v<Data>
        : Data(), TimePoint(time) {}
    constexpr WallClockElement(TimePoint time, Data data) noexcept(std::is_nothrow_move_constructible_v<Data>)
        : Data(std::move(data)), TimePoint(time) {}
};

template<class T>
concept WallClockElementLike = ValueObject<T>
    && std::derived_from<T, WallClockElement<typename T::DataType>>
    && std::derived_from<T, std::chrono::system_clock::time_point>;

// 按数量保留严格递增的墙钟历史，满后覆盖最旧元素；重复/倒退时间不入环，不删除已有数据。
// 元素及其时间在入环后须保持有效、只读；线程同步由持有方负责。
// 历史本体禁止复制和移动；重建容量时创建新对象并替换所有者指针。
// 所有借用均不保活：追加或销毁历史前，须结束其引用、迭代器和范围的使用。
template<WallClockElementLike T>
class WallClockHistory final : private boost::circular_buffer<T>
{
    using TimePoint = std::chrono::system_clock::time_point;
public:
    explicit WallClockHistory(const std::size_t capacity)
        : boost::circular_buffer<T>(std::max<std::size_t>(1, capacity)) {}
    DISABLE_COPY_MOVE(WallClockHistory)

    using boost::circular_buffer<T>::empty;
    using boost::circular_buffer<T>::size;

    bool append(T value)
    {
        if (!empty() && std::less_equal<TimePoint>{}(value, back()))
            return false;
        this->push_back(std::move(value));
        return true;
    }
    [[nodiscard]] const T &at(const std::size_t index) const & { return boost::circular_buffer<T>::at(index); }
    const T &at(std::size_t) const && = delete;
    // back 要求历史非空；空历史由调用方决定返回什么业务值。
    [[nodiscard]] const T &back() const & { return boost::circular_buffer<T>::back(); }
    const T &back() const && = delete;
    [[nodiscard]] auto begin() const & { return this->cbegin(); }
    auto begin() const && = delete;
    [[nodiscard]] auto end() const & { return this->cend(); }
    auto end() const && = delete;

    // 先与历史首末时间求闭区间交集，再抽取前值保持窗口；空历史或交集为空时返回空。
    // 包含交集起点的前值及不晚于交集终点的记录；业务所需的完整覆盖由调用方判断。
    // 借出的只读范围不复制元素；调用方须在修改/销毁历史前完成读取，异步使用需自行取得所有权。
    [[nodiscard]] auto extract(const std::chrono::system_clock::time_point from,
                               const std::chrono::system_clock::time_point to) const &
    {
        const auto first = begin(), last = end();
        if (empty())
            return std::ranges::subrange(first, first);
        const auto windowFrom = std::max<TimePoint>(from, *first);
        const auto windowTo = std::min<TimePoint>(to, back());
        if (windowFrom > windowTo)
            return std::ranges::subrange(first, first);
        const auto after = [&](const auto time) {
            return std::upper_bound(first, last, time, std::less<TimePoint>{});
        };
        return std::ranges::subrange(after(windowFrom) - 1, after(windowTo));
    }
    auto extract(std::chrono::system_clock::time_point, std::chrono::system_clock::time_point) const && = delete;
};

static_assert(ValueObject<WallClockElement<std::monostate>>);
static_assert(StationaryObject<WallClockHistory<WallClockElement<std::monostate>>>);
