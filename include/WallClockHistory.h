#pragma once
#include <algorithm>
#include <chrono>
#include <concepts>
#include <cstddef>
#include <functional>
#include <ranges>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <boost/circular_buffer.hpp>

// 时间提取器在编译期指定；元素可按值持有，也可持有只读整帧份额，不复制时间字段。
template<class T, auto TimeOf>
concept WallClockElement = requires(const T &value)
{
    requires std::same_as<std::remove_cvref_t<decltype(std::invoke(TimeOf, value))>,
                          std::chrono::system_clock::time_point>;
};

// 按数量保留严格递增的墙钟历史，满后覆盖最旧元素；重复/倒退时间不入环，不删除已有数据。
// 元素及其时间在入环后须保持有效、只读；线程同步由持有方负责。
// 移后源对象仅用于销毁或重新赋值；不保证仍有正容量，不向其追加。
// 所有借用均不保活：追加、赋值、移动或销毁涉及的历史前，须结束其引用、迭代器和范围的使用。
template<class T, auto TimeOf> requires WallClockElement<T, TimeOf>
class WallClockHistory : private boost::circular_buffer<T>
{
public:
    explicit WallClockHistory(const std::size_t capacity) : boost::circular_buffer<T>(capacity)
    {
        if (capacity == 0) throw std::invalid_argument("History capacity must be positive.");
    }
    WallClockHistory(const WallClockHistory &) = delete;
    WallClockHistory &operator=(const WallClockHistory &) = delete;
    WallClockHistory(WallClockHistory &&) = default;
    WallClockHistory &operator=(WallClockHistory &&) = default;

    using boost::circular_buffer<T>::empty;
    using boost::circular_buffer<T>::size;

    bool append(T value)
    {
        if (!empty() && std::invoke(TimeOf, value) <= std::invoke(TimeOf, back()))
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
        const auto windowFrom = std::max(from, std::invoke(TimeOf, *first));
        const auto windowTo = std::min(to, std::invoke(TimeOf, back()));
        if (windowFrom > windowTo)
            return std::ranges::subrange(first, first);
        const auto after = [&](const auto time) {
            return std::upper_bound(first, last, time, [](const auto at, const T &value) {
                return at < std::invoke(TimeOf, value);
            });
        };
        return std::ranges::subrange(after(windowFrom) - 1, after(windowTo));
    }
    auto extract(std::chrono::system_clock::time_point, std::chrono::system_clock::time_point) const && = delete;
};
