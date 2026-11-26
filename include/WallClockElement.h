#pragma once
#include <chrono>
#include <type_traits>

// 在同一个对象中保存数据及其墙钟时刻；发布只读份额后，两部分一同只读。
template<class Data>
struct WallClockElement : public Data, public std::chrono::system_clock::time_point
{
    using TimePoint = std::chrono::system_clock::time_point;
    explicit constexpr WallClockElement(TimePoint time) noexcept(std::is_nothrow_default_constructible_v<Data>)
        : Data{}, TimePoint(time) {}
};
