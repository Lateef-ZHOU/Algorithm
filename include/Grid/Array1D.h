#pragma once
#include <array>
#include <cstddef>
#include <memory>

#include "AxisMapping.h"
#include "ObjectPolicy.h"

// 一维数组：每个轴点一个元素。
template<MappingLike Axis, class T = double>
class Array1D final : private std::array<T, static_cast<std::size_t>(Axis::count)>
{
    using Base = std::array<T, static_cast<std::size_t>(Axis::count)>;
public:
    using AxisType = Axis;
    constexpr Array1D() noexcept : Base{} {}
    DISABLE_COPY_MOVE(Array1D)

    using Base::operator[];
    using Base::size;
    using Base::begin;
    using Base::end;

    // 数组子对象与原帧共用控制块，最后一份只读引用释放时才销毁原帧。
    [[nodiscard]] static std::shared_ptr<const Base> shareValues(const std::shared_ptr<const Array1D> &frame) noexcept
    { return {frame, frame.get()}; }

    static constexpr Axis axis{};
};

static_assert(StationaryObject<Array1D<LinearMapping<0.0, 1.0, 1>>>);
