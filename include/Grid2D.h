#pragma once
#include <array>
#include <cstddef>
#include <span>

#include "AxisMapping.h"
#include "ObjectPolicy.h"

// 二维数组：行轴逐行、列轴逐列，行主序；行视图只从左值借用，不保活原数组。
// 第三类型可携带列方向的附加静态值映射（如频点到风速），容器只保存类型、不解释或实例化它。
template<MappingLike RowAxis, MappingLike ColumnAxis, class Wind = void, class T = double>
class Grid2D final : private std::array<T, static_cast<std::size_t>(RowAxis::count) * static_cast<std::size_t>(ColumnAxis::count)>
{
    using Base = std::array<T, static_cast<std::size_t>(RowAxis::count) * static_cast<std::size_t>(ColumnAxis::count)>;
public:
    using RowAxisType = RowAxis;
    using ColumnAxisType = ColumnAxis;
    using WindType = Wind;
    constexpr Grid2D() noexcept : Base{} {}
    DISABLE_COPY_MOVE(Grid2D)

    using Base::operator[];
    using Base::size;
    using Base::begin;
    using Base::end;

    [[nodiscard]] constexpr std::span<const T> row(const std::size_t index) const & noexcept
    {
        if (index >= static_cast<std::size_t>(RowAxis::count))
            return {};
        return {this->data() + index * static_cast<std::size_t>(ColumnAxis::count),
                static_cast<std::size_t>(ColumnAxis::count)};
    }
    auto row(std::size_t) const && = delete;

    static constexpr RowAxis rowAxis{};
    static constexpr ColumnAxis columnAxis{};
};

static_assert(StationaryObject<Grid2D<LinearMapping<0.0, 1.0, 1>, LinearMapping<0.0, 1.0, 1>>>);
