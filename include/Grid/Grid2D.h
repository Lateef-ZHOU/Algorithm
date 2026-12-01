#pragma once
#include <array>
#include <concepts>
#include <cstddef>
#include <span>

#include "AxisMapping.h"
#include "ObjectPolicy.h"

// 二维数组：行轴逐行、列轴逐列，行主序；行视图只从左值借用，不保活原数组。
template<MappingLike RowAxis, MappingLike ColumnAxis>
class Grid2D : private std::array<double, static_cast<std::size_t>(RowAxis::count) * static_cast<std::size_t>(ColumnAxis::count)>
{
    using Base = std::array<double, static_cast<std::size_t>(RowAxis::count) * static_cast<std::size_t>(ColumnAxis::count)>;
public:
    using RowAxisType = RowAxis;
    using ColumnAxisType = ColumnAxis;
    DISABLE_COPY_MOVE(Grid2D)

    using Base::operator[];
    using Base::size;
    using Base::begin;
    using Base::end;

    [[nodiscard]] constexpr std::span<const double> row(const std::size_t index) const & noexcept
    {
        if (index >= static_cast<std::size_t>(RowAxis::count))
            return {};
        return {this->data() + index * static_cast<std::size_t>(ColumnAxis::count),
                static_cast<std::size_t>(ColumnAxis::count)};
    }
    auto row(std::size_t) const && = delete;

    static constexpr RowAxis rowAxis{};
    static constexpr ColumnAxis columnAxis{};

protected:
    constexpr Grid2D() noexcept : Base{} {}
    ~Grid2D() = default;
};

template<MappingLike RowAxis, MappingLike ColumnAxis>
class PlainGrid2D final : public Grid2D<RowAxis, ColumnAxis>
{
public:
    constexpr PlainGrid2D() noexcept = default;
};

template<class T>
concept Grid2DLike = std::derived_from<T, Grid2D<typename T::RowAxisType, typename T::ColumnAxisType>>;

static_assert(RestrictedStationaryObject<Grid2D<LinearMapping<0.0, 1.0, 1>, LinearMapping<0.0, 1.0, 1>>>);
static_assert(StationaryObject<PlainGrid2D<LinearMapping<0.0, 1.0, 1>, LinearMapping<0.0, 1.0, 1>>>);
