#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <memory>

#include "Grid2D.h"
#include "Math/Matrix.h"

namespace GridSmoothingDetail
{
template<Grid2DLike Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothAlongRows(
    const std::shared_ptr<const Grid> &source, const LinAlg::Vec3 &weights)
{
    if (!source)
        return {};

    using BaseGrid = Grid2D<typename Grid::RowAxisType, typename Grid::ColumnAxisType>;
    constexpr auto rows = static_cast<std::ptrdiff_t>(Grid::RowAxisType::count);
    constexpr auto columns = static_cast<std::size_t>(Grid::ColumnAxisType::count);
    if constexpr (rows == 0 || columns == 0) {
        return source;
    } else {
        auto result = std::make_shared<Grid>();
        const BaseGrid &input = *source;
        BaseGrid &output = *result;

#pragma omp parallel for schedule(static)
        for (std::ptrdiff_t index = 0; index < rows; ++index) {
            const auto row = static_cast<std::size_t>(index);
            const auto before = input.row(row == 0 ? 0 : row - 1);
            const auto center = input.row(row);
            const auto after = input.row(std::min(row + 1, static_cast<std::size_t>(rows - 1)));
            for (std::size_t col = 0; col < columns; ++col)
                output[row * columns + col] =
                    before[col] * weights.x() + center[col] * weights.y() + after[col] * weights.z();
        }
        return result;
    }
}

template<Grid2DLike Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothAlongColumns(
    const std::shared_ptr<const Grid> &source, const LinAlg::Vec3 &weights)
{
    if (!source)
        return {};

    using BaseGrid = Grid2D<typename Grid::RowAxisType, typename Grid::ColumnAxisType>;
    constexpr auto rows = static_cast<std::ptrdiff_t>(Grid::RowAxisType::count);
    constexpr auto columns = static_cast<std::size_t>(Grid::ColumnAxisType::count);
    auto result = std::make_shared<Grid>();
    if constexpr (rows != 0 && columns != 0) {
        const BaseGrid &input = *source;
        BaseGrid &output = *result;

#pragma omp parallel for schedule(static)
        for (std::ptrdiff_t row = 0; row < rows; ++row) {
            const auto offset = static_cast<std::size_t>(row) * columns;
            const auto values = input.row(static_cast<std::size_t>(row));
            for (std::size_t col = 0; col < columns; ++col) {
                const auto before = col == 0 ? 0 : col - 1;
                const auto after = std::min(col + 1, columns - 1);
                output[offset + col] =
                    values[before] * weights.x() + values[col] * weights.y() + values[after] * weights.z();
            }
        }
    }
    return result;
}

} // namespace GridSmoothingDetail

// 权重依次对应前一项、当前项、后一项。每轴独立归一化，网格边缘延拓端点。
// 空输入或任一组权重含非有限值、负数、全零时返回空。
template<Grid2DLike Grid>
    requires std::default_initializable<Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothGrid(
    const std::shared_ptr<const Grid> &source,
    const LinAlg::Vec3 &rowWeights, const LinAlg::Vec3 &columnWeights)
{
    using namespace GridSmoothingDetail;
    std::array axisWeights{rowWeights, columnWeights};
    for (auto &weights : axisWeights) {
        const double a = weights.x(), b = weights.y(), c = weights.z();
        if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || a < 0 || b < 0 || c < 0)
            return {};
        const double maximum = std::max({a, b, c});
        if (maximum == 0)
            return {};

        // 先按最大项缩放，让 Vec3 除法的除数落在 [1, 3]。
        const LinAlg::Vec3 scaled{a / maximum, b / maximum, c / maximum};
        weights = *(scaled / (scaled.x() + scaled.y() + scaled.z()));
    }

    const auto &[vertical, horizontal] = axisWeights;
    const auto intermediate = smoothAlongRows(source, vertical);
    return smoothAlongColumns(intermediate, horizontal);
}
