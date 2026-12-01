#pragma once
#include <algorithm>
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
    using BaseGrid = Grid2D<typename Grid::RowAxisType, typename Grid::ColumnAxisType>;
    constexpr auto rows = static_cast<std::ptrdiff_t>(Grid::RowAxisType::count);
    constexpr auto columns = static_cast<std::size_t>(Grid::ColumnAxisType::count);
    if (!source)
        return {};

    auto result = std::make_shared<Grid>();
    const BaseGrid &input = *source;
    BaseGrid &output = *result;

#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t index = 0; index < rows; ++index) {
        const auto row = static_cast<std::size_t>(index);
        const auto beforeOffset = (row == 0 ? 0 : row - 1) * columns;
        const auto rowOffset = row * columns;
        const auto afterOffset = std::min(row + 1, static_cast<std::size_t>(rows - 1)) * columns;
        for (std::size_t col = 0; col < columns; ++col)
            output[rowOffset + col] =
                input[beforeOffset + col] * weights.x()
                + input[rowOffset + col] * weights.y()
                + input[afterOffset + col] * weights.z();
    }
    return result;
}

template<Grid2DLike Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothAlongColumns(
    const std::shared_ptr<const Grid> &source, const LinAlg::Vec3 &weights)
{
    using BaseGrid = Grid2D<typename Grid::RowAxisType, typename Grid::ColumnAxisType>;
    constexpr auto rows = static_cast<std::ptrdiff_t>(Grid::RowAxisType::count);
    constexpr auto columns = static_cast<std::size_t>(Grid::ColumnAxisType::count);
    if (!source)
        return {};

    auto result = std::make_shared<Grid>();
    const BaseGrid &input = *source;
    BaseGrid &output = *result;

#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t row = 0; row < rows; ++row) {
        const auto rowOffset = static_cast<std::size_t>(row) * columns;
        for (std::size_t col = 0; col < columns; ++col) {
            const auto before = col == 0 ? 0 : col - 1;
            const auto after = std::min(col + 1, columns - 1);
            output[rowOffset + col] =
                input[rowOffset + before] * weights.x()
                + input[rowOffset + col] * weights.y()
                + input[rowOffset + after] * weights.z();
        }
    }
    return result;
}

} // namespace GridSmoothingDetail

// 权重依次对应前一项、当前项、后一项。每轴独立归一化，网格边缘延拓端点。
// 输入为空指针或权重非有限、为负、全零时返回空指针。零格点返回新网格。
template<Grid2DLike Grid>
    requires std::default_initializable<Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothGrid(
    const std::shared_ptr<const Grid> &source,
    const LinAlg::Vec3 &rowWeights, const LinAlg::Vec3 &columnWeights)
{
    using namespace GridSmoothingDetail;
    if (!(rowWeights.x() >= 0.0 && rowWeights.y() >= 0.0 && rowWeights.z() >= 0.0
          && columnWeights.x() >= 0.0 && columnWeights.y() >= 0.0 && columnWeights.z() >= 0.0))
        return {};
    const double rowMaximum = std::max({rowWeights.x(), rowWeights.y(), rowWeights.z()});
    const double columnMaximum = std::max({columnWeights.x(), columnWeights.y(), columnWeights.z()});
    if (rowMaximum == 0.0 || columnMaximum == 0.0 || !std::isfinite(rowMaximum) || !std::isfinite(columnMaximum))
        return {};

    // 先按各轴最大项缩放，让 Vec3 除法的除数落在 [1, 3]。
    const LinAlg::Vec3 scaledRows{rowWeights.x() / rowMaximum, rowWeights.y() / rowMaximum,
                                  rowWeights.z() / rowMaximum};
    const LinAlg::Vec3 scaledColumns{columnWeights.x() / columnMaximum, columnWeights.y() / columnMaximum,
                                     columnWeights.z() / columnMaximum};
    const auto vertical = *(scaledRows / (scaledRows.x() + scaledRows.y() + scaledRows.z()));
    const auto horizontal = *(scaledColumns / (scaledColumns.x() + scaledColumns.y() + scaledColumns.z()));
    const auto intermediate = smoothAlongRows(source, vertical);
    return smoothAlongColumns(intermediate, horizontal);
}
