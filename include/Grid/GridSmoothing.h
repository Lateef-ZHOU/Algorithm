#pragma once
#include <algorithm>
#include <concepts>
#include <cstddef>
#include <memory>
#include <span>

#include "Grid2D.h"
#include "Math/Matrix.h"

namespace GridSmoothingDetail
{
template<Grid2DLike Grid>
void smoothAlongRows(
    const Grid &source,
    std::span<double, Grid::RowAxisType::count * Grid::ColumnAxisType::count> output,
    const LinAlg::RowVector<3> &weights)
{
    using BaseGrid = Grid2D<typename Grid::RowAxisType, typename Grid::ColumnAxisType>;
    constexpr auto rows = static_cast<std::ptrdiff_t>(Grid::RowAxisType::count);
    constexpr auto columns = Grid::ColumnAxisType::count;
    const BaseGrid &input = source;

#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t index = 0; index < rows; ++index) {
        const auto row = static_cast<std::size_t>(index);
        const auto beforeOffset = (row == 0 ? 0 : row - 1) * columns;
        const auto rowOffset = row * columns;
        const auto afterOffset = std::min(row + 1, static_cast<std::size_t>(rows - 1)) * columns;
        for (std::size_t col = 0; col < columns; ++col)
            output[rowOffset + col] =
                input[beforeOffset + col] * weights(0, 0)
                + input[rowOffset + col] * weights(0, 1)
                + input[afterOffset + col] * weights(0, 2);
    }
}

template<Grid2DLike Grid>
    requires std::default_initializable<Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothAlongColumns(
    std::span<const double> input, const LinAlg::RowVector<3> &weights)
{
    using BaseGrid = Grid2D<typename Grid::RowAxisType, typename Grid::ColumnAxisType>;
    constexpr auto rows = static_cast<std::ptrdiff_t>(Grid::RowAxisType::count);
    constexpr auto columns = Grid::ColumnAxisType::count;
    if (input.size() != Grid::RowAxisType::count * columns)
        return {};

    auto result = std::make_shared<Grid>();
    BaseGrid &output = *result;

#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t row = 0; row < rows; ++row) {
        const auto rowOffset = static_cast<std::size_t>(row) * columns;
        for (std::size_t col = 0; col < columns; ++col) {
            const auto before = col == 0 ? 0 : col - 1;
            const auto after = std::min(col + 1, columns - 1);
            output[rowOffset + col] =
                input[rowOffset + before] * weights(0, 0)
                + input[rowOffset + col] * weights(0, 1)
                + input[rowOffset + after] * weights(0, 2);
        }
    }
    return result;
}

} // namespace GridSmoothingDetail

// 权重依次对应前一项、当前项、后一项。每轴独立归一化，网格边缘延拓端点。
// 空指针或归一化除法失败时返回空指针。
template<Grid2DLike Grid>
    requires std::default_initializable<Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothGrid(
    const std::shared_ptr<const Grid> &source,
    const LinAlg::RowVector<3> &rowWeights, const LinAlg::RowVector<3> &columnWeights)
{
    using namespace GridSmoothingDetail;
    const double rowSum = rowWeights(0, 0) + rowWeights(0, 1) + rowWeights(0, 2);
    const double columnSum = columnWeights(0, 0) + columnWeights(0, 1) + columnWeights(0, 2);
    const auto vertical = rowWeights / rowSum;
    const auto horizontal = columnWeights / columnSum;
    if (!source || !vertical || !horizontal)
        return {};

    constexpr auto count = Grid::RowAxisType::count * Grid::ColumnAxisType::count;
    const auto storage = std::make_unique_for_overwrite<double[]>(count);
    const std::span<double, count> intermediate{storage.get(), count};
    smoothAlongRows(*source, intermediate, *vertical);
    return smoothAlongColumns<Grid>(intermediate, *horizontal);
}
