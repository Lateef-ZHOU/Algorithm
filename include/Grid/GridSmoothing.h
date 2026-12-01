#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <memory>
#include <optional>

#include <omp.h>

#include "Grid2D.h"
#include "Math/Matrix.h"

namespace GridSmoothingDetail
{
using Weights = std::array<double, 3>;

[[nodiscard]] inline std::optional<Weights> normalizeWeights(const LinAlg::Vec3 &weights) noexcept
{
    const double a = weights.x(), b = weights.y(), c = weights.z();
    if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || a < 0 || b < 0 || c < 0)
        return std::nullopt;
    const double maximum = std::max({a, b, c});
    if (maximum == 0)
        return std::nullopt;
    const double first = a / maximum, center = b / maximum, last = c / maximum;
    const double sum = first + center + last;
    return Weights{first / sum, center / sum, last / sum};
}

[[nodiscard]] inline double weighted(double before, double center, double after, const Weights &weights) noexcept
{
    return (weights[0] == 0 ? 0.0 : before * weights[0])
         + (weights[1] == 0 ? 0.0 : center * weights[1])
         + (weights[2] == 0 ? 0.0 : after * weights[2]);
}

template<Grid2DLike Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothAlongRows(
    const std::shared_ptr<const Grid> &source, const Weights &weights, int workers)
{
    using BaseGrid = Grid2D<typename Grid::RowAxisType, typename Grid::ColumnAxisType>;
    constexpr auto rows = static_cast<std::ptrdiff_t>(Grid::RowAxisType::count);
    constexpr auto columns = static_cast<std::size_t>(Grid::ColumnAxisType::count);
    auto result = std::make_shared<Grid>();
    const BaseGrid &input = *source;
    BaseGrid &output = *result;

#pragma omp parallel for schedule(static) num_threads(workers) if(workers > 1)
    for (std::ptrdiff_t index = 0; index < rows; ++index) {
        const auto row = static_cast<std::size_t>(index);
        const auto before = input.row(row == 0 ? 0 : row - 1);
        const auto center = input.row(row);
        const auto after = input.row(std::min(row + 1, static_cast<std::size_t>(rows - 1)));
        for (std::size_t col = 0; col < columns; ++col)
            output[row * columns + col] = weighted(before[col], center[col], after[col], weights);
    }
    return result;
}

template<Grid2DLike Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothAlongColumns(
    const std::shared_ptr<const Grid> &source, const Weights &weights, int workers)
{
    using BaseGrid = Grid2D<typename Grid::RowAxisType, typename Grid::ColumnAxisType>;
    constexpr auto rows = static_cast<std::ptrdiff_t>(Grid::RowAxisType::count);
    constexpr auto columns = static_cast<std::size_t>(Grid::ColumnAxisType::count);
    auto result = std::make_shared<Grid>();
    const BaseGrid &input = *source;
    BaseGrid &output = *result;

#pragma omp parallel for schedule(static) num_threads(workers) if(workers > 1)
    for (std::ptrdiff_t row = 0; row < rows; ++row) {
        const auto offset = static_cast<std::size_t>(row) * columns;
        const auto values = input.row(static_cast<std::size_t>(row));
        for (std::size_t col = 0; col < columns; ++col) {
            const auto before = col == 0 ? 0 : col - 1;
            const auto after = std::min(col + 1, columns - 1);
            output[offset + col] = weighted(values[before], values[col], values[after], weights);
        }
    }
    return result;
}

} // namespace GridSmoothingDetail

// 权重依次对应前一项、当前项、后一项。每轴独立归一化，网格边缘延拓端点。
// 空输入或任一组权重含非有限值、负数、全零时返回空。零权重的样本不参与运算。
template<Grid2DLike Grid>
    requires std::default_initializable<Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothGrid(
    const std::shared_ptr<const Grid> &source,
    const LinAlg::Vec3 &rowWeights, const LinAlg::Vec3 &columnWeights)
{
    using namespace GridSmoothingDetail;
    constexpr auto rows = static_cast<std::size_t>(Grid::RowAxisType::count);
    constexpr auto columns = static_cast<std::size_t>(Grid::ColumnAxisType::count);

    const auto vertical = normalizeWeights(rowWeights);
    const auto horizontal = normalizeWeights(columnWeights);
    if (!source || !vertical || !horizontal)
        return {};

    if constexpr (rows != 0 && columns != 0) {
        constexpr std::size_t samplesPerWorker = 16 * 1024;
        const auto maxWorkers = static_cast<std::size_t>(omp_get_max_threads());
        const auto workers = static_cast<int>(std::min({rows, maxWorkers,
            std::max<std::size_t>(1, rows * columns / samplesPerWorker)}));

        const auto intermediate = smoothAlongRows(source, *vertical, workers);
        return smoothAlongColumns(intermediate, *horizontal, workers);
    }
    return std::make_shared<Grid>();
}
