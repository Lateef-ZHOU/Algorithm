#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <vector>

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

template<MappingLike RowAxis, MappingLike ColumnAxis>
void smoothAlongRows(const Grid2D<RowAxis, ColumnAxis> &source, std::span<double> intermediate,
                     const Weights &weights, int workers) noexcept
{
    constexpr auto rows = static_cast<std::ptrdiff_t>(RowAxis::count);
    constexpr auto columns = static_cast<std::size_t>(ColumnAxis::count);
#pragma omp parallel for schedule(static) num_threads(workers) if(workers > 1)
    for (std::ptrdiff_t index = 0; index < rows; ++index) {
        const auto row = static_cast<std::size_t>(index);
        const auto before = source.row(row == 0 ? 0 : row - 1);
        const auto center = source.row(row);
        const auto after = source.row(std::min(row + 1, static_cast<std::size_t>(rows - 1)));
        for (std::size_t col = 0; col < columns; ++col)
            intermediate[row * columns + col] = weighted(before[col], center[col], after[col], weights);
    }
}

inline void smoothAlongColumns(std::ptrdiff_t rows, std::size_t columns,
                               std::span<const double> intermediate, std::span<double> output,
                               const Weights &weights, int workers) noexcept
{
#pragma omp parallel for schedule(static) num_threads(workers) if(workers > 1)
    for (std::ptrdiff_t row = 0; row < rows; ++row) {
        const auto offset = static_cast<std::size_t>(row) * columns;
        for (std::size_t col = 0; col < columns; ++col) {
            const auto before = col == 0 ? 0 : col - 1;
            const auto after = std::min(col + 1, columns - 1);
            output[offset + col] = weighted(
                intermediate[offset + before], intermediate[offset + col],
                intermediate[offset + after], weights);
        }
    }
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
    using RowAxis = typename Grid::RowAxisType;
    using ColumnAxis = typename Grid::ColumnAxisType;
    constexpr auto rows = static_cast<std::ptrdiff_t>(RowAxis::count);
    constexpr auto columns = static_cast<std::size_t>(ColumnAxis::count);

    const auto vertical = normalizeWeights(rowWeights);
    const auto horizontal = normalizeWeights(columnWeights);
    if (!source || !vertical || !horizontal)
        return {};

    auto result = std::make_shared<Grid>();
    if constexpr (rows != 0 && columns != 0) {
        std::vector<double> intermediate(static_cast<std::size_t>(rows) * columns);
        constexpr std::size_t samplesPerWorker = 16 * 1024;
        const auto maxWorkers = static_cast<std::size_t>(omp_get_max_threads());
        const auto workers = static_cast<int>(std::min({static_cast<std::size_t>(rows), maxWorkers,
            std::max<std::size_t>(1, intermediate.size() / samplesPerWorker)}));

        // 每遍的并行循环结束后同步，再读取本遍写入的结果。
        smoothAlongRows<RowAxis, ColumnAxis>(*source, intermediate, *vertical, workers);
        smoothAlongColumns(rows, columns, intermediate,
                           std::span<double>{result->begin(), result->size()}, *horizontal, workers);
    }
    return result;
}
