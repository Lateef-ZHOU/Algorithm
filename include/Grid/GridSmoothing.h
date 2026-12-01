#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <span>
#include <thread>
#include <type_traits>
#include <vector>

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

template<class Accum>
[[nodiscard]] Accum weighted(Accum before, Accum center, Accum after, const Weights &weights) noexcept
{
    return (weights[0] == 0 ? Accum{} : before * weights[0])
         + (weights[1] == 0 ? Accum{} : center * weights[1])
         + (weights[2] == 0 ? Accum{} : after * weights[2]);
}

template<class Grid, class Accum>
void smoothAlongRows(std::size_t first, std::size_t last, const Grid &source,
                     std::span<Accum> intermediate, const Weights &weights) noexcept
{
    constexpr auto rows = static_cast<std::size_t>(Grid::RowAxisType::count);
    constexpr auto columns = static_cast<std::size_t>(Grid::ColumnAxisType::count);
    for (std::size_t row = first; row < last; ++row) {
        const auto before = source.row(row == 0 ? 0 : row - 1);
        const auto center = source.row(row);
        const auto after = source.row(std::min(row + 1, rows - 1));
        for (std::size_t col = 0; col < columns; ++col)
            intermediate[row * columns + col] = weighted<Accum>(before[col], center[col], after[col], weights);
    }
}

template<class Accum, class T>
void smoothAlongColumns(std::size_t first, std::size_t last, std::size_t columns,
                        std::span<const Accum> intermediate, std::span<T> output, const Weights &weights) noexcept
{
    for (std::size_t row = first; row < last; ++row) {
        const auto offset = row * columns;
        for (std::size_t col = 0; col < columns; ++col) {
            const auto before = col == 0 ? 0 : col - 1;
            const auto after = std::min(col + 1, columns - 1);
            output[offset + col] = static_cast<T>(weighted(
                intermediate[offset + before], intermediate[offset + col],
                intermediate[offset + after], weights));
        }
    }
}

// 各线程负责连续的整行。小网格由调用线程完成，返回前汇合本遍的全部线程。
template<class Work, class... Args>
void runRowBlocks(std::size_t rows, std::size_t samples, Work work, Args... args)
{
    constexpr std::size_t samplesPerWorker = 16 * 1024;
    const auto concurrency = std::max<std::size_t>(1, std::thread::hardware_concurrency());
    const auto workers = std::min({rows, concurrency, std::max<std::size_t>(1, samples / samplesPerWorker)});
    const auto block = rows / workers;
    std::vector<std::jthread> threads;
    threads.reserve(workers - 1);
    for (std::size_t i = 0; i + 1 < workers; ++i)
        threads.emplace_back(work, i * block, (i + 1) * block, args...);
    work((workers - 1) * block, rows, args...);
}
} // namespace GridSmoothingDetail

// 权重依次对应前一项、当前项、后一项。每轴独立归一化，网格边缘延拓端点。
// 空输入或任一组权重含非有限值、负数、全零时返回空。零权重的样本不参与运算。
template<MappingLike RowAxis, MappingLike ColumnAxis, class Wind, std::floating_point T>
[[nodiscard]] std::shared_ptr<const Grid2D<RowAxis, ColumnAxis, Wind, T>> smoothGrid(
    const std::shared_ptr<const Grid2D<RowAxis, ColumnAxis, Wind, T>> &source,
    const LinAlg::Vec3 &rowWeights, const LinAlg::Vec3 &columnWeights)
{
    using namespace GridSmoothingDetail;
    using Grid = Grid2D<RowAxis, ColumnAxis, Wind, T>;
    using Accum = std::common_type_t<T, double>;
    constexpr auto rows = static_cast<std::size_t>(RowAxis::count);
    constexpr auto columns = static_cast<std::size_t>(ColumnAxis::count);

    const auto vertical = normalizeWeights(rowWeights);
    const auto horizontal = normalizeWeights(columnWeights);
    if (!source || !vertical || !horizontal)
        return {};

    auto result = std::make_shared<Grid>();
    if constexpr (rows != 0 && columns != 0) {
        std::vector<Accum> intermediate(rows * columns);
        runRowBlocks(rows, intermediate.size(), smoothAlongRows<Grid, Accum>,
                     std::cref(*source), std::span<Accum>{intermediate}, std::cref(*vertical));
        runRowBlocks(rows, intermediate.size(), smoothAlongColumns<Accum, T>,
                     columns, std::span<const Accum>{intermediate},
                     std::span<T>{result->begin(), result->size()}, std::cref(*horizontal));
    }
    return result;
}
