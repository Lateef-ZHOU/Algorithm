#pragma once
#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <memory>
#include <numbers>
#include <numeric>
#include <span>

#include "Grid2D.h"
#include "Math/Matrix.h"

// Row 沿行下标变化，Column 沿列下标变化。
enum class GridAxis { Row, Column };

namespace GridSmoothingDetail
{
template<std::size_t Window>
[[nodiscard]] constexpr std::size_t clampedSample(
    std::size_t coordinate, std::size_t count, std::size_t tap) noexcept
{
    constexpr auto center = Window / 2;
    return tap < center
        ? coordinate - std::min(coordinate, center - tap)
        : coordinate + std::min(count - 1 - coordinate, tap - center);
}

template<std::size_t Window>
[[nodiscard]] double smoothEdge(const double *samples, std::size_t coordinate, std::size_t count,
                               std::span<const double, Window> kernel) noexcept
{
    double value = samples[clampedSample<Window>(coordinate, count, 0)] * kernel[0];
    for (std::size_t tap = 1; tap < Window; ++tap)
        value += samples[clampedSample<Window>(coordinate, count, tap)] * kernel[tap];
    return value;
}
}

// 权重按所选轴的下标顺序排列，第 Window / 2 项对应当前格点。
// 权重按和值归一化，轴外取最近端点。空输入或归一化失败时返回空指针。
template<GridAxis Axis, std::size_t Window, Grid2DLike Grid>
    requires std::default_initializable<Grid>
[[nodiscard]] std::shared_ptr<const Grid> smoothAlong(
    const std::shared_ptr<const Grid> &source, const LinAlg::RowVector<Window> &weights)
{
    static_assert(Axis == GridAxis::Row || Axis == GridAxis::Column);
    if (!source)
        return {};

    const auto rawWeights = weights[0];
    const auto normalized = weights / std::accumulate(rawWeights.begin(), rawWeights.end(), 0.0);
    if (!normalized)
        return {};
    const auto kernel = (*normalized)[0];

    using BaseGrid = Grid2D<typename Grid::RowAxisType, typename Grid::ColumnAxisType>;
    constexpr auto rows = Grid::RowAxisType::count;
    constexpr auto columns = Grid::ColumnAxisType::count;
    auto result = std::make_shared<Grid>();
    const BaseGrid &input = *source;
    BaseGrid &output = *result;

#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t rowIndex = 0; rowIndex < static_cast<std::ptrdiff_t>(rows); ++rowIndex) {
        const auto row = static_cast<std::size_t>(rowIndex);
        const auto rowOffset = row * columns;
        auto *destination = &output[rowOffset];
        if constexpr (Axis == GridAxis::Row) {
            // 每个窗系数只定位一次源行，再连续处理整行。
            const auto first = GridSmoothingDetail::clampedSample<Window>(row, rows, 0);
            const auto *firstRow = &input[first * columns];
            for (std::size_t col = 0; col < columns; ++col)
                destination[col] = firstRow[col] * kernel[0];
            for (std::size_t tap = 1; tap < Window; ++tap) {
                const auto sample = GridSmoothingDetail::clampedSample<Window>(row, rows, tap);
                const auto *sampleRow = &input[sample * columns];
                const double weight = kernel[tap];
                for (std::size_t col = 0; col < columns; ++col)
                    destination[col] += sampleRow[col] * weight;
            }
        } else {
            // [firstFull, endFull) 内的每个窗口都完整落在当前行。
            constexpr auto center = Window / 2;
            constexpr auto firstFull = Window <= columns ? center : columns;
            constexpr auto endFull = Window <= columns ? columns - (Window - 1 - center) : columns;
            const auto *samples = &input[rowOffset];
            std::size_t col = 0;
            for (; col < firstFull; ++col)
                destination[col] = GridSmoothingDetail::smoothEdge(samples, col, columns, kernel);
            for (; col < endFull; ++col) {
                const auto *window = samples + (col - center);
                double value = window[0] * kernel[0];
                for (std::size_t tap = 1; tap < Window; ++tap)
                    value += window[tap] * kernel[tap];
                destination[col] = value;
            }
            for (; col < columns; ++col)
                destination[col] = GridSmoothingDetail::smoothEdge(samples, col, columns, kernel);
        }
    }
    return result;
}

template<GridAxis Axis, std::size_t Window = 3, Grid2DLike Grid>
    requires (Window > 0 && std::default_initializable<Grid>)
[[nodiscard]] std::shared_ptr<const Grid> smoothAverage(const std::shared_ptr<const Grid> &source)
{
    LinAlg::RowVector<Window> weights;
    std::ranges::fill(weights[0], 1.0);
    return smoothAlong<Axis>(source, weights);
}

template<GridAxis Axis, std::size_t Window = 7, Grid2DLike Grid>
    requires (Window > 0 && std::default_initializable<Grid>)
[[nodiscard]] std::shared_ptr<const Grid> smoothHann(const std::shared_ptr<const Grid> &source)
{
    LinAlg::RowVector<Window> weights;
    if constexpr (Window == 1) {
        weights[0][0] = 1.0;
    } else {
        for (std::size_t i = 1; i < Window - 1; ++i) {
            const double phase = 2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(Window - 1);
            weights[0][i] = 0.5 * (1.0 - std::cos(phase));
        }
    }
    return smoothAlong<Axis>(source, weights);
}

template<GridAxis Axis, std::size_t Window = 3, Grid2DLike Grid>
    requires (Window > 0 && std::default_initializable<Grid>)
[[nodiscard]] std::shared_ptr<const Grid> smoothGaussian(const std::shared_ptr<const Grid> &source)
{
    constexpr double center = static_cast<double>(Window - 1) * 0.5;
    constexpr double sigma = static_cast<double>(Window) / 5.0;
    LinAlg::RowVector<Window> weights;
    for (std::size_t i = 0; i < Window; ++i) {
        const double distance = (static_cast<double>(i) - center) / sigma;
        weights[0][i] = std::exp(-0.5 * distance * distance);
    }
    return smoothAlong<Axis>(source, weights);
}
