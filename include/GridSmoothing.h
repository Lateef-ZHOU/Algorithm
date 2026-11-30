#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <memory>
#include <optional>
#include <thread>
#include <type_traits>
#include <vector>

#include "Grid2D.h"
#include "Matrix.h"

// 权重依次对应前一项、当前项、后一项。每轴独立归一化，网格边缘延拓端点。
// 空输入或任一组权重含非有限值、负数、全零时返回空。零权重的样本不参与运算。
template<MappingLike RowAxis, MappingLike ColumnAxis, class Wind, std::floating_point T>
[[nodiscard]] std::shared_ptr<const Grid2D<RowAxis, ColumnAxis, Wind, T>> smoothGrid(
    const std::shared_ptr<const Grid2D<RowAxis, ColumnAxis, Wind, T>> &source,
    const LinAlg::Vec3 &rowWeights, const LinAlg::Vec3 &columnWeights)
{
    using Grid = Grid2D<RowAxis, ColumnAxis, Wind, T>;
    using Accum = std::common_type_t<T, double>;
    constexpr auto rows = static_cast<std::size_t>(RowAxis::count);
    constexpr auto columns = static_cast<std::size_t>(ColumnAxis::count);

    const auto normalize = [](const LinAlg::Vec3 &weights) -> std::optional<std::array<double, 3>> {
        const double a = weights.x(), b = weights.y(), c = weights.z();
        if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || a < 0 || b < 0 || c < 0)
            return std::nullopt;
        const double maximum = std::max({a, b, c});
        if (maximum == 0)
            return std::nullopt;
        const double first = a / maximum, center = b / maximum, last = c / maximum;
        const double sum = first + center + last;
        return std::array{first / sum, center / sum, last / sum};
    };
    const auto vertical = normalize(rowWeights);
    const auto horizontal = normalize(columnWeights);
    if (!source || !vertical || !horizontal)
        return {};

    auto result = std::make_shared<Grid>();
    if constexpr (rows == 0 || columns == 0) {
        return result;
    } else {
        std::vector<Accum> intermediate(rows * columns);
        const auto weighted = [](Accum before, Accum center, Accum after,
                                 const std::array<double, 3> &weights) noexcept {
            return (weights[0] == 0 ? Accum{} : before * weights[0])
                 + (weights[1] == 0 ? Accum{} : center * weights[1])
                 + (weights[2] == 0 ? Accum{} : after * weights[2]);
        };

        // 两遍都按连续的整行分组，小网格留在调用线程。
        constexpr std::size_t samplesPerWorker = 16 * 1024;
        const auto concurrency = std::max<std::size_t>(1, std::thread::hardware_concurrency());
        const auto workers = std::min({rows, concurrency, std::max<std::size_t>(1, intermediate.size() / samplesPerWorker)});
        const auto parallelRows = [&](const auto &work) {
            std::vector<std::jthread> threads;
            threads.reserve(workers - 1);
            const auto block = rows / workers;
            for (std::size_t i = 0; i + 1 < workers; ++i)
                threads.emplace_back(work, i * block, (i + 1) * block);
            work((workers - 1) * block, rows);
        }; // 本遍的 jthread 全部汇合后才返回。

        parallelRows([&](std::size_t first, std::size_t last) {
            for (std::size_t row = first; row < last; ++row) {
                const auto before = source->row(row == 0 ? 0 : row - 1);
                const auto center = source->row(row);
                const auto after = source->row(std::min(row + 1, rows - 1));
                for (std::size_t col = 0; col < columns; ++col)
                    intermediate[row * columns + col] = weighted(before[col], center[col], after[col], *vertical);
            }
        });
        parallelRows([&](std::size_t first, std::size_t last) {
            for (std::size_t row = first; row < last; ++row) {
                const auto offset = row * columns;
                for (std::size_t col = 0; col < columns; ++col) {
                    const auto before = col == 0 ? 0 : col - 1;
                    const auto after = std::min(col + 1, columns - 1);
                    (*result)[offset + col] = static_cast<T>(weighted(
                        intermediate[offset + before], intermediate[offset + col],
                        intermediate[offset + after], *horizontal));
                }
            }
        });
        return result;
    }
}
