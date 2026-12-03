#pragma once
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <utility>

namespace LinAlg
{
    template<std::size_t N>
    using AugmentedMatrix = std::array<std::array<double, N + 1>, N>;

    // 最后一列为方程右端项。消元在传入矩阵的副本中进行。
    template<std::size_t N, std::size_t Columns>
        requires (Columns == N + 1)
    [[nodiscard]] std::optional<std::array<double, N>> solve(std::array<std::array<double, Columns>, N> system) noexcept
    {
        for (std::size_t col = 0; col < N; ++col) {
            std::size_t pivot = col;
            for (std::size_t row = col + 1; row < N; ++row)
                if (std::abs(system[row][col]) > std::abs(system[pivot][col]))
                    pivot = row;
            if (!std::isfinite(system[pivot][col]) || std::abs(system[pivot][col]) < 1e-15)
                return std::nullopt;

            std::swap(system[pivot], system[col]);
            for (std::size_t row = col + 1; row < N; ++row) {
                const double factor = system[row][col] / system[col][col];
                for (std::size_t k = col; k <= N; ++k)
                    system[row][k] -= factor * system[col][k];
            }
        }

        std::array<double, N> solution{};
        for (std::size_t row = N; row > 0;) {
            --row;
            double value = system[row][N];
            for (std::size_t col = row + 1; col < N; ++col)
                value -= system[row][col] * solution[col];
            solution[row] = value / system[row][row];
            if (!std::isfinite(solution[row]))
                return std::nullopt;
        }
        return solution;
    }
} // namespace LinAlg
