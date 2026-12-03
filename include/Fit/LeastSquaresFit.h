#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "Math/Matrix.h"
#include "ObjectPolicy.h"

// 参数顺序由模型定义，迭代器只处理 N 个系数和固定的逐项上下界。
template<std::size_t N>
    requires (N > 0)
class LeastSquaresFit
{
    using Matrix = std::array<std::array<double, N + 1>, N>;

protected:
    using Parameters = std::array<double, N>;

    class ParameterRange final : private LinAlg::Vec3
    {
    public:
        constexpr ParameterRange() noexcept = default;
        ParameterRange(double lower, double initial, double upper)
            : LinAlg::Vec3(lower, checkedInitial(lower, initial, upper), upper) {}

        [[nodiscard]] constexpr double initial() const noexcept { return y(); }

        [[nodiscard]] double clamp(double value) const noexcept
        {
            return clampToBounds(value, x(), z());
        }

    private:
        [[nodiscard]] static double checkedInitial(double lower, double initial, double upper)
        {
            constexpr double infinity = std::numeric_limits<double>::infinity();
            if (!(lower <= upper) || lower == infinity || upper == -infinity)
                throw std::invalid_argument("Invalid least-squares parameter bounds");
            return clampToBounds(initial, lower, upper);
        }

        [[nodiscard]] static double clampToBounds(double value, double lower, double upper) noexcept
        {
            return std::isnan(value) ? value : std::clamp(value, lower, upper);
        }
    };

    using ParameterRanges = std::array<ParameterRange, N>;

    struct Evaluation
    {
        double value;
        Parameters gradient;
    };

    static_assert(ValueObject<ParameterRange>);
    static_assert(ValueObject<Evaluation>);

    LeastSquaresFit() = default;
    virtual ~LeastSquaresFit() = default;
    DISABLE_COPY_MOVE(LeastSquaresFit)

    [[nodiscard]] virtual Evaluation evaluate(double x, const Parameters &params) const = 0;

    // 只比较误差时用此入口，模型可覆写以省去偏导计算。
    [[nodiscard]] virtual double valueAt(double x, const Parameters &params) const
    {
        return evaluate(x, params).value;
    }

    // x 为零基采样下标。范围对象提供已钳位的初值，候选参数求值前使用同一组闭区间。
    [[nodiscard]] Parameters fit(const std::span<const double> &y, const ParameterRanges &ranges,
                                 int maxIter = 50, double tol = 1e-6) const
    {
        Parameters params{};
        bool finite = true;
        for (std::size_t j = 0; j < N; ++j) {
            params[j] = ranges[j].initial();
            finite = std::isfinite(params[j]) && finite;
        }
        if (!finite || y.size() < N || maxIter <= 0)
            return params;

        double lambda = 1e-3;
        double sse = sumSquaredError(y, params);
        for (int iter = 0; iter < maxIter; ++iter) {
            auto system = normalEquations(y, params, lambda);
            const auto delta = solve(system);
            if (!delta) {
                lambda *= 10.0;
                continue;
            }

            auto next = params;
            for (std::size_t j = 0; j < N; ++j)
                next[j] += (*delta)[j];
            if (!project(next, ranges) || next == params) {
                lambda *= 10.0;
                continue;
            }

            const double nextSse = sumSquaredError(y, next);
            if (nextSse < sse) {
                params = next;
                const double improvement = (sse - nextSse) / (sse + 1e-30);
                sse = nextSse;
                lambda *= 0.1;
                if (improvement < tol)
                    break;
            } else {
                lambda *= 10.0;
            }
        }
        return params;
    }

private:
    [[nodiscard]] static bool project(Parameters &params, const ParameterRanges &ranges) noexcept
    {
        bool finite = true;
        for (std::size_t j = 0; j < N; ++j) {
            params[j] = ranges[j].clamp(params[j]);
            finite = std::isfinite(params[j]) && finite;
        }
        return finite;
    }

    [[nodiscard]] double sumSquaredError(std::span<const double> y, const Parameters &params) const
    {
        double sse = 0.0;
        for (std::size_t i = 0; i < y.size(); ++i) {
            const double residual = y[i] - valueAt(static_cast<double>(i), params);
            sse += residual * residual;
        }
        return sse;
    }

    [[nodiscard]] Matrix normalEquations(std::span<const double> y, const Parameters &params, double lambda) const
    {
        Matrix system{};
        for (std::size_t i = 0; i < y.size(); ++i) {
            const auto [value, gradient] = evaluate(static_cast<double>(i), params);
            const double residual = y[i] - value;
            for (std::size_t r = 0; r < N; ++r) {
                system[r][N] += gradient[r] * residual;
                for (std::size_t c = 0; c < N; ++c)
                    system[r][c] += gradient[r] * gradient[c];
            }
        }
        for (std::size_t j = 0; j < N; ++j)
            system[j][j] *= 1.0 + lambda;
        return system;
    }

    [[nodiscard]] static std::optional<Parameters> solve(Matrix &system)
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

        Parameters delta{};
        for (std::size_t row = N; row > 0;) {
            --row;
            double value = system[row][N];
            for (std::size_t col = row + 1; col < N; ++col)
                value -= system[row][col] * delta[col];
            delta[row] = value / system[row][row];
            if (!std::isfinite(delta[row]))
                return std::nullopt;
        }
        return delta;
    }
};

static_assert(std::is_abstract_v<LeastSquaresFit<1>> && RestrictedStationaryObject<LeastSquaresFit<1>>);
