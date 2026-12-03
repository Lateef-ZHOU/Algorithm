#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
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

    class ParameterRange final : public LinAlg::Vec3
    {
    public:
        ParameterRange(double lower, double initial, double upper)
            : LinAlg::Vec3(lower, checkedInitial(lower, initial, upper), upper) {}

    private:
        [[nodiscard]] static double checkedInitial(double lower, double initial, double upper)
        {
            constexpr double infinity = std::numeric_limits<double>::infinity();
            if (!(lower <= upper) || lower == infinity || upper == -infinity)
                throw std::invalid_argument("Invalid least-squares parameter bounds");
            const double clamped = std::isnan(initial) ? initial : std::clamp(initial, lower, upper);
            if (!std::isfinite(clamped))
                throw std::domain_error("Non-finite least-squares parameter initial value");
            return clamped;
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
        return fit<std::dynamic_extent>(y, ranges, maxIter, tol);
    }

    template<std::size_t SampleCount>
    [[nodiscard]] Parameters fit(std::span<const double, SampleCount> y, const ParameterRanges &ranges,
                                 int maxIter = 50, double tol = 1e-6) const
    {
        Parameters params{};
        for (std::size_t j = 0; j < N; ++j)
            params[j] = ranges[j].y();
        if (y.size() < N || maxIter <= 0)
            return params;

        const auto storage = std::make_unique_for_overwrite<double[]>(y.size());
        const std::span<double, SampleCount> predicted{storage.get(), y.size()};
        const std::span<const double, SampleCount> predictedValues = predicted;
        predict(predicted, params);
        double lambda = 1e-3;
        double sse = sumSquaredError(y, predictedValues);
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

            predict(predicted, next);
            const double nextSse = sumSquaredError(y, predictedValues);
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
            const auto &range = ranges[j];
            double &value = params[j];
            if (value < range.x())
                value = range.x();
            else if (range.z() < value)
                value = range.z();
            finite = std::isfinite(value) && finite;
        }
        return finite;
    }

    void predict(std::span<double> values, const Parameters &params) const
    {
        for (std::size_t i = 0; i < values.size(); ++i)
            values[i] = valueAt(static_cast<double>(i), params);
    }

    template<std::size_t SampleCount>
    [[nodiscard]] static double sumSquaredError(std::span<const double, SampleCount> observed,
                                                std::span<const double, SampleCount> predicted) noexcept
    {
        double sse = 0.0;
        for (std::size_t i = 0; i < observed.size(); ++i) {
            const double residual = observed[i] - predicted[i];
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
