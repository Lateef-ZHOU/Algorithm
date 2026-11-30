#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <utility>

#include "ObjectPolicy.h"

// 模型只提供算值函数。成员指针列出参与拟合的 double 系数，其余参数保持初值。
template<ValueObject ParamsT, double ParamsT::*... Coefficients>
    requires (sizeof...(Coefficients) > 0)
class LeastSquaresFit
{
    static constexpr std::size_t count = sizeof...(Coefficients);
    static constexpr std::array fields{Coefficients...};
    using Matrix = std::array<std::array<double, count + 1>, count>;

protected:
    using Gradient = std::array<double, count>;
    using Linearize = double (*)(const ParamsT &, double, Gradient &);
    using AdjustStep = void (*)(ParamsT &);

    LeastSquaresFit() = default;
    virtual ~LeastSquaresFit() = default;
    DISABLE_COPY_MOVE(LeastSquaresFit)

    [[nodiscard]] virtual double valueAt(const ParamsT &params, double x) const = 0;

    // x 为谱行的零基下标。模型可以额外提供解析导数和候选参数调整。
    [[nodiscard]] ParamsT fit(const std::span<const double> &y, ParamsT params,
                              int maxIter = 50, double tol = 1e-6,
                              Linearize linearize = nullptr, AdjustStep adjustStep = nullptr) const
    {
        if (y.size() < count || maxIter <= 0)
            return params;

        double lambda = 1e-3;
        double sse = sumSquaredError(y, params);
        for (int iter = 0; iter < maxIter; ++iter) {
            auto system = normalEquations(y, params, lambda, linearize);
            const auto delta = solve(system);
            if (!delta) {
                lambda *= 10.0;
                continue;
            }

            auto next = params;
            for (std::size_t j = 0; j < count; ++j)
                next.*fields[j] += (*delta)[j];
            if (adjustStep)
                adjustStep(next);

            const double nextSse = sumSquaredError(y, next);
            if (nextSse < sse) {
                params = std::move(next);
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
    [[nodiscard]] double sumSquaredError(std::span<const double> y, const ParamsT &params) const
    {
        double sse = 0.0;
        for (std::size_t i = 0; i < y.size(); ++i) {
            const double residual = y[i] - valueAt(params, static_cast<double>(i));
            sse += residual * residual;
        }
        return sse;
    }

    [[nodiscard]] static ParamsT perturb(ParamsT params, double ParamsT::*field)
    {
        const double step = std::sqrt(std::numeric_limits<double>::epsilon())
                          * std::max(1.0, std::abs(params.*field));
        params.*field += step;
        return params;
    }

    static void accumulate(Matrix &system, const Gradient &jacobian, double residual)
    {
        for (std::size_t r = 0; r < count; ++r) {
            system[r][count] += jacobian[r] * residual;
            for (std::size_t c = 0; c < count; ++c)
                system[r][c] += jacobian[r] * jacobian[c];
        }
    }

    void accumulateDifferences(Matrix &system, std::span<const double> y, const ParamsT &params) const
    {
        const std::array shifted{perturb(params, Coefficients)...};
        Gradient steps{};
        for (std::size_t j = 0; j < count; ++j)
            steps[j] = shifted[j].*fields[j] - params.*fields[j];

        for (std::size_t i = 0; i < y.size(); ++i) {
            const double x = static_cast<double>(i);
            const double model = valueAt(params, x);
            Gradient jacobian{};
            for (std::size_t j = 0; j < count; ++j)
                jacobian[j] = (valueAt(shifted[j], x) - model) / steps[j];
            accumulate(system, jacobian, y[i] - model);
        }
    }

    [[nodiscard]] Matrix normalEquations(std::span<const double> y, const ParamsT &params,
                                         double lambda, Linearize linearize) const
    {
        Matrix system{};
        if (linearize) {
            for (std::size_t i = 0; i < y.size(); ++i) {
                Gradient jacobian{};
                const double model = linearize(params, static_cast<double>(i), jacobian);
                accumulate(system, jacobian, y[i] - model);
            }
        } else {
            accumulateDifferences(system, y, params);
        }
        for (std::size_t j = 0; j < count; ++j)
            system[j][j] *= 1.0 + lambda;
        return system;
    }

    [[nodiscard]] static std::optional<Gradient> solve(Matrix &system)
    {
        for (std::size_t col = 0; col < count; ++col) {
            std::size_t pivot = col;
            for (std::size_t row = col + 1; row < count; ++row)
                if (std::abs(system[row][col]) > std::abs(system[pivot][col]))
                    pivot = row;
            if (!std::isfinite(system[pivot][col]) || std::abs(system[pivot][col]) < 1e-15)
                return std::nullopt;
            std::swap(system[pivot], system[col]);
            for (std::size_t row = col + 1; row < count; ++row) {
                const double factor = system[row][col] / system[col][col];
                for (std::size_t k = col; k <= count; ++k)
                    system[row][k] -= factor * system[col][k];
            }
        }

        Gradient delta{};
        for (std::size_t row = count; row > 0;) {
            --row;
            double value = system[row][count];
            for (std::size_t col = row + 1; col < count; ++col)
                value -= system[row][col] * delta[col];
            delta[row] = value / system[row][row];
        }
        return delta;
    }
};
