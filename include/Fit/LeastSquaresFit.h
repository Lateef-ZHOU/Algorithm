#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "Math/Matrix.h"
#include "ObjectPolicy.h"

// N 是参数个数，SampleCount 是观测点数，参数顺序由模型定义。
template<std::size_t N, std::size_t SampleCount>
    requires (N > 0 && SampleCount != std::dynamic_extent)
class LeastSquaresFit
{
protected:
    using Parameters = std::array<double, N>;

    class ParameterRange final
    {
    public:
        ParameterRange(double lower, double initial, double upper)
            : lower_(lower), upper_(upper)
        {
            constexpr double infinity = std::numeric_limits<double>::infinity();
            if (!(lower <= upper) || lower == infinity || upper == -infinity)
                throw std::invalid_argument("Invalid least-squares parameter bounds");
            if (!setValue(initial))
                throw std::domain_error("Non-finite least-squares parameter initial value");
        }

        ParameterRange(const ParameterRange &) = default;
        ParameterRange(ParameterRange &&) = default;

        [[nodiscard]] double value() const noexcept { return value_; }

        [[nodiscard]] bool setValue(double value) noexcept
        {
            if (std::isnan(value))
                return false;
            const double clamped = std::clamp(value, lower_, upper_);
            if (!std::isfinite(clamped))
                return false;
            value_ = clamped;
            return true;
        }

    private:
        const double lower_;
        const double upper_;
        double value_{};
    };

    using ParameterRanges = std::array<ParameterRange, N>;

    // 空谱的求值结果用空数组表示。Matrix 要求正维度。
    template<std::size_t Columns>
    using SampleMatrix = std::conditional_t<SampleCount == 0,
        std::array<std::array<double, Columns>, 0>,
        LinAlg::Matrix<std::max(SampleCount, std::size_t{1}), Columns>>;

    struct Evaluation
    {
        SampleMatrix<N> jacobian;
        SampleMatrix<1> predicted;
    };

    static_assert(std::is_destructible_v<ParameterRange>
        && std::is_copy_constructible_v<ParameterRange> && std::is_move_constructible_v<ParameterRange>
        && !std::is_copy_assignable_v<ParameterRange> && !std::is_move_assignable_v<ParameterRange>);
    static_assert(ValueObject<Evaluation>);

    LeastSquaresFit() = default;
    virtual ~LeastSquaresFit() = default;
    DISABLE_COPY_MOVE(LeastSquaresFit)

    // 雅可比矩阵和预测列向量的第 i 行均对应 x = i。
    [[nodiscard]] virtual Evaluation evaluate(const ParameterRanges &params) const = 0;

    // 模型返回整行预测值，第 i 项对应 x = i。
    [[nodiscard]] virtual std::array<double, SampleCount> predict(const ParameterRanges &params) const = 0;

    // x 为零基采样下标。直接在范围副本上迭代，候选被拒绝时恢复上一组值。
    [[nodiscard]] const ParameterRanges fit(std::span<const double, SampleCount> y, ParameterRanges ranges,
                                            int maxIter = 50, double tol = 1e-6) const
    {
        if constexpr (SampleCount >= N) {
            if (maxIter <= 0)
                return ranges;

            SampleMatrix<1> observed;
            for (std::size_t i = 0; i < y.size(); ++i)
                observed[i][0] = y[i];

            double lambda = 1e-3;
            double sse = sumSquaredError(y, predict(ranges));
            for (int iter = 0; iter < maxIter; ++iter) {
                auto [coefficients, rhs] = normalEquations(observed, evaluate(ranges), lambda);
                const auto delta = LinAlg::solveByPivotedGaussianElimination(std::move(coefficients), std::move(rhs));
                if (!delta) {
                    lambda *= 10.0;
                    continue;
                }

                Parameters previous{};
                std::size_t updated = 0;
                bool changed = false;
                for (; updated < N; ++updated) {
                    auto &range = ranges[updated];
                    previous[updated] = range.value();
                    if (!range.setValue(previous[updated] + (*delta)(updated, 0)))
                        break;
                    changed = changed || range.value() != previous[updated];
                }

                if (updated == N && changed) {
                    const double nextSse = sumSquaredError(y, predict(ranges));
                    if (nextSse < sse) {
                        const double improvement = (sse - nextSse) / (sse + 1e-30);
                        sse = nextSse;
                        lambda *= 0.1;
                        if (improvement < tol)
                            break;
                        continue;
                    }
                }

                // 备份值已通过同一组固定上下界的校验，可直接恢复。
                for (std::size_t j = 0; j < updated; ++j)
                    (void)ranges[j].setValue(previous[j]);
                lambda *= 10.0;
            }
        }
        return ranges;
    }

private:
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

    [[nodiscard]] static std::pair<LinAlg::Matrix<N, N>, LinAlg::ColumnVector<N>>
    normalEquations(const SampleMatrix<1> &observed, const Evaluation &evaluation, double lambda) noexcept
    {
        const auto &[jacobian, predicted] = evaluation;
        const auto transposed = jacobian.transpose();
        auto coefficients = transposed * jacobian;
        const auto residuals = observed - predicted;
        // JᵀJ 已包含一份对角线，缩放后即加入阻尼项。
        for (std::size_t j = 0; j < N; ++j)
            coefficients[j][j] *= 1.0 + lambda;
        return {std::move(coefficients), transposed * residuals};
    }
};

static_assert(std::is_abstract_v<LeastSquaresFit<1, 1>> && RestrictedStationaryObject<LeastSquaresFit<1, 1>>);
