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
    requires (N > 0 && SampleCount > 0 && SampleCount != std::dynamic_extent)
class LeastSquaresFit
{
protected:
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

        [[nodiscard]] bool setValue(double direction, double step) noexcept
        {
            return setValue(value_ + direction * step);
        }

        [[nodiscard]] bool setValue(const ParameterRange &candidate) noexcept
        {
            if (lower_ != candidate.lower_ || upper_ != candidate.upper_)
                return setValue(candidate.value_);
            value_ = candidate.value_;
            return true;
        }

    private:
        const double lower_;
        const double upper_;
        double value_{};
    };

    using ParameterRanges = std::array<ParameterRange, N>;

    struct Evaluation
    {
        LinAlg::Matrix<SampleCount, N> jacobian;
        LinAlg::ColumnVector<SampleCount> predicted;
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

    // 预测列向量的第 i 行对应 x = i。
    [[nodiscard]] virtual LinAlg::ColumnVector<SampleCount> predict(const ParameterRanges &params) const = 0;

    // x 为零基采样下标。每轮在参数副本上评估候选，误差下降后提交候选值。
    [[nodiscard]] const ParameterRanges fit(std::span<const double, SampleCount> y, ParameterRanges ranges,
                                            int maxIter = 50, double tol = 1e-6) const
    {
        if (SampleCount < N || maxIter <= 0)
            return ranges;

        LinAlg::ColumnVector<SampleCount> observed;
        for (std::size_t i = 0; i < y.size(); ++i)
            observed[i][0] = y[i];

        double lambda = 1e-3;
        double sse = LinAlg::norm2(observed - predict(ranges));
        for (int iter = 0; iter < maxIter; ++iter) {
            auto [coefficients, rhs] = normalEquations(observed, evaluate(ranges), lambda);
            const auto delta = LinAlg::solveByPivotedGaussianElimination(std::move(coefficients), std::move(rhs));
            if (!delta) {
                lambda *= 10.0;
                continue;
            }

            auto candidate = ranges;
            bool valid = true;
            bool changed = false;
            for (std::size_t i = 0; i < N; ++i) {
                if (!candidate[i].setValue((*delta)(i, 0), 1.0)) {
                    valid = false;
                    break;
                }
                changed = changed || candidate[i].value() != ranges[i].value();
            }

            if (valid && changed) {
                const double nextSse = LinAlg::norm2(observed - predict(candidate));
                if (nextSse < sse) {
                    // 候选值已通过同一组固定上下界的校验。
                    for (std::size_t i = 0; i < N; ++i)
                        (void)ranges[i].setValue(candidate[i]);
                    const double improvement = (sse - nextSse) / (sse + 1e-30);
                    sse = nextSse;
                    lambda *= 0.1;
                    if (improvement < tol)
                        break;
                    continue;
                }
            }

            lambda *= 10.0;
        }
        return ranges;
    }

private:
    [[nodiscard]] static std::pair<LinAlg::SquareMatrix<N>, LinAlg::ColumnVector<N>>
    normalEquations(const LinAlg::ColumnVector<SampleCount> &observed, const Evaluation &evaluation,
                    double lambda) noexcept
    {
        const auto &[jacobian, predicted] = evaluation;
        const auto transposed = jacobian.transpose();
        LinAlg::SquareMatrix<N> coefficients{transposed * jacobian};
        const auto residuals = observed - predicted;
        // JᵀJ 已包含一份对角线，缩放后即加入阻尼项。
        coefficients.scaleDiagonal(1.0 + lambda);
        return {std::move(coefficients), transposed * residuals};
    }
};

static_assert(std::is_abstract_v<LeastSquaresFit<1, 1>> && RestrictedStationaryObject<LeastSquaresFit<1, 1>>);
