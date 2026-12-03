#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <ranges>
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

        [[nodiscard]] bool applyDelta(double delta) noexcept
        {
            return setValue(value_ + delta);
        }

        // 候选使用与当前参数相同的上下界，值已在该区间内钳位。
        void setValue(const ParameterRange &candidate) noexcept
        {
            value_ = candidate.value_;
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
        if constexpr (SampleCount < N)
            return ranges;
        if (maxIter <= 0)
            return ranges;

        LinAlg::ColumnVector<SampleCount> observed;
        std::ranges::for_each(std::views::iota(std::size_t{0}, SampleCount),
            [&observed, &y](std::size_t index) {
                observed[index][0] = y[index];
            });

        double lambda = 1e-3;
        double sse = LinAlg::norm2(observed - predict(ranges));
        for (; maxIter > 0; --maxIter) {
            if (auto [coefficients, rhs] = normalEquations(observed, evaluate(ranges), lambda);
                const auto delta = LinAlg::solveByPivotedGaussianElimination(
                    std::move(coefficients), std::move(rhs))) {
                auto candidate = ranges;
                std::size_t i = 0;
                while (i < N && candidate[i].applyDelta((*delta)(i, 0)))
                    ++i;

                if (const double nextSse = i == N
                        ? LinAlg::norm2(observed - predict(candidate))
                        : sse;
                    nextSse < sse) {
                    std::ranges::for_each(std::views::iota(std::size_t{0}, N),
                        [&ranges, &candidate](std::size_t index) {
                            ranges[index].setValue(candidate[index]);
                        });
                    if ((sse - nextSse) / sse < tol)
                        break;
                    sse = nextSse;
                    lambda *= 0.1;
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
