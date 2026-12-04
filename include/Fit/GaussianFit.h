#pragma once
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>

#include "LeastSquaresFit.h"
#include "Math/Matrix.h"

struct GaussianParams
{
    double A = 1.0;  ///< 峰幅值
    double x0 = 0.0; ///< 峰位（bin）
    double w = 1.0;  ///< 高斯宽（σ，bin）
    double d = 0.0;  ///< 基底
};

template<std::size_t SampleCount>
    requires (SampleCount > 0 && SampleCount != std::dynamic_extent)
class GaussFit final : public LeastSquaresFit<4, SampleCount>
{
    using Base = LeastSquaresFit<4, SampleCount>;
    using typename Base::Evaluation;
    using typename Base::ParameterRanges;

public:
    // 基类构造完成后再拟合，算值调用可派发到本层。
    explicit GaussFit(std::span<const double, SampleCount> y, int maxIter = 50, double tol = 1e-6)
        : GaussFit(y, estimateInitial(y), maxIter, tol) {}

    explicit GaussFit(std::span<const double, SampleCount> y, const GaussianParams &initial,
                      int maxIter = 50, double tol = 1e-6)
        : params(fitGaussian(y, initial, maxIter, tol)) {}

    const GaussianParams params;

private:
    [[nodiscard]] static GaussianParams toParams(const ParameterRanges &ranges) noexcept
    {
        const auto &[A, x0, w, d] = ranges;
        return {A.value(), x0.value(), w.value(), d.value()};
    }

    [[nodiscard]] static double gaussianKernel(double dx) noexcept
    {
        return std::exp(-0.5 * dx * dx);
    }

    [[nodiscard]] LinAlg::ColumnVector<SampleCount> predict(const ParameterRanges &ranges) const noexcept override
    {
        const auto [A, x0, w, d] = toParams(ranges);
        LinAlg::ColumnVector<SampleCount> predicted;
        for (std::size_t i = 0; i < SampleCount; ++i)
            predicted[i][0] = A * gaussianKernel((static_cast<double>(i) - x0) / w) + d;
        return predicted;
    }

    [[nodiscard]] Evaluation evaluate(const ParameterRanges &ranges) const noexcept override
    {
        const auto [A, x0, w, d] = toParams(ranges);
        Evaluation evaluation;
        for (std::size_t i = 0; i < SampleCount; ++i) {
            const double dx = (static_cast<double>(i) - x0) / w;
            const double expv = gaussianKernel(dx);
            const double signal = A * expv;
            evaluation.predicted[i][0] = signal + d;
            auto gradient = evaluation.jacobian[i];
            gradient[0] = expv;
            gradient[1] = signal * dx / w;
            gradient[2] = signal * dx * dx / w;
            gradient[3] = 1.0;
        }
        return evaluation;
    }

    [[nodiscard]] GaussianParams fitGaussian(std::span<const double, SampleCount> y, const GaussianParams &initial,
                                              int maxIter, double tol) const
    {
        constexpr double infinity = std::numeric_limits<double>::infinity();
        constexpr double minWidth = 1e-6;
        const auto &[A, x0, w, d] = initial;
        try {
            const ParameterRanges ranges{{
                {-infinity, A, infinity},
                {-infinity, x0, infinity},
                {minWidth, w, infinity},
                {-infinity, d, infinity}
            }};
            return toParams(Base::fit(y, ranges, maxIter, tol));
        } catch (const std::domain_error &) {
            // 初值无法钳为有限值时交回该组初值。
            return initial;
        }
    }

    // 初值估计：基底取两端均值，峰位/幅值取最大点，宽由半高全宽 / 2.3548 估。
    [[nodiscard]] static GaussianParams estimateInitial(std::span<const double, SampleCount> y)
    {
        GaussianParams p;
        p.d = (y.front() + y.back()) * 0.5;

        std::size_t iMax = 0;
        double yMax = y[0];
        for (std::size_t i = 1; i < y.size(); ++i)
        {
            if (y[i] > yMax)
            {
                yMax = y[i];
                iMax = i;
            }
        }
        p.A = yMax - p.d;
        p.x0 = static_cast<double>(iMax);

        const double halfMax = p.d + p.A * 0.5;
        std::size_t left = iMax, right = iMax;
        while (left > 0 && y[left] > halfMax) --left;
        while (right < y.size() - 1 && y[right] > halfMax) ++right;
        if (right > left)
            p.w = static_cast<double>(right - left) / 2.3548;

        if (p.A <= 0.0) p.A = 1.0;

        return p;
    }
};

static_assert(ValueObject<GaussianParams>);
static_assert(StationaryObject<GaussFit<4>>);
