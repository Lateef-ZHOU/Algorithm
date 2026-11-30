#pragma once
#include <cmath>
#include <cstddef>
#include <span>

#include "LeastSquaresFit.h"

struct GaussFitParams
{
    double A = 1.0;  ///< 峰幅值
    double x0 = 0.0; ///< 峰位（bin）
    double w = 1.0;  ///< 高斯宽（σ，bin）
    double d = 0.0;  ///< 基底
};

class GaussFit final : public LeastSquaresFit<GaussFitParams, &GaussFitParams::A, &GaussFitParams::x0,
                                              &GaussFitParams::w, &GaussFitParams::d>
{
public:
    using Params = GaussFitParams;

    // 基类构造完成后再拟合，算值调用可派发到本层。
    explicit GaussFit(const std::span<const double> &y, int maxIter = 50, double tol = 1e-6)
        : params(fitGaussian(y, maxIter, tol)) {}

    const Params params;

private:
    [[nodiscard]] double valueAt(const Params &p, double x) const noexcept override
    {
        const double dx = (x - p.x0) / p.w;
        return p.A * std::exp(-0.5 * dx * dx) + p.d;
    }

    [[nodiscard]] static double linearize(const Params &p, double x, Gradient &jacobian) noexcept
    {
        const double dx = (x - p.x0) / p.w;
        const double expv = std::exp(-0.5 * dx * dx);
        jacobian = {expv, p.A * expv * dx / p.w, p.A * expv * dx * dx / p.w, 1.0};
        return p.A * expv + p.d;
    }

    static void adjustWidth(Params &p) noexcept
    {
        if (p.w <= 0.0)
            p.w = std::abs(p.w) + 1e-6;
    }

    [[nodiscard]] Params fitGaussian(const std::span<const double> &y, int maxIter, double tol) const
    {
        auto result = fit(y, estimateInitial(y), maxIter, tol, linearize, adjustWidth);
        result.w = std::abs(result.w);
        return result;
    }

    // 初值估计：基底取两端均值，峰位/幅值取最大点，宽由半高全宽 / 2.3548 估。
    [[nodiscard]] static Params estimateInitial(const std::span<const double> &y)
    {
        Params p;
        if (y.empty()) return p;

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
        const double fwhm = static_cast<double>(right - left);
        p.w = fwhm > 0.0 ? fwhm / 2.3548 : 1.0;

        if (p.A <= 0.0) p.A = 1.0;
        if (p.w <= 0.0) p.w = 1.0;

        return p;
    }
};

static_assert(ValueObject<GaussFitParams>);
static_assert(StationaryObject<GaussFit>);
static_assert(RestrictedStationaryObject<LeastSquaresFit<GaussFitParams, &GaussFitParams::A,
    &GaussFitParams::x0, &GaussFitParams::w, &GaussFitParams::d>>);
