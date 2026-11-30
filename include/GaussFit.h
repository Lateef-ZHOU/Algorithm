#pragma once
#include "ObjectPolicy.h"
#include <cmath>
#include <cstddef>
#include <span>
#include <utility>

// ============================================================
// GaussFit — 单峰高斯拟合（谱线 → 峰位/峰宽/幅值/基底）
//
// 「构造即拟合」：传入一段谱线（频点索引空间，与世界坐标无关），ctor 内部完成初值估计 +
// Levenberg-Marquardt 迭代。每一步算法都是 **private static** 纯函数——本类对外只有"喂一段谱、
// 读拟合结果"这一条机制化用途，不暴露任何中间步骤。
//
// 结果（params）作 **公开 const 数据成员**铺开，构造期定死、不可变：
//   GaussFit fit(spectrum.row(row));
//   fit.params.x0 ...
// 实现：公开 ctor 在初始化列表里调静态 fit() 直接初始化 const 成员（const 成员只能初始化列表
// 赋值，静态函数入列表合法）。由 RadialWindCalculation::Calc 逐行（每个距离门一条谱）调用。
//
// 成员函数都在类内定义（header-only，单文件）。
// ============================================================
class GaussFit final
{
public:
    DISABLE_COPY_MOVE(GaussFit)
    struct Params
    {
        double A = 1.0;  ///< 峰幅值
        double x0 = 0.0; ///< 峰位（bin）
        double w = 1.0;  ///< 高斯宽（σ，bin）
        double d = 0.0;  ///< 基底
    };

    // 只在构造期间借用连续谱线，不保存视图；少于 4 点时仅以初值落定。
    explicit GaussFit(const std::span<const double> &y, int maxIter = 50, double tol = 1e-6)
        : params(fit(y, maxIter, tol))
    {
    }

    const Params params; ///< 拟合参数，构造期定死

private:
    // ── 私有算法步骤（全部静态纯函数）──
    [[nodiscard]] static double gauss(double x, double A, double x0, double w, double d)
    {
        const double dx = (x - x0) / w;
        return A * std::exp(-0.5 * dx * dx) + d;
    }
    // 残差平方和（SSE）：模型 gauss(i; p) 与样本 y 的逐点差平方累加，拟合优度度量。
    [[nodiscard]] static double sumSquaredError(const std::span<const double> &y, const Params &p)
    {
        double sse = 0.0;
        for (std::size_t i = 0; i < y.size(); ++i)
        {
            const double r = y[i] - gauss(static_cast<double>(i), p.A, p.x0, p.w, p.d);
            sse += r * r;
        }
        return sse;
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
    // 拟合主体（Levenberg-Marquardt）：estimateInitial → 迭代，返回参数。
    // 少于 4 点（参数个数）→ 仅以初值落定。
    [[nodiscard]] static Params fit(const std::span<const double> &y, int maxIter, double tol)
    {
        constexpr int NP = 4;

        Params p0 = estimateInitial(y);
        if (y.size() < NP) return p0;

        double A = p0.A, x0 = p0.x0, w = p0.w, d = p0.d;

        double lambda = 1e-3;
        double sse = sumSquaredError(y, {A, x0, w, d});

        for (int iter = 0; iter < maxIter; ++iter)
        {
            double JtJ[NP][NP] = {};
            double Jtr[NP] = {};

            for (std::size_t i = 0; i < y.size(); ++i)
            {
                const double xi = static_cast<double>(i);
                const double dx = (xi - x0) / w;
                const double expv = std::exp(-0.5 * dx * dx);
                const double ri = y[i] - (A * expv + d);

                double J[NP];
                J[0] = expv;
                J[1] = A * expv * dx / w;
                J[2] = A * expv * dx * dx / w;
                J[3] = 1.0;

                for (int r = 0; r < NP; ++r)
                {
                    Jtr[r] += J[r] * ri;
                    for (int c = 0; c < NP; ++c)
                        JtJ[r][c] += J[r] * J[c];
                }
            }

            double H[NP][NP];
            for (int r = 0; r < NP; ++r)
            {
                for (int c = 0; c < NP; ++c)
                    H[r][c] = JtJ[r][c];
                H[r][r] *= 1.0 + lambda;
            }

            double aug[NP][NP + 1];
            for (int r = 0; r < NP; ++r)
            {
                for (int c = 0; c < NP; ++c)
                    aug[r][c] = H[r][c];
                aug[r][NP] = Jtr[r];
            }

            bool singular = false;
            for (int col = 0; col < NP; ++col)
            {
                int pivotRow = col;
                for (int r = col + 1; r < NP; ++r)
                    if (std::abs(aug[r][col]) > std::abs(aug[pivotRow][col]))
                        pivotRow = r;
                if (pivotRow != col)
                    for (int c = 0; c <= NP; ++c)
                        std::swap(aug[col][c], aug[pivotRow][c]);
                if (std::abs(aug[col][col]) < 1e-15)
                {
                    singular = true;
                    break;
                }
                for (int r = col + 1; r < NP; ++r)
                {
                    const double factor = aug[r][col] / aug[col][col];
                    for (int c = col; c <= NP; ++c)
                        aug[r][c] -= factor * aug[col][c];
                }
            }

            if (singular)
            {
                lambda *= 10.0;
                continue;
            }

            double dp[NP];
            for (int r = NP - 1; r >= 0; --r)
            {
                dp[r] = aug[r][NP];
                for (int c = r + 1; c < NP; ++c)
                    dp[r] -= aug[r][c] * dp[c];
                dp[r] /= aug[r][r];
            }

            const double A_new = A + dp[0];
            const double x0_new = x0 + dp[1];
            double w_new = w + dp[2];
            const double d_new = d + dp[3];

            if (w_new <= 0.0) w_new = std::abs(w_new) + 1e-6;

            if (const double sse_new = sumSquaredError(y, {A_new, x0_new, w_new, d_new}); sse_new < sse)
            {
                A = A_new;
                x0 = x0_new;
                w = w_new;
                d = d_new;

                const double improvement = (sse - sse_new) / (sse + 1e-30);
                sse = sse_new;
                lambda *= 0.1;

                if (improvement < tol)
                    break;
            }
            else
            {
                lambda *= 10.0;
            }
        }

        return {A, x0, std::abs(w), d};
    }
};

static_assert(StationaryObject<GaussFit>);
static_assert(ValueObject<GaussFit::Params>);
