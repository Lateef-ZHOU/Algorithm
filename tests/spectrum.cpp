#include "RadialWind.h"
#include "DAQChannelSpec.h"

#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <span>
#include <vector>

struct ChannelSpec
{
    static constexpr const char *name = "test";
    static constexpr int rangeGateCount = 2, frequencyBinCount = 17;
    static constexpr double rangeStartM = 30, rangeStepM = 15;
    static constexpr double frequencyStartMHz = 10, frequencyStepMHz = 2;
    static constexpr double wavelengthM = 1.55e-6, zeroWindMHz = 18;
};
struct WithState : ChannelSpec { int state = 0; };
struct RuntimeWavelength : ChannelSpec { static inline double wavelengthM = 1.55e-6; };
struct RuntimeRangeGateCount : ChannelSpec { static inline int rangeGateCount = 2; };
struct NoRangeGates : ChannelSpec { static constexpr int rangeGateCount = 0; };
struct NegativeRangeGateCount : ChannelSpec { static constexpr int rangeGateCount = -2; };
struct LargeSize : ChannelSpec { static constexpr int rangeGateCount = 2147483647, frequencyBinCount = 2147483647; };
static_assert(DAQChannelSpec<ChannelSpec>);
static_assert(!DAQChannelSpec<WithState> && !DAQChannelSpec<RuntimeWavelength>);
static_assert(!DAQChannelSpec<RuntimeRangeGateCount> && !DAQChannelSpec<NoRangeGates>);
static_assert(!DAQChannelSpec<NegativeRangeGateCount> && !DAQChannelSpec<LargeSize>);
static_assert(std::same_as<decltype(Spectrum<ChannelSpec>::values), std::array<double, 34>>);
static_assert(sizeof(Spectrum<ChannelSpec>) == sizeof(std::array<double, 34>));
static_assert(Spectrum<ChannelSpec>{}.values[33] == 0);

// 公开计算入口只接受静态 Spectrum 或现有二维传输类型，不再按结构接收任意对象。
struct UnrelatedSpectrum
{
    static constexpr int rows = 2, columns = 17;
    static constexpr double rowStart = 30, rowStep = 15, columnStart = 10, columnStep = 2;
    std::array<double, 34> values{};
    bool complete() const { return true; }
    bool hasValidAxes() const { return true; }
    std::span<const double> row(std::size_t index) const
    {
        return {values.data() + index * columns, columns};
    }
};
template<class T>
concept CanCalculate = requires(const T &value) { RadialWind::Calc(value, 0.775, 18.0); };
static_assert(CanCalculate<Spectrum<ChannelSpec>> && CanCalculate<LinearArray2D<double>>);
static_assert(!CanCalculate<UnrelatedSpectrum> && !CanCalculate<LinearArray2D<float>>);
static_assert(!CanCalculate<std::array<double, 34>> && !CanCalculate<std::span<const double>>);

bool same(const RadialWind::Result &a, const RadialWind::Result &b)
{
    return a.ws.sameAxis(b.ws) && a.cnr.sameAxis(b.cnr)
        && static_cast<const std::vector<double>&>(a.ws) == static_cast<const std::vector<double>&>(b.ws)
        && static_cast<const std::vector<double>&>(a.cnr) == static_cast<const std::vector<double>&>(b.cnr);
}

int main()
{
    Spectrum<ChannelSpec> fixed{};
    // 不同门用不同峰位及幅度，验证行列布局没有颠倒。
    for (int gate = 0; gate < fixed.rows; ++gate)
        for (int bin = 0; bin < fixed.columns; ++bin)
        {
            const double center = gate == 0 ? 6.0 : 10.0;
            fixed.values[gate * fixed.columns + bin] = 3 + (gate + 1) * 100
                * std::exp(-(bin - center) * (bin - center) / 2.0);
        }
    const auto original = fixed.values;
    const LinearArray2D<double> owned(fixed.rows, fixed.columns, fixed.rowStart, fixed.rowStep,
        fixed.columnStart, fixed.columnStep, {fixed.values.begin(), fixed.values.end()});
    const auto baseline = RadialWind::Calc(owned, 0.775, 18.0);
    if (!same(baseline, RadialWind::Calc(fixed))) return 7;
    if (!same(RadialWind::Calc(owned, 0.8, 16.0), RadialWind::Calc(fixed, 0.8, 16.0))) return 8;
    if (fixed.row(1).data() != fixed.values.data() + ChannelSpec::frequencyBinCount) return 9;
    if (!same(baseline, RadialWind::Calc(fixed, 0.775, 18.0))) return 1;
    if (fixed.values != original) return 2;
    for (int gate = 0; gate < fixed.rows; ++gate)
    {
        const double expectedWind = (gate == 0 ? 4.0 : 12.0) * 0.775;
        const double expectedCnr = 10 * std::log10(std::sqrt(2 * std::numbers::pi)
            * (gate + 1) * 100 / (3 * fixed.columns));
        if (std::abs(baseline.ws[gate] - expectedWind) > 0.01
            || std::abs(baseline.cnr[gate] - expectedCnr) > 0.01) return 3;
    }
    // 无效输入仍返回空产物，不进入行读取。
    auto shortFrame = owned;
    shortFrame.pop_back();
    if (!RadialWind::Calc(shortFrame, 0.775, 18).ws.empty()) return 4;
    auto invalid = owned;
    invalid.rowStep = 0;
    if (!RadialWind::Calc(invalid, 0.775, 18).ws.empty()) return 5;
    const LinearArray2D<double> narrow(2, 1, 30, 15, 10, 2, {1, 2});
    if (!RadialWind::Calc(narrow, 0.775, 18).ws.empty()) return 6;
    std::puts("Spectrum: static configuration, existing transport and explicit input checks passed");
}
