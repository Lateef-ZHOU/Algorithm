#include <array>
#include <cmath>
#include <iostream>
#include <span>
#include <vector>
#include "GaussianFit.h"

struct LineParams
{
    double slope;
    double offset;
    double fixed;
};
class LineFit final : public LeastSquaresFit<LineParams, &LineParams::slope, &LineParams::offset>
{
public:
    explicit LineFit(const std::span<const double> &y)
        : params(fit(y, LineParams{0.5, 0.25, 2.0})) {}

    const LineParams params;

private:
    double valueAt(const LineParams &p, double x) const override
    {
        return p.slope * x + p.offset + p.fixed;
    }
};

static_assert(ValueObject<LineParams>);
static_assert(StationaryObject<LineFit>);

int main()
{
    // 同一条已知高斯谱：固定数组、动态数组和带边界哨兵的子视图应得到相同结果。
    std::array<double, 33> samples{};
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const double x = (static_cast<double>(i) - 12.3) / 2.4;
        samples[i] = 3.0 + 80.0 * std::exp(-0.5 * x * x);
    }
    const auto original = samples;
    const auto expected = [](const GaussFit::Params &p) {
        return std::abs(p.A - 80.0) < 1e-5 && std::abs(p.x0 - 12.3) < 1e-5
            && std::abs(p.w - 2.4) < 1e-5 && std::abs(p.d - 3.0) < 1e-5;
    };
    const GaussFit fromArray(samples);
    const std::vector<double> dynamic(samples.begin(), samples.end());
    const GaussFit fromVector(dynamic);
    std::vector<double> padded{-1e20};
    padded.insert(padded.end(), samples.begin(), samples.end());
    padded.push_back(1e20);
    const GaussFit fromSlice(std::span<const double>(padded).subspan(1, samples.size()));
    if (!expected(fromArray.params) || !expected(fromVector.params) || !expected(fromSlice.params)
        || samples != original) {
        std::cerr << "Array, vector or subspan fit changed the Gaussian result or input\n";
        return 1;
    }
    // 输入临时容器在调用表达式结束后销毁；拟合对象只保留数值结果。
    const GaussFit fromTemporary(std::vector<double>(samples.begin(), samples.end()));
    if (!expected(fromTemporary.params)) return 2;
    const GaussFit empty(std::span<const double>{});
    if (empty.params.A != 1 || empty.params.x0 != 0 || empty.params.w != 1 || empty.params.d != 0) return 3;
    const GaussFit single(std::array<double, 1>{7});
    if (single.params.A != 1 || single.params.x0 != 0 || single.params.w != 1 || single.params.d != 7) return 4;
    const GaussFit shortSpectrum(std::array<double, 3>{2, 10, 2});
    if (shortSpectrum.params.A != 8 || shortSpectrum.params.x0 != 1 || shortSpectrum.params.d != 2
        || std::abs(shortSpectrum.params.w - 2.0 / 2.3548) > 1e-12) return 5;
    const LineFit line(std::array<double, 5>{-1, 2, 5, 8, 11});
    if (std::abs(line.params.slope - 3.0) > 1e-5
        || std::abs(line.params.offset + 3.0) > 1e-5 || line.params.fixed != 2.0)
        return 6;
    return 0;
}
