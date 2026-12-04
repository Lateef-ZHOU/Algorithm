#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>
#include "GaussianFit.h"

class LineFit final : public LeastSquaresFit<2, 5>
{
public:
    explicit LineFit(std::span<const double, 5> y)
        : params(fit(y, {{{-infinity, 0.5, infinity}, {-infinity, 0.25, infinity}}})) {}

    const ParameterRanges params;

private:
    static constexpr double infinity = std::numeric_limits<double>::infinity();

    LinAlg::ColumnVector<5> predict(const ParameterRanges &p) const override
    {
        const double slope = p[0].value();
        const double intercept = p[1].value();
        LinAlg::ColumnVector<5> predicted;
        for (std::size_t i = 0; i < 5; ++i)
            predicted[i][0] = slope * static_cast<double>(i) + intercept;
        return predicted;
    }

    Evaluation evaluate(const ParameterRanges &p) const override
    {
        const double slope = p[0].value();
        const double intercept = p[1].value();
        Evaluation evaluation;
        for (std::size_t i = 0; i < 5; ++i) {
            const double x = static_cast<double>(i);
            evaluation.predicted[i][0] = slope * x + intercept;
            evaluation.jacobian[i][0] = x;
            evaluation.jacobian[i][1] = 1.0;
        }
        return evaluation;
    }
};

class BoundedConstantFit final : public LeastSquaresFit<1, 3>
{
    mutable std::size_t predictionCalls_ = 0;
    mutable std::size_t combinedCalls_ = 0;

public:
    using LeastSquaresFit<1, 3>::ParameterRange;

    BoundedConstantFit(std::span<const double, 3> y, double initial, int maxIter = 50)
        : params(fit(y, {{{lower, initial, upper}}}, maxIter)) {}

    [[nodiscard]] bool hasCallCounts(std::size_t predictionCalls, std::size_t combinedCalls) const noexcept
    {
        return predictionCalls_ == predictionCalls && combinedCalls_ == combinedCalls;
    }

    const ParameterRanges params;

private:
    static constexpr double lower = -1.0;
    static constexpr double upper = 2.0;

    static double boundedValue(const ParameterRanges &p)
    {
        const double value = p[0].value();
        if (!(lower <= value && value <= upper))
            std::abort();
        return value;
    }

    LinAlg::ColumnVector<3> predict(const ParameterRanges &p) const override
    {
        ++predictionCalls_;
        const double value = boundedValue(p);
        return {value, value, value};
    }

    Evaluation evaluate(const ParameterRanges &p) const override
    {
        ++combinedCalls_;
        const double value = boundedValue(p);
        return {{1.0, 1.0, 1.0}, {value, value, value}};
    }
};

class SquaredFit final : public LeastSquaresFit<1, 3>
{
public:
    explicit SquaredFit(std::span<const double, 3> y)
        : params(fit(y, {{{-10.0, 0.1, 10.0}}}, 1)) {}

    const ParameterRanges params;

private:
    LinAlg::ColumnVector<3> predict(const ParameterRanges &p) const override
    {
        const double value = p[0].value();
        const double predicted = value * value;
        return {predicted, predicted, predicted};
    }

    Evaluation evaluate(const ParameterRanges &p) const override
    {
        const double value = p[0].value();
        const double predicted = value * value;
        const double derivative = 2.0 * value;
        return {{derivative, derivative, derivative}, {predicted, predicted, predicted}};
    }
};

static_assert(StationaryObject<LineFit>);
static_assert(StationaryObject<BoundedConstantFit>);
static_assert(StationaryObject<SquaredFit>);
static_assert(!std::default_initializable<BoundedConstantFit::ParameterRange>);

template<class Samples>
concept CanDeduceGaussFit = requires(Samples samples) { GaussFit{samples}; };

static_assert(!CanDeduceGaussFit<std::span<const double>>);
static_assert(!CanDeduceGaussFit<std::span<const double, 0>>);

template<std::size_t SampleCount>
concept CanInstantiateLeastSquaresFit = requires { typename LeastSquaresFit<1, SampleCount>; };

static_assert(!CanInstantiateLeastSquaresFit<0>);

int main()
{
    // 同一条已知高斯谱：数组、定长视图和带哨兵的定长子视图应得到相同结果。
    constexpr std::size_t sampleCount = 33;
    std::array<double, sampleCount> samples{};
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const double x = (static_cast<double>(i) - 12.3) / 2.4;
        samples[i] = 3.0 + 80.0 * std::exp(-0.5 * x * x);
    }
    const auto original = samples;
    const auto expected = [](const auto &p) {
        return std::abs(p.A - 80.0) < 1e-5 && std::abs(p.x0 - 12.3) < 1e-5
            && std::abs(p.w - 2.4) < 1e-5 && std::abs(p.d - 3.0) < 1e-5;
    };
    const GaussFit<sampleCount> fromArray(samples);
    const GaussFit fromFixedSpan{std::span<const double, sampleCount>{samples}};
    const std::vector<double> vectorSamples(samples.begin(), samples.end());
    const GaussFit fromVector{std::span<const double, sampleCount>{vectorSamples}};
    static_assert(std::same_as<decltype(fromFixedSpan), const GaussFit<sampleCount>>);
    static_assert(!std::constructible_from<GaussFit<sampleCount>, std::span<const double>>);
    static_assert(!std::constructible_from<GaussFit<sampleCount>, std::span<const double, sampleCount + 1>>);
    std::array<double, sampleCount + 2> padded{};
    padded.front() = -1e20;
    std::ranges::copy(samples, padded.begin() + 1);
    padded.back() = 1e20;
    const GaussFit fromSlice{std::span<const double, sampleCount + 2>{padded}.subspan<1, sampleCount>()};
    if (!expected(fromArray.params) || !expected(fromFixedSpan.params)
        || !expected(fromVector.params) || !expected(fromSlice.params)
        || samples != original) {
        std::cerr << "A Gaussian fit changed the result or input\n";
        return 1;
    }
    // 输入临时容器在调用表达式结束后销毁；拟合对象只保留数值结果。
    const GaussFit fromTemporary{
        std::span<const double, sampleCount>{std::vector<double>(samples.begin(), samples.end())}};
    if (!expected(fromTemporary.params)) return 2;

    const GaussianParams providedInitial{65.0, 11.5, 3.0, 2.0};
    const std::span<const double, sampleCount> observed{samples};
    const GaussFit withInitialOnly(observed, providedInitial, 0);
    const auto [A, x0, w, d] = withInitialOnly.params;
    if (A != providedInitial.A || x0 != providedInitial.x0 || w != providedInitial.w || d != providedInitial.d
        || !expected(GaussFit(observed, providedInitial).params))
        return 21;

    const GaussFit<1> single(std::array<double, 1>{7});
    static_assert(std::same_as<decltype(single.params), const GaussianParams>
        && std::same_as<decltype(fromArray.params), const GaussianParams>);
    if (single.params.A != 1 || single.params.x0 != 0 || single.params.w != 1 || single.params.d != 7) return 4;
    const GaussFit<3> shortSpectrum(std::array<double, 3>{2, 10, 2});
    if (shortSpectrum.params.A != 8 || shortSpectrum.params.x0 != 1 || shortSpectrum.params.d != 2
        || std::abs(shortSpectrum.params.w - 2.0 / 2.3548) > 1e-12) return 5;
    const LineFit line(std::array<double, 5>{-1, 2, 5, 8, 11});
    if (std::abs(line.params[0].value() - 3.0) > 1e-5 || std::abs(line.params[1].value() + 1.0) > 1e-5)
        return 6;

    const BoundedConstantFit upper(std::array<double, 3>{6, 6, 6}, -10.0);
    const BoundedConstantFit lower(std::array<double, 3>{-5, -5, -5}, 10.0);
    if (upper.params[0].value() != 2.0 || lower.params[0].value() != -1.0)
        return 7;

    // 初始和候选误差各预测一整行，建方程前组合求值一整行。
    const std::array<double, 3> boundedSamples{6, 6, 6};
    const BoundedConstantFit oneIteration(boundedSamples, -10.0, 1);
    if (oneIteration.params[0].value() != 2.0 || !oneIteration.hasCallCounts(2, 1))
        return 8;

    // 两轮都钳回上界，分别计算误差，并因误差相等继续迭代。
    const BoundedConstantFit atUpperBound(boundedSamples, 2.0, 2);
    if (atUpperBound.params[0].value() != 2.0 || !atUpperBound.hasCallCounts(3, 2))
        return 19;

    // 极小的初始平方误差仍以相对下降量判停。
    constexpr double tinySample = 1e-20;
    const BoundedConstantFit nearZero(std::array{tinySample, tinySample, tinySample}, 0.0, 2);
    if (!nearZero.hasCallCounts(3, 2) || std::abs(nearZero.params[0].value() - tinySample) > 1e-26)
        return 20;

    using Range = BoundedConstantFit::ParameterRange;
    Range range{-1.0, -10.0, 2.0};
    if (range.value() != -1.0 || !range.setValue(10.0) || range.value() != 2.0
        || !range.setValue(-10.0) || range.value() != -1.0)
        return 9;
    try {
        (void)Range{2.0, 0.0, -1.0};
        return 10;
    } catch (const std::invalid_argument &) {
        // 反序上下界在构造时拒绝。
    }

    constexpr double infinity = std::numeric_limits<double>::infinity();
    if (Range{-1.0, infinity, 2.0}.value() != 2.0)
        return 11;
    for (const double initial : std::array{std::numeric_limits<double>::quiet_NaN(), infinity}) {
        try {
            (void)Range{-infinity, initial, infinity};
            return 12;
        } catch (const std::domain_error &) {
            // 范围对象拒绝无法钳为有限值的初值。
        }
    }

    const GaussFit<5> nonFiniteSpectrum(std::array<double, 5>{1.0, 2.0, infinity, 2.0, 1.0});
    const auto &p = nonFiniteSpectrum.params;
    if (p.A != infinity || p.x0 != 2.0 || p.w != 1.0 || p.d != 1.0)
        return 13;

    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (range.setValue(nan) || range.value() != -1.0)
        return 14;
    Range unbounded{-infinity, 1.0, infinity};
    if (unbounded.setValue(infinity) || unbounded.value() != 1.0)
        return 15;

    // 平方模型从 0.1 出发时首步越过最优点，误差增加时保留初值。
    const SquaredFit rejected(std::array<double, 3>{1.0, 1.0, 1.0});
    if (rejected.params[0].value() != 0.1)
        return 16;

    Range candidate = range;
    if (!candidate.applyDelta(0.5) || candidate.value() != -0.5
        || !candidate.applyDelta(-2.0) || candidate.value() != -1.0
        || !candidate.applyDelta(5.0) || candidate.value() != 2.0
        || range.value() != -1.0)
        return 17;
    range.setValue(candidate);
    if (range.value() != 2.0)
        return 18;
    return 0;
}
