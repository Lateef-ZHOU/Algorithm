#pragma once

#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <span>
#include <type_traits>
#include <limits>

// 一路采集通道的型号规格，不带帧数据或实例状态。所有参数须可在编译期读取。
// 当前固定波长及零风速参考沿用型号现值；以后动态配置在计算边界调整，不在此复制运行状态。
// 不在概念中替硬件验证参考频率的物理含义；包括缺测值在内的数值语义沿用调用方契约。
template<class Spec>
concept DAQChannelSpec = std::is_empty_v<Spec> && requires
{
    { Spec::name } -> std::convertible_to<const char *>;
    { Spec::wavelengthM } -> std::convertible_to<double>;
    { Spec::zeroWindMHz } -> std::convertible_to<double>;
    { Spec::rangeStartM } -> std::convertible_to<double>;
    { Spec::rangeStepM } -> std::convertible_to<double>;
    { Spec::frequencyStartMHz } -> std::convertible_to<double>;
    { Spec::frequencyStepMHz } -> std::convertible_to<double>;
    typename std::integral_constant<int, Spec::rangeGateCount>;
    typename std::integral_constant<int, Spec::frequencyBinCount>;
    // 这些类型要求表达式能常量求值；允许 false，不据此施加正值或频带限制。
    typename std::bool_constant<(Spec::name != nullptr)>;
    typename std::bool_constant<(Spec::wavelengthM > 0)>;
    typename std::bool_constant<(Spec::zeroWindMHz > 0)>;
    typename std::bool_constant<(Spec::rangeStartM > 0)>;
    typename std::bool_constant<(Spec::rangeStepM > 0)>;
    typename std::bool_constant<(Spec::frequencyStartMHz > 0)>;
    typename std::bool_constant<(Spec::frequencyStepMHz > 0)>;
    requires (Spec::rangeGateCount > 0 && Spec::frequencyBinCount > 0);
    requires (static_cast<std::size_t>(Spec::rangeGateCount) <= std::numeric_limits<std::size_t>::max()
        / sizeof(double) / static_cast<std::size_t>(Spec::frequencyBinCount));
};

// 一帧功率谱：静态规格不占实例空间，唯一数据存储是固定长度 double 数组。
// 按距离门逐行、频点逐列排列。凑帧进度属于 Collector，不由数组容量或 complete 判断。
// 构造即有完整的零初始化数组；大规格应由上层在堆上的收集实例中原地构造。
template<DAQChannelSpec Spec>
struct Spectrum : Spec
{
    // 与现有二维谱共用的轴名称，仅为编译期常量，不在每帧重复保存。
    static constexpr int rows = Spec::rangeGateCount, columns = Spec::frequencyBinCount;
    static constexpr double rowStart = Spec::rangeStartM, rowStep = Spec::rangeStepM;
    static constexpr double columnStart = Spec::frequencyStartMHz, columnStep = Spec::frequencyStepMHz;

    std::array<double, static_cast<std::size_t>(Spec::rangeGateCount) * static_cast<std::size_t>(Spec::frequencyBinCount)> values{};

    [[nodiscard]] constexpr bool complete() const noexcept { return true; }
    [[nodiscard]] bool hasValidAxes() const noexcept
    {
        return std::isfinite(rowStart) && std::isfinite(rowStep) && rowStep > 0.0
            && std::isfinite(columnStart) && std::isfinite(columnStep) && columnStep > 0.0;
    }
    [[nodiscard]] constexpr std::span<const double> row(const std::size_t index) const noexcept
    {
        return {values.data() + index * static_cast<std::size_t>(Spec::frequencyBinCount),
                static_cast<std::size_t>(Spec::frequencyBinCount)};
    }
};
