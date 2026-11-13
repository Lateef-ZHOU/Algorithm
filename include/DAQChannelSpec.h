#pragma once

#include <concepts>
#include <cstddef>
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
