#pragma once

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

// 功率谱读取契约：行是距离门，列是频点；行轴单位 m，列轴单位 MHz。
// 尺寸沿用 int，可由实例成员或静态常量提供；坐标沿用 double。
// complete 判断 rows*columns 个数据是否齐全；hasValidAxes 要求尺寸为正、
// 坐标有限且两轴步长为正。有效谱的 row(i) 必须提供 columns 个连续 double，
// 并保持原有距离门、频点顺序。
// concept 只检查接口。调用期间存储须有效且不被改写，const 读取须支持并行；
// 视图不保活数据。本契约不要求容器继承、动态分配或 Qt 登记。
template<class T>
concept SpectrumLike = requires(const T &spectrum, std::size_t row)
{
    requires std::same_as<std::remove_cvref_t<decltype(spectrum.rows)>, int>;
    requires std::same_as<std::remove_cvref_t<decltype(spectrum.columns)>, int>;
    requires std::same_as<std::remove_cvref_t<decltype(spectrum.rowStart)>, double>;
    requires std::same_as<std::remove_cvref_t<decltype(spectrum.rowStep)>, double>;
    requires std::same_as<std::remove_cvref_t<decltype(spectrum.columnStart)>, double>;
    requires std::same_as<std::remove_cvref_t<decltype(spectrum.columnStep)>, double>;
    { spectrum.complete() } -> std::same_as<bool>;
    { spectrum.hasValidAxes() } -> std::same_as<bool>;
    { spectrum.row(row) } -> std::convertible_to<std::span<const double>>;
};
