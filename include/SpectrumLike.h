#pragma once

#include <concepts>
#include <cstddef>
#include <span>
#include <type_traits>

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
