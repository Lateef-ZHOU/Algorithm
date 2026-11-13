#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <span>

#include "SpectrumLike.h"

// 一帧功率谱：静态规格不占实例空间，唯一数据存储是固定长度 double 数组。
// 按距离门逐行、频点逐列排列。凑帧进度属于 Collector，不由数组容量或 complete 判断。
// 构造即有完整的零初始化数组；大规格应由上层在堆上的收集实例中原地构造。
template<DAQChannelSpec Spec>
struct Spectrum : Spec
{
    // 适配现有 SpectrumLike 轴名称，仅为编译期常量，不在每帧重复保存。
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
