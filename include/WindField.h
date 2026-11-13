#pragma once
#include "ObjectPolicy.h"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include "WindProfile.h"

// 虚拟风场的输入工厂。人工输入采用水平风速/气象来向，进入帧时转为 ENU。
// 场为水平均匀、仅随高度变化；保持 ENU 插值与覆盖外取端值。
namespace WindField
{
    // 虚拟风场高度网格独立于采集通道；禁止复制和移动，直接在最终帧内填充，发布后只读。
    struct Frame
    {
        const std::chrono::system_clock::time_point at;
        LinearArray<std::optional<LinAlg::Vec3>> winds;
        Frame(std::chrono::system_clock::time_point time, double start, double step,
              std::vector<std::optional<LinAlg::Vec3>> values = {})
            : at(time), winds(start, step, std::move(values)) {}
        DISABLE_COPY_MOVE(Frame)
        [[nodiscard]] std::span<const std::optional<LinAlg::Vec3>> values() const & noexcept { return winds; }
        auto values() const && = delete;
        [[nodiscard]] double heightStartM() const noexcept { return winds.start; }
        [[nodiscard]] double heightStepM() const noexcept { return winds.step; }
        [[nodiscard]] bool hasValidGrid() const
        {
            return !winds.empty() && winds.hasValidAxis() && std::isfinite(winds.positionAt(winds.size() - 1));
        }

        // 按均匀网格直接定位相邻样本，以 ENU 分量线性插值；覆盖外取端值。
        // 空/非法网格、非有限查询或插值邻点缺测时返回 nullopt。
        [[nodiscard]] std::optional<LinAlg::Vec3> windAt(const double heightM) const
        {
            if (!hasValidGrid() || !std::isfinite(heightM)) return std::nullopt;
            if (heightM <= winds.start || winds.size() == 1) return winds.front();
            if (heightM >= winds.positionAt(winds.size() - 1)) return winds.back();
            const double position = (heightM - winds.start) / winds.step;
            const auto low = static_cast<std::size_t>(position);
            if (low >= winds.size() - 1) return winds.back(); // 端点附近可能舍入到末下标。
            // 用同一高度映射识别节点，避免小数步长的反算舍入把精确落点误当作插值。
            if (heightM == winds.positionAt(low)) return winds[low];
            if (heightM == winds.positionAt(low + 1)) return winds[low + 1];
            const double fraction = position - static_cast<double>(low);
            if (!winds[low] || !winds[low + 1]) return std::nullopt;
            return *winds[low] * (1.0 - fraction) + *winds[low + 1] * fraction;
        }
    };

    [[nodiscard]] inline LinAlg::Vec3 velocity(const double speed, const double dirDeg, const double vertical)
    {
        const double rad = dirDeg * std::numbers::pi / 180.0;
        return {-speed * std::sin(rad), -speed * std::cos(rad), vertical};
    }

    [[nodiscard]] inline std::shared_ptr<const Frame> uniform(std::chrono::system_clock::time_point at, double start, double step, std::size_t count, const double speed,
                                       const double dirDeg, const double vertical = 0.0)
    {
        return std::make_shared<Frame>(at, start, step,
            std::vector<std::optional<LinAlg::Vec3>>(count, velocity(speed, dirDeg, vertical)));
    }

    // 两端风由地面参数和每千米增量确定，按目标网格填入 ENU；覆盖外取端值。
    [[nodiscard]] inline std::shared_ptr<const Frame> linearShear(std::chrono::system_clock::time_point at, double start, double step, std::size_t count, const double speedAtGround,
        const double speedGainPerKm, const double dirAtGroundDeg, const double dirGainPerKm,
        const double topM, const double vertical = 0.0)
    {
        auto result = std::make_shared<Frame>(at, start, step,
            std::vector<std::optional<LinAlg::Vec3>>(count));
        if (!(topM > 0.0) || !std::isfinite(topM)) return result;
        const double km = topM / 1000.0;
        const auto low = velocity(speedAtGround, dirAtGroundDeg, vertical);
        const auto high = velocity(speedAtGround + speedGainPerKm * km, dirAtGroundDeg + dirGainPerKm * km, vertical);
        for (std::size_t i = 0; i < count; ++i) {
            const double fraction = std::clamp(result->winds.positionAt(i) / topM, 0.0, 1.0);
            result->winds[i] = low * (1.0 - fraction) + high * fraction;
        }
        return result;
    }
}

static_assert(StationaryObject<WindField::Frame>);
