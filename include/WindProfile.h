#pragma once
#include "ObjectPolicy.h"
#include <cmath>
#include <numbers>
#include <optional>
#include <span>
#include <vector>
#include <memory>
#include <chrono>
#include <cstddef>
#include <utility>

#include "LinearArray.h"
#include "DAQChannelSpec.h"
#include "Matrix.h"
#include "GimbalModel.h"

// 绘图、QML 与异构通道保存列表的只读边界：保活原帧，借用其数组，不复制风矢量。
// 视图只保存解释数组所需的时间/高度轴；反演结果本体仍是具体 Spec 的固定数组。
struct WindProfileView
{
    struct Layers : std::span<const std::optional<LinAlg::Vec3>>
    {
        const double start, step;
        Layers(std::span<const std::optional<LinAlg::Vec3>> values, double first, double spacing)
            : std::span<const std::optional<LinAlg::Vec3>>(values), start(first), step(spacing) {}
        DISABLE_COPY_MOVE(Layers)
        [[nodiscard]] double positionAt(std::size_t i) const noexcept { return start + i * step; }
        [[nodiscard]] bool hasValidAxis() const noexcept
        { return std::isfinite(start) && std::isfinite(step) && step > 0.0; }
    };
    const std::chrono::system_clock::time_point at;
    const Layers winds;
    DISABLE_COPY_MOVE(WindProfileView)

    template<ImmutableWallClockFrame Frame>
    explicit WindProfileView(std::shared_ptr<const Frame> frame)
        : at(frame->at), winds{frame->values(), frame->heightStartM(), frame->heightStepM()},
          owner_(std::move(frame)) {}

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
private:
    const std::shared_ptr<const void> owner_;
};

using VerticalWindProfilePtr = std::shared_ptr<const WindProfileView>;

// 只在统一消费边界调用；空份额仍为空，原帧由视图保活。
template<ImmutableWallClockFrame Frame>
[[nodiscard]] VerticalWindProfilePtr shareWindProfile(std::shared_ptr<const Frame> frame)
{
    return frame ? std::make_shared<const WindProfileView>(std::move(frame)) : nullptr;
}

// ============================================================
// WindProfile — 多波束径向风反演风廓线
//
// 一轮 ≥4 个不同方位的波束（各自世界系方位角/高度角 + 一列径向风速），最小二乘解出
// 固定时间与平均高度角后，直接在最终帧中计算各高度门的 ENU 向量 (u,v,w)。
//
// Input 按值持有朝向及径向风的只读共享份额；Calc 借用调用方已准备的波束列表，不另存历史。
// ============================================================
namespace WindProfile
{
    // **一组反演用几束**——全栈唯一事实源。这个数同时被三处使用，三处必须一致，否则风廓线
    // 要么永远凑不齐、要么拿半组去反演：
    //   · 本文件 Calc 的下限（少于它，方位矩阵解不出三个风分量）；
    //   · worker 的风廓线**环长**（HfnlWorker / LidarQWorker）；
    //   · 四轴计划的**束数**（CycleTask / SnakeTask 的固定束数），协程的同步位间隔正建立在两者相等上。
    // 它既是算法的下限，也是系统的选择（正好取下限）。要改成 6 束扫描，只改这一行。
    inline constexpr int kBeams = 4;

    struct Input
    {
        /// 该波束的**世界朝向**（只读方位与高度；翻滚与光束无关）。**空 = 朝向未知**。
        /// **参考系由类型钉住**：只收 `WorldModel`，由编排层经云台族口 `worldOf` 换好再交——
        /// 收一袋裸数的话，喂进来的若是云台角，基座一歪就指错且不响。
        std::optional<WorldModel> dir;
        LinearSeriesPtr ws; ///< 该波束逐门径向风速；轴为斜距（第 k 门 = ws->positionAt(k)，米）
    };

    // 反演直接生成带到料时刻的只读整帧；层数组属于该帧，失败返回空份额。
    namespace detail {
    template<DAQChannelSpec Spec>
    [[nodiscard]] std::shared_ptr<const VerticalWindProfileUnit<Spec>> solve(std::span<const Input> beams,
        std::chrono::system_clock::time_point at)
    {
        const int N = static_cast<int>(beams.size());
        if (N < kBeams) return {};
        for (const auto &b : beams)
            if (!b.dir || !b.ws) return {}; // 任一束朝向未知（无云台 / 到位斗上还没有实测位形）→ 整组不反演

        constexpr double DEG_TO_RAD = std::numbers::pi / 180.0;

        // 设计矩阵每行 = 波束世界指向的单位矢量（ENU 球面→笛卡尔，方位/高度，本就是风反演的内核）。
        std::vector<double> A(N * 3);
        for (int i = 0; i < N; ++i)
        {
            const double h = beams[i].dir->azimuth() * DEG_TO_RAD;
            const double v = beams[i].dir->elevation() * DEG_TO_RAD;
            const double cv = std::cos(v);
            A[i * 3 + 0] = std::sin(h) * cv;
            A[i * 3 + 1] = std::cos(h) * cv;
            A[i * 3 + 2] = std::sin(v);
        }

        LinAlg::Mat3 AtA = LinAlg::Mat3::Zeros();
        for (int i = 0; i < N; ++i)
        {
            const double x = A[i * 3], y = A[i * 3 + 1], z = A[i * 3 + 2];
            AtA = AtA + LinAlg::Mat3{x * x, x * y, x * z,
                                    y * x, y * y, y * z,
                                    z * x, z * y, z * z};
        }

        const auto AtA_inv = AtA.inverse();
        if (!AtA_inv) return {}; // 伪逆 (AᵀA)⁻¹ 奇异 → 几何退化

        std::vector<double> Pinv(3 * N, 0.0);
        for (int r = 0; r < 3; ++r)
            for (int i = 0; i < N; ++i)
            {
                double val = 0.0;
                for (int c = 0; c < 3; ++c)
                    val += (*AtA_inv)(r, c) * A[i * 3 + c];
                Pinv[r * N + i] = val;
            }

        // 各束须在同一斜距网格上（起点、门距、门数都相同）。
        const int nGates = static_cast<int>(beams[0].ws->size());
        if (nGates != Spec::rangeGateCount || !beams[0].ws->hasValidAxis()
            || beams[0].ws->start != Spec::rangeStartM || beams[0].ws->step != Spec::rangeStepM) return {};
        for (int i = 1; i < N; ++i)
        {
            if (!beams[i].ws->sameAxis(*beams[0].ws)) return {};
        }

        // 高度 = 斜距 × **sin**(高度角)。高度角自水平面起、抬头为正（WorldModel 的 el），
        // 与上面设计矩阵的竖直分量 sin(v) 是同一个口径。
        // ⚠ 别写成 cos：高度 = 斜距 × cos 是**天顶角**口径的式子，而喂进来的是高度角。写反了不会
        // 报错——60° 高度角下算出的高度只有正确值的 58%（cos60° / sin60°），还随风廓线一起落盘；
        // 只有 45° 时两者碰巧相等。
        double meanEl = 0.0;
        for (int i = 0; i < N; ++i) meanEl += beams[i].dir->elevation() * DEG_TO_RAD;
        meanEl /= N;
        const double sinEl = std::sin(meanEl);
        if (!(sinEl > 0.0)) return {};
        auto result = std::make_shared<VerticalWindProfileUnit<Spec>>(at, meanEl / DEG_TO_RAD);
        const double *pinvU = Pinv.data() + 0 * N;
        const double *pinvV = Pinv.data() + 1 * N;
        const double *pinvW = Pinv.data() + 2 * N;

#pragma omp parallel for
        for (int k = 0; k < nGates; ++k)
        {
            double uk = 0.0, vk = 0.0, wk = 0.0;
            bool valid = true;
            for (int i = 0; i < N; ++i)
            {
                const double vr = (*beams[i].ws)[k]; // const 元素直读
                if (!std::isfinite(vr)) { valid = false; break; }
                uk += pinvU[i] * vr;
                vk += pinvV[i] * vr;
                wk += pinvW[i] * vr;
            }
            (*result)[k] = valid ? std::optional<LinAlg::Vec3>(std::in_place, uk, vk, wk) : std::nullopt;
        }
        return result; // 转交 const 份额，不搬运数组。
    }
    } // namespace detail

    // Spec 确定数组长度和斜距轴；最终对象内完成计算，再交只读共享份额。
    template<DAQChannelSpec Spec>
    [[nodiscard]] std::shared_ptr<const VerticalWindProfileUnit<Spec>>
    Calc(std::span<const Input> beams, std::chrono::system_clock::time_point at)
    {
        return detail::solve<Spec>(beams, at);
    }
} // namespace WindProfile

static_assert(StationaryObject<WindProfileView>);
static_assert(StationaryObject<WindProfileView::Layers>);
static_assert(ValueObject<WindProfile::Input>);
