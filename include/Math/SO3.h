#pragma once
#include "ObjectPolicy.h"
#include <algorithm>
#include <cmath>
#include <cstddef>

#include "Matrix.h"

// 角度单位：设备、UI、保存及 GimbalModel 的关节角使用度。
// exp 的旋转向量与 logRotation 的返回向量以弧度表示角量；调用方负责度/弧度转换。
// 此处不保存关节角，也不负责装配模型的角度回绕与单位转换。
//
// SO3 以三阶方阵保存朝向，提供旋转复合、逆旋转及相关算法。
// 公开的方阵基类只用于只读借用或按值复制。朝向整体赋值使用 SO3。
// 直接访问以 operator()(row, col) 读分量，旋转复合及逆旋转返回 SO3。
// fromApprox 保留原迭代结果，不验证正交性、行列式为 +1 或是否收敛。
// 所有数值运算沿用 Matrix.h 的有限输入及中间结果契约。
class SO3 : public LinAlg::SquareMatrix<3>
{
    using Base = LinAlg::SquareMatrix<3>;
    using Base::operator[];
    using Base::scaleDiagonal;

public:
    constexpr SO3() noexcept : Base(Base::Identity()) {} // 单位朝向

    [[nodiscard]] static constexpr SO3 Identity() noexcept { return {}; }

    // 对近似矩阵执行原投影迭代后包装；调用方负责确认结果可作为旋转使用。
    [[nodiscard]] static SO3 fromApprox(const LinAlg::Matrix<3, 3> &m) noexcept { return SO3(nearestRotation(m)); }

    [[nodiscard]] constexpr SO3 inverseRotation() const noexcept { return SO3(transpose()); } // 满足旋转矩阵契约时，转置即逆
    // 复合保型（左乘）：旋转不可交换，顺序固定。
    using Base::operator*;
    [[nodiscard]] constexpr SO3 operator*(const SO3 &o) const noexcept { return SO3(Base::operator*(o)); }

    // ── SO(3) 流形工具（手眼标定 / 装配模型用）──
    // 指数映射（Rodrigues）：旋转向量 axis·angle（弧度）→ SO3。PoE 正向的积木。
    //   R = cosθ·I + sinθ·[û]× + (1−cosθ)·ûûᵀ，θ=‖rotvec‖。近零 → 单位阵。
    [[nodiscard]] static SO3 exp(const LinAlg::ColumnVector<3> &rotvec) noexcept
    {
        const double th = LinAlg::norm(rotvec);
        const auto u = rotvec / th;
        if (!u) return {};
        const double c = std::cos(th), s = std::sin(th), k = 1.0 - c;
        const double x = (*u)(0, 0), y = (*u)(1, 0), z = (*u)(2, 0);
        return SO3(LinAlg::Matrix<3, 3>{c + k * x * x, k * x * y - s * z, k * x * z + s * y,
                k * y * x + s * z, c + k * y * y, k * y * z - s * x,
                k * z * x - s * y, k * z * y + s * x, c + k * z * z});
    }   // 指数映射（Rodrigues，弧度）
    // 正交极分解迭代：收敛时可能得到 det=-1 的反射阵；提前退出或达到上限时返回当前近似。
    // 不报告收敛状态，调用方须保证适用性，单看行列式不足以验证正交或收敛。
    [[nodiscard]] static LinAlg::SquareMatrix<3> nearestRotation(const LinAlg::Matrix<3, 3> &M) noexcept
    {
        Base R{M};
        for (int it = 0; it < 32; ++it)
        {
            const auto Rinv = R.inverse();
            if (!Rinv)
                break;
            const Base next{(R + Rinv->transpose()) * 0.5};
            const LinAlg::Matrix<3, 3> delta = next - R;
            double diff = 0.0;
            for (std::size_t r = 0; r < 3; ++r)
                for (std::size_t c = 0; c < 3; ++c)
                    diff += std::abs(delta(r, c));
            R = next;
            if (diff < 1e-12)
                break;
        }
        return R;
    } // 最近旋转（Higham 极分解）
    // 旋转对数（SO(3) → so(3)）：axis·angle 向量（弧度）。角 0 → 零向量；角 = π 时退化为零向量（轴向与模长一起丢），近 π 轴向不可靠。
    [[nodiscard]] static LinAlg::ColumnVector<3> logRotation(const LinAlg::Matrix<3, 3> &R) noexcept
    {
        const double cosA = std::clamp((R(0, 0) + R(1, 1) + R(2, 2) - 1.0) * 0.5, -1.0, 1.0);
        const double angle = std::acos(cosA);
        const LinAlg::ColumnVector<3> w{R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1)};
        const auto axis = w / LinAlg::norm(w);
        if (!axis)
            return {}; // 反对称部分近零：近单位或接近 π 时均可能走此退化分支。
        return *axis * angle;
    }     // 旋转对数（SO(3)→so(3)，弧度）

private:
    // 内部按值包装，不执行正交性校验；fromApprox 的结果适用性仍由调用方保证。
    explicit constexpr SO3(const LinAlg::Matrix<3, 3> &m) noexcept : Base(m) {}
};

static_assert(ValueObject<SO3>);
