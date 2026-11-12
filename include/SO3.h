#pragma once
#include <algorithm>
#include <cmath>

#include "Matrix.h" // LinAlg::Vec3 / Mat3 + 线性代数底座

// 角度单位：设备、UI、保存及 GimbalModel 的关节角使用度。
// exp 的旋转向量与 logRotation 的返回向量以弧度表示角量；调用方负责度/弧度转换。
// Wrap360 接收并返回度。此处不保存关节角，也不负责装配模型的单位转换。
//
// SO3 以 Mat3 保存朝向，提供旋转复合、逆旋转及相关算法，不增加成员状态。
// 公开继承 Mat3，通用算法直接借用 const Mat3& 或复制矩阵值。
// 调用方不得通过 Mat3& / Mat3* 对 SO3 的基类部分整体赋值；旋转整体赋值使用 SO3。
// 分量只读，通用矩阵运算返回 Mat3 新值；旋转复合及逆旋转返回 SO3。
// fromApprox 保留原迭代结果，不验证正交性、行列式为 +1 或是否收敛。
// 所有数值运算沿用 Matrix.h 的有限输入及中间结果契约。
class SO3 : public LinAlg::Mat3
{
public:
    constexpr SO3() noexcept : LinAlg::Mat3(LinAlg::Mat3::Identity()) {} // 单位朝向

    // 对近似矩阵执行原投影迭代后包装；调用方负责确认结果可作为旋转使用。
    [[nodiscard]] static SO3 fromApprox(const LinAlg::Mat3 &m) noexcept { return SO3(nearestRotation(m)); }

    [[nodiscard]] constexpr SO3 inverseRotation() const noexcept { return SO3(transpose()); } // 满足旋转矩阵契约时，转置即逆
    // 复合保型（左乘）：旋转不可交换，顺序固定。
    using LinAlg::Mat3::operator*; // 同时保留通用矩阵乘法和数乘，无转发。
    [[nodiscard]] constexpr SO3 operator*(const SO3 &o) const noexcept { return SO3(LinAlg::Mat3::operator*(o)); }

    // 角度回绕到 [0, 360)（关节进窗、反解收尾用）。
    [[nodiscard]] static double Wrap360(double deg) noexcept
    {
        deg = std::fmod(deg, 360.0);
        return deg < 0.0 ? deg + 360.0 : deg;
    }

    // ── SO(3) 流形工具（手眼标定 / 装配模型用）──
    // 指数映射（Rodrigues）：旋转向量 axis·angle（弧度）→ SO3。PoE 正向的积木。
    //   R = cosθ·I + sinθ·[û]× + (1−cosθ)·ûûᵀ，θ=‖rotvec‖。近零 → 单位阵。
    [[nodiscard]] static SO3 exp(const LinAlg::Vec3 &rotvec) noexcept
    {
        const double th = rotvec.norm();
        const auto u = rotvec / th;
        if (!u) return {};
        const double c = std::cos(th), s = std::sin(th), k = 1.0 - c;
        const double x = u->x(), y = u->y(), z = u->z();
        return SO3(LinAlg::Mat3{c + k * x * x, k * x * y - s * z, k * x * z + s * y,
                k * y * x + s * z, c + k * y * y, k * y * z - s * x,
                k * z * x - s * y, k * z * y + s * x, c + k * z * z});
    }   // 指数映射（Rodrigues，弧度）
    // 正交极分解迭代：收敛时可能得到 det=-1 的反射阵；提前退出或达到上限时返回当前近似。
    // 不报告收敛状态，调用方须保证适用性，单看行列式不足以验证正交或收敛。
    [[nodiscard]] static LinAlg::Mat3 nearestRotation(const LinAlg::Mat3 &M) noexcept
    {
        LinAlg::Mat3 R = M;
        for (int it = 0; it < 32; ++it)
        {
            const auto Rinv = R.inverse();
            if (!Rinv)
                break; // 当前 R 被 Mat3 的求逆阈值拒绝，原样返回本轮 R。
            const LinAlg::Mat3 next = (R + Rinv->transpose()) * 0.5;
            const LinAlg::Mat3 delta = next - R;
            double diff = 0.0;
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    diff += std::abs(delta(r, c));
            R = next;
            if (diff < 1e-12)
                break;
        }
        return R;
    } // 最近旋转（Higham 极分解）
    // 旋转对数（SO(3) → so(3)）：axis·angle 向量（弧度）。角 0 → 零向量；角 = π 时退化为零向量（轴向与模长一起丢），近 π 轴向不可靠。
    [[nodiscard]] static LinAlg::Vec3 logRotation(const LinAlg::Mat3 &R) noexcept
    {
        const double cosA = std::clamp((R(0, 0) + R(1, 1) + R(2, 2) - 1.0) * 0.5, -1.0, 1.0);
        const double angle = std::acos(cosA);
        const LinAlg::Vec3 w{R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1)};
        const auto axis = w / w.norm();
        if (!axis)
            return LinAlg::Vec3::Zeros(); // 反对称部分近零：近单位或接近 π 时均可能走此退化分支。
        return *axis * angle;
    }     // 旋转对数（SO(3)→so(3)，弧度）

private:
    // 内部按值包装，不执行正交性校验；fromApprox 的结果适用性仍由调用方保证。
    explicit constexpr SO3(const LinAlg::Mat3 &m) noexcept : LinAlg::Mat3(m) {}
};

