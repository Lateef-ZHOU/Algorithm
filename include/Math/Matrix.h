#pragma once
#include "ObjectPolicy.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>

// ============================================================
// LinAlg — 线性代数原语（零几何 / 坐标系 / 角度语义）
//
// 定长矩阵运算、方阵的行列式和代数余子式，以及 Vec3 / Mat3 的向量、矩阵运算。
// 这是能搬去任何项目的**通用设施**，故命名空间叫 LinAlg（线性代数），不挂"几何"招牌——
// 几何 / 旋转是线代的一个应用，反过来拿应用命名底座是错位。凡是"知道矩阵是旋转"的东西
// （指数映射、最近旋转、旋转对数、角 ↔ 朝向的约定）都在 SO3.h：本文件管裸矩阵，那个管旋转。
//
// Vec3 / Mat3 是**封装类**：数据私有，对外只给构造函数 + 访问器（Vec3 的 x()/y()/z()、
// Mat3 的 operator()(r,c)）+ 运算。分量只读，允许整体赋值；运算构造新值。Vec3 的缺测由调用方用 optional 表达，
// 求逆失败和标量除法拒绝由 optional 表达，不在对象内维护有效位。
// 构造和读取保留分量原值。向量与矩阵运算要求分量、标量及运算结果有限，本层不做 NaN/Inf 检查。
// Mat3 元素访问要求行列下标均在 [0, 3)；越界不属于本层可恢复错误。
// 「左操作数即本类型」的运算做成成员（A*B、a+b、v*s、A.transpose()/inverse()/determinant()）；
// dot / cross 使用静态双参；标量乘统一使用类内的 v*s 成员运算符。
// ============================================================
namespace LinAlg
{
    // 行主序连续存储，通过 [row][col] 访问有效行和列。
    template<std::size_t Row, std::size_t Col>
        requires (Row > 0 && Col > 0)
    class Matrix : private std::array<double, Row * Col>
    {
        using Base = std::array<double, Row * Col>;

    public:
        constexpr Matrix() noexcept : Base{} {}
        explicit constexpr Matrix(const std::array<std::array<double, Col>, Row> &rows) noexcept : Base{}
        {
            for (std::size_t row = 0; row < Row; ++row)
                for (std::size_t col = 0; col < Col; ++col)
                    Base::operator[](row * Col + col) = rows[row][col];
        }

        [[nodiscard]] constexpr std::span<double, Col> operator[](std::size_t row) & noexcept
        {
            return std::span<double, Col>{Base::data() + row * Col, Col};
        }

        [[nodiscard]] constexpr std::span<const double, Col> operator[](std::size_t row) const & noexcept
        {
            return std::span<const double, Col>{Base::data() + row * Col, Col};
        }

        auto operator[](std::size_t) const && = delete;

        [[nodiscard]] constexpr Matrix operator+(const Matrix &right) const noexcept
        {
            Matrix result;
            for (std::size_t index = 0; index < Row * Col; ++index)
                result.data()[index] = this->data()[index] + right.data()[index];
            return result;
        }

        [[nodiscard]] constexpr Matrix operator-(const Matrix &right) const noexcept
        {
            Matrix result;
            for (std::size_t index = 0; index < Row * Col; ++index)
                result.data()[index] = this->data()[index] - right.data()[index];
            return result;
        }

        [[nodiscard]] constexpr Matrix operator*(double scalar) const noexcept
        {
            Matrix result;
            for (std::size_t index = 0; index < Row * Col; ++index)
                result.data()[index] = this->data()[index] * scalar;
            return result;
        }

        [[nodiscard]] constexpr std::optional<Matrix> operator/(double scalar) const noexcept
        {
            if (scalar > -1e-12 && scalar < 1e-12)
                return std::nullopt;

            Matrix result;
            for (std::size_t index = 0; index < Row * Col; ++index)
                result.data()[index] = this->data()[index] / scalar;
            return result;
        }

        template<std::size_t RightCol>
        [[nodiscard]] constexpr Matrix<Row, RightCol> operator*(const Matrix<Col, RightCol> &right) const noexcept
        {
            Matrix<Row, RightCol> result;
            for (std::size_t row = 0; row < Row; ++row) {
                const auto leftRow = (*this)[row];
                auto resultRow = result[row];
                for (std::size_t inner = 0; inner < Col; ++inner) {
                    const double factor = leftRow[inner];
                    const auto rightRow = right[inner];
                    for (std::size_t col = 0; col < RightCol; ++col)
                        resultRow[col] += factor * rightRow[col];
                }
            }
            return result;
        }

        [[nodiscard]] constexpr Matrix<Col, Row> transpose() const noexcept
        {
            Matrix<Col, Row> result;
            for (std::size_t row = 0; row < Row; ++row) {
                const auto sourceRow = (*this)[row];
                for (std::size_t col = 0; col < Col; ++col)
                    result[col][row] = sourceRow[col];
            }
            return result;
        }
    };

    template<std::size_t N>
        requires (N > 0)
    class SquareMatrix : public Matrix<N, N>
    {
        using Base = Matrix<N, N>;

    public:
        using Base::Base;

        [[nodiscard]] constexpr double determinant() const noexcept
        {
            SquareMatrix upper = *this;
            double result = 1.0;
            for (std::size_t col = 0; col < N; ++col) {
                std::size_t pivot = col;
                double largest = 0.0;
                for (std::size_t row = col; row < N; ++row) {
                    const double value = upper[row][col];
                    const double magnitude = value < 0.0 ? -value : value;
                    if (magnitude > largest) {
                        pivot = row;
                        largest = magnitude;
                    }
                }
                if (largest == 0.0)
                    return 0.0;

                if (pivot != col) {
                    std::ranges::swap_ranges(upper[pivot], upper[col]);
                    result = -result;
                }

                const auto pivotRow = upper[col];
                const double diagonal = pivotRow[col];
                result *= diagonal;
                for (std::size_t row = col + 1; row < N; ++row) {
                    auto current = upper[row];
                    const double factor = current[col] / diagonal;
                    for (std::size_t k = col + 1; k < N; ++k)
                        current[k] -= factor * pivotRow[k];
                }
            }
            return result;
        }

        // row 和 col 使用零基下标，且须在方阵范围内。
        [[nodiscard]] constexpr double cofactor(std::size_t row, std::size_t col) const noexcept
        {
            if constexpr (N == 1) {
                return 1.0;
            } else {
                SquareMatrix<N - 1> minor;
                for (std::size_t minorRow = 0; minorRow < N - 1; ++minorRow) {
                    const std::size_t sourceRow = minorRow < row ? minorRow : minorRow + 1;
                    const auto source = (*this)[sourceRow];
                    auto target = minor[minorRow];
                    for (std::size_t minorCol = 0; minorCol < N - 1; ++minorCol) {
                        const std::size_t sourceCol = minorCol < col ? minorCol : minorCol + 1;
                        target[minorCol] = source[sourceCol];
                    }
                }
                const double value = minor.determinant();
                return (row + col) % 2 == 0 ? value : -value;
            }
        }
    };

    // array 仅作为私有存储，外部通过分量访问器和向量运算使用 Vec3。
    // 缺测由使用方的 optional<Vec3> 表达，向量自身只有三个分量。
    class Vec3 : private std::array<double, 3>
    {
    public:
        constexpr Vec3() noexcept : std::array<double, 3>{} {}
        constexpr Vec3(const double x, const double y, const double z) noexcept : std::array<double, 3>{x, y, z} {}

        [[nodiscard]] constexpr double x() const noexcept { return (*this)[0]; }
        [[nodiscard]] constexpr double y() const noexcept { return (*this)[1]; }
        [[nodiscard]] constexpr double z() const noexcept { return (*this)[2]; }
        [[nodiscard]] static constexpr Vec3 Zeros() noexcept { return {}; }

        [[nodiscard]] constexpr Vec3 operator+(const Vec3 &b) const noexcept
        {
            return {x() + b.x(), y() + b.y(), z() + b.z()};
        }
        [[nodiscard]] constexpr Vec3 operator-(const Vec3 &b) const noexcept
        {
            return {x() - b.x(), y() - b.y(), z() - b.z()};
        }
        [[nodiscard]] constexpr Vec3 operator-() const noexcept { return {-x(), -y(), -z()}; }
        [[nodiscard]] constexpr Vec3 operator*(const double s) const noexcept { return {x() * s, y() * s, z() * s}; }
        // 有限除数的绝对值小于 1e-12 时拒绝；边界值可除，不额外检查 NaN/Inf。
        [[nodiscard]] constexpr std::optional<Vec3> operator/(const double s) const noexcept
        {
            if (s > -1e-12 && s < 1e-12)
                return std::nullopt;
            return Vec3{x() / s, y() / s, z() / s};
        }
        [[nodiscard]] static constexpr double dot(const Vec3 &a, const Vec3 &b) noexcept
        {
            return a.x() * b.x() + a.y() * b.y() + a.z() * b.z();
        }
        [[nodiscard]] static constexpr Vec3 cross(const Vec3 &a, const Vec3 &b) noexcept
        {
            return {a.y() * b.z() - a.z() * b.y(), a.z() * b.x() - a.x() * b.z(), a.x() * b.y() - a.y() * b.x()};
        }
        [[nodiscard]] constexpr double norm2() const noexcept { return dot(*this, *this); }
        // C++20 的 std::sqrt 未保证 constexpr。
        [[nodiscard]] double norm() const noexcept { return std::sqrt(norm2()); }
    };

    class Mat3 : private std::array<double, 9>
    {
    public:
        constexpr Mat3() noexcept : std::array<double, 9>{} {}
        // 行优先 9 元素构造：让上层把矩阵式一步写出，如 transpose()/inverse() 及 SO3::exp 的构造。
        constexpr Mat3(const double a00, const double a01, const double a02,
             const double a10, const double a11, const double a12,
             const double a20, const double a21, const double a22) noexcept
            : std::array<double, 9>{a00, a01, a02, a10, a11, a12, a20, a21, a22} {}

        // 元素只按值读取；更新通过构造新矩阵及整体赋值完成。
        [[nodiscard]] constexpr double operator()(const int r, const int c) const noexcept { return (*this)[r * 3 + c]; }

        // ---- 矩阵运算 ----
        [[nodiscard]] constexpr Mat3 operator+(const Mat3 &B) const noexcept
        {
            return {(*this)(0, 0) + B(0, 0), (*this)(0, 1) + B(0, 1), (*this)(0, 2) + B(0, 2),
                    (*this)(1, 0) + B(1, 0), (*this)(1, 1) + B(1, 1), (*this)(1, 2) + B(1, 2),
                    (*this)(2, 0) + B(2, 0), (*this)(2, 1) + B(2, 1), (*this)(2, 2) + B(2, 2)};
        }

        [[nodiscard]] constexpr Mat3 operator-(const Mat3 &B) const noexcept
        {
            return {(*this)(0, 0) - B(0, 0), (*this)(0, 1) - B(0, 1), (*this)(0, 2) - B(0, 2),
                    (*this)(1, 0) - B(1, 0), (*this)(1, 1) - B(1, 1), (*this)(1, 2) - B(1, 2),
                    (*this)(2, 0) - B(2, 0), (*this)(2, 1) - B(2, 1), (*this)(2, 2) - B(2, 2)};
        }

        [[nodiscard]] constexpr Mat3 operator*(const Mat3 &B) const noexcept
        {
            return {(*this)(0, 0) * B(0, 0) + (*this)(0, 1) * B(1, 0) + (*this)(0, 2) * B(2, 0),
                    (*this)(0, 0) * B(0, 1) + (*this)(0, 1) * B(1, 1) + (*this)(0, 2) * B(2, 1),
                    (*this)(0, 0) * B(0, 2) + (*this)(0, 1) * B(1, 2) + (*this)(0, 2) * B(2, 2),
                    (*this)(1, 0) * B(0, 0) + (*this)(1, 1) * B(1, 0) + (*this)(1, 2) * B(2, 0),
                    (*this)(1, 0) * B(0, 1) + (*this)(1, 1) * B(1, 1) + (*this)(1, 2) * B(2, 1),
                    (*this)(1, 0) * B(0, 2) + (*this)(1, 1) * B(1, 2) + (*this)(1, 2) * B(2, 2),
                    (*this)(2, 0) * B(0, 0) + (*this)(2, 1) * B(1, 0) + (*this)(2, 2) * B(2, 0),
                    (*this)(2, 0) * B(0, 1) + (*this)(2, 1) * B(1, 1) + (*this)(2, 2) * B(2, 1),
                    (*this)(2, 0) * B(0, 2) + (*this)(2, 1) * B(1, 2) + (*this)(2, 2) * B(2, 2)};
        }

        [[nodiscard]] constexpr Mat3 operator*(const double s) const noexcept
        {
            return {(*this)(0, 0) * s, (*this)(0, 1) * s, (*this)(0, 2) * s,
                    (*this)(1, 0) * s, (*this)(1, 1) * s, (*this)(1, 2) * s,
                    (*this)(2, 0) * s, (*this)(2, 1) * s, (*this)(2, 2) * s};
        }

        // 与 Vec3 相同：有限除数的绝对值小于 1e-12 时拒绝，边界值可除。
        [[nodiscard]] constexpr std::optional<Mat3> operator/(const double s) const noexcept
        {
            if (s > -1e-12 && s < 1e-12)
                return std::nullopt;
            return Mat3{(*this)(0, 0) / s, (*this)(0, 1) / s, (*this)(0, 2) / s,
                        (*this)(1, 0) / s, (*this)(1, 1) / s, (*this)(1, 2) / s,
                        (*this)(2, 0) / s, (*this)(2, 1) / s, (*this)(2, 2) / s};
        }

        // 转置（正交阵的转置即逆）。
        [[nodiscard]] constexpr Mat3 transpose() const noexcept
        {
            return {(*this)(0, 0), (*this)(1, 0), (*this)(2, 0),
                    (*this)(0, 1), (*this)(1, 1), (*this)(2, 1),
                    (*this)(0, 2), (*this)(1, 2), (*this)(2, 2)};
        }

        [[nodiscard]] constexpr double determinant() const noexcept
        {
            return (*this)(0, 0) * ((*this)(1, 1) * (*this)(2, 2) - (*this)(1, 2) * (*this)(2, 1)) -
                   (*this)(0, 1) * ((*this)(1, 0) * (*this)(2, 2) - (*this)(1, 2) * (*this)(2, 0)) +
                   (*this)(0, 2) * ((*this)(1, 0) * (*this)(2, 1) - (*this)(1, 1) * (*this)(2, 0));
        }

        // 逆：沿用固定绝对阈值 |det| < 1e-15 时返回 nullopt，并非尺度无关的可逆性判定。
        // 输入及中间运算须满足上述有限数契约；nullopt 不承担非法数值诊断。
        // 其余情况计算伴随阵 / det。C++20 的 std::abs 未保证 constexpr，因此本函数不标 constexpr。
        [[nodiscard]] std::optional<Mat3> inverse() const noexcept
        {
            const double det = determinant();
            if (std::abs(det) < 1e-15)
                return std::nullopt;
            const double s = 1.0 / det;
            return Mat3{((*this)(1, 1) * (*this)(2, 2) - (*this)(1, 2) * (*this)(2, 1)) * s,
                    ((*this)(0, 2) * (*this)(2, 1) - (*this)(0, 1) * (*this)(2, 2)) * s,
                    ((*this)(0, 1) * (*this)(1, 2) - (*this)(0, 2) * (*this)(1, 1)) * s,
                    ((*this)(1, 2) * (*this)(2, 0) - (*this)(1, 0) * (*this)(2, 2)) * s,
                    ((*this)(0, 0) * (*this)(2, 2) - (*this)(0, 2) * (*this)(2, 0)) * s,
                    ((*this)(0, 2) * (*this)(1, 0) - (*this)(0, 0) * (*this)(1, 2)) * s,
                    ((*this)(1, 0) * (*this)(2, 1) - (*this)(1, 1) * (*this)(2, 0)) * s,
                    ((*this)(0, 1) * (*this)(2, 0) - (*this)(0, 0) * (*this)(2, 1)) * s,
                    ((*this)(0, 0) * (*this)(1, 1) - (*this)(0, 1) * (*this)(1, 0)) * s};
        }

        [[nodiscard]] static constexpr Mat3 Identity() noexcept { return {1, 0, 0, 0, 1, 0, 0, 0, 1}; }
        [[nodiscard]] static constexpr Mat3 Zeros() noexcept { return {}; }
    };
    // 注：SO(3) 流形工具（exp / nearestRotation / logRotation）在 SO3.h——它们"知道矩阵是旋转"，
    // 属旋转层；本头是零几何语义的纯线代。绕基轴的初等旋转不单列：它只是 SO3::exp 的特例
    // （绕 x̂ 转 a ≡ SO3::exp(a·x̂)）。
} // namespace LinAlg

static_assert(ValueObject<LinAlg::Matrix<2, 3>>);
static_assert(ValueObject<LinAlg::SquareMatrix<2>>);
static_assert(ValueObject<LinAlg::Vec3>);
static_assert(ValueObject<LinAlg::Mat3>);
