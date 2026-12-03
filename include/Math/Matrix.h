#pragma once
#include "ObjectPolicy.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <type_traits>
#include <utility>

// 定长线性代数。元素下标须在矩阵范围内，数值及中间运算结果须有限。
// 旋转的指数、对数和投影由 SO3.h 提供。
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
        template<class... Values>
            requires (sizeof...(Values) == Row * Col && (std::is_arithmetic_v<Values> && ...))
        explicit (sizeof...(Values) == 1) constexpr Matrix(Values... values) noexcept
            : Base{static_cast<double>(values)...} {}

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

        [[nodiscard]] constexpr double operator()(std::size_t row, std::size_t col) const noexcept
        {
            return Base::operator[](row * Col + col);
        }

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
        constexpr SquareMatrix() noexcept = default;
        explicit constexpr SquareMatrix(const Base &matrix) noexcept : Base(matrix) {}

        [[nodiscard]] static constexpr SquareMatrix Identity() noexcept
        {
            SquareMatrix result;
            for (std::size_t i = 0; i < N; ++i)
                result[i][i] = 1.0;
            return result;
        }

        constexpr void scaleDiagonal(double factor) noexcept
        {
            for (std::size_t i = 0; i < N; ++i)
                (*this)[i][i] *= factor;
        }

        [[nodiscard]] constexpr double determinant() const noexcept
        {
            if constexpr (N <= 3) {
                const auto firstRow = (*this)[0];
                double result = firstRow[0] * cofactor(0, 0);
                for (std::size_t col = 1; col < N; ++col)
                    result += firstRow[col] * cofactor(0, col);
                return result;
            }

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

        [[nodiscard]] constexpr std::optional<SquareMatrix> inverse() const noexcept
        {
            const double det = determinant();
            if (det > -1e-15 && det < 1e-15)
                return std::nullopt;

            const double scale = 1.0 / det;
            SquareMatrix result;
            for (std::size_t row = 0; row < N; ++row)
                for (std::size_t col = 0; col < N; ++col)
                    result[col][row] = cofactor(row, col) * scale;
            return result;
        }
    };

    template<std::size_t N>
    using RowVector = Matrix<1, N>;

    template<std::size_t N>
    using ColumnVector = Matrix<N, 1>;

    template<std::size_t N>
    [[nodiscard]] constexpr double dot(const ColumnVector<N> &left, const ColumnVector<N> &right) noexcept
    {
        double result = left[0][0] * right[0][0];
        for (std::size_t i = 1; i < N; ++i)
            result += left[i][0] * right[i][0];
        return result;
    }

    template<std::size_t N>
    [[nodiscard]] constexpr double norm2(const ColumnVector<N> &vector) noexcept
    {
        return dot(vector, vector);
    }

    template<std::size_t N>
    [[nodiscard]] double norm(const ColumnVector<N> &vector) noexcept
    {
        return std::sqrt(norm2(vector));
    }

    // 按列选主元做高斯消元，解 Ax = b。系数矩阵和右端列向量按值传入。
    template<std::size_t N>
    [[nodiscard]] std::optional<ColumnVector<N>>
    solveByPivotedGaussianElimination(Matrix<N, N> coefficients, ColumnVector<N> rhs) noexcept
    {
        for (std::size_t col = 0; col < N; ++col) {
            std::size_t pivot = col;
            for (std::size_t row = col + 1; row < N; ++row)
                if (std::abs(coefficients[row][col]) > std::abs(coefficients[pivot][col]))
                    pivot = row;
            const double diagonal = coefficients[pivot][col];
            if (!std::isfinite(diagonal) || std::abs(diagonal) < 1e-15)
                return std::nullopt;

            if (pivot != col) {
                std::ranges::swap_ranges(coefficients[pivot], coefficients[col]);
                std::swap(rhs[pivot][0], rhs[col][0]);
            }
            const auto pivotRow = coefficients[col];
            const double pivotRhs = rhs[col][0];
            for (std::size_t row = col + 1; row < N; ++row) {
                auto target = coefficients[row];
                const double factor = target[col] / diagonal;
                for (std::size_t k = col; k < N; ++k)
                    target[k] -= factor * pivotRow[k];
                rhs[row][0] -= factor * pivotRhs;
            }
        }

        // 回代时从后往前将右端值替换为解。
        for (std::size_t row = N; row > 0;) {
            --row;
            const auto rowCoefficients = coefficients[row];
            double value = rhs[row][0];
            for (std::size_t col = row + 1; col < N; ++col)
                value -= rowCoefficients[col] * rhs[col][0];
            const double solved = value / rowCoefficients[row];
            if (!std::isfinite(solved))
                return std::nullopt;
            rhs[row][0] = solved;
        }
        return rhs;
    }
} // namespace LinAlg

static_assert(ValueObject<LinAlg::Matrix<2, 3>>);
static_assert(ValueObject<LinAlg::SquareMatrix<2>>);
