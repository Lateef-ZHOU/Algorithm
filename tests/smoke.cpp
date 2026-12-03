#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <type_traits>
#include "AxisMapping.h"
#include "Matrix.h"
#include "ObjectPolicy.h"
#include "SO3.h"

namespace
{
template<std::size_t Row, std::size_t Col>
concept MatrixShape = requires { typename LinAlg::Matrix<Row, Col>; };

static_assert(!MatrixShape<0, 2> && !MatrixShape<2, 0>);

template<class Left, class Right>
concept CanAdd = requires(const Left &left, const Right &right) { left + right; };

template<class Left, class Right>
concept CanSubtract = requires(const Left &left, const Right &right) { left - right; };

static_assert(!CanAdd<LinAlg::Matrix<2, 3>, LinAlg::Matrix<3, 2>>);
static_assert(!CanSubtract<LinAlg::Matrix<2, 3>, LinAlg::Matrix<3, 2>>);

template<class Left, class Right>
concept CanMultiply = requires(const Left &left, const Right &right) { left * right; };

static_assert(!CanMultiply<LinAlg::Matrix<2, 3>, LinAlg::Matrix<4, 2>>);

struct IndependentAxis : Mapping<2>
{
    [[nodiscard]] constexpr double at(std::size_t i) const noexcept override { return 2.0 * static_cast<double>(i); }
};

struct AxisEdges final
{
    AxisEdges() = delete;
    static constexpr std::size_t size = 3;
    [[nodiscard]] static consteval std::array<double, size> makeCoordinates() noexcept { return {0.0, 2.0, 8.0}; }
};

struct DescendingEdges final
{
    static constexpr std::size_t size = 3;
    [[nodiscard]] static consteval std::array<double, size> makeCoordinates() noexcept { return {75.0, 15.0, 0.0}; }
};

struct RepeatedEdges final
{
    static constexpr std::size_t size = 3;
    [[nodiscard]] static consteval std::array<double, size> makeCoordinates() noexcept { return {0.0, 15.0, 15.0}; }
};

struct DescendingRepeatedEdges final
{
    static constexpr std::size_t size = 3;
    [[nodiscard]] static consteval std::array<double, size> makeCoordinates() noexcept { return {30.0, 15.0, 15.0}; }
};

struct LookupValues final
{
    static constexpr std::size_t size = 3;
    [[nodiscard]] static consteval std::array<double, size> makeCoordinates() noexcept { return {5.0, 1.0, 3.0}; }
};

template<std::size_t N>
struct FlatEdges final
{
    static constexpr std::size_t size = N;
    [[nodiscard]] static consteval std::array<double, size> makeCoordinates() noexcept { return {}; }
};

struct MissingCoordinates final
{
    static constexpr std::size_t size = 2;
};

struct WrongCoordinateCount final
{
    static constexpr std::size_t size = 2;
    [[nodiscard]] static consteval std::array<double, 3> makeCoordinates() noexcept { return {0.0, 1.0, 2.0}; }
};

template<std::size_t N>
constexpr bool hasMapping = requires { typename Mapping<N>; };

using LinearAxis = LinearMapping<0.0, 2.0, 2>;
using WideLinearAxis = LinearMapping<0.0, 1.0, std::numeric_limits<std::size_t>::max()>;
using MonotonicTableAxis = MonotonicTableMapping<AxisEdges>;
using DescendingAxis = MonotonicTableMapping<DescendingEdges>;
using RepeatedTailAxis = MonotonicTableMapping<RepeatedEdges>;
using DescendingRepeatedTailAxis = MonotonicTableMapping<DescendingRepeatedEdges>;
using FlatAxis = MonotonicTableMapping<FlatEdges<1>>;
using LookupAxis = TableMapping<LookupValues>;

struct LookupWithIndexAt : TableMapping<LookupValues>
{
    constexpr double indexAt(double) const noexcept { return 0.0; }
};

static_assert(ValueObject<IndependentAxis>);
static_assert(ValueObject<LookupWithIndexAt>);
static_assert(ValueObject<AxisEdges> && ValueObject<DescendingEdges>
    && ValueObject<RepeatedEdges> && ValueObject<DescendingRepeatedEdges>
    && ValueObject<LookupValues> && ValueObject<FlatEdges<2>>);
static_assert(ValueObject<MissingCoordinates> && ValueObject<WrongCoordinateCount>);
static_assert(ValueObject<LinearAxis>);
static_assert(ValueObject<TableMapping<AxisEdges>>);
static_assert(ValueObject<MonotonicTableAxis>);
static_assert(TableGeneratorLike<AxisEdges> && !std::default_initializable<AxisEdges>);
static_assert(!TableGeneratorLike<MissingCoordinates> && !TableGeneratorLike<WrongCoordinateCount>);
static_assert(!TableGeneratorLike<std::array<double, 3>>);
static_assert(!hasMapping<0> && hasMapping<1>);
static_assert(!TableGeneratorLike<FlatEdges<0>>);
static_assert(TableGeneratorLike<FlatEdges<1>> && TableGeneratorLike<FlatEdges<2>>);
static_assert(FlatAxis::count == 1 && TableMapping<FlatEdges<1>>::count == 1);
static_assert(MappingLike<IndependentAxis> && !LinearMappingLike<IndependentAxis>
    && !MonotonicMappingLike<IndependentAxis>);
static_assert(std::same_as<decltype(LinearAxis::count), const std::size_t>);
static_assert(MappingLike<TableMapping<AxisEdges>>);
static_assert(std::derived_from<MonotonicTableAxis, TableMapping<AxisEdges>>);
static_assert(std::derived_from<MonotonicTableAxis, Mapping<3>>);
static_assert(!std::is_base_of_v<Mapping<3>, MonotonicMapping>);
static_assert(std::same_as<decltype(TableMapping<AxisEdges>::edges),
    const std::array<double, AxisEdges::size>>);
static_assert(std::equal_to<>{}(&MonotonicTableAxis::edges, &TableMapping<AxisEdges>::edges));
static_assert(LinearMappingLike<LinearAxis> && !LinearMappingLike<MonotonicTableAxis> && !LinearMappingLike<LookupAxis>);
static_assert(MonotonicMappingLike<LinearAxis> && MonotonicMappingLike<MonotonicTableAxis>);
static_assert(MonotonicMappingLike<DescendingAxis>);
static_assert(MonotonicMappingLike<RepeatedTailAxis>);
static_assert(MappingLike<LookupAxis> && !MonotonicMappingLike<LookupAxis>);
static_assert(MappingLike<LookupWithIndexAt> && !MonotonicMappingLike<LookupWithIndexAt>);
static_assert(static_cast<const MonotonicMapping &>(LinearAxis{}).indexAt(1.0) == 0.5);
static_assert(static_cast<const MonotonicMapping &>(MonotonicTableAxis{}).indexAt(5.0) == 1.5);
static_assert(static_cast<const Mapping<2> &>(LinearAxis{}).interpolate(0.5) == 1.0);
static_assert(LinearAxis{}.interpolate(1.5) == 2.0 && LinearAxis{}.indexAt(3.0) == 1.0);
static_assert(static_cast<const Mapping<3> &>(MonotonicTableAxis{}).interpolate(1.5) == 5.0);
static_assert(MonotonicTableAxis::count == 3 && MonotonicTableAxis{}.at(MonotonicTableAxis::count - 1) == 8.0
    && MonotonicTableAxis{}.interpolate(3.0) == 8.0);
static_assert(static_cast<const Mapping<3> &>(LookupAxis{}).interpolate(0.5) == 3.0);
static_assert(WideLinearAxis{}.interpolate(std::numeric_limits<double>::max())
    == WideLinearAxis{}.at(WideLinearAxis::count - 1));
static_assert(MonotonicTableAxis{}.indexAt(-1.0) == 0.0 && MonotonicTableAxis{}.indexAt(0.0) == 0.0
    && MonotonicTableAxis{}.indexAt(5.0) == 1.5 && MonotonicTableAxis{}.indexAt(9.0) == 2.0);
static_assert(DescendingAxis{}.indexAt(76.0) == 0.0 && DescendingAxis{}.indexAt(75.0) == 0.0
    && DescendingAxis{}.indexAt(45.0) == 0.5 && DescendingAxis{}.indexAt(-1.0) == 2.0);
static_assert(RepeatedTailAxis{}.indexAt(15.0) == 1.0 && RepeatedTailAxis{}.indexAt(16.0) == 2.0);
static_assert(DescendingRepeatedTailAxis{}.indexAt(15.0) == 1.0
    && DescendingRepeatedTailAxis{}.indexAt(14.0) == 2.0);
static_assert(MonotonicTableAxis{}.indexAt(std::numeric_limits<double>::max()) == 2.0);
static_assert(DescendingAxis{}.indexAt(std::numeric_limits<double>::lowest()) == 2.0);
static_assert(FlatAxis{}.indexAt(-1.0) == 0.0 && FlatAxis{}.indexAt(0.0) == 0.0
    && FlatAxis{}.indexAt(1.0) == 0.0);
static_assert(FlatAxis{}.interpolate(0.5) == 0.0);
}

static_assert(std::is_same_v<decltype(LinAlg::SquareMatrix<3>{} / 2.0), std::optional<LinAlg::Matrix<3, 3>>>);
static_assert([] {
    constexpr LinAlg::SquareMatrix<3> matrix{0, -2, 4, 6, -8, 10, 12, -14, 16};
    if (matrix / 0.0 || matrix / -0.0 || matrix / 0.5e-12 || matrix / -0.5e-12)
        return false;
    for (const double divisor : {2.0, -2.0, 1e-12, -1e-12}) {
        const auto result = matrix / divisor;
        if (!result) return false;
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                if ((*result)(r, c) != matrix(r, c) / divisor) return false;
    }
    const auto zero = LinAlg::SquareMatrix<3>{} / 2.0;
    return zero && (*zero)(0, 0) == 0.0 && noexcept(matrix / 2.0);
}());
static_assert([] {
    LinAlg::SquareMatrix<2> matrix{2.0, 3.0, -5.0, 7.0};
    matrix.scaleDiagonal(-2.0);
    return matrix(0, 0) == -4.0 && matrix(1, 1) == -14.0
        && matrix(0, 1) == 3.0 && matrix(1, 0) == -5.0;
}());
static_assert([] {
    constexpr SO3 identity = SO3::Identity();
    constexpr auto inverse = identity.inverseRotation();
    constexpr auto product = identity * inverse;
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            if (product(r, c) != (r == c ? 1.0 : 0.0)) return false;
    return noexcept(SO3{}) && noexcept(SO3::Identity())
        && noexcept(identity.inverseRotation()) && noexcept(identity * inverse);
}());
static_assert(std::is_same_v<decltype(SO3::Identity()), SO3>);
static_assert(std::is_base_of_v<LinAlg::SquareMatrix<3>, SO3>);
static_assert(std::is_convertible_v<SO3*, LinAlg::SquareMatrix<3>*>);
static_assert(std::is_convertible_v<const SO3&, const LinAlg::SquareMatrix<3>&>);
template<class T> concept PublicMatrixMutation = requires(T &v) { v(0, 0) = 2.0; };
static_assert(!PublicMatrixMutation<SO3>);
template<class T> concept PublicRowMutation = requires(T &v) { v[0][0] = 2.0; };
static_assert(!PublicRowMutation<SO3> && PublicRowMutation<LinAlg::SquareMatrix<3>>);
template<class T> concept PublicDiagonalScaling = requires(T &v) { v.scaleDiagonal(2.0); };
static_assert(!PublicDiagonalScaling<SO3> && PublicDiagonalScaling<LinAlg::SquareMatrix<3>>);
static_assert(std::is_same_v<LinAlg::RowVector<3>, LinAlg::Matrix<1, 3>>);
static_assert(std::is_same_v<LinAlg::ColumnVector<3>, LinAlg::Matrix<3, 1>>);
static_assert(!PublicMatrixMutation<LinAlg::SquareMatrix<3>>);
static_assert(std::is_copy_assignable_v<LinAlg::SquareMatrix<3>> && std::is_move_assignable_v<LinAlg::SquareMatrix<3>>);
static_assert(std::is_copy_assignable_v<LinAlg::ColumnVector<3>> && std::is_move_assignable_v<LinAlg::ColumnVector<3>>);
static_assert([] {
    LinAlg::ColumnVector<3> v;
    v = LinAlg::ColumnVector<3>{1, 2, 3};
    return v(0, 0) == 1 && v(1, 0) == 2 && v(2, 0) == 3;
}());
static_assert(std::is_same_v<decltype(SO3{} * SO3{}), SO3>);
static_assert(std::is_same_v<decltype(SO3{} * LinAlg::SquareMatrix<3>{}), LinAlg::Matrix<3, 3>>);
static_assert(std::is_same_v<decltype(LinAlg::SquareMatrix<3>{} * SO3{}), LinAlg::Matrix<3, 3>>);
static_assert(std::is_same_v<decltype(SO3{} * 2.0), LinAlg::Matrix<3, 3>>);
static_assert(std::is_same_v<decltype(SO3{} + SO3{}), LinAlg::Matrix<3, 3>>);
static_assert(std::is_same_v<decltype(SO3{} - SO3{}), LinAlg::Matrix<3, 3>>);
static_assert(std::is_same_v<decltype(SO3{}.transpose()), LinAlg::Matrix<3, 3>>);
static_assert(!std::is_assignable_v<SO3&, LinAlg::SquareMatrix<3>>);
static_assert([] {
    constexpr SO3 rotation;
    const LinAlg::SquareMatrix<3> &borrowed = rotation;
    LinAlg::SquareMatrix<3> copy = rotation;
    copy = LinAlg::SquareMatrix<3>{};
    SO3 assigned;
    assigned = rotation.inverseRotation();
    return &borrowed == static_cast<const LinAlg::SquareMatrix<3>*>(&rotation)
        && copy(0, 0) == 0 && rotation(0, 0) == 1 && assigned(0, 0) == 1
        && (rotation * 2.0)(0, 0) == 2 && (rotation + rotation)(0, 0) == 2;
}());
static_assert(std::is_same_v<decltype(SO3::exp(LinAlg::ColumnVector<3>{})), SO3>);
static_assert(noexcept(SO3::exp(LinAlg::ColumnVector<3>{})));
static_assert(noexcept(SO3::fromApprox(LinAlg::SquareMatrix<3>{})));
static_assert(noexcept(SO3::nearestRotation(LinAlg::SquareMatrix<3>{})));
static_assert(noexcept(SO3::logRotation(LinAlg::SquareMatrix<3>{})));
// 私有数组存储不能被外部转换或直接访问。
static_assert(std::is_base_of_v<std::array<double, 3>, LinAlg::ColumnVector<3>>);
static_assert(!std::is_convertible_v<LinAlg::ColumnVector<3> *, std::array<double, 3> *>);
template<class T>
concept PublicArrayAccess = requires(T &v) { v[0]; v.data(); v.fill(0.0); };
static_assert(!PublicArrayAccess<LinAlg::ColumnVector<3>>);
static_assert(std::is_base_of_v<std::array<double, 9>, LinAlg::SquareMatrix<3>>);
static_assert(!std::is_convertible_v<LinAlg::SquareMatrix<3> *, std::array<double, 9> *>);
static_assert(!PublicArrayAccess<LinAlg::SquareMatrix<3>>);
static_assert([] {
    constexpr LinAlg::ColumnVector<3> v(2, -4, 6);
    constexpr auto positive = v / 2, negative = v / -2;
    if (!positive || !negative || positive->operator()(0, 0) != 1 || positive->operator()(1, 0) != -2 || positive->operator()(2, 0) != 3
        || negative->operator()(0, 0) != -1 || negative->operator()(1, 0) != 2 || negative->operator()(2, 0) != -3) return false;
    if (v / 0.0 || v / -0.0 || v / 0.5e-12 || v / -0.5e-12
        || !(v / 1e-12) || !(v / -1e-12)) return false;
    constexpr LinAlg::SquareMatrix<3> a(1, -2, 3, -4, 5, -6, 7, -8, 9);
    constexpr LinAlg::SquareMatrix<3> b(9, 8, -7, 6, -5, 4, -3, 2, 1);
    constexpr auto sum = a + b, difference = a - b;
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            if (sum(r, c) != a(r, c) + b(r, c) || difference(r, c) != a(r, c) - b(r, c)) return false;
    return noexcept(v / 2) && noexcept(a + b) && noexcept(a - b);
}());
// 真正常量求值，防止只标 constexpr 却仍依赖运行期调用。
static_assert([] {
    constexpr LinAlg::ColumnVector<3> a(1, 2, 3), b(4, 5, 6);
    constexpr auto sum = a + b, difference = a - b, scaled = a * 2;
    constexpr LinAlg::SquareMatrix<3> m(1, 2, 3, 0, 1, 4, 5, 6, 0);
    constexpr auto product = m * LinAlg::SquareMatrix<3>::Identity(), transpose = m.transpose(), twice = m * 2;
    auto mutableMatrix = LinAlg::SquareMatrix<3>{};
    mutableMatrix = LinAlg::SquareMatrix<3>{0, 0, 0, 0, 0, 7, 0, 0, 0};
    return LinAlg::norm2(LinAlg::ColumnVector<3>{}) == 0 && LinAlg::ColumnVector<3>{}(0, 0) == 0
        && sum(0, 0) == 5 && difference(1, 0) == -3 && scaled(2, 0) == 6
        && LinAlg::dot(a, b) == 32 && LinAlg::norm2(a) == 14
        && LinAlg::SquareMatrix<3>{}(0, 0) == 0 && product(1, 2) == 4 && transpose(2, 1) == 4
        && twice(2, 1) == 12 && m.determinant() == 1 && mutableMatrix(1, 2) == 7;
}());
static_assert([] {
    const LinAlg::ColumnVector<3> v(1, 2, 3);
    const LinAlg::SquareMatrix<3> m;
    LinAlg::SquareMatrix<3> writable;
    return noexcept(LinAlg::ColumnVector<3>{}) && noexcept(LinAlg::ColumnVector<3>(1, 2, 3))
        && noexcept(v(0, 0)) && noexcept(v(1, 0)) && noexcept(v(2, 0)) && noexcept(LinAlg::ColumnVector<3>{})
        && noexcept(v + v) && noexcept(v - v) && noexcept(v * 2)
        && noexcept(LinAlg::dot(v, v))
        && noexcept(LinAlg::norm2(v)) && noexcept(LinAlg::norm(v)) && noexcept(LinAlg::SquareMatrix<3>{})
        && noexcept(LinAlg::SquareMatrix<3>(1, 2, 3, 4, 5, 6, 7, 8, 9))
        && noexcept(m(0, 0)) && noexcept(writable(0, 0)) && noexcept(m * m) && noexcept(m * 2)
        && noexcept(m.transpose()) && noexcept(m.determinant()) && noexcept(m.inverse())
        && noexcept(LinAlg::SquareMatrix<3>::Identity()) && noexcept(LinAlg::SquareMatrix<3>{});
}());

int main()
{
    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (const double coordinate : {-infinity, infinity, std::numeric_limits<double>::quiet_NaN()})
        if (!std::isnan(MonotonicTableAxis{}.indexAt(coordinate)) || !std::isnan(FlatAxis{}.indexAt(coordinate)))
            return 14;

    // 向量只存分量；有效静风与缺测由 optional 区分。
    const auto zero = [](const LinAlg::ColumnVector<3> &v) { return v(0, 0) == 0 && v(1, 0) == 0 && v(2, 0) == 0; };
    static_assert(sizeof(LinAlg::ColumnVector<3>) == sizeof(std::array<double, 3>));
    static_assert(!std::is_constructible_v<bool, LinAlg::ColumnVector<3>>);
    const LinAlg::ColumnVector<3> defaultVector;
    if (!zero(defaultVector) || !zero(LinAlg::ColumnVector<3>{})) return 15;
    const LinAlg::ColumnVector<3> a(1, 2, 3), b(4, 5, 6);
    const auto sum = a + b, difference = a - b;
    const auto scaled = a * 2.0;
    if (sum(0, 0) != 5 || sum(1, 0) != 7 || sum(2, 0) != 9
        || difference(0, 0) != -3 || difference(1, 0) != -3 || difference(2, 0) != -3
        || scaled(0, 0) != 2 || scaled(1, 0) != 4 || scaled(2, 0) != 6
        || LinAlg::dot(a, b) != 32 || LinAlg::norm2(a) != 14
        || std::abs(LinAlg::norm(a) - std::sqrt(14.0)) > 1e-12) return 16;
    // 非对称矩阵覆盖行优先索引、乘法、转置和求逆，避免对角矩阵掩盖行列颠倒。
    const LinAlg::SquareMatrix<3> matrix(1, 2, 3, 0, 1, 4, 5, 6, 0);
    const LinAlg::SquareMatrix<3> other(2, 0, 1, 1, 3, 0, 0, 2, 4);
    const LinAlg::SquareMatrix<3> productExpected(4, 12, 13, 1, 11, 16, 16, 18, 5);
    const LinAlg::SquareMatrix<3> inverseExpected(-24, 18, 5, 20, -15, -4, -5, 4, 1);
    const auto product = matrix * other;
    const auto transposed = matrix.transpose();
    const auto scaledMatrix = matrix * -2.0;
    const auto zeroProduct = matrix * 0.0;
    const auto inverse = matrix.inverse();
    static_assert(std::is_same_v<decltype(matrix.inverse()), std::optional<LinAlg::SquareMatrix<3>>>);
    if (!inverse) return 20;
    const auto identity = matrix * *inverse;
    const LinAlg::SquareMatrix<3> defaultMatrix;
    const auto zeroMatrix = LinAlg::SquareMatrix<3>{};
    if (matrix.determinant() != 1) return 20;
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            if (defaultMatrix(row, col) != 0 || zeroMatrix(row, col) != 0
                || scaledMatrix(row, col) != matrix(row, col) * -2.0 || zeroProduct(row, col) != 0
                || product(row, col) != productExpected(row, col)
                || transposed(row, col) != matrix(col, row)
                || (*inverse)(row, col) != inverseExpected(row, col)
                || identity(row, col) != (row == col ? 1.0 : 0.0)
                || LinAlg::SquareMatrix<3>::Identity()(row, col) != identity(row, col)) return 21;
        }
    }
    auto writable = matrix;
    writable = LinAlg::SquareMatrix<3>{1, 2, 3, 0, 1, 9, 5, 6, 0};
    if (writable(1, 2) != 9 || matrix(1, 2) != 4 || writable(2, 1) != 6) return 22;
    // 零矩阵和非零奇异矩阵都是正常矩阵，只是不存在逆。
    const LinAlg::SquareMatrix<3> singular(1, 2, 3, 2, 4, 6, 0, 0, 0);
    if (zeroMatrix.inverse() || singular.inverse()) return 23;
    const LinAlg::SquareMatrix<3> nearSingular(1, 0, 0, 0, 1, 0, 0, 0, 1e-16);
    if (nearSingular.inverse()) return 24;
    writable = matrix;
    if (writable(1, 2) != 4) return 25;
    // 旋转求逆保留 SO3 类型，通用矩阵求逆仍返回 optional。
    const auto rotation = SO3::exp(LinAlg::ColumnVector<3>(0.2, -0.3, 0.4));
    static_assert(std::is_same_v<decltype(rotation.inverseRotation()), SO3>);
    static_assert(std::is_same_v<decltype(rotation.inverse()), std::optional<LinAlg::SquareMatrix<3>>>);
    const auto cancelledRotation = rotation * rotation.inverseRotation();
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            if (std::abs(cancelledRotation(row, col) - (row == col ? 1.0 : 0.0)) > 1e-12) return 28;
    // 与改写前的逐元素迭代比对，包含求逆失败及 32 次迭代仍未收敛的输入。
    const auto previousIteration = [](LinAlg::SquareMatrix<3> R) {
        for (int it = 0; it < 32; ++it) {
            const auto inv = R.inverse();
            if (!inv) break;
            const auto transposedInv = inv->transpose();
            std::array<double, 9> nextValues{};
            double diff = 0;
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) {
                    nextValues[r * 3 + c] = 0.5 * (R(r, c) + transposedInv(r, c));
                    diff += std::abs(nextValues[r * 3 + c] - R(r, c));
                }
            R = LinAlg::SquareMatrix<3>{nextValues[0], nextValues[1], nextValues[2],
                             nextValues[3], nextValues[4], nextValues[5],
                             nextValues[6], nextValues[7], nextValues[8]};
            if (diff < 1e-12) break;
        }
        return R;
    };
    const std::array inputs{matrix, singular, zeroMatrix, LinAlg::SquareMatrix<3>::Identity(),
        LinAlg::SquareMatrix<3>(1e-14, 0, 0, 0, 1, 0, 0, 0, 1),
        LinAlg::SquareMatrix<3>(-2, 0, 0, 0, 3, 0, 0, 0, 4)};
    for (const auto &input : inputs) {
        const auto actual = SO3::nearestRotation(input), expected = previousIteration(input);
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                if (actual(r, c) != expected(r, c)) return 29;
    }
    const auto recovered = SO3::logRotation(rotation);
    if (LinAlg::norm(recovered - LinAlg::ColumnVector<3>(0.2, -0.3, 0.4)) > 1e-12
        || !zero(SO3::logRotation(LinAlg::SquareMatrix<3>::Identity()))
        || SO3::exp(LinAlg::ColumnVector<3>(0.5e-12, 0, 0))(1, 2) != 0
        || SO3::exp(LinAlg::ColumnVector<3>(1e-12, 0, 0))(1, 2) != -std::sin(1e-12)) return 30;
    const double below = std::nextafter(1e-12, 0.0);
    if (a / below || a / -below) return 31;
    if (matrix / below || matrix / -below) return 48;
    const double above = std::nextafter(1e-12, 1.0);
    if (!(matrix / above) || !(matrix / -above)) return 49;

    const LinAlg::Matrix<3, 3> coefficients(0, 2, 1, 2, 1, 0, 1, 0, 1);
    const LinAlg::ColumnVector<3> rhs(7, 4, 4);
    if (coefficients[0].data() + coefficients[0].size() != coefficients[1].data()) return 53;
    const auto solution = LinAlg::solveByPivotedGaussianElimination(coefficients, rhs);
    static_assert(std::is_same_v<decltype(solution), const std::optional<LinAlg::ColumnVector<3>>>);
    if (!solution || (*solution)(0, 0) != 1 || (*solution)(1, 0) != 2 || (*solution)(2, 0) != 3) return 51;
    const LinAlg::Matrix<2, 2> singularCoefficients(1, 2, 2, 4);
    if (LinAlg::solveByPivotedGaussianElimination(singularCoefficients, LinAlg::ColumnVector<2>{3, 6})) return 52;

    constexpr LinAlg::Matrix<2, 3> left{{{{1, 2, 3}, {4, 5, 6}}}};
    constexpr auto scaledResult = left * -2.0;
    constexpr auto matrixSum = left + scaledResult;
    constexpr auto matrixDifference = left - scaledResult;
    static_assert(std::is_same_v<decltype(scaledResult), const LinAlg::Matrix<2, 3>>
        && std::is_same_v<decltype(matrixSum), const LinAlg::Matrix<2, 3>>
        && std::is_same_v<decltype(matrixDifference), const LinAlg::Matrix<2, 3>>);
    static_assert(scaledResult[0][0] == -2 && scaledResult[0][1] == -4 && scaledResult[0][2] == -6
        && scaledResult[1][0] == -8 && scaledResult[1][1] == -10 && scaledResult[1][2] == -12);
    static_assert(matrixSum[0][0] == -1 && matrixSum[0][1] == -2 && matrixSum[0][2] == -3
        && matrixSum[1][0] == -4 && matrixSum[1][1] == -5 && matrixSum[1][2] == -6);
    static_assert(matrixDifference[0][0] == 3 && matrixDifference[0][1] == 6 && matrixDifference[0][2] == 9
        && matrixDifference[1][0] == 12 && matrixDifference[1][1] == 15 && matrixDifference[1][2] == 18);

    constexpr auto quotient = left / -2.0;
    static_assert(std::is_same_v<decltype(quotient), const std::optional<LinAlg::Matrix<2, 3>>>);
    static_assert(quotient && (*quotient)[0][0] == -0.5 && (*quotient)[0][1] == -1.0 && (*quotient)[0][2] == -1.5
        && (*quotient)[1][0] == -2.0 && (*quotient)[1][1] == -2.5 && (*quotient)[1][2] == -3.0);
    static_assert(!(left / 0.0) && !(left / -0.0));
    static_assert((left / 1e-12) && (left / -1e-12));
    if (left / below || left / -below) return 55;

    constexpr LinAlg::Matrix<3, 4> right{{{{1, 2, 3, 4}, {5, 6, 7, 8}, {9, 10, 11, 12}}}};
    constexpr auto rectangularProduct = left * right;
    static_assert(std::is_same_v<decltype(rectangularProduct), const LinAlg::Matrix<2, 4>>);
    static_assert(rectangularProduct[0][0] == 38 && rectangularProduct[0][1] == 44
        && rectangularProduct[0][2] == 50 && rectangularProduct[0][3] == 56
        && rectangularProduct[1][0] == 83 && rectangularProduct[1][1] == 98
        && rectangularProduct[1][2] == 113 && rectangularProduct[1][3] == 128);

    constexpr auto transposedRectangle = left.transpose();
    static_assert(std::is_same_v<decltype(transposedRectangle), const LinAlg::Matrix<3, 2>>);
    static_assert(transposedRectangle[0][0] == 1 && transposedRectangle[0][1] == 4
        && transposedRectangle[1][0] == 2 && transposedRectangle[1][1] == 5
        && transposedRectangle[2][0] == 3 && transposedRectangle[2][1] == 6);

    constexpr LinAlg::SquareMatrix<3> square{{{{0, 2, 1}, {2, 1, 0}, {1, 1, 1}}}};
    static_assert(std::is_convertible_v<const LinAlg::SquareMatrix<3> *, const LinAlg::Matrix<3, 3> *>);
    static_assert(square.determinant() == -3 && square.cofactor(0, 0) == 1
        && square.cofactor(0, 1) == -2 && square.cofactor(1, 0) == -1);
    constexpr LinAlg::SquareMatrix<1> oneByOne{{{{7}}}};
    static_assert(oneByOne.determinant() == 7 && oneByOne.cofactor(0, 0) == 1);
    constexpr LinAlg::SquareMatrix<2> singularSquare{{{{1, 2}, {2, 4}}}};
    constexpr LinAlg::SquareMatrix<2> tinyPivot{{{{1e-16, 0}, {0, 1}}}};
    static_assert(singularSquare.determinant() == 0 && tinyPivot.determinant() == 1e-16);
    constexpr LinAlg::SquareMatrix<4> pivoted(0, 2, 1, 0, 2, 1, 0, 0,
                                             1, 1, 1, 0, 0, 0, 0, 2);
    static_assert(pivoted.determinant() == -6);
    return 0;
}
