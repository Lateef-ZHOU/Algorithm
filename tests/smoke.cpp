#include <array>
#include <chrono>
#include <cmath>
#include <memory>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <type_traits>
#include <vector>
#include <QCoreApplication>
#include <QMetaType>
#include "RadialWind.h"
#include "WindProfile.h"
#include "WallClockHistory.h"
#include "LidarForward.h"
#include "SO3.h"
#include "GimbalModel.h"
#include "SiteCalibration.h"
static_assert(std::is_same_v<decltype(&SiteCalibration::estimateFromSamples),
    std::optional<SiteCalibration::Estimate> (*)(const std::span<const SiteCalibration::Sample>&) noexcept>);
static_assert(noexcept(SiteCalibration::estimateFromSamples(std::span<const SiteCalibration::Sample>{})));
static_assert(std::is_same_v<decltype(LinAlg::Mat3{} / 2.0), std::optional<LinAlg::Mat3>>);
static_assert([] {
    constexpr LinAlg::Mat3 matrix{0, -2, 4, 6, -8, 10, 12, -14, 16};
    if (matrix / 0.0 || matrix / -0.0 || matrix / 0.5e-12 || matrix / -0.5e-12)
        return false;
    for (const double divisor : {2.0, -2.0, 1e-12, -1e-12}) {
        const auto result = matrix / divisor;
        if (!result) return false;
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                if ((*result)(r, c) != matrix(r, c) / divisor) return false;
    }
    const auto zero = LinAlg::Mat3::Zeros() / 2.0;
    return zero && (*zero)(0, 0) == 0.0 && noexcept(matrix / 2.0);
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
static_assert(std::is_base_of_v<LinAlg::Mat3, SO3>);
static_assert(std::is_convertible_v<SO3*, LinAlg::Mat3*>);
static_assert(std::is_convertible_v<const SO3&, const LinAlg::Mat3&>);
template<class T> concept PublicMatrixMutation = requires(T &v) { v(0, 0) = 2.0; };
static_assert(!PublicMatrixMutation<SO3>);
static_assert(!PublicMatrixMutation<LinAlg::Mat3>);
template<class T> concept WritableX = requires(T &v) { v.x() = 1.0; };
template<class T> concept WritableY = requires(T &v) { v.y() = 1.0; };
template<class T> concept WritableZ = requires(T &v) { v.z() = 1.0; };
static_assert(!WritableX<LinAlg::Vec3> && !WritableY<LinAlg::Vec3> && !WritableZ<LinAlg::Vec3>);
static_assert(std::is_copy_assignable_v<LinAlg::Mat3> && std::is_move_assignable_v<LinAlg::Mat3>);
static_assert(std::is_copy_assignable_v<LinAlg::Vec3> && std::is_move_assignable_v<LinAlg::Vec3>);
static_assert([] {
    LinAlg::Vec3 v;
    v = LinAlg::Vec3{1, 2, 3};
    return v.x() == 1 && v.y() == 2 && v.z() == 3;
}());
static_assert(std::is_same_v<decltype(SO3{} * SO3{}), SO3>);
static_assert(std::is_same_v<decltype(SO3{} * LinAlg::Mat3{}), LinAlg::Mat3>);
static_assert(std::is_same_v<decltype(LinAlg::Mat3{} * SO3{}), LinAlg::Mat3>);
static_assert(std::is_same_v<decltype(SO3{} * 2.0), LinAlg::Mat3>);
static_assert(std::is_same_v<decltype(SO3{} + SO3{}), LinAlg::Mat3>);
static_assert(std::is_same_v<decltype(SO3{} - SO3{}), LinAlg::Mat3>);
static_assert(std::is_same_v<decltype(SO3{}.transpose()), LinAlg::Mat3>);
static_assert(!std::is_assignable_v<SO3&, LinAlg::Mat3>);
static_assert([] {
    constexpr SO3 rotation;
    const LinAlg::Mat3 &borrowed = rotation;
    LinAlg::Mat3 copy = rotation;
    copy = LinAlg::Mat3::Zeros();
    SO3 assigned;
    assigned = rotation.inverseRotation();
    return &borrowed == static_cast<const LinAlg::Mat3*>(&rotation)
        && copy(0, 0) == 0 && rotation(0, 0) == 1 && assigned(0, 0) == 1
        && (rotation * 2.0)(0, 0) == 2 && (rotation + rotation)(0, 0) == 2;
}());
static_assert(std::is_same_v<decltype(SO3::exp(LinAlg::Vec3{})), SO3>);
static_assert(noexcept(SO3::exp(LinAlg::Vec3{})));
static_assert(noexcept(SO3::fromApprox(LinAlg::Mat3{})));
static_assert(noexcept(SO3::nearestRotation(LinAlg::Mat3{})));
static_assert(noexcept(SO3::logRotation(LinAlg::Mat3{})));
static_assert(noexcept(Wrap360(0.0)));
static_assert(std::is_base_of_v<std::vector<Joint>, GimbalModel>);
struct MissingInverse : GimbalModel {};
struct WrongInverseResult : GimbalModel {
    static WorldModel fromOrientation(const SO3 &);
};
struct InheritedInverse : WorldModel {};
struct UnrelatedModel {
    static UnrelatedModel fromOrientation(const SO3 &);
};
class PrivateModel : private GimbalModel {
public:
    static PrivateModel fromOrientation(const SO3 &);
};
static_assert(!GimbalModelLike<GimbalModel> && !GimbalModelLike<MissingInverse>);
static_assert(!GimbalModelLike<WrongInverseResult> && !GimbalModelLike<InheritedInverse>);
static_assert(!GimbalModelLike<UnrelatedModel> && !GimbalModelLike<PrivateModel>);
template<class T> concept ModelDistanceAvailable = requires(const T &a, const T &b) {
    { GimbalModel::distance(a, b) } -> std::same_as<double>;
};
static_assert(ModelDistanceAvailable<WorldModel> && ModelDistanceAvailable<PanTiltModel>);
static_assert(!ModelDistanceAvailable<GimbalModel> && !ModelDistanceAvailable<MissingInverse>);
static_assert(!ModelDistanceAvailable<WrongInverseResult> && !ModelDistanceAvailable<InheritedInverse>);
static_assert(!ModelDistanceAvailable<UnrelatedModel> && !ModelDistanceAvailable<PrivateModel>);
static_assert(!std::is_convertible_v<WorldModel*, std::vector<Joint>*>);
static_assert(!std::is_convertible_v<PanTiltModel*, std::vector<Joint>*>);
template<class T> concept PublicJointContainer = requires(T &v) { v.clear(); v[0]; v.begin(); };
template<class T> concept PublicEquality = requires(const T &a, const T &b) { a == b; };
static_assert(!PublicJointContainer<WorldModel> && !PublicJointContainer<PanTiltModel>);
static_assert(!PublicEquality<WorldModel> && !PublicEquality<PanTiltModel>);
template<class T> concept PublicAxis = requires(const T &v) { v.axis(0); };
static_assert(!PublicAxis<GimbalModel> && !PublicAxis<WorldModel> && !PublicAxis<PanTiltModel>);
// 测试派生类可读关节，生产模型不公开该入口。
struct AxisProbe : WorldModel { using GimbalModel::axis; };
static_assert(std::is_same_v<decltype(std::declval<const AxisProbe&>().axis(0)), const Joint&>);
static_assert(noexcept(std::declval<const AxisProbe&>().axis(0)));
static_assert([] {
    constexpr Joint joint({0, 0, -1}, 0, 35);
    return joint.value() == 35 && joint.z() == -1;
}());
static_assert(noexcept(Joint({0, 0, -1}, 0, 35)));
static_assert(noexcept(std::declval<const Joint&>().value()));
static_assert(noexcept(std::declval<const WorldModel&>().azimuth()));
static_assert(noexcept(std::declval<const WorldModel&>().elevation()));
static_assert(noexcept(std::declval<const WorldModel&>().roll()));
static_assert(noexcept(std::declval<const PanTiltModel&>().pan()));
static_assert(noexcept(std::declval<const PanTiltModel&>().tilt()));
static_assert(noexcept(std::declval<const GimbalModel&>().toOrientation()));
static_assert(std::is_copy_assignable_v<WorldModel> && std::is_move_assignable_v<WorldModel>);
static_assert(std::is_copy_assignable_v<PanTiltModel> && std::is_move_assignable_v<PanTiltModel>);
static_assert(std::is_copy_constructible_v<WorldModel> && std::is_copy_constructible_v<PanTiltModel>);
static_assert(std::is_nothrow_move_constructible_v<WorldModel> && std::is_nothrow_move_assignable_v<WorldModel>);
static_assert(std::is_nothrow_move_constructible_v<PanTiltModel> && std::is_nothrow_move_assignable_v<PanTiltModel>);
// 私有数组存储不能被外部转换或直接访问；Joint 仍只继承向量接口。
static_assert(std::is_base_of_v<std::array<double, 3>, LinAlg::Vec3>);
static_assert(!std::is_convertible_v<LinAlg::Vec3 *, std::array<double, 3> *>);
template<class T>
concept PublicArrayAccess = requires(T &v) { v[0]; v.data(); v.fill(0.0); };
static_assert(!PublicArrayAccess<LinAlg::Vec3>);
static_assert(!PublicArrayAccess<Joint>);
static_assert(std::is_base_of_v<std::array<double, 9>, LinAlg::Mat3>);
static_assert(!std::is_convertible_v<LinAlg::Mat3 *, std::array<double, 9> *>);
static_assert(!PublicArrayAccess<LinAlg::Mat3>);
static_assert([] {
    constexpr LinAlg::Vec3 v(2, -4, 6);
    constexpr auto positive = v / 2, negative = v / -2;
    if (!positive || !negative || positive->x() != 1 || positive->y() != -2 || positive->z() != 3
        || negative->x() != -1 || negative->y() != 2 || negative->z() != -3) return false;
    if (v / 0.0 || v / -0.0 || v / 0.5e-12 || v / -0.5e-12
        || !(v / 1e-12) || !(v / -1e-12)) return false;
    constexpr LinAlg::Mat3 a(1, -2, 3, -4, 5, -6, 7, -8, 9);
    constexpr LinAlg::Mat3 b(9, 8, -7, 6, -5, 4, -3, 2, 1);
    constexpr auto sum = a + b, difference = a - b;
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            if (sum(r, c) != a(r, c) + b(r, c) || difference(r, c) != a(r, c) - b(r, c)) return false;
    return noexcept(v / 2) && noexcept(a + b) && noexcept(a - b);
}());
// 真正常量求值，防止只标 constexpr 却仍依赖运行期调用。
static_assert([] {
    constexpr LinAlg::Vec3 a(1, 2, 3), b(4, 5, 6);
    constexpr auto sum = a + b, difference = a - b, negated = -a, scaled = a * 2;
    constexpr auto crossed = LinAlg::Vec3::cross(a, b);
    constexpr LinAlg::Mat3 m(1, 2, 3, 0, 1, 4, 5, 6, 0);
    constexpr auto product = m * LinAlg::Mat3::Identity(), transpose = m.transpose(), twice = m * 2;
    auto mutableMatrix = LinAlg::Mat3::Zeros();
    mutableMatrix = LinAlg::Mat3{0, 0, 0, 0, 0, 7, 0, 0, 0};
    return LinAlg::Vec3{}.norm2() == 0 && LinAlg::Vec3::Zeros().x() == 0
        && sum.x() == 5 && difference.y() == -3 && negated.z() == -3 && scaled.z() == 6
        && crossed.x() == -3 && LinAlg::Vec3::dot(a, b) == 32 && a.norm2() == 14
        && LinAlg::Mat3{}(0, 0) == 0 && product(1, 2) == 4 && transpose(2, 1) == 4
        && twice(2, 1) == 12 && m.determinant() == 1 && mutableMatrix(1, 2) == 7;
}());
static_assert([] {
    const LinAlg::Vec3 v(1, 2, 3);
    const LinAlg::Mat3 m;
    LinAlg::Mat3 writable;
    return noexcept(LinAlg::Vec3{}) && noexcept(LinAlg::Vec3(1, 2, 3))
        && noexcept(v.x()) && noexcept(v.y()) && noexcept(v.z()) && noexcept(LinAlg::Vec3::Zeros())
        && noexcept(v + v) && noexcept(v - v) && noexcept(-v) && noexcept(v * 2)
        && noexcept(LinAlg::Vec3::dot(v, v)) && noexcept(LinAlg::Vec3::cross(v, v))
        && noexcept(v.norm2()) && noexcept(v.norm()) && noexcept(LinAlg::Mat3{})
        && noexcept(LinAlg::Mat3(1, 2, 3, 4, 5, 6, 7, 8, 9))
        && noexcept(m(0, 0)) && noexcept(writable(0, 0)) && noexcept(m * m) && noexcept(m * 2)
        && noexcept(m.transpose()) && noexcept(m.determinant()) && noexcept(m.inverse())
        && noexcept(LinAlg::Mat3::Identity()) && noexcept(LinAlg::Mat3::Zeros());
}());
using RxTime = std::chrono::system_clock::time_point;
template<class Model>
bool modelStorageTransfer()
{
    struct Probe : Model {
        using Model::Model;
        using GimbalModel::axis;
    };
    Probe source(35.0, 60.0);
    const Joint *storage = &source.axis(0);
    Probe copied(source);
    if (&copied.axis(0) == storage || copied.axis(0).value() != 35.0) return false;
    Probe moved(std::move(source));
    if (&moved.axis(0) != storage || moved.axis(1).value() != 60.0) return false;
    Probe assigned(10.0, 20.0);
    assigned = std::move(moved);
    if (&assigned.axis(0) != storage || assigned.axis(0).value() != 35.0) return false;
    // 移出对象先重新赋值，再读取；不依赖移后容器是否为空。
    source = copied;
    moved = Probe(15.0, -20.0);
    return &source.axis(0) != &copied.axis(0)
        && source.axis(0).value() == 35.0 && source.axis(1).value() == 60.0
        && moved.axis(0).value() == 15.0 && moved.axis(1).value() == -20.0;
}

template<int Gates, int Start = 0, int Step = 15>
struct ProfileSpec {
    static constexpr const char *name = "test";
    static constexpr int rangeGateCount = Gates, frequencyBinCount = 1;
    static constexpr double rangeStartM = Start, rangeStepM = Step, frequencyStartMHz = 0, frequencyStepMHz = 1;
    static constexpr double wavelengthM = 1.55e-6, zeroWindMHz = 80;
};

int main(int argc, char **argv)
{
    QCoreApplication app(argc, argv);
    const auto now = std::chrono::system_clock::now();
    using Frame = VerticalWindProfileUnit<ProfileSpec<1, 100, 25>>;
    auto frameOwner = std::make_shared<Frame>(now, 90.0);
    (*frameOwner)[0] = LinAlg::Vec3{1,2,3};
    auto &frame = *frameOwner;
    if (!WindProfile::hasValidGrid(frame) || frame.heightStartM() != 100.0 || frame.at != now) return 1;
    const WorldModel world(35.0, 60.0);
    const WorldPoseHistory history{{now, world}};
    if (history.front().first != now) return 2;
    WallClockHistory<std::shared_ptr<const Frame>, [](const std::shared_ptr<const Frame> &profile) { return profile->at; }> history2(2);
    auto column = std::shared_ptr<const Frame>(std::move(frameOwner));
    std::weak_ptr<const Frame> old = column;
    history2.append(column);
    if (history2.at(0).get() != column.get()) return 3;
    column.reset();
    history2.append(std::make_shared<const Frame>(
        now + std::chrono::seconds(1), 90.0));
    if (history2.size() != 2 || old.expired()) return 4;
    history2.append(std::make_shared<const Frame>(
        now + std::chrono::seconds(2), 90.0));
    if (history2.size() != 2 || !old.expired() || history2.at(0)->at != now + std::chrono::seconds(1)
        || history2.back()->at != now + std::chrono::seconds(2)) return 5;
    const LinearArray<double> axis(10, 15, {0, 0, 0, 0});
    if (axis.positionAt(3) != 55 || !axis.hasValidAxis() || LinearArray<double>(0, 0).hasValidAxis()
        || !axis.sameAxis(LinearArray<int>(10, 15, {1, 2, 3, 4})) || axis.sameAxis(LinearArray<double>(10, 15, {0}))) return 6;
    std::array<WindProfile::Input, 4> beams;
    for (int i = 0; i < 4; ++i)
        beams[i] = {WorldModel(90.0 * i, 30.0), std::make_shared<const LinearArray<double>>(0.0, 15.0, std::vector<double>{1.0, 2.0, 3.0})};
    // 30° 仰角：高度 = 斜距 / 2；起点 0、门距 15 m。
    const auto column3 = WindProfile::Calc<ProfileSpec<3>>(beams, now);
    if (!column3 || column3->at != now || column3->heightStartM() != 0 || std::abs((column3->heightStartM() + 2 * column3->heightStepM()) - 15) > 1e-9
        || std::abs(column3->values()[2]->z() - 6) > 1e-9) return 7;
    // 各束斜距网格不一致或门距非正：不反演。
    beams[3].ws = std::make_shared<const LinearArray<double>>(0, 30, std::vector<double>{1, 2, 3});
    if (WindProfile::Calc<ProfileSpec<3>>(beams, now)) return 8;
    for (auto &beam : beams) beam.ws = std::make_shared<const LinearArray<double>>(0, 0, std::vector<double>{1, 2, 3});
    if (WindProfile::Calc<ProfileSpec<3>>(beams, now)) return 9;
    // 二维谱 → 径向风：两门、九个频点，列轴 10 MHz 起、步长 2 MHz；峰在第 4 列（18 MHz）。
    std::vector<double> values;
    for (int gate = 0; gate < 2; ++gate)
        for (int bin = 0; bin < 9; ++bin)
            values.push_back(1.0 + 100.0 * std::exp(-(bin - 4.0) * (bin - 4.0) / 2.0));
    const LinearArray2D<double> spectrum(2, 9, 30.0, 15.0, 10.0, 2.0, values);
    if (!spectrum.complete() || spectrum.columnPosition(8) != 26.0 || spectrum.row(1).size() != 9) return 10;
    const auto calm = RadialWindCalculation::Calc(spectrum, 0.775, 18.0);
    if (calm.ws->size() != 2 || calm.ws->start != 30.0 || calm.ws->step != 15.0 || !calm.cnr->sameAxis(*calm.ws)
        || std::abs((*calm.ws)[0]) > 0.01) return 11;
    const auto shifted = RadialWindCalculation::Calc(spectrum, 0.775, 16.0);
    if (std::abs((*shifted.ws)[1] - 2.0 * 0.775) > 0.01) return 12;
    // 参考频率在不在频带内是硬件配置的事，算法照常换算。
    const auto outOfBand = RadialWindCalculation::Calc(spectrum, 0.775, 80.0);
    if (std::abs((*outOfBand.ws)[0] - (18.0 - 80.0) * 0.775) > 0.01 || (*outOfBand.cnr)[0] != (*calm.cnr)[0]) return 13;
    if (!RadialWindCalculation::Calc(LinearArray2D<double>(2, 9, 0, 15, 10, 2, {1, 2}), 0.775, 18).ws->empty()) return 14;
    // 向量只存分量；有效静风与缺测由 optional 区分。
    const auto zero = [](const LinAlg::Vec3 &v) { return v.x() == 0 && v.y() == 0 && v.z() == 0; };
    static_assert(sizeof(LinAlg::Vec3) == sizeof(std::array<double, 3>));
    static_assert(!std::is_constructible_v<bool, LinAlg::Vec3>);
    const LinAlg::Vec3 defaultVector;
    if (!zero(defaultVector) || !zero(LinAlg::Vec3::Zeros())) return 15;
    const LinAlg::Vec3 a(1, 2, 3), b(4, 5, 6);
    const auto sum = a + b, difference = a - b, negated = -a;
    const auto scaled = a * 2.0;
    const auto cross = LinAlg::Vec3::cross(a, b);
    if (sum.x() != 5 || sum.y() != 7 || sum.z() != 9
        || difference.x() != -3 || difference.y() != -3 || difference.z() != -3
        || negated.x() != -1 || negated.y() != -2 || negated.z() != -3
        || scaled.x() != 2 || scaled.y() != 4 || scaled.z() != 6
        || cross.x() != -3 || cross.y() != 6 || cross.z() != -3
        || LinAlg::Vec3::dot(a, b) != 32 || a.norm2() != 14
        || std::abs(a.norm() - std::sqrt(14.0)) > 1e-12) return 16;
    VerticalWindProfileUnit<ProfileSpec<3, 0, 10>> hole(now, 90);
    hole[0] = a; hole[2] = b;
    if (!WindProfile::windAt(hole, 0) || WindProfile::windAt(hole, 5) || WindProfile::windAt(hole, 10) || WindProfile::windAt(hole, 15)
        || !WindProfile::windAt(hole, 20) || WindProfile::windAt(hole, 0)->x() != 1 || WindProfile::windAt(hole, 20)->z() != 6) return 17;
    VerticalWindProfileUnit<ProfileSpec<2, 0, 10>> still(now, 90);
    still.fill(LinAlg::Vec3::Zeros());
    if (!WindProfile::windAt(still, 5) || !zero(*WindProfile::windAt(still, 5))) return 18;
    VerticalWindProfileUnit<ProfileSpec<2, 0, 10>> ramp(now, 90);
    ramp[0] = a; ramp[1] = b;
    if (!WindProfile::windAt(ramp, 5) || WindProfile::windAt(ramp, 5)->x() != 2.5 || WindProfile::windAt(ramp, 5)->z() != 4.5) return 19;
    // 非对称矩阵覆盖行优先索引、乘法、转置和求逆，避免对角矩阵掩盖行列颠倒。
    const LinAlg::Mat3 matrix(1, 2, 3, 0, 1, 4, 5, 6, 0);
    const LinAlg::Mat3 other(2, 0, 1, 1, 3, 0, 0, 2, 4);
    const LinAlg::Mat3 productExpected(4, 12, 13, 1, 11, 16, 16, 18, 5);
    const LinAlg::Mat3 inverseExpected(-24, 18, 5, 20, -15, -4, -5, 4, 1);
    const auto product = matrix * other;
    const auto transposed = matrix.transpose();
    const auto scaledMatrix = matrix * -2.0;
    const auto zeroProduct = matrix * 0.0;
    const auto inverse = matrix.inverse();
    static_assert(std::is_same_v<decltype(matrix.inverse()), std::optional<LinAlg::Mat3>>);
    if (!inverse) return 20;
    const auto identity = matrix * *inverse;
    const LinAlg::Mat3 defaultMatrix;
    const auto zeroMatrix = LinAlg::Mat3::Zeros();
    if (matrix.determinant() != 1) return 20;
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            if (defaultMatrix(row, col) != 0 || zeroMatrix(row, col) != 0
                || scaledMatrix(row, col) != matrix(row, col) * -2.0 || zeroProduct(row, col) != 0
                || product(row, col) != productExpected(row, col)
                || transposed(row, col) != matrix(col, row)
                || (*inverse)(row, col) != inverseExpected(row, col)
                || identity(row, col) != (row == col ? 1.0 : 0.0)
                || LinAlg::Mat3::Identity()(row, col) != identity(row, col)) return 21;
        }
    }
    auto writable = matrix;
    writable = LinAlg::Mat3{1, 2, 3, 0, 1, 9, 5, 6, 0};
    if (writable(1, 2) != 9 || matrix(1, 2) != 4 || writable(2, 1) != 6) return 22;
    // 零矩阵和非零奇异矩阵都是正常矩阵，只是不存在逆。
    const LinAlg::Mat3 singular(1, 2, 3, 2, 4, 6, 0, 0, 0);
    if (zeroMatrix.inverse() || singular.inverse()) return 23;
    const LinAlg::Mat3 nearSingular(1, 0, 0, 0, 1, 0, 0, 0, 1e-16);
    if (nearSingular.inverse()) return 24;
    writable = matrix;
    if (writable(1, 2) != 4) return 25;
    for (int i = 0; i < 4; ++i)
        beams[i] = {WorldModel(90.0 * i, 30.0), std::make_shared<const LinearArray<double>>(0, 15, std::vector<double>{0, 0})};
    beams[0].ws = std::make_shared<const LinearArray<double>>(0, 15, std::vector<double>{0, std::numeric_limits<double>::quiet_NaN()});
    const auto missingLayer = WindProfile::Calc<ProfileSpec<2>>(beams, now);
    if (!missingLayer || !missingLayer->values()[0] || !zero(*missingLayer->values()[0]) || missingLayer->values()[1]) return 26;
    if (!std::isnan(LidarForward::radialWind(hole, WorldModel(0, 90), 10, 10, 0))) return 27;
    // 旋转求逆保留 SO3 类型，通用矩阵求逆仍返回 optional。
    const auto rotation = SO3::exp(LinAlg::Vec3(0.2, -0.3, 0.4));
    static_assert(std::is_same_v<decltype(rotation.inverseRotation()), SO3>);
    static_assert(std::is_same_v<decltype(rotation.inverse()), std::optional<LinAlg::Mat3>>);
    const auto cancelledRotation = rotation * rotation.inverseRotation();
    for (int row = 0; row < 3; ++row)
        for (int col = 0; col < 3; ++col)
            if (std::abs(cancelledRotation(row, col) - (row == col ? 1.0 : 0.0)) > 1e-12) return 28;
    // 与改写前的逐元素迭代比对，包含求逆失败及 32 次迭代仍未收敛的输入。
    const auto previousIteration = [](LinAlg::Mat3 R) {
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
            R = LinAlg::Mat3{nextValues[0], nextValues[1], nextValues[2],
                             nextValues[3], nextValues[4], nextValues[5],
                             nextValues[6], nextValues[7], nextValues[8]};
            if (diff < 1e-12) break;
        }
        return R;
    };
    const std::array inputs{matrix, singular, zeroMatrix, LinAlg::Mat3::Identity(),
        LinAlg::Mat3(1e-14, 0, 0, 0, 1, 0, 0, 0, 1),
        LinAlg::Mat3(-2, 0, 0, 0, 3, 0, 0, 0, 4)};
    for (const auto &input : inputs) {
        const auto actual = SO3::nearestRotation(input), expected = previousIteration(input);
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                if (actual(r, c) != expected(r, c)) return 29;
    }
    const auto recovered = SO3::logRotation(rotation);
    if ((recovered - LinAlg::Vec3(0.2, -0.3, 0.4)).norm() > 1e-12
        || !zero(SO3::logRotation(LinAlg::Mat3::Identity()))
        || SO3::exp(LinAlg::Vec3(0.5e-12, 0, 0))(1, 2) != 0
        || SO3::exp(LinAlg::Vec3(1e-12, 0, 0))(1, 2) != -std::sin(1e-12)) return 30;
    const double below = std::nextafter(1e-12, 0.0);
    if (a / below || a / -below) return 31;
    if (matrix / below || matrix / -below) return 48;
    const double above = std::nextafter(1e-12, 1.0);
    if (!(matrix / above) || !(matrix / -above)) return 49;
    // 多轴样本覆盖标定的外积、补秩及朝向求和；单轴保持原退化行为。
    const auto base = SO3::exp(LinAlg::Vec3(0.1, -0.2, 0.3));
    const auto offset = SO3::exp(LinAlg::Vec3(-0.05, 0.08, 0.02));
    std::array<SiteCalibration::Sample, 8> samples;
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto gimbal = PanTiltModel(static_cast<double>(i) * 40.0, static_cast<double>(i % 2) * 40.0).toOrientation();
        samples[i] = {gimbal, base * gimbal * offset};
    }
    const auto estimate = SiteCalibration::estimateFromSamples(samples);
    if (!estimate || !estimate->offsetResolved || estimate->residualDeg > 1e-5) return 32;
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            if (std::abs(estimate->base(r, c) - base(r, c)) > 1e-9
                || std::abs(estimate->offset(r, c) - offset(r, c)) > 1e-9) return 33;
    std::array<SiteCalibration::Sample, 4> singleAxisSamples;
    for (std::size_t i = 0; i < singleAxisSamples.size(); ++i) {
        const auto gimbal = PanTiltModel(static_cast<double>(i) * 30.0, 0.0).toOrientation();
        singleAxisSamples[i] = {gimbal, base * gimbal};
    }
    const auto singleAxis = SiteCalibration::estimateFromSamples(singleAxisSamples);
    if (!singleAxis || singleAxis->offsetResolved || singleAxis->residualDeg > 1e-5) return 34;
    for (std::size_t count = 0; count < 3; ++count)
        if (SiteCalibration::estimateFromSamples(std::span<const SiteCalibration::Sample>(samples).first(count))) return 35;
    // 动态容器同样可借用；输入不被改写，结果与固定数组一致。
    const std::vector<SiteCalibration::Sample> dynamicSamples(samples.begin(), samples.end());
    const auto dynamicEstimate = SiteCalibration::estimateFromSamples(dynamicSamples);
    if (!dynamicEstimate || dynamicEstimate->offsetResolved != estimate->offsetResolved
        || dynamicEstimate->residualDeg != estimate->residualDeg) return 44;
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) {
            if (dynamicEstimate->base(r, c) != estimate->base(r, c)
                || dynamicEstimate->offset(r, c) != estimate->offset(r, c)
                || singleAxis->offset(r, c) != (r == c ? 1.0 : 0.0)) return 45;
            for (std::size_t i = 0; i < samples.size(); ++i)
                if (samples[i].gimbal(r, c) != dynamicSamples[i].gimbal(r, c)
                    || samples[i].measured(r, c) != dynamicSamples[i].measured(r, c)) return 46;
        }
    // 相邻转动为 120°，地基求和退化；失败只交 nullopt，不暴露部分结果。
    const std::array<SiteCalibration::Sample, 3> contradictory{{
        {SO3::Identity(), SO3::Identity()},
        {SO3::Identity(), SO3::exp({0, 0, 2.0 * std::numbers::pi / 3.0})},
        {SO3::Identity(), SO3::exp({0, 0, 4.0 * std::numbers::pi / 3.0})}}};
    if (SiteCalibration::estimateFromSamples(contradictory)) return 47;
    // 角度回绕归装配模型；保留负角、整圈与带偏置关节窗的行为。
    if (Wrap360(-30.0) != 330.0 || Wrap360(390.0) != 30.0
        || Wrap360(360.0) != 0.0 || Wrap360(-360.0) != 0.0
        || Joint({1, 0, 0}, -180.0, 190.0).value() != -170.0) return 36;
    // 私有容器继承不向 Qt 泄露 vector 比较；位形复制、赋值及跨零距离保持。
    if (!QMetaType::fromType<WorldModel>().isValid()
        || !QMetaType::fromType<PanTiltModel>().isValid()) return 37;
    WorldModel assignedWorld;
    assignedWorld = world;
    PanTiltModel assignedPose;
    assignedPose = PanTiltModel(359.0, -20.0);
    const auto restoredWorld = WorldModel::fromOrientation(assignedWorld.toOrientation());
    const auto restoredPose = PanTiltModel::fromOrientation(assignedPose.toOrientation());
    if (WorldModel::distance(world, assignedWorld) != 0.0
        || WorldModel::distance(world, restoredWorld) > 1e-9
        || PanTiltModel::distance(assignedPose, restoredPose) > 1e-9
        || PanTiltModel::distance(assignedPose, PanTiltModel(1.0, -20.0)) != 2.0) return 38;
    // 三轴反解归 WorldModel；普通姿态、极点及阈值两侧仍保持原代表解。
    for (const double elevation : {-90.0, -89.95, -89.85, 0.0, 89.85, 89.95, 90.0}) {
        const WorldModel input(35.0, elevation, 20.0);
        const SO3 orientation = input.toOrientation();
        const WorldModel restored = WorldModel::fromOrientation(orientation);
        const PanTiltModel projected = PanTiltModel::fromOrientation(orientation);
        if (AngularDistance(restored.elevation(), elevation) > 1e-6
            || projected.pan() != restored.azimuth()
            || projected.tilt() != restored.elevation()) return 39;
        if (std::abs(elevation) >= 89.95) {
            if (restored.roll() != 0.0) return 40;
            if (std::abs(elevation) == 90.0
                && AngularDistance(restored.azimuth(), elevation > 0 ? 55.0 : 15.0) > 1e-9) return 41;
        } else if (WorldModel::distance(input, restored) > 1e-9) return 42;
    }
    if (!modelStorageTransfer<WorldModel>() || !modelStorageTransfer<PanTiltModel>()) return 43;
    return 0;
}
