#include "GridSmoothing.h"
#include "ObjectPolicy.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <memory>

using LinAlg::RowVector;

namespace
{
template<class RowAxis, class ColumnAxis>
concept HasGrid = requires { typename Grid2D<RowAxis, ColumnAxis>; };

using SinglePointAxis = LinearMapping<0.0, 1.0, 1>;

struct ZeroColumnAxis final : public SinglePointAxis
{
    static constexpr std::size_t count = 0;
};
static_assert(ValueObject<ZeroColumnAxis>);
static_assert(!HasGrid<SinglePointAxis, ZeroColumnAxis>);

using OverflowRows = LinearMapping<0.0, 1.0, std::numeric_limits<std::size_t>::max() / 2 + 1>;
using TwoColumns = LinearMapping<0.0, 1.0, 2>;
static_assert(!HasGrid<OverflowRows, TwoColumns>);

using NonzeroWrapRows = LinearMapping<0.0, 1.0, std::numeric_limits<std::size_t>::max() / 2 + 2>;
static_assert(!HasGrid<NonzeroWrapRows, TwoColumns>);

template<MappingLike RowAxis, MappingLike ColumnAxis>
class TestGrid final : public Grid2D<RowAxis, ColumnAxis>
{
public:
    inline static std::size_t constructions = 0;
    TestGrid() noexcept { ++constructions; }
};

bool closeTo(double actual, double expected)
{
    return std::abs(actual - expected) <= 1e-12;
}
}

int main()
{
    constexpr std::size_t rows = 256;
    constexpr std::size_t columns = 193;
    using Range = LinearMapping<0.0, 15.0, rows>;
    using Frequency = LinearMapping<80.0, 1.0, columns>;
    using Grid = TestGrid<Range, Frequency>;
    using GridPtr = std::shared_ptr<const Grid>;

    auto values = std::make_shared<Grid>();
    for (std::size_t i = 0; i < values->size(); ++i)
        (*values)[i] = static_cast<double>((i * 17 + i / columns * 13) % 97);
    const GridPtr source = values;

    const auto constructionsBeforeSmoothing = Grid::constructions;
    const auto rowSmoothed = smoothAlong<GridAxis::Row>(source, RowVector<3>{1, 2, 4});
    static_assert(std::same_as<decltype(rowSmoothed), const GridPtr>);
    if (!rowSmoothed || rowSmoothed == source || Grid::constructions != constructionsBeforeSmoothing + 1)
        return 1;
    const auto columnSmoothed = smoothAlong<GridAxis::Column>(source, RowVector<3>{3, 1, 2});
    static_assert(std::same_as<decltype(columnSmoothed), const GridPtr>);
    if (!columnSmoothed || columnSmoothed == source || Grid::constructions != constructionsBeforeSmoothing + 2)
        return 1;

    for (std::size_t row = 0; row < rows; ++row) {
        const auto beforeRow = row == 0 ? 0 : row - 1;
        const auto afterRow = std::min(row + 1, rows - 1);
        for (std::size_t col = 0; col < columns; ++col) {
            const auto beforeColumn = col == 0 ? 0 : col - 1;
            const auto afterColumn = std::min(col + 1, columns - 1);
            const double expectedRow = (source->row(beforeRow)[col] + 2.0 * source->row(row)[col]
                + 4.0 * source->row(afterRow)[col]) / 7.0;
            const double expectedColumn = (3.0 * source->row(row)[beforeColumn] + source->row(row)[col]
                + 2.0 * source->row(row)[afterColumn]) / 6.0;
            if (!closeTo(rowSmoothed->row(row)[col], expectedRow)
                || !closeTo(columnSmoothed->row(row)[col], expectedColumn))
                return 2;
        }
    }

    using Line = TestGrid<LinearMapping<0.0, 1.0, 1>, LinearMapping<0.0, 1.0, 2>>;
    auto lineValues = std::make_shared<Line>();
    (*lineValues)[0] = 7;
    (*lineValues)[1] = -3;
    const std::shared_ptr<const Line> line = lineValues;
    const RowVector<3> identity{0, 1, 0};
    const auto rowAverage = smoothAverage<GridAxis::Row>(line);
    const auto columnAverage = smoothAverage<GridAxis::Column>(line);
    const auto columnIdentity = smoothAlong<GridAxis::Column>(line, RowVector<3>{0, 4, 0});
    const auto evenWindow = smoothAverage<GridAxis::Column, 2>(line);
    static_assert(std::same_as<decltype(rowAverage), const std::shared_ptr<const Line>>);
    if (!rowAverage || !closeTo((*rowAverage)[0], 7.0) || !closeTo((*rowAverage)[1], -3.0)
        || !columnAverage || !closeTo((*columnAverage)[0], 11.0 / 3.0) || !closeTo((*columnAverage)[1], 1.0 / 3.0)
        || !columnIdentity || (*columnIdentity)[0] != 7.0 || (*columnIdentity)[1] != -3.0
        || !evenWindow || (*evenWindow)[0] != 7.0 || (*evenWindow)[1] != 2.0)
        return 3;
    const std::shared_ptr<const Line> noInput;
    if (smoothAlong<GridAxis::Row>(noInput, identity)
        || smoothAverage<GridAxis::Row>(noInput)
        || smoothHann<GridAxis::Column>(noInput)
        || smoothGaussian<GridAxis::Row>(noInput)
        || smoothAlong<GridAxis::Row>(line, RowVector<3>{})
        || !smoothAlong<GridAxis::Column>(line, RowVector<3>{1, -1, 1})
        || !smoothAlong<GridAxis::Column>(line, RowVector<3>{1, 1, std::numeric_limits<double>::infinity()}))
        return 4;

    using Cell = TestGrid<SinglePointAxis, SinglePointAxis>;
    auto cellValues = std::make_shared<Cell>();
    (*cellValues)[0] = 7.0;
    const std::shared_ptr<const Cell> cell = cellValues;
    const auto hannCell = smoothHann<GridAxis::Row>(cell);
    const auto gaussianCell = smoothGaussian<GridAxis::Column>(cell);
    const auto unitHann = smoothHann<GridAxis::Column, 1>(line);
    if (!hannCell || !closeTo((*hannCell)[0], 7.0)
        || !gaussianCell || !closeTo((*gaussianCell)[0], 7.0)
        || !unitHann || (*unitHann)[0] != 7.0 || (*unitHann)[1] != -3.0)
        return 5;

    using KernelAxis = LinearMapping<0.0, 1.0, 7>;
    using KernelGrid = TestGrid<KernelAxis, KernelAxis>;
    using KernelPtr = std::shared_ptr<const KernelGrid>;
    constexpr std::size_t center = 3;
    auto impulseValues = std::make_shared<KernelGrid>();
    (*impulseValues)[center * KernelAxis::count + center] = 1.0;
    const KernelPtr impulse = impulseValues;
    const auto hannRows = smoothHann<GridAxis::Row>(impulse);
    const auto hannColumns = smoothHann<GridAxis::Column>(impulse);
    const auto gaussianRows = smoothGaussian<GridAxis::Row>(impulse);
    const auto gaussianColumns = smoothGaussian<GridAxis::Column>(impulse);
    static_assert(std::same_as<decltype(hannRows), const KernelPtr>);
    static_assert(std::same_as<decltype(gaussianColumns), const KernelPtr>);
    if (!hannRows || !hannColumns || !gaussianRows || !gaussianColumns)
        return 6;

    constexpr std::array hannExpected{0.0, 1.0 / 12.0, 0.25, 1.0 / 3.0, 0.25, 1.0 / 12.0, 0.0};
    const double gaussianSide = std::exp(-0.5 / (0.6 * 0.6));
    const double gaussianSum = 1.0 + 2.0 * gaussianSide;
    const std::array gaussianExpected{0.0, 0.0, gaussianSide / gaussianSum, 1.0 / gaussianSum,
                                      gaussianSide / gaussianSum, 0.0, 0.0};
    for (std::size_t row = 0; row < KernelAxis::count; ++row)
        for (std::size_t col = 0; col < KernelAxis::count; ++col) {
            if (!closeTo(hannRows->row(row)[col], col == center ? hannExpected[row] : 0.0)
                || !closeTo(hannColumns->row(row)[col], row == center ? hannExpected[col] : 0.0)
                || !closeTo(gaussianRows->row(row)[col], col == center ? gaussianExpected[row] : 0.0)
                || !closeTo(gaussianColumns->row(row)[col], row == center ? gaussianExpected[col] : 0.0))
                return 7;
        }
}

static_assert(StationaryObject<TestGrid<LinearMapping<0.0, 1.0, 1>, LinearMapping<0.0, 1.0, 2>>>);
