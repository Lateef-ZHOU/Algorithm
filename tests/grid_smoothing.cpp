#include "GridSmoothing.h"
#include "ObjectPolicy.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <memory>
#include <span>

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
}

int main()
{
    constexpr int count = 256;
    using Range = LinearMapping<0.0, 15.0, count>;
    using Frequency = LinearMapping<80.0, 1.0, count>;
    using Grid = TestGrid<Range, Frequency>;
    using GridPtr = std::shared_ptr<const Grid>;
    using RowPass = void (*)(const Grid &, std::span<double, Range::count * Frequency::count>, const RowVector<3> &);
    using ColumnPass = GridPtr (*)(std::span<const double>, const RowVector<3> &);
    static_assert(std::same_as<decltype(&GridSmoothingDetail::smoothAlongRows<Grid>), RowPass>);
    static_assert(std::same_as<decltype(&GridSmoothingDetail::smoothAlongColumns<Grid>), ColumnPass>);

    auto values = std::make_shared<Grid>();
    for (std::size_t i = 0; i < values->size(); ++i)
        (*values)[i] = static_cast<double>((i * 17 + i / count * 13) % 97);
    const GridPtr source = values;

    const auto constructionsBeforeSmoothing = Grid::constructions;
    const auto smoothed = smoothGrid(source, RowVector<3>{1, 2, 4}, RowVector<3>{3, 1, 2});
    static_assert(std::same_as<decltype(smoothed), const GridPtr>);
    if (!smoothed || smoothed == source || Grid::constructions != constructionsBeforeSmoothing + 1)
        return 1;

    constexpr std::array rowWeights{1, 2, 4};
    constexpr std::array columnWeights{3, 1, 2};
    for (int row = 0; row < count; ++row)
        for (int col = 0; col < count; ++col) {
            double expected = 0;
            for (int dr = 0; dr < 3; ++dr)
                for (int dc = 0; dc < 3; ++dc) {
                    const auto inputRow = static_cast<std::size_t>(std::clamp(row + dr - 1, 0, count - 1));
                    const auto inputCol = static_cast<std::size_t>(std::clamp(col + dc - 1, 0, count - 1));
                    expected += source->row(inputRow)[inputCol] * rowWeights[dr] * columnWeights[dc];
                }
            if (std::abs(smoothed->row(row)[col] - expected / 42.0) > 1e-12)
                return 2;
        }

    using Line = TestGrid<LinearMapping<0.0, 1.0, 1>, LinearMapping<0.0, 1.0, 2>>;
    auto lineValues = std::make_shared<Line>();
    (*lineValues)[0] = 7;
    (*lineValues)[1] = -3;
    const std::shared_ptr<const Line> line = lineValues;
    const RowVector<3> identity{0, 1, 0};
    const auto identityResult = smoothGrid(line, RowVector<3>{2, 2, 2}, RowVector<3>{0, 4, 0});
    if (!(identityResult && std::abs((*identityResult)[0] - 7.0) <= 1e-12
          && std::abs((*identityResult)[1] + 3.0) <= 1e-12))
        return 3;
    const std::shared_ptr<const Line> noInput;
    const std::span<const double> shortInput(line->begin(), 1);
    if (GridSmoothingDetail::smoothAlongColumns<Line>({}, identity)
        || GridSmoothingDetail::smoothAlongColumns<Line>(shortInput, identity)
        || smoothGrid(noInput, identity, identity)
        || smoothGrid(line, RowVector<3>{}, identity)
        || !smoothGrid(line, identity, RowVector<3>{1, -1, 1})
        || !smoothGrid(line, identity, RowVector<3>{1, 1, std::numeric_limits<double>::infinity()}))
        return 4;
}

static_assert(StationaryObject<TestGrid<LinearMapping<0.0, 1.0, 1>, LinearMapping<0.0, 1.0, 2>>>);
