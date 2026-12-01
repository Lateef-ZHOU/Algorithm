#include "GridSmoothing.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <limits>
#include <memory>

using LinAlg::Vec3;

namespace
{
struct EmptyAxis : Mapping<EmptyAxis>
{
    static constexpr bool uniform = true;
    static constexpr int count = 0;
    static constexpr double stop = 0.0;
    static constexpr double at(std::size_t) noexcept { return 0.0; }
};

template<MappingLike RowAxis, MappingLike ColumnAxis>
class TestGrid final : public Grid2D<RowAxis, ColumnAxis>
{
public:
    constexpr TestGrid() noexcept = default;
};
}

int main()
{
    constexpr int count = 256;
    using Range = LinearMapping<0.0, 15.0, count>;
    using Frequency = LinearMapping<80.0, 1.0, count>;
    using Grid = TestGrid<Range, Frequency>;
    using GridPtr = std::shared_ptr<const Grid>;
    using Pass = GridPtr (*)(const GridPtr &, const Vec3 &);
    static_assert(std::same_as<decltype(&GridSmoothingDetail::smoothAlongRows<Grid>), Pass>);
    static_assert(std::same_as<decltype(&GridSmoothingDetail::smoothAlongColumns<Grid>), Pass>);

    auto values = std::make_shared<Grid>();
    for (std::size_t i = 0; i < values->size(); ++i)
        (*values)[i] = static_cast<double>((i * 17 + i / count * 13) % 97);
    const GridPtr source = values;

    const auto smoothed = smoothGrid(source, Vec3{1, 2, 4}, Vec3{3, 1, 2});
    static_assert(std::same_as<decltype(smoothed), const GridPtr>);
    if (!smoothed || smoothed == source)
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
    const Vec3 identity{0, 1, 0};
    for (const double magnitude : {std::numeric_limits<double>::max(), std::numeric_limits<double>::denorm_min()}) {
        const auto identityResult = smoothGrid(line, Vec3{magnitude, magnitude, magnitude}, Vec3{0, magnitude, 0});
        if (!(identityResult && std::abs((*identityResult)[0] - 7.0) <= 1e-12
              && std::abs((*identityResult)[1] + 3.0) <= 1e-12))
            return 3;
    }
    const std::shared_ptr<const Line> noInput;
    if (GridSmoothingDetail::smoothAlongRows(noInput, identity)
        || GridSmoothingDetail::smoothAlongColumns(noInput, identity)
        || smoothGrid(noInput, identity, identity)
        || smoothGrid(line, Vec3{}, identity)
        || smoothGrid(line, identity, Vec3{1, -1, 1})
        || smoothGrid(line, identity, Vec3{1, 1, std::numeric_limits<double>::infinity()}))
        return 4;

    const auto emptyRows = std::make_shared<const TestGrid<EmptyAxis, Frequency>>();
    const auto emptyColumns = std::make_shared<const TestGrid<Range, EmptyAxis>>();
    const auto rowResult = smoothGrid(emptyRows, identity, identity);
    const auto columnResult = smoothGrid(emptyColumns, identity, identity);
    if (!rowResult || rowResult == emptyRows || rowResult->size() != 0
        || !columnResult || columnResult == emptyColumns || columnResult->size() != 0)
        return 5;
}

static_assert(ValueObject<EmptyAxis>);
static_assert(StationaryObject<TestGrid<LinearMapping<0.0, 1.0, 1>, LinearMapping<0.0, 1.0, 2>>>);
