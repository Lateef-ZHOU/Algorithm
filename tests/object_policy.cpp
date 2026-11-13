#include "ObjectPolicy.h"
#include "WallClockHistory.h"
#include "LinearArray.h"
#include <concepts>
#include <memory>
#include <span>
#include <type_traits>
#include <utility>

struct Plain { int value{}; };
struct Fixed {
    explicit Fixed(int v) : value(v) {}
    DISABLE_COPY_MOVE(Fixed)
    int value;
};
struct CopyOnly {
    CopyOnly() = default;
    CopyOnly(const CopyOnly &) = default;
    CopyOnly &operator=(const CopyOnly &) = default;
};
struct CopyForbidden { CopyForbidden() = default; DISABLE_COPY(CopyForbidden) };
struct MoveForbidden {
    MoveForbidden() = default;
    MoveForbidden(const MoveForbidden &) = default;
    MoveForbidden &operator=(const MoveForbidden &) = default;
    DISABLE_MOVE(MoveForbidden)
};
static_assert(ValueObject<Plain> && ValueObject<CopyOnly>);
static_assert(StationaryObject<Fixed> && StationaryObject<CopyForbidden>);
static_assert(!ValueObject<MoveForbidden> && !StationaryObject<MoveForbidden>);
static_assert(!ValueObject<int> && !ValueObject<Plain&> && !ValueObject<const Plain>);
static_assert(!StationaryObject<int> && !StationaryObject<Fixed&> && !StationaryObject<const Fixed>);
static_assert(StationaryObject<LinearArray<float>> && StationaryObject<LinearArray2D<float>>);
template<class T>
concept CanBorrowRow = requires(T &&spectrum) {
    { std::forward<T>(spectrum).row(0) } -> std::same_as<std::span<const double>>;
};
static_assert(CanBorrowRow<LinearArray2D<double>&>);
static_assert(CanBorrowRow<const LinearArray2D<double>&>);
static_assert(!CanBorrowRow<LinearArray2D<double>>);
static_assert(!CanBorrowRow<const LinearArray2D<double>>);
static_assert(StationaryObject<WallClockHistory<std::chrono::system_clock::time_point, std::identity{}>>);
int main()
{
    auto building = std::make_shared<LinearArray2D<double>>(3, 4, 0, 6, 0, 1, std::vector<double>(12));
    (*building)[7] = 42;
    const auto *address = building->data();
    std::weak_ptr<const LinearArray2D<double>> weak = building;
    LinearSpectrumPtr published = std::move(building);
    auto receiver = published;
    published.reset();
    if (building || weak.expired() || receiver->data() != address || (*receiver)[7] != 42) return 1;
    receiver.reset();
    return weak.expired() ? 0 : 2;
}
