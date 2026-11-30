#include "ObjectPolicy.h"
#include "WallClockHistory.h"
#include <concepts>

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
struct BorrowedBase {
    BorrowedBase() = default;
    DISABLE_COPY_MOVE(BorrowedBase)
protected:
    virtual ~BorrowedBase() = default;
};
struct OwnedLeaf final : BorrowedBase {};
struct CopyableWithProtectedDestructor {
    CopyableWithProtectedDestructor(const CopyableWithProtectedDestructor &) = default;
    const int value{};
protected:
    ~CopyableWithProtectedDestructor() = default;
};
static_assert(RestrictedStationaryObject<BorrowedBase> && !StationaryObject<BorrowedBase>);
static_assert(StationaryObject<OwnedLeaf> && !RestrictedStationaryObject<OwnedLeaf>);
static_assert(!RestrictedStationaryObject<CopyableWithProtectedDestructor>);
static_assert(!RestrictedStationaryObject<int> && !RestrictedStationaryObject<const BorrowedBase>);

template<class T>
concept CanStamp = requires { typename WallClockElement<T>; };
struct FinalValue final {};
struct FixedSample : WallClockElement<Plain> {
    using WallClockElement<Plain>::WallClockElement;
    DISABLE_COPY_MOVE(FixedSample)
};
static_assert(CanStamp<CopyOnly> && ValueObject<WallClockElement<CopyOnly>>);
static_assert(ValueObject<FinalValue> && !CanStamp<FinalValue>);
static_assert(!CanStamp<Fixed> && !CanStamp<MoveForbidden>);
static_assert(StationaryObject<FixedSample> && !WallClockElementLike<FixedSample>);
static_assert(StationaryObject<WallClockHistory<WallClockElement<Plain>>>);
int main()
{
    return 0;
}
