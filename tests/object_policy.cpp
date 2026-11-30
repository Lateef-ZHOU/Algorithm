#include "ObjectPolicy.h"
#include "WallClockHistory.h"
#include <concepts>

struct Plain { int value{}; };
struct Fixed final {
    explicit Fixed(int v) : value(v) {}
    DISABLE_COPY_MOVE(Fixed)
    int value;
};
struct CopyOnly {
    CopyOnly() = default;
    CopyOnly(const CopyOnly &) = default;
    CopyOnly &operator=(const CopyOnly &) = default;
};
struct CopyForbidden final { CopyForbidden() = default; DISABLE_COPY(CopyForbidden) };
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
    virtual void PreDestruction() noexcept {}
protected:
    virtual ~BorrowedBase() = default;
};
struct OwnedLeaf final : BorrowedBase {
    void PreDestruction() noexcept override {}
};
struct CopyableWithProtectedDestructor {
    CopyableWithProtectedDestructor(const CopyableWithProtectedDestructor &) = default;
    const int value{};
protected:
    ~CopyableWithProtectedDestructor() = default;
};
// 未显式声明析构的中间层会重新获得公开析构。
struct OpenMiddle : BorrowedBase {};
struct ProtectedMiddle : BorrowedBase {
protected:
    ~ProtectedMiddle() override = default;
};
// 保留纯虚预析构，单独验证 final 但仍抽象的类型不能作为末端。
template<class Base>
struct UnfinishedLeaf final : Base {
    void PreDestruction() noexcept override = 0;
};
using AbstractLeaf = UnfinishedLeaf<BorrowedBase>;
static_assert(StationaryObject<AbstractLeaf> && std::is_abstract_v<AbstractLeaf>);

using RootHook = decltype(&BorrowedBase::PreDestruction);
using LeafHook = decltype(&OwnedLeaf::PreDestruction);
static_assert(LifecycleLayer<BorrowedBase, BorrowedBase, RootHook>);
static_assert(!FinalLifecycleLayer<BorrowedBase, BorrowedBase, RootHook>);
static_assert(FinalLifecycleLayer<OwnedLeaf, BorrowedBase, LeafHook>);
static_assert(!FinalLifecycleLayer<OwnedLeaf, Plain, LeafHook>);
static_assert(!LifecycleLayer<OpenMiddle, BorrowedBase, decltype(&OpenMiddle::PreDestruction)>);
static_assert(!LifecycleLayer<OwnedLeaf, BorrowedBase, void (OwnedLeaf::*)(int) noexcept>);
static_assert(!LifecycleLayer<OwnedLeaf, BorrowedBase, void (OwnedLeaf::*)()>);
static_assert(LifecycleLayer<AbstractLeaf, BorrowedBase, decltype(&AbstractLeaf::PreDestruction)>);
static_assert(!FinalLifecycleLayer<AbstractLeaf, BorrowedBase, decltype(&AbstractLeaf::PreDestruction)>);

struct PrivateBase {
    DISABLE_COPY_MOVE(PrivateBase)
private:
    virtual ~PrivateBase() = default;
};
struct FinalResource final {
    DISABLE_COPY_MOVE(FinalResource)
private:
    ~FinalResource() = default;
};
static_assert(StationaryObject<BorrowedBase> && StationaryObject<ProtectedMiddle>);
static_assert(!StationaryObject<OpenMiddle> && std::is_destructible_v<OpenMiddle>);
static_assert(!StationaryObject<PrivateBase>);
static_assert(RestrictedStationaryObject<FinalResource>);
static_assert(StationaryObject<OwnedLeaf> && !RestrictedStationaryObject<OwnedLeaf>);
static_assert(!RestrictedStationaryObject<CopyableWithProtectedDestructor>);
static_assert(!RestrictedStationaryObject<int> && !RestrictedStationaryObject<const BorrowedBase>);

template<class T>
concept CanStamp = requires { typename WallClockElement<T>; };
struct FinalValue final {};
struct FixedSample final : WallClockElement<Plain> {
    using WallClockElement<Plain>::WallClockElement;
    DISABLE_COPY_MOVE(FixedSample)
};
static_assert(CanStamp<CopyOnly> && ValueObject<WallClockElement<CopyOnly>>);
static_assert(ValueObject<FinalValue> && !CanStamp<FinalValue>);
static_assert(!CanStamp<OpenMiddle> && !CanStamp<MoveForbidden>);
static_assert(StationaryObject<FixedSample> && !WallClockElementLike<FixedSample>);
static_assert(StationaryObject<WallClockHistory<WallClockElement<Plain>>>);
int main()
{
    return 0;
}
