#include "WallClockHistory.h"
#include <array>
#include <concepts>
#include <iostream>
#include <memory>
#include <vector>

using Clock = std::chrono::system_clock;
struct Reading { int value; };
using Sample = WallClockElement<Reading>;
struct Derived : Sample { using Sample::Sample; };
struct PrivateSample : private Sample {};
struct WithTime { Clock::time_point at; };
struct AmbiguousSample : Sample, WallClockElement<WithTime> { using DataType = Reading; };
struct ExplicitReading {
    int value;
    explicit constexpr ExplicitReading(int v) : value(v) {}
};
struct TimeOnly : Clock::time_point { using DataType = Reading; };
template<class T>
concept CanStoreHistory = requires { typename WallClockHistory<T>; };

using TimedPair = WallClockElement<std::array<int, 2>>;
static_assert(std::derived_from<TimedPair, Clock::time_point>);
static_assert(std::derived_from<TimedPair, std::array<int, 2>>);
static_assert(ValueObject<TimedPair>);
static_assert(TimedPair{Clock::time_point{}}.at(0) == 0);
using ExplicitSample = WallClockElement<ExplicitReading>;
static_assert(!std::constructible_from<ExplicitSample, Clock::time_point>);
static_assert(ExplicitSample{Clock::time_point{}, ExplicitReading{42}}.value == 42);
static_assert(CanStoreHistory<ExplicitSample>);
static_assert(CanStoreHistory<Sample> && CanStoreHistory<Derived>);
static_assert(ValueObject<AmbiguousSample> && std::derived_from<AmbiguousSample, Sample>);
static_assert(!CanStoreHistory<AmbiguousSample>);
static_assert(!CanStoreHistory<PrivateSample> && !CanStoreHistory<WithTime>);
static_assert(!CanStoreHistory<Clock::time_point> && !CanStoreHistory<TimeOnly>);
static_assert(!CanStoreHistory<std::shared_ptr<const Sample>>);

template<class H, bool allowed>
constexpr bool checkBorrowing()
{
    static_assert(requires(H &&h) { std::forward<H>(h).at(0); } == allowed);
    static_assert(requires(H &&h) { std::forward<H>(h).back(); } == allowed);
    static_assert(requires(H &&h) { std::forward<H>(h).begin(); } == allowed);
    static_assert(requires(H &&h) { std::forward<H>(h).end(); } == allowed);
    static_assert(requires(H &&h) { std::forward<H>(h).extract(Clock::time_point{}, Clock::time_point{}); } == allowed);
    return true;
}

template<class H>
concept HasCapacity = requires(const H &h) { h.capacity(); };

int main()
{
    int failures = 0;
    const auto check = [&](bool ok, const char *what) {
        if (!ok) { std::cerr << what << '\n'; ++failures; }
    };
    const auto time = [](int seconds) { return Clock::time_point{} + std::chrono::seconds(seconds); };
    using History = WallClockHistory<Sample>;
    static_assert(checkBorrowing<History &, true>());
    static_assert(checkBorrowing<const History &, true>());
    static_assert(checkBorrowing<History, false>());
    static_assert(checkBorrowing<const History, false>());
    static_assert(!HasCapacity<History>);
    static_assert(!std::is_copy_constructible_v<History> && !std::is_copy_assignable_v<History>);
    static_assert(std::same_as<decltype(std::declval<History &>().at(0)), const Sample &>);
    static_assert(std::same_as<decltype(*std::declval<History &>().begin()), const Sample &>);
    History minimum(0);
    check(minimum.empty(), "zero capacity starts empty");
    check(minimum.append({time(1), {10}}) && minimum.size() == 1 && minimum.back().value == 10,
          "zero capacity retains the first sample");
    check(minimum.append({time(2), {20}}) && minimum.size() == 1 && minimum.back().value == 20,
          "zero capacity replaces the single retained sample");
    History history(4);
    check(history.extract(time(0), time(5)).empty(), "empty history");
    const auto values = [&](int from, int to) {
        std::vector<int> result;
        for (const auto &sample : history.extract(time(from), time(to))) result.push_back(sample.value);
        return result;
    };
    check(history.append({time(1), {10}}), "first sample accepted");
    check(values(0, 0).empty() && values(2, 3).empty(), "single sample rejects disjoint windows");
    check(values(0, 1) == std::vector<int>{10} && values(1, 2) == std::vector<int>{10},
          "single sample includes touching boundaries");
    history.append({time(3), {30}});
    check(history.size() == 2 && history.at(0).value == 10, "fill before overwrite");
    check(!history.append({time(3), {31}}), "duplicate timestamp rejected before full");
    check(history.size() == 2 && history.back().value == 30, "rejection preserves size and latest value");
    history.append({time(5), {50}});
    check(values(0, 4) == std::vector<int>({10, 30}), "partial overlap starts at first sample");
    check(values(0, 6) == std::vector<int>({10, 30, 50}), "window containing history returns all samples");
    check(values(-2, 0).empty(), "window before history");
    check(values(6, 20).empty(), "window after history does not extrapolate");
    check(values(0, 1) == std::vector<int>{10}, "end touching first timestamp");
    check(values(5, 20) == std::vector<int>{50}, "start touching last timestamp");
    check(values(2, 2) == std::vector<int>{10}, "window in sample gap keeps preceding value");
    check(values(5, 4).empty(), "reversed window");
    check(values(3, 3) == std::vector<int>{30}, "accepted sample anchors a zero-length window");
    check(values(2, 3) == std::vector<int>({10, 30}), "anchor plus inclusive end");
    check(values(4, 20) == std::vector<int>({30, 50}), "end beyond newest keeps latest");
    history.append({time(7), {70}});
    history.append({time(8), {80}});
    check(history.size() == 4 && history.at(0).value == 30 && history.back().value == 80,
          "bounded wrap preserves chronological logical indexing");
    check(values(4, 7) == std::vector<int>({30, 50, 70}), "extract across physical wrap");
    check(values(0, 7) == std::vector<int>({30, 50, 70}), "partial overlap after physical wrap");
    check(!history.append({time(6), {60}}), "clock rollback rejected on append");
    check(!history.append({time(7), {71}}), "still older than last accepted time");
    check(!history.append({time(8), {81}}), "duplicate timestamp rejected when full");
    check(values(3, 9) == std::vector<int>({30, 50, 70, 80}), "rejections do not evict or invalidate existing history");
    check(history.append({time(9), {90}}), "resume above last accepted timestamp");
    check(values(6, 9) == std::vector<int>({50, 70, 80, 90}), "next accepted sample evicts only oldest");

    static_assert(StationaryObject<History>);
    auto owner = std::make_unique<History>(2);
    owner->append({time(10), {100}});
    const auto *address = &owner->at(0);
    const auto borrowed = owner->extract(time(10), time(10));
    auto nextOwner = std::move(owner);
    check(!owner && &nextOwner->at(0) == address && &*borrowed.begin() == address,
          "pointer transfer preserves history object and borrowed range");

    using Frame = std::shared_ptr<const Reading>;
    WallClockHistory<WallClockElement<Frame>> frames(1);
    frames.append({time(1), std::make_shared<const Reading>(42)});
    std::weak_ptr<const Reading> weak = frames.back();
    std::vector<Frame> snapshot;
    for (const auto &frame : frames.extract(time(1), time(2))) snapshot.push_back(frame);
    frames.append({time(2), std::make_shared<const Reading>(43)});
    check(!weak.expired() && snapshot.front()->value == 42, "owned snapshot survives ring overwrite");
    snapshot.clear();
    check(weak.expired(), "overwritten frame released after last snapshot owner");
    {
        decltype(frames) local(1);
        local.append({time(3), std::make_shared<const Reading>(44)});
        weak = local.back();
        for (const auto &frame : local.extract(time(3), time(4))) snapshot.push_back(frame);
    }
    check(!weak.expired() && snapshot.front()->value == 44, "owned elements survive history destruction");
    snapshot.clear();
    check(weak.expired(), "destroyed history frame released after snapshot");
    return failures == 0 ? 0 : 1;
}
