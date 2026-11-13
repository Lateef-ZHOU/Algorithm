#include "WallClockHistory.h"
#include <iostream>
#include <memory>
#include <vector>

using Clock = std::chrono::system_clock;
struct Sample { Clock::time_point at; int value; };
struct WrongClock { std::chrono::steady_clock::time_point at; };
static_assert(WallClockElement<Sample, &Sample::at>);
static_assert(WallClockElement<Clock::time_point, std::identity{}>);
static_assert(!WallClockElement<WrongClock, &WrongClock::at>);
static_assert(!WallClockElement<Sample, &Sample::value>);
static_assert(!WallClockElement<int, std::identity{}>);

int main()
{
    int failures = 0;
    const auto check = [&](bool ok, const char *what) {
        if (!ok) { std::cerr << what << '\n'; ++failures; }
    };
    const auto time = [](int seconds) { return Clock::time_point{} + std::chrono::seconds(seconds); };
    using History = WallClockHistory<Sample, &Sample::at>;
    static_assert(std::same_as<decltype(std::declval<History &>().at(0)), const Sample &>);
    static_assert(std::same_as<decltype(*std::declval<History &>().begin()), const Sample &>);
    bool rejected = false;
    try { History invalid(0); } catch (const std::invalid_argument &) { rejected = true; }
    check(rejected, "zero capacity must be rejected");
    History history(4);
    check(history.extract(time(0), time(5)).empty(), "empty history");
    const auto values = [&](int from, int to) {
        std::vector<int> result;
        for (const auto &sample : history.extract(time(from), time(to))) result.push_back(sample.value);
        return result;
    };
    history.append({time(1), 10});
    history.append({time(3), 30});
    check(history.size() == 2 && history.at(0).value == 10, "fill before overwrite");
    history.append({time(3), 31});
    history.append({time(5), 50});
    check(values(0, 5).empty(), "missing begin anchor");
    check(values(5, 4).empty(), "reversed window");
    check(values(3, 3) == std::vector<int>{31}, "last duplicate anchors a zero-length window");
    check(values(2, 3) == std::vector<int>({10, 30, 31}), "anchor plus inclusive end duplicates");
    check(values(4, 20) == std::vector<int>({31, 50}), "end beyond newest keeps latest");
    history.append({time(7), 70});
    history.append({time(8), 80});
    check(history.size() == 4 && history.at(0).value == 31 && history.back().value == 80,
          "bounded wrap preserves chronological logical indexing");
    check(values(4, 7) == std::vector<int>({31, 50, 70}), "extract across physical wrap");
    history.append({time(6), 60});
    check(values(5, 9).empty(), "clock rollback rejects unordered history");
    history.append({time(7), 71});
    history.append({time(8), 81});
    history.append({time(9), 90});
    check(values(6, 9) == std::vector<int>({60, 71, 81, 90}), "recovery after unordered prefix overwritten");

    using Frame = std::shared_ptr<const Sample>;
    WallClockHistory<Frame, [](const Frame &frame) { return frame->at; }> frames(1);
    frames.append(std::make_shared<const Sample>(Sample{time(1), 42}));
    std::weak_ptr<const Sample> weak = frames.back();
    std::vector<Frame> snapshot;
    for (const auto &frame : frames.extract(time(1), time(2))) snapshot.push_back(frame);
    frames.append(std::make_shared<const Sample>(Sample{time(2), 43}));
    check(!weak.expired() && snapshot.front()->value == 42, "owned snapshot survives ring overwrite");
    snapshot.clear();
    check(weak.expired(), "overwritten frame released after last snapshot owner");
    return failures == 0 ? 0 : 1;
}
