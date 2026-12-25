#pragma once

#include <atomic>
#include <limits>

namespace mosflm::util {

/// Ordered cancellation for a parallel frame loop whose consumer aborts the
/// run on the first bad frame.
///
/// A worker that throws calls ``record_failure``; every other worker tests
/// ``cancelled`` before starting a frame. Only frames ABOVE the earliest
/// failure are skipped -- frames below it still run, so a consumer walking
/// the results in frame order reaches the real failure first and reports its
/// own message, unchanged by the cancellation.
///
/// Without this, a frame that throws at the start of a chunk leaves the rest
/// of the chunk to integrate in full before the serial consumer reports it.
/// With ``POSTREFINE`` off the chunk is the whole scan, so a failure on frame
/// 5 of 2400 costs a complete sweep before the error surfaces.
class FailureGate {
public:
    /// True when ``frame`` lies after a frame that has already failed.
    [[nodiscard]] bool cancelled(int frame) const noexcept {
        return frame > fail_at_.load(std::memory_order_relaxed);
    }

    /// Note that ``frame`` threw. Keeps the LOWEST frame seen: a failure
    /// discovered later in wall-clock time, but earlier in the sweep, must
    /// narrow the gate rather than widen it.
    void record_failure(int frame) noexcept {
        int cur = fail_at_.load(std::memory_order_relaxed);
        while (frame < cur &&
               !fail_at_.compare_exchange_weak(
                   cur, frame, std::memory_order_relaxed
               )) {
        }
    }

    /// Earliest failed frame, or ``no_failure()`` when none has failed.
    [[nodiscard]] int earliest_failure() const noexcept {
        return fail_at_.load(std::memory_order_relaxed);
    }

    [[nodiscard]] static constexpr int no_failure() noexcept {
        return std::numeric_limits<int>::max();
    }

private:
    std::atomic<int> fail_at_{std::numeric_limits<int>::max()};
};

}  // namespace mosflm::util
