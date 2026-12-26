/**
 * Ordered cancellation for the parallel frame loop (util::FailureGate).
 *
 * The property that matters is not "stop early" but "stop early WITHOUT
 * changing what the run reports". PROCESS and REINTEGRATE walk the outcomes
 * in frame order and throw on the first bad frame, so cancelling a frame
 * BELOW the earliest failure would make the consumer report the wrong error.
 * Only frames above it may be skipped.
 */
#include "mosflm/util/FailureGate.hpp"
#include "test_util.hpp"

#include <algorithm>
#include <numeric>
#include <random>
#include <thread>
#include <vector>

using mosflm::util::FailureGate;

int main() {
    // 1. A fresh gate cancels nothing, however large the frame number.
    {
        FailureGate g;
        CHECK_EQ(g.earliest_failure(), FailureGate::no_failure());
        CHECK(!g.cancelled(1));
        CHECK(!g.cancelled(2400));
        CHECK(!g.cancelled(FailureGate::no_failure() - 1));
    }

    // 2. After one failure, frames above it cancel and frames at or below it
    //    do not. The failing frame itself must still be consumable: the
    //    consumer prints its IER=-1 row and rethrows its message.
    {
        FailureGate g;
        g.record_failure(50);
        CHECK_EQ(g.earliest_failure(), 50);
        CHECK(!g.cancelled(1));
        CHECK(!g.cancelled(49));
        CHECK(!g.cancelled(50));
        CHECK(g.cancelled(51));
        CHECK(g.cancelled(2400));
    }

    // 3. A failure discovered LATER in wall-clock time but further along the
    //    sweep must not widen the gate. Dynamic scheduling makes this the
    //    common case: frame 80 can finish before frame 50 is even started.
    {
        FailureGate g;
        g.record_failure(50);
        g.record_failure(80);
        CHECK_EQ(g.earliest_failure(), 50);
        // Still bounded by 50, not relaxed to 80.
        CHECK(!g.cancelled(49));
        CHECK(!g.cancelled(50));
        CHECK(g.cancelled(51));
        CHECK(g.cancelled(80));
    }

    // 4. An EARLIER failure must narrow it. Frames between the old and new
    //    bound stop being runnable, which is correct: the consumer will now
    //    throw at 20 and never look at them.
    {
        FailureGate g;
        g.record_failure(50);
        g.record_failure(20);
        CHECK_EQ(g.earliest_failure(), 20);
        CHECK(g.cancelled(21));
        CHECK(!g.cancelled(20));
        CHECK(!g.cancelled(19));
    }

    // 5. Idempotent: recording the same frame twice changes nothing.
    {
        FailureGate g;
        g.record_failure(7);
        g.record_failure(7);
        CHECK_EQ(g.earliest_failure(), 7);
    }

    // 6. The compare-exchange loop under contention. Every thread records a
    //    distinct frame in a shuffled order; the gate must converge on the
    //    minimum no matter who wins the races. This is the part that a
    //    plain `if (frame < fail_at) fail_at = frame;` would get wrong.
    {
        constexpr int n = 2000;
        std::vector<int> frames(n);
        std::iota(frames.begin(), frames.end(), 1);
        for (unsigned seed = 0; seed < 8; ++seed) {
            std::shuffle(
                frames.begin(), frames.end(), std::mt19937(seed)
            );
            FailureGate g;
            const unsigned n_threads = std::max(2u, std::min(
                8u, std::thread::hardware_concurrency()
            ));
            std::vector<std::thread> pool;
            pool.reserve(n_threads);
            for (unsigned t = 0; t < n_threads; ++t) {
                pool.emplace_back([&, t] {
                    for (std::size_t k = t; k < frames.size();
                         k += n_threads) {
                        g.record_failure(frames[k]);
                    }
                });
            }
            for (auto& th : pool) {
                th.join();
            }
            CHECK_EQ(g.earliest_failure(), 1);
        }
    }

    // 7. Negative and zero frame numbers are ordered like any other, so a
    //    caller numbering frames from 0 is not a special case.
    {
        FailureGate g;
        g.record_failure(0);
        CHECK_EQ(g.earliest_failure(), 0);
        CHECK(g.cancelled(1));
        CHECK(!g.cancelled(0));
        CHECK(!g.cancelled(-1));
    }

    return mosflm_test::finish("failure_gate");
}
