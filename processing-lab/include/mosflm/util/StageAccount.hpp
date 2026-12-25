#pragma once

#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>

namespace mosflm::util {

/// Where PROCESS wall time goes, summed over threads.
///
/// `Read` is INCLUSIVE: it brackets the whole image read, of which
/// `HdfLockWait`, `HdfLocked` and `Decode` are the parts. The three parts
/// are what distinguishes "HDF5 serialises us" (lock wait dominates) from
/// "HDF5 I/O is simply expensive" (locked dominates) from "the limit is
/// CPU" (integrate dominates) -- a question a sampling profiler answers
/// only indirectly, because a thread blocked on a mutex and a thread
/// blocked at a barrier both show up as a wait.
enum class Stage : std::size_t {
    Read = 0,       ///< whole read_diffraction_image call (inclusive)
    HdfLockWait,    ///< blocked acquiring the process-wide HDF5 mutex
    HdfLocked,      ///< holding it: open, metadata, raw frame read
    Decode,         ///< unpacking raw pixels, outside the lock
    Request,        ///< make_process_request (geometry, masks, prediction setup)
    Integrate,      ///< ProcessPipeline::run
    Collect,        ///< serial consumer: append, log, postrefine
    TrustedMask,    ///< build_trusted_mask + DEFPIX merge (a part of Request)
    MaskBlock,      ///< whole cached-mask section, hits included (part of Request)
    MaskKey,        ///< building the cache key string (part of MaskBlock)
    PostRefProbe,   ///< postrefinement probe predict + refine (part of Integrate)
    Predict,        ///< ReflectionPredictor::predict (part of Integrate)
    BoxSize,        ///< sizing the MEAS peak box from the image (part of Integrate)
    Fit,            ///< profile fit / MEAS / summation dispatch (part of Integrate)
    Rows,           ///< per-observation metadata and MTZ/MOSFLM rows (part of Integrate)
    Count
};

/// Process-wide nanosecond counters. Off by default; when off, every probe
/// costs one relaxed load and nothing else.
class StageAccount {
public:
    static bool enabled() noexcept {
        return flag().load(std::memory_order_relaxed);
    }

    static void set_enabled(bool on) noexcept {
        flag().store(on, std::memory_order_relaxed);
    }

    static void add(Stage s, std::int64_t ns) noexcept {
        counters()[static_cast<std::size_t>(s)].fetch_add(
            ns, std::memory_order_relaxed
        );
    }

    static std::int64_t get(Stage s) noexcept {
        return counters()[static_cast<std::size_t>(s)].load(
            std::memory_order_relaxed
        );
    }

    static void reset() noexcept {
        for (auto& c : counters()) {
            c.store(0, std::memory_order_relaxed);
        }
    }

private:
    static std::atomic<bool>& flag() noexcept {
        static std::atomic<bool> on{false};
        return on;
    }

    using Counters = std::array<
        std::atomic<std::int64_t>,
        static_cast<std::size_t>(Stage::Count)
    >;

    static Counters& counters() noexcept {
        static Counters c{};
        return c;
    }
};

/// Counts, not times: how many candidates survive each filter of the
/// prediction loop. The loop runs (2h+1)(2k+1)(2l+1) times per frame, far
/// too often to clock individually -- a `steady_clock` read per candidate
/// would cost more than the work it measures. Counting is a register
/// increment per candidate and one atomic add per frame, so the shape of
/// the cost is measurable where its timing is not.
enum class Tally : std::size_t {
    PredCalls = 0,        ///< predict_rocking invocations
    PredCandidates,       ///< h/k/l triples entered
    PredPastResolution,   ///< survived dmin/dmax (+ ice rings)
    PredPastAbsence,      ///< survived systematic absences
    PredPastCusp,         ///< survived the near-spindle test
    PredPhiRoots,         ///< Ewald phi solutions examined
    PredAccepted,         ///< reflections emitted
    Count
};

/// Process-wide counts, gated on the same flag as StageAccount.
class StageTally {
public:
    static void add(Tally t, std::int64_t n) noexcept {
        if (n == 0) {
            return;
        }
        counters()[static_cast<std::size_t>(t)].fetch_add(
            n, std::memory_order_relaxed
        );
    }

    static std::int64_t get(Tally t) noexcept {
        return counters()[static_cast<std::size_t>(t)].load(
            std::memory_order_relaxed
        );
    }

    static void reset() noexcept {
        for (auto& c : counters()) {
            c.store(0, std::memory_order_relaxed);
        }
    }

private:
    using Counters = std::array<
        std::atomic<std::int64_t>,
        static_cast<std::size_t>(Tally::Count)
    >;

    static Counters& counters() noexcept {
        static Counters c{};
        return c;
    }
};

/// RAII probe. Reads `enabled` once at construction, so turning accounting
/// on mid-scope cannot produce a half-measured interval.
class ScopedStage {
public:
    explicit ScopedStage(Stage s) noexcept
        : stage_(s), on_(StageAccount::enabled()) {
        if (on_) {
            t0_ = std::chrono::steady_clock::now();
        }
    }

    ScopedStage(const ScopedStage&) = delete;
    ScopedStage& operator=(const ScopedStage&) = delete;

    ~ScopedStage() {
        if (!on_) {
            return;
        }
        const auto dt = std::chrono::steady_clock::now() - t0_;
        StageAccount::add(
            stage_,
            std::chrono::duration_cast<std::chrono::nanoseconds>(dt).count()
        );
    }

private:
    Stage stage_;
    bool on_;
    std::chrono::steady_clock::time_point t0_{};
};

}  // namespace mosflm::util
