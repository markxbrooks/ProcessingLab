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
