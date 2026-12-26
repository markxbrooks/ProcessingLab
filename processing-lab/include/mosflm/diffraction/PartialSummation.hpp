#pragma once

#include "mosflm/crystal/MtzAdapter.hpp"

#include <algorithm>
#include <optional>
#include <vector>

namespace mosflm::diffraction {

/// Options for :func:`sum_partial_slices`.
struct PartialSummationSettings {
    /// Slices of the same original HKL whose calculated φ differ by more than
    /// this (degrees) belong to different reflections (e.g. 180° apart).
    double max_phic_gap_deg{1.0};
    /// Slices below this fraction do not contribute flag bits (weak tails).
    double flag_min_fraction{0.2};
    /// Slices below this fraction (beyond the ±3σ core) are left out of the
    /// summed intensity but still used for the observed φ statistics.
    /// 0.02 drops weak rocking tails that add noise at mid/high-res
    /// (was 1e-3 ≈ keep almost everything).
    double core_min_fraction{0.02};
};

/// MOSFLM-style partials summation of rocking-curve slices.
///
/// Groups rows by original Miller index (``h0,k0,l0``) and calculated φ
/// (``rot``), then writes one row per reflection: intensities summed and
/// variances added over the core slices, ``FRACTIONCALC`` = summed fraction (capped at 1),
/// ``BATCH``/``XDET``/``YDET``/``LP`` from the slice holding the largest
/// fraction, ``phi_obs`` and the observed centroid intensity-weighted over
/// slices. Background and peak-ratio flags are OR-ed over the main slices;
/// the negative-profile flag is recomputed on the sum and set only when the
/// summed profile intensity is below −5σ. Reflections with no core slice
/// (core frames masked or rejected) are dropped.
///
/// :param slices: Per-frame rows (order irrelevant).
/// :param settings: Options.
/// :return: Summed reflections sorted by batch.
/// :param n_dropped_no_core: If non-null, set to the number of reflection
///     groups whose every core slice carried the spatial-overlap flag (or
///     had no core slice at all) and were therefore dropped.
[[nodiscard]] std::vector<crystal::MosflmReflection> sum_partial_slices(
    std::vector<crystal::MosflmReflection> slices,
    const PartialSummationSettings& settings = {},
    std::size_t* n_dropped_no_core = nullptr,
    std::vector<crystal::MosflmReflection>* dropped_mains = nullptr
);

/// Result of :func:`fit_rocking_width`.
struct RockingWidthFit {
    /// Median reflecting-range standard deviation σ_M (degrees), XDS
    /// ``REFLECTING_RANGE_E.S.D.``. The predictor uses ``σφ = σ_M / ζ``.
    double sigma_m_deg{};
    /// Reflections whose core contributed to the median.
    std::size_t n_reflections{};
};

/// One AUTOSIGMA MOSAIC update toward a fitted σ_M.
///
/// The first seed (``first_seed``) adopts the fit in one step so a
/// provisional default is not a crawling bias. Later calls: faster fall
/// than rise (gain 0.7 down / 0.35 up) with a tight +0.015° upward cap so
/// mid-sweep inflation cannot walk MOSAIC away from a stable estimate.
[[nodiscard]] inline double mosaic_step_toward_fit(
    double current_deg, double fit_deg, bool first_seed
) {
    if (first_seed) {
        return std::clamp(fit_deg, 0.02, 2.0);
    }
    const double delta = fit_deg - current_deg;
    const double gain = delta < 0.0 ? 0.7 : 0.35;
    const double step = std::clamp(gain * delta, -0.25, 0.015);
    return std::clamp(current_deg + step, 0.02, 2.0);
}

/// Blend a new rocking-width fit into a running EMA (α = 0.3).
[[nodiscard]] inline double mosaic_fit_ema_update(
    double ema_deg, double fit_deg, bool ema_set
) {
    return ema_set ? 0.7 * ema_deg + 0.3 * fit_deg : fit_deg;
}

/// Estimate σ_M from the core of each strong reflection's rocking curve.
///
/// For each reflection, ζ is recovered from the latest slice (``width`` is
/// ``6 σφ`` predicted at ``sigma_m_now_deg``). Slices with
/// ``|ε| = |ζ (φ_obs − φ_calc)|`` above 1° are ignored, so the sample does
/// not grow when the prediction reach does. A constant background is the
/// median intensity beyond 2.5σ of a first pass (and at least 0.75° from
/// φ calc). The reflecting-range variance is
/// the intensity-weighted second moment of ε minus the frame-bin term
/// ``(ζ Δφ)² / 12``. σ_M is the median of those standard deviations over
/// reflections with at least three frames in the cap and summed I/σ ≥ 10.
/// Spatially overlapped slices are kept: their φ extent is still a width.
///
/// :param slices: Per-frame rocking-mode rows (``rot`` = φ calc, ``phi_obs``
///     = frame mid-point).
/// :param sigma_m_now_deg: σ_M the latest slices were predicted with.
/// :param osc_deg: Oscillation width of one frame.
/// :param settings: Grouping options (as for :func:`sum_partial_slices`).
/// :param min_reflections: Fewer usable reflections → no estimate.
/// :return: The median σ_M, or ``std::nullopt`` if too few reflections qualify.
[[nodiscard]] std::optional<RockingWidthFit> fit_rocking_width(
    const std::vector<crystal::MosflmReflection>& slices,
    double sigma_m_now_deg,
    double osc_deg,
    const PartialSummationSettings& settings = {},
    std::size_t min_reflections = 40
);

}  // namespace mosflm::diffraction
