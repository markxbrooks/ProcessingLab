#pragma once

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/geometry/DetectorGeometry.hpp"
#include "mosflm/geometry/OrientationMatrix.hpp"

#include <limits>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace mosflm::diffraction {

/// One predicted spot (I/O contract from docs/FIRST_ROUTINE.md).
struct PredictedReflection {
    int h{};
    int k{};
    int l{};
    double x_mm{};
    double y_mm{};
    double phi_begin_deg{};
    double phi_end_deg{};
    bool full{true};  ///< false ⇒ partial
    /// Rocking-curve mode only: exact Ewald-crossing φ (degrees) and the
    /// fraction of the reflection's rocking curve recorded on this frame.
    /// ``phi_begin_deg``/``phi_end_deg`` then span the whole rocking curve
    /// (±3σ), not just this frame.
    double phi_calc_deg{std::numeric_limits<double>::quiet_NaN()};
    double fraction{1.0};
};

/// Acquisition rotation range (physical oscillation / still).
///
/// ``phi_end_deg == phi_start_deg`` ⇒ still.
struct ScanRange {
    double phi_start_deg{0.0};
    double phi_end_deg{0.0};
};

/// Algorithm controls for reflection prediction.
struct PredictionSettings {
    double dmin_A{1.5};
    /// Low-resolution cutoff (Å); spots with ``d > dmax`` are skipped.
    double dmax_A{200.0};
    /// Accept reflections with ``||s1| - 1/λ| ≤`` this (Å⁻¹).
    double ewald_tolerance_Ainv{0.0025};
    /// Predictor angular search increment (not physical oscillation width).
    double phi_step_deg{0.05};
    /// Crystal mosaic spread σ_M (degrees): the standard deviation of
    /// ε = ζ Δφ, XDS ``REFLECTING_RANGE_E.S.D.``. In the rocking model
    /// ``σφ = σ_M / ζ``. Widens the stills Ewald gate by approximately
    /// ``σ_M / λ`` (Å⁻¹). Zero ⇒ use ``ewald_tolerance_Ainv`` alone.
    double mosaic_spread_deg{0.0};
    /// Beam divergence full-angles (degrees), MOSFLM ``DIVH`` / ``DIVV``.
    /// Combined with mosaic as ``(η + max(DIVH,DIVV)) / λ`` in Å⁻¹ (REEK E0
    /// isotropic stand-in; not yet a full anisotropic rocking curve).
    double divh_deg{0.0};
    double divv_deg{0.0};
    /// Skip predictions whose d-spacing falls in MOSFLM ice-ring shells
    /// (REEK / DPSCHOOSE ``RINGTEST=1`` bands).
    bool exclude_ice_rings{false};
    /// If true (default), skip Miller indices systematically absent for
    /// ``PredictionRequest::crystal.spacegroup``.
    bool apply_systematic_absences{true};
    /// Reject spots whose observed φ interval exceeds this width (NWMAX-like).
    /// Zero disables. F77 insulin rejects ~12 "too wide in φ".
    double max_phi_width_deg{0.0};
    /// Rocking model only (replaces ``max_phi_width_deg`` there): skip
    /// reflections with Lorentz factor ``ζ`` below this (XDS
    /// ``MINIMUM_ZETA``). A cap on the φ width itself also scales with
    /// MOSAIC and dropped every reflection once MOSAIC passed ~0.85°.
    double min_zeta{0.05};
    /// Reject near-spindle (cusp) reflections, whose scattering vector is
    /// nearly parallel to the rotation axis and which therefore never reach
    /// the Ewald sphere: ``|axis·q̂| > 1 - cusp_fraction``. Note the sense —
    /// ``|axis·q̂| → 0`` is the zero layer, the best-recorded reflections,
    /// not the cusp.
    bool exclude_cusp{false};
    double cusp_fraction{0.05};
    /// Shrink the on-detector acceptance by this many pixels (REEK margin).
    bool apply_reek_detector_margin{false};
    double detector_margin_px{8.0};
    /// If false, Ewald acceptance uses ``ewald_tolerance_Ainv`` only; mosaic
    /// still affects partiality via the observed φ interval. REEK PROCESS
    /// paths set this false to avoid over-predicting.
    bool widen_ewald_with_mosaic{true};
    /// Scale applied to mosaic+divergence when widening the Ewald gate
    /// (1 = full; 0.5 ≈ REEK-like PROCESS for insulin).
    double mosaic_ewald_scale{1.0};
    /// Goniometer axis in the predictor frame: ``n = normalize(1, ay, az)``.
    /// Zero is rotation about +X.
    double spindle_ay{0.0};
    double spindle_az{0.0};
    /// When true, the on-detector test uses ``panel_beam_*`` and the real
    /// panel rectangle. When false, a square centered on the beam (legacy
    /// fixtures whose beam sits at the panel centre).
    bool use_panel_beam{false};
    double panel_beam_x_mm{0.0};
    double panel_beam_y_mm{0.0};
    /// Rocking-curve prediction (oscillation scans only): solve the Ewald
    /// crossing φc analytically and model each reflection's rocking curve as
    /// a Gaussian in φ with σφ = σ_M / ζ, where σ_M is
    /// ``mosaic_spread_deg`` (XDS ``REFLECTING_RANGE_E.S.D.``) and
    /// ζ = |m·(ŝ1 × ŝ0)| is the inverse rotation Lorentz factor. A reflection
    /// is predicted on every frame within ``±(3σφ + osc)`` of φc; slices
    /// beyond the ±3σ core carry ``fraction`` < 0.001. The mosaicity sample
    /// uses only |ζ Δφ| ≤ 1°, so that reach does not set the next σ_M.
    bool rocking_model{false};
    /// Reuse one frame-invariant table of Ewald roots across the frames of a
    /// refinement chunk instead of re-enumerating h/k/l per frame. Within a
    /// chunk the orientation, cell, detector and mosaicity are frozen, so
    /// every root is too -- only the frame's phi window moves. Off by
    /// default; see PL_XDS_PAIRED_PLAN section 17.
    bool use_prediction_table{false};
};

/// A conservative window, expressed in the solver's canonical (-180, 180]
/// range, holding every phi whose 360-degree period lands in [lo, hi].
///
/// Deliberately a SUPERSET: callers apply the exact per-root test to what it
/// returns, so a window that is slightly too wide costs a little time and
/// cannot change the result. That is what makes the wrap arithmetic safe.
struct PhiWindow {
    double lo0{0.0};   ///< first range, inclusive
    double hi0{0.0};
    double lo1{0.0};   ///< second range, used only when `split`
    double hi1{0.0};
    bool split{false}; ///< the window straddles +/-180
    bool all{false};   ///< [lo, hi] spans a whole turn: take everything
};

/// Build the window for a frame spanning [lo, hi] degrees.
[[nodiscard]] PhiWindow phi_window_canonical(double lo, double hi);

/// Cohesive inputs for stills or oscillation PREDICT.
struct PredictionRequest {
    crystal::CrystalMetadata crystal;
    OrientationMatrix orientation;
    DetectorGeometry detector;
    ScanRange scan;
    PredictionSettings settings;
};

/// Output of :meth:`ReflectionPredictor::predict`.
struct PredictionResult {
    std::vector<PredictedReflection> reflections;
};

/// Reflection prediction for stills and fine-sliced oscillations.
///
/// Frame: incident ``s0 = (0,0,1/λ)``, spindle rotation about
/// ``n = normalize(1, spindle_ay, spindle_az)`` (default +X), flat detector
/// at ``z = distance`` via :meth:`DetectorGeometry::lab_to_detector_mm`.
///
/// Oscillation: sample φ in ``[scan.phi_start, scan.phi_end]`` using
/// ``settings.phi_step_deg``; a spot is recorded if it meets the Ewald test on
/// the detector for any sample. ``full`` is true when the on-sphere φ interval
/// lies strictly inside the oscillation (does not touch either endpoint);
/// stills are always ``full``.
class ReflectionPredictor {
public:
    [[nodiscard]] PredictionResult predict(
        const PredictionRequest& request
    ) const;

    static void write_dump(
        const std::filesystem::path& path,
        const std::vector<PredictedReflection>& spots
    );

    [[nodiscard]] static std::vector<PredictedReflection> read_dump(
        const std::filesystem::path& path
    );

    /// Frozen analytical stills request (``predict_still.dump``).
    [[nodiscard]] static PredictionRequest analytical_still_fixture();

    /// Frozen analytical oscillation request (``predict_osc.dump``):
    /// same cell/detector as stills, ``φ ∈ [0, 0.5]°``, ``dmin = 5 Å``.
    [[nodiscard]] static PredictionRequest analytical_oscillation_fixture();
};

}  // namespace mosflm::diffraction
