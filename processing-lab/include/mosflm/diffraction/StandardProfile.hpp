#pragma once

#include "mosflm/diffraction/MeasurementBox.hpp"
#include "mosflm/diffraction/SummationIntegrator.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

// ProfileShoeboxCollector is incomplete here to avoid a circular include;
// the .cpp includes ProfileShoebox.hpp.

namespace mosflm::diffraction {

/// Which standard-profile slot supplied the shape for a fit.
enum class ProfileSource : std::uint8_t {
    Seed = 0,         ///< Gaussian seed (too few global learners)
    Local = 1,        ///< Detector tile with enough learners
    Ring = 2,         ///< Same 2θ ring slot
    NearestRing = 3,  ///< Adjacent populated 2θ ring
    Global = 4,       ///< Whole-detector accumulator
};

/// One standard-profile fitted observation (MOSFLM INTEG3/INTEG4 contract).
///
/// Intensity uses the unweighted Rossmann formula from ``unoptimizable.f``
/// PROCESS::
/// ``I = (Σ P·(OD − bg) · ΣP) / ΣP²`` with planar ``bg = a·p + b·q + c``.
struct ProfileObservation : MeasObservation {
    double profile_intensity{};
    double profile_sigma{};
    double summation_intensity{};
    double summation_sigma{};
    double pkratio{};  ///< ``|I_sum − I_prf| / max(|I_prf|,1)``
    /// MOSFLM PKRATIO: ``√(Σ (od − model)² / max(1, |bg| + |I_sum|))`` over
    /// valid peak pixels. About 1 when the profile matches counting
    /// statistics. ``FLAG`` bit 2 is set above 5 (MOSFLM's default PKRAT).
    double profile_gof{0.0};
    bool profile_ok{false};
    /// Detector-region index ``iy * n_bins_x + ix`` (0 if global-only).
    int profile_region{0};
    /// Slot that supplied the fitted shape (seed / local / ring / …).
    ProfileSource profile_source{ProfileSource::Global};
    /// Learner count for the chosen slot at fit time.
    int profile_nlearn{0};
    /// Full peak-box ΣP (including pixels later skipped as invalid).
    double profile_pr3{0.0};
    /// Valid-pixel ΣP (DEFPIX-ok, not overloaded).
    double profile_p_valid{0.0};
    /// Valid-pixel ΣP² used as the LS denominator.
    double profile_pr4_valid{0.0};
    /// PROCESS batch (frame) this observation came from; set when appending.
    int profile_batch{0};
    /// True when ``PROFILE HOLDOUT`` marked this block as evaluate-only.
    bool profile_holdout_eval{false};
};

/// Learned standard-profile sums: unit-volume learner profiles, sampled by
/// each pixel centre's offset from the predicted spot centre on an
/// oversampled grid, summed per detector region and over all regions, with
/// counts. Additive, so several frames' learners can be pooled into the
/// profiles for the next block.
struct ProfileAccumulator {
    int half{-1};  ///< Peak half-width the profiles were learned at.
    int grid_half{-1};  ///< Grid half-extent (px, or reference px when width-normalised).
    int oversample{1};  ///< Profile cells per pixel (each axis).
    int n_bins_x{0};
    int n_bins_y{0};
    /// Reference spot σ (px) the grid coordinates are in units of when the
    /// profile was learned width-normalised; 0 when it was not. Pooling
    /// across frames needs the same reference, so it is checked.
    double ref_sigma{0.0};
    /// Whether offsets were rotated into each spot's radial frame.
    bool radial_frame{false};
    /// Whether cells hold ``Σ(od − bg) / Σvolume`` rather than an unweighted
    /// mean of per-learner unit-volume shapes.
    bool flux_weighted{false};
    /// [slot][cell] bilinear-splatted learner values and their weights; the
    /// profile is ``sum / w`` per cell. Slots are the ``n_bins_x × n_bins_y`` tiles,
    /// then six 8°-wide rings of 2θ (a tile's fallback).
    std::vector<double> region_sum;
    std::vector<double> region_w;
    std::vector<int> region_n;
    std::vector<double> global_sum;
    std::vector<double> global_w;
    int global_n{0};
    /// ``eps3``-slabbed copies of the same learners (Stage C). Indexed
    /// ``((slot * eps3_slabs) + slab) * cells``, with slot ``n_slots`` the
    /// global profile. Empty when ``eps3_slabs == 1``, in which case the
    /// collapsed arrays above are the whole profile and behaviour is
    /// identical to before Stage C.
    int eps3_slabs{1};
    std::vector<double> slab_sum;
    std::vector<double> slab_w;
    std::vector<int> slab_n;

    /// Add ``other``; ignored if its peak size or tiling differs.
    void add(const ProfileAccumulator& other);
    [[nodiscard]] bool empty() const { return global_n == 0; }
};

/// Options for building / applying detector-region standard profiles.
struct StandardProfileSettings {
    MeasurementBoxSettings box{};
    /// Minimum summation I/σ to contribute to the learned profile.
    double learn_min_isigi{5.0};
    /// Soft floor on number of learners per region; if fewer, fall back to
    /// the global (all-region) profile, then a Gaussian seed.
    int min_learners{8};
    /// Seed Gaussian σ (px) when the learned profile is too weak.
    double fallback_sigma_px{1.5};
    /// If true, write profile intensity as the primary ``intensity`` field
    /// when ``pkratio`` is below ``max_pkratio_for_profile``.
    bool prefer_profile{true};
    /// Prefer summation when ``|I_sum−I_prf|/|I_prf|`` exceeds this.
    double max_pkratio_for_profile{1.5};
    /// Number of ``eps3`` slabs the profile is split into; 1 disables it.
    ///
    /// Stage C of ``doc/PL_3D_EWALD_PROFILE_PLAN.md``. PL fits each frame's
    /// *slice* of a reflection against a shape pooled over the whole sweep,
    /// which is the one structural difference from XDS and DIALS left after
    /// items 10-14 of COMPARISON_PLAN §2.6 normalised the radial direction.
    /// A slice's shape depends on where in the rocking curve the frame cuts,
    /// so splitting the learned profile along the rocking coordinate lets a
    /// slice be fitted with the shape belonging to its own point on the
    /// curve.
    ///
    /// The coordinate is ``eps3 = zeta * (phi_mid - phi_calc)``, **not** raw
    /// ``phi``: §8.5b measured the width in ``eps3`` flat to 1.16x across
    /// 2theta and 1.81x across the detector, where the width in ``phi``
    /// spans 3.38x tile to tile. Slabbing in ``phi`` would mix curve
    /// positions together near the rotation axis and separate them at the
    /// edge.
    ///
    /// Only the rotation direction is treated this way. §8.5c measured the
    /// ``eps1``/``eps2`` widths ramping 2.10x and 1.77x with 2theta even at
    /// fixed I/sigma, so the in-plane shape is *not* reflection-invariant on
    /// this detector and keeps its existing radial normalisation.
    int eps3_slabs{1};
    /// Width of one ``eps3`` slab in degrees. Five slabs at 0.05 span
    /// +-0.125, about +-1.9 sigma at the measured sigma(eps3) = 0.065.
    double eps3_slab_deg{0.05};
    /// Spindle direction, for ``zeta``; must match the predictor's.
    double spindle_ay{0.0};
    double spindle_az{0.0};
    /// This frame's rotation range, for ``phi_mid``.
    double scan_phi_start_deg{0.0};
    double scan_phi_end_deg{0.0};
    /// Rectangular detector tiling (MOSFLM ``NMASKS`` / XLINES×YLINES).
    /// Defaults ``1×1`` (single global profile). PROCESS uses ``5×5`` (25).
    int n_bins_x{1};
    int n_bins_y{1};
    /// Learners pooled from earlier frames, added to this frame's before
    /// profiles are formed (MOSFLM / XDS average profiles over a block of
    /// images; one 0.15° Eiger frame left 15 of 25 regions short of
    /// learners, so 60% of spots were fitted with the global profile).
    std::shared_ptr<const ProfileAccumulator> prior{};
    /// Profile cells per pixel (each axis). Spots are learned and fitted at
    /// their predicted sub-pixel positions (XDS reflection frame); 1 is the
    /// old integer-pixel profile.
    int oversample{4};
    /// Spot σ (px) against distance from the beam centre, for
    /// ``width_norm``. Measured once for a run from strong spots.
    std::optional<RadialSigmaMap> radial_sigma{};
    /// Learn and fit in units of each spot's own measured width, so one
    /// shape serves every detector radius.
    ///
    /// Spot width grows with 2θ while a slot averages over a whole detector
    /// tile -- the innermost of thaumatin's 25 holds every reflection from
    /// 20 to ~3 Å -- so the shape a slot learns is too broad for its inner
    /// spots and too narrow for its outer ones: ``ΣIPR/ΣI`` read 1.35 at
    /// 20-6 Å and 0.93 at 2.0-1.8 Å. Dividing every offset by
    /// ``radial_sigma`` at the spot takes width out of the shape being
    /// learned, so one shape describes every radius and is rescaled back to
    /// each spot's own width (COMPARISON_PLAN §2.6 item 6).
    bool width_norm{false};
    /// Exponent on the width ratio: ``scale = (σ_ref / σ_local)^γ``.
    ///
    /// ``radial_sigma`` is a *thresholded* second moment of an averaged
    /// spot, so it tracks the true width only up to a monotone bias -- near
    /// the beam it reads 0.37 px, below a single pixel's own 0.29. For a
    /// power-law bias ``σ_est ∝ σ_true^p`` the exponent that cancels it is
    /// ``γ = 1/p``, which is why this is worth one parameter: at γ = 1 on
    /// thaumatin the inner spots are stretched too far and the shared shape
    /// grows a tail that reads the 2.2-2.0 Å shell 1.132 against 1.045
    /// before. Calibrated by ``ipr_scale.py`` flatness.
    double width_gamma{1.0};
    /// Rotate every offset into the spot's own radial frame before
    /// splatting and sampling, so the radial direction is always the
    /// profile's +x.
    ///
    /// A spot away from the beam is elongated radially, and a Cartesian
    /// tile averages over whatever azimuths it covers -- the innermost of
    /// 25 covers *all* of them. Averaging an elongated shape over azimuth
    /// gives an isotropically broader one, and a profile broader than the
    /// spot reads it high: ``(p·q)/(p·p) > 1``. That is what is left in
    /// ``ΣIPR/ΣI`` once width is normalised away, and it is worst in the
    /// mid shells, which the central tile holds (COMPARISON_PLAN §2.6
    /// item 15).
    ///
    /// The rotation aligns mosaic/divergence elongation, which is radial,
    /// and scrambles rocking-curve elongation, whose direction is fixed in
    /// the lab frame -- so it is expected to pay off near the beam, where
    /// the φ footprint is smallest and the tiling is worst, and to be
    /// neutral in outer tiles that already subtend a narrow azimuth.
    bool radial_frame{false};
    /// Pool learners as ``Σ(od − bg) / Σvolume`` instead of as an unweighted
    /// mean of shapes each divided by its own volume.
    ///
    /// The unweighted mean is a biased estimator of the common shape: a
    /// weak learner divided by its own small, noisy volume is a flat noisy
    /// pattern, and it counts for as much as a strong one, so the pooled
    /// profile comes out too broad. A profile broader than the spot reads
    /// it high, which is the near-constant ``IPR > I`` level. Measured on
    /// thaumatin's central tile, the profile read its *own learners* 9.7%
    /// high -- peak 20% below their flux-weighted shape, tails 20-25%
    /// above -- where the flux-weighted estimator would have been 3.4% the
    /// other way (COMPARISON_PLAN §2.6 item 16).
    bool flux_weighted{false};
    /// Optional stratified shoebox capture (``PROFILE SHOEBOX``). Non-owning;
    /// PROCESS sets this only on holdout-eval frames.
    class ProfileShoeboxCollector* shoebox_collector{nullptr};
    /// PROCESS batch / frame index stamped onto captured records.
    int shoebox_batch{0};
};

/// Learn peak-shaped standard profiles per detector region, then fit spots.
///
/// Replaces the 2D-Gaussian :class:`ProfileFitter` stand-in for the
/// known-indexed PROCESS path. Regions are a uniform pixel grid
/// (``n_bins_x × n_bins_y``); spots with too few local learners use the
/// global accumulated profile.
class StandardProfileFitter {
public:
    [[nodiscard]] std::vector<ProfileObservation> fit(
        const IntegrationRequest& request,
        const StandardProfileSettings& settings
    ) const;

    /// As above; also returns this frame's own learners (without the
    /// prior) in ``learned`` so callers can pool them.
    [[nodiscard]] std::vector<ProfileObservation> fit(
        const IntegrationRequest& request,
        const StandardProfileSettings& settings,
        ProfileAccumulator* learned
    ) const;
};

}  // namespace mosflm::diffraction
