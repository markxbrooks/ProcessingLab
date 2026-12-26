#pragma once

#include "mosflm/diffraction/SummationIntegrator.hpp"
#include "mosflm/image/DiffractionImage.hpp"

#include <cmath>
#include <limits>
#include <optional>
#include <utility>
#include <cstdint>
#include <memory>
#include <vector>

namespace mosflm::diffraction {

/// Planar background ``bg = a·Δcol + b·Δrow + c`` (MOSFLM EVAL / INTEG2).
struct BackgroundPlane {
    double a{0.0};
    double b{0.0};
    double c{0.0};
    bool ok{false};
    int n_used{0};
    int n_rejected{0};
    /// RMS residual of the kept background pixels about the plane
    /// (MOSFLM ``RMSBG``).
    double rms{0.0};

    [[nodiscard]] double at(double dc, double dr) const {
        return a * dc + b * dr + c;
    }
};

/**
 * Highest background count kept for an expected count ``lambda``.
 *
 * Returns the smallest ``k`` with Poisson ``P(X > k) < p``, where ``p`` is
 * the one-sided Gaussian tail beyond ``nsigma``. Sparse photon-counting
 * backgrounds (λ ≪ 1) keep their 1- and 2-count pixels: a symmetric
 * ``nsigma·sd`` clip rejects them and drives the background to zero.
 */
[[nodiscard]] double poisson_upper_limit(double lambda, double nsigma);

/**
 * Fit a tilted background plane in the measurement-box rim.
 *
 * Excludes the peak square and neighbour peak footprints. Optional
 * ``reject_nsigma`` iterates a one-sided (high) outlier clip at the larger
 * of ``reject_nsigma·sd`` and the Poisson limit (BGREJECT stand-in).
 */
[[nodiscard]] BackgroundPlane fit_background_plane(
    const image::DiffractionImage& image,
    int c0,
    int r0,
    int peak_half,
    int outer,
    const std::vector<int>& neigh_cols,
    const std::vector<int>& neigh_rows,
    double reject_nsigma = 3.0,
    const std::vector<std::uint8_t>* trusted_mask = nullptr,
    int trusted_width = 0
);

/// Where the rotation axis crosses the detector, for :class:`ApertureMap`.
struct RotationAxisLine {
    double beam_col{0.0};  ///< Beam position (px).
    double beam_row{0.0};
    bool along_fast{false};  ///< Axis along image columns (Pilatus "X"); else along rows.

    /// Distance (px) of pixel (``col``, ``row``) from the axis line through the beam.
    [[nodiscard]] double distance(double col, double row) const {
        return along_fast ? std::abs(row - beam_row) : std::abs(col - beam_col);
    }
};

/// Fraction of a spot's flux a peak box encloses over the detector.
///
/// Spots have long, faint tails along the rotation direction (76c1b: a
/// σ ≈ 1 px core with tails to ±10 px), longer the further they are from the
/// axis, which a box sized for precision cuts off. Dividing by the enclosed
/// fraction measured on strong spots (an aperture correction) restores that
/// flux without enlarging the box, which would add background noise.
///
/// Prefer a 2D detector grid (``n_bins_x`` × ``n_bins_y``); a 1×N layout is
/// the older radial binning by distance from the rotation axis.
struct ApertureMap {
    RotationAxisLine axis;
    double max_distance{1.0};  ///< Distance covered by radial bins (px).
    int half_box{0};  ///< The peak box the fractions are for.
    int n_bins_x{1};
    int n_bins_y{1};
    int detector_width{0};
    int detector_height{0};
    /// Enclosed fraction per cell (row-major ``iy * n_bins_x + ix``); cells
    /// with too few strong spots take a neighbour or ``overall``.
    std::vector<double> fraction;
    std::vector<std::size_t> n_spots;
    double overall{1.0};

    /// Fraction at pixel (``col``, ``row``); bilinear on a 2D grid, or
    /// linear along radial bins when ``n_bins_y == 1``.
    [[nodiscard]] double at(double col, double row) const;
};

/// Peak-box half-width by detector tile (from :class:`SpotExtentEstimator`).
struct HalfBoxMap {
    int n_bins_x{1};
    int n_bins_y{1};
    int detector_width{0};
    int detector_height{0};
    /// Row-major ``iy * n_bins_x + ix``; values are peak half-widths (px).
    std::vector<int> half_box;
    int fallback{3};

    /// Half-box at pixel (``col``, ``row``); ``fallback`` if the map is empty.
    [[nodiscard]] int at(double col, double row) const;
};

/// Spot σ (px) against distance from the beam centre.
///
/// Spot width grows with 2θ, and one detector tile spans a wide range of it
/// -- on thaumatin the innermost of 25 tiles holds every reflection from 20
/// to ~3 Å -- so a profile learned over a tile is too broad for the tile's
/// inner spots and too narrow for its outer ones. ``ΣIPR/ΣI`` read 1.35 at
/// 20-6 Å and 0.93 at 2.0-1.8 Å for exactly that reason. This is the curve
/// a profile has to be rescaled along (COMPARISON_PLAN §2.6 item 6).
struct RadialSigmaMap {
    double beam_col{0.0};
    double beam_row{0.0};
    double r_max{0.0};  ///< Outer edge of the last bin (px).
    /// Mean σ (px) per equal-width radius bin; ``<= 0`` where unmeasured.
    std::vector<double> sigma;
    /// Detector-wide mean σ (px): the reference width, fixed for a run.
    double sigma_overall{0.0};
    /// Bins that held enough strong spots to be measured; the rest were
    /// extrapolated along a line through the outer half of those.
    int n_measured{0};

    /// σ (px) at pixel (``col``, ``row``): linear between bin centres, the
    /// nearest populated bin past the ends, ``sigma_overall`` if the curve
    /// holds nothing.
    [[nodiscard]] double at(double col, double row) const;
    [[nodiscard]] bool empty() const {
        return sigma.empty() || !(sigma_overall > 0.0);
    }
};

/// MOSFLM MEAS-inspired measurement-box / background / overlap controls.
///
/// Mirrors the SEPARATION keyword and a simplified BGREJECT / OVERLAP contract
/// from amalgamation ``MEAS``. Peak/background are concentric squares;
/// overlapped neighbours are excluded from the background rim. Background is
/// a tilted plane (EVAL), not a flat mean.
struct MeasurementBoxSettings {
    /// MOSFLM ``SEPARATION`` in millimetres (scanner X / Y).
    double separation_x_mm{0.57};
    double separation_y_mm{0.57};
    /// If >= 0, overrides the peak half-width derived from SEPARATION.
    int peak_half_px{-1};
    /// Optional per-region peak half-width; when set, each spot uses its
    /// detector tile (``peak_half_px`` is the global fallback).
    std::optional<HalfBoxMap> half_box_map{};
    /// Detector gain for counting-stats variance (INIT-lite / header).
    double detector_gain{1.0};
    /// Background rim thickness outside the peak square (pixels).
    int bg_rim_px{2};
    /// Iterative background outlier clip on plane residuals; 0 disables.
    double bg_reject_nsigma{3.0};
    /// Spots closer than SEPARATION are flagged overlapped; their peak
    /// footprints are excluded from each other's background.
    bool mark_overlaps{true};
    /// If true, overlapped spots are still integrated (``ok`` may stay true)
    /// but ``IntegratedReflection::overlapped`` is set.
    bool integrate_overlaps{true};
    /// Use tilted ``BackgroundPlane`` (default); false → flat mean of rim.
    bool use_bg_plane{true};
    /// Local COM refine of predicted (col,row) before integrate.
    bool refine_centroid{true};
    /// Half-window (px) for COM refine around the predicted pixel.
    int centroid_half_px{3};
    /// Cap on COM shift from prediction (px).
    double centroid_max_shift_px{2.0};
    /// Optional INIT/DEFPIX-lite trusted mask (row-major, 1=ok). Null = all.
    ///
    /// Shared, not owned: the mask is one buffer per (panel, geometry,
    /// resolution, DEFPIX) combination and every frame in a chunk wants the
    /// same one. Holding it by value copied 18.1 MB per frame per thread on
    /// an Eiger 16M, for a buffer no consumer mutates -- every one of them
    /// reads it through a `const std::vector<std::uint8_t>*`.
    ///
    /// This is a memory fix, not a speed fix: it cut peak RSS 2650 -> 2276
    /// MB (-14%) on a 100-frame run, while an interleaved A/B put the wall
    /// time within 0.5%, inside noise.
    std::shared_ptr<const std::vector<std::uint8_t>> trusted_mask{};
    int trusted_width{0};
    /// DEFPIX mask (row-major, 1 = ok, ``trusted_width`` wide). Masked peak
    /// pixels are skipped; the spot is omitted only when no valid peak
    /// pixel remains.
    std::shared_ptr<const std::vector<std::uint8_t>> defpix_mask{};
    /// Smallest fraction of the peak box that must be unmasked for the slice
    /// to be kept and measured by the profile column alone. At 1.0 a single
    /// masked peak pixel omits the slice, which is the historical
    /// MOSFLM-strict behaviour and the default until the lever is measured.
    /// Below 1.0 the clipped box is kept with
    /// :attr:`MeasObservation::summation_invalid` set.
    double min_valid_peak_frac{1.0};
    /// Aperture correction: intensities are divided by the fraction of the
    /// spot's flux the peak box encloses at that position (unset: none).
    std::optional<ApertureMap> aperture{};
};

/// Extra fields filled by :class:`MeasIntegrator`.
struct MeasObservation : IntegratedReflection {
    /// Background-subtracted peak centroid in image pixels (column, row);
    /// NaN unless the spot has summation I/σ ≥ 3. With
    /// ``mosflm_detector_axes`` these equal MOSFLM ``XDET``/``YDET``.
    double xobs_px{std::numeric_limits<double>::quiet_NaN()};
    double yobs_px{std::numeric_limits<double>::quiet_NaN()};
    bool overlapped{false};
    /// Peak pixels that were masked (DEFPIX-untrusted or −1).
    ///
    /// A masked peak pixel used to force ``!ok``, which omitted the slice
    /// before either integrator saw it. On an Eiger that is a module-gap
    /// cull: 9.1% of thaumatin's predicted slices, 1.04 M of them, all on
    /// the gap bands (``doc/PL_XDS_PAIRED_PLAN_20261206.md`` §2). Summation
    /// genuinely cannot measure such a box, but the profile fit can -- it
    /// fits over the valid pixels and rescales by ΣP/ΣP²|valid -- so the box
    /// is now kept when the valid fraction clears
    /// :attr:`MeasurementBoxSettings::min_valid_peak_frac`, with
    /// :attr:`summation_invalid` set to say the summation column is not
    /// usable for it.
    int n_masked{0};
    /// Peak pixels actually summed (not masked, not overloaded).
    int n_valid_peak{0};
    /// Set when the box is clipped enough that only the profile column is
    /// trustworthy. ``ok`` stays true: the slice is measurable, just not by
    /// summation.
    bool summation_invalid{false};
    int n_overload{0};
    int n_bg_rejected{0};
    int box_half_px{0};
    double bg_a{0.0};
    double bg_b{0.0};
    double bg_c{0.0};
    /// :attr:`BackgroundPlane::rms` of the plane above.
    double bg_rms{0.0};
};

/// Intensity-weighted COM refine of predicted pixel; capped shift.
void refine_centroid_com(
    const image::DiffractionImage& image,
    int& col,
    int& row,
    int half,
    double max_shift_px
);

/// Spot extent from :func:`estimate_spot_extent`.
struct SpotExtent {
    int half_x{0};       ///< Peak-region half-width along columns (px).
    int half_y{0};       ///< Peak-region half-width along rows (px).
    double sigma_x{0.0};  ///< Second-moment σ of the average spot (px).
    double sigma_y{0.0};
    std::size_t n_spots{0};
    /// Peak-box half-width to integrate with: ⌈2·mean(σ)⌉ + 1 px.
    int half_box{0};
    /// Largest regional half-box (detector-corner σ); 0 if no grid.
    int half_box_max{0};
    /// Largest regional mean(σ) in px; 0 if no grid.
    double sigma_max{0.0};
};

/**
 * Peak-region size from the image, as MOSFLM (measurement-box / raster
 * optimisation from the average strong-spot profile) and XDS (spot size
 * from strong reflections) do, instead of from SEPARATION.
 *
 * Strong spots near ``centres_px`` (column, row) are re-centred on their
 * 3×3 maximum, background-subtracted (window median), normalised and
 * averaged over ±``window_half``. The peak region is the 4-connected area
 * around the centre where that average is ≥ ``threshold_frac`` of its peak
 * (20% ≈ 1.8σ for a Gaussian; on CCP4 insulin this gave ipmosflm's peak
 * size and the best agreement with it, where 3% added background noise);
 * its extent gives ``half_x``/``half_y`` and its second moments
 * ``sigma_x``/``sigma_y``; ``half_box`` = ⌈2·mean(σ)⌉ + 1 px is the box to
 * integrate with. Pixels nearer another predicted spot are masked out.
 * Neighbours sit at varying offsets, so they blur into the average's
 * background rather than joining the region.
 *
 * :param image: Frame to measure.
 * :param centres_px: Predicted spot centres (column, row).
 * :param window_half: Half-size of the averaging window (px).
 * :param min_snr: 3×3 peak signal / noise needed to use a spot.
 * :param threshold_frac: Peak-region threshold as a fraction of the peak.
 * :param min_spots: Fewer strong spots → no estimate.
 * :return: The extent, or ``std::nullopt``.
 */
[[nodiscard]] std::optional<SpotExtent> estimate_spot_extent(
    const image::DiffractionImage& image,
    const std::vector<std::pair<double, double>>& centres_px,
    int window_half = 15,
    double min_snr = 10.0,
    double threshold_frac = 0.2,
    std::size_t min_spots = 20
);

/// :func:`estimate_spot_extent` over several frames, one at a time (one
/// 0.15° Eiger frame has too few strong spots away from the beam, and
/// holding many frames costs ~70 MB each).
class SpotExtentEstimator {
public:
    explicit SpotExtentEstimator(
        int window_half = 15,
        double min_snr = 10.0,
        double threshold_frac = 0.2,
        std::size_t min_spots = 20
    );
    /// Add one frame's strong spots near ``centres_px`` (column, row). Pixels nearer another predicted
    /// spot (in ``centres_px`` or ``others``) are left out of a spot's
    /// average, so neighbours cannot inflate the box.
    void add(
        const image::DiffractionImage& image,
        const std::vector<std::pair<double, double>>& centres_px,
        const std::vector<std::pair<double, double>>* others = nullptr
    );
    /// Extent so far, or ``std::nullopt`` if too few strong spots.
    [[nodiscard]] std::optional<SpotExtent> result() const;
    /// Bin the spots by distance from this axis line (before :meth:`add`), for :meth:`aperture`.
    void set_axis(const RotationAxisLine& axis, int width, int height);
    /// Also bin spots onto an ``nx`` × ``ny`` detector grid for a 2D aperture
    /// surface and regional σ (call after :meth:`set_axis`).
    void set_grid(int nx, int ny, int width, int height);
    /// Also bin spots by distance from the beam centre (px), for
    /// :meth:`sigma_radial` (call before :meth:`add`).
    void set_beam_radial(double beam_col, double beam_row, int nbins, double r_max);
    /// Spot σ against distance from the beam centre; ``std::nullopt`` unless
    /// :meth:`set_beam_radial` was called and enough strong spots arrived.
    [[nodiscard]] std::optional<RadialSigmaMap> sigma_radial() const;
    /// Fraction of the flux a ±``half_box`` box encloses. Uses the 2D grid
    /// when set, otherwise radial bins from the rotation axis. The total is
    /// the average spot summed to ``window_half − 3`` px (the ring beyond is
    /// its background). ``std::nullopt`` if too few strong spots.
    [[nodiscard]] std::optional<ApertureMap> aperture(int half_box) const;
    /// Like :meth:`aperture`, but each detector tile uses its own peak
    /// half-box so the correction matches per-spot integrate sizing.
    [[nodiscard]] std::optional<ApertureMap> aperture(
        const HalfBoxMap& half_boxes
    ) const;
    /// Peak half-box per detector tile (same grid as :meth:`set_grid`).
    [[nodiscard]] std::optional<HalfBoxMap> half_box_map() const;
    /// Fill the unsampled tiles of :meth:`half_box_map` by scaling the
    /// nearest measured tile along the beam-divergence gradient, instead of
    /// copying its value flat.
    ///
    /// The strong spots the map is built from sit at low resolution -- on
    /// thaumatin 1797 of them over 25 frames -- so the outer tiles are not
    /// sampled and inherit an inner tile's box unchanged, with no radial
    /// growth at all. An angular spread sigma_D subtends sigma_D * |r|
    /// perpendicular to the diffracted beam, and the detector is inclined to
    /// that beam by 2theta, so the radial footprint on the panel is
    /// sigma_D * |r| / cos(2theta) = sigma_D * |r|^2 / D. Only the ratio of
    /// that term between two tiles is used, so sigma_D itself cancels --
    /// which matters here, because PL's sigma_D is back-derived from the
    /// measured spot sigma by AUTOSIGMA and so carries no independent
    /// information about the box.
    ///
    /// Requires :meth:`set_beam_radial` for the beam centre. Passing a
    /// non-positive distance or pixel size leaves the flat copy in place.
    void set_divergence_gradient(double distance_mm, double pixel_mm);

private:
    struct Acc {
        std::vector<double> avg;  ///< Σ normalised values per cell.
        std::vector<double> cnt;  ///< Spots that owned each cell.
        std::size_t n{0};
    };
    [[nodiscard]] std::optional<SpotExtent> extent_of(const Acc& acc, std::size_t min_spots) const;
    int R_;
    double min_snr_;
    double threshold_frac_;
    std::size_t min_spots_;
    Acc all_;
    std::vector<Acc> bins_;  ///< Radial bins by distance from the axis.
    std::vector<Acc> grid_;  ///< ``ny_ * nx_`` detector tiles.
    std::vector<Acc> radial_;  ///< Equal-width bins of beam-centre radius.
    double rad_bx_{0.0};
    double rad_by_{0.0};
    double rad_max_{0.0};
    int nx_{0};
    int ny_{0};
    int det_w_{0};
    int det_h_{0};
    std::optional<RotationAxisLine> axis_;
    double max_distance_{1.0};
    /// Crystal-to-detector distance and pixel size for the divergence
    /// gradient; <= 0 keeps the historical flat fill.
    double div_distance_mm_{0.0};
    double div_pixel_mm_{0.0};
    [[nodiscard]] double enclosed_fraction(const Acc& acc, int half_box) const;
};

/// Random-access measurement boxes (MEAS science contract without the
/// Fortran stripe I/O buffer). Feeds PROCESS-style summation / profiles.
class MeasIntegrator {
public:
    [[nodiscard]] std::vector<MeasObservation> integrate(
        const IntegrationRequest& request,
        const MeasurementBoxSettings& box
    ) const;
};

}  // namespace mosflm::diffraction
