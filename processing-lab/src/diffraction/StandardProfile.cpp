#include "mosflm/diffraction/StandardProfile.hpp"

#include "mosflm/geometry/LabFrame.hpp"
#include "mosflm/geometry/ReflectionFrame.hpp"

#include "mosflm/diffraction/LpCorrection.hpp"
#include "mosflm/diffraction/ProfileShoebox.hpp"
#include "mosflm/geometry/LabFrame.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <tuple>
#include <utility>
#include <vector>

namespace mosflm::diffraction {
namespace {

inline std::int32_t pixel_at(
    const image::DiffractionImage& image,
    int col,
    int row
) {
    const int w = image.metadata.width;
    const int h = image.metadata.height;
    if (col < 0 || row < 0 || col >= w || row >= h) {
        return 0;
    }
    return image.pixels[static_cast<std::size_t>(row) * static_cast<std::size_t>(w) +
                        static_cast<std::size_t>(col)];
}

void to_pixel(
    const DetectorGeometry& detector,
    const IntegrationSettings& settings,
    double x_mm,
    double y_mm,
    int& col,
    int& row
) {
    if (settings.mosflm_detector_axes) {
        double xdet = 0.0;
        double ydet = 0.0;
        mosflm::cpp_mm_to_mosflm_xdet_yscale(
            x_mm,
            y_mm,
            settings.image_beam_x_mm,
            settings.image_beam_y_mm,
            detector.pixel_size_x_mm,
            detector.pixel_size_y_mm,
            detector.yscale,
            xdet,
            ydet
        );
        col = static_cast<int>(std::lround(xdet));
        row = static_cast<int>(std::lround(ydet));
        return;
    }
    SummationIntegrator::mm_to_image_pixel(detector, x_mm, y_mm, col, row);
}

/// Predicted spot centre in fractional image pixels (column, row).
void to_pixel_f(
    const DetectorGeometry& detector,
    const IntegrationSettings& settings,
    double x_mm,
    double y_mm,
    double& col,
    double& row
) {
    if (settings.mosflm_detector_axes) {
        mosflm::cpp_mm_to_mosflm_xdet_yscale(
            x_mm, y_mm, settings.image_beam_x_mm, settings.image_beam_y_mm,
            detector.pixel_size_x_mm, detector.pixel_size_y_mm, detector.yscale,
            col, row
        );
        return;
    }
    double xf = 0.0;
    double yf = 0.0;
    detector.mm_to_pixel(x_mm, y_mm, xf, yf);
    col = xf + 0.5 * detector.nfast;
    row = yf + 0.5 * detector.nslow;
}

/// Oversampled profile: value of a pixel (fraction of the spot volume) as a
/// function of that pixel centre's offset (px) from the predicted centre,
/// on a grid of ``s`` cells per pixel spanning ±(half + 0.5) px.
struct FineGrid {
    int half{0};
    int s{1};
    int side{1};  ///< Cells per row: (2·half + 1)·s.

    FineGrid(int h, int over) : half(h), s(std::max(over, 1)), side((2 * h + 1) * std::max(over, 1)) {}

    [[nodiscard]] std::size_t size() const {
        return static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    }
    /// Continuous cell coordinate of offset ``x`` (px).
    [[nodiscard]] double cell(double x) const {
        return (x + half + 0.5) * s - 0.5;
    }
    /// Bilinear sample of the profile (sum/w) at offset (x, y), skipping
    /// empty cells; negatives clipped (learned tails dip below 0).
    [[nodiscard]] double sample(const double* sum, const double* w, double x, double y) const {
        const double u = cell(x);
        const double t = cell(y);
        const int i0 = static_cast<int>(std::floor(u));
        const int j0 = static_cast<int>(std::floor(t));
        const double fu = u - i0;
        const double ft = t - j0;
        double acc = 0.0;
        double wsum = 0.0;
        for (int dj = 0; dj <= 1; ++dj) {
            for (int di = 0; di <= 1; ++di) {
                const int i = std::clamp(i0 + di, 0, side - 1);
                const int j = std::clamp(j0 + dj, 0, side - 1);
                const auto k = static_cast<std::size_t>(j * side + i);
                if (!(w[k] > 0.0)) {
                    continue;
                }
                const double wt = (di ? fu : 1.0 - fu) * (dj ? ft : 1.0 - ft);
                acc += wt * sum[k] / w[k];
                wsum += wt;
            }
        }
        return wsum > 0.0 ? std::max(acc / wsum, 0.0) : 0.0;
    }
};

int derive_peak_half(
    const DetectorGeometry& detector,
    const MeasurementBoxSettings& box
) {
    if (box.peak_half_px >= 0) {
        return box.peak_half_px;
    }
    // Match MeasIntegrator: when a regional map exists, size the profile
    // grid for the largest tile so corner spots are not truncated.
    if (box.half_box_map && !box.half_box_map->half_box.empty()) {
        int h = box.half_box_map->fallback;
        for (int v : box.half_box_map->half_box) {
            h = std::max(h, v);
        }
        return std::clamp(h, 2, 14);
    }
    const double px = std::max(detector.pixel_size_x_mm, 1e-9);
    const double py = std::max(detector.pixel_size_y_mm, 1e-9);
    const int hx = static_cast<int>(std::lround(0.5 * box.separation_x_mm / px));
    const int hy = static_cast<int>(std::lround(0.5 * box.separation_y_mm / py));
    return std::max(2, std::min(hx, hy));
}

int region_index(
    int col,
    int row,
    int width,
    int height,
    int n_bins_x,
    int n_bins_y
) {
    const int nx = std::max(1, n_bins_x);
    const int ny = std::max(1, n_bins_y);
    const int w = std::max(width, 1);
    const int h = std::max(height, 1);
    int ix = (col * nx) / w;
    int iy = (row * ny) / h;
    if (ix < 0) {
        ix = 0;
    }
    if (iy < 0) {
        iy = 0;
    }
    if (ix >= nx) {
        ix = nx - 1;
    }
    if (iy >= ny) {
        iy = ny - 1;
    }
    return iy * nx + ix;
}

}  // namespace

void ProfileAccumulator::add(const ProfileAccumulator& other) {
    if (other.empty()) {
        return;
    }
    if (empty() && region_sum.empty()) {
        *this = other;
        return;
    }
    if (other.half != half || other.grid_half != grid_half ||
        other.oversample != oversample ||
        other.n_bins_x != n_bins_x || other.n_bins_y != n_bins_y ||
        other.ref_sigma != ref_sigma ||
        other.radial_frame != radial_frame ||
        other.flux_weighted != flux_weighted ||
        other.region_sum.size() != region_sum.size() ||
        other.eps3_slabs != eps3_slabs ||
        other.slab_sum.size() != slab_sum.size() ||
        other.global_sum.size() != global_sum.size()) {
        return;
    }
    for (std::size_t k = 0; k < slab_sum.size(); ++k) {
        slab_sum[k] += other.slab_sum[k];
        slab_w[k] += other.slab_w[k];
    }
    for (std::size_t k = 0; k < slab_n.size(); ++k) {
        slab_n[k] += other.slab_n[k];
    }
    for (std::size_t k = 0; k < region_sum.size(); ++k) {
        region_sum[k] += other.region_sum[k];
        region_w[k] += other.region_w[k];
    }
    for (std::size_t r = 0; r < region_n.size(); ++r) {
        region_n[r] += other.region_n[r];
    }
    for (std::size_t k = 0; k < global_sum.size(); ++k) {
        global_sum[k] += other.global_sum[k];
        global_w[k] += other.global_w[k];
    }
    global_n += other.global_n;
}

std::vector<ProfileObservation> StandardProfileFitter::fit(
    const IntegrationRequest& request,
    const StandardProfileSettings& settings
) const {
    return fit(request, settings, nullptr);
}

std::vector<ProfileObservation> StandardProfileFitter::fit(
    const IntegrationRequest& request,
    const StandardProfileSettings& settings,
    ProfileAccumulator* learned
) const {
    IntegrationSettings iset_no_lp = request.settings;
    iset_no_lp.apply_lp = false;
    const IntegrationRequest ireq_meas{
        request.image, request.detector, request.reflections, iset_no_lp
    };
    const auto meas =
        MeasIntegrator{}.integrate(ireq_meas, settings.box);

    const auto& image = request.image;
    const auto& detector = request.detector;
    const auto& predictions = request.reflections;
    const auto& iset = request.settings;
    const int n = static_cast<int>(predictions.size());
    std::vector<ProfileObservation> out;
    out.reserve(static_cast<std::size_t>(n));
    if (n == 0) {
        return out;
    }

    const int peak_half = derive_peak_half(detector, settings.box);
    const int rim = std::max(0, settings.box.bg_rim_px);
    const int outer = peak_half + rim;
    const int side = 2 * peak_half + 1;
    const int np = side * side;
    const int n_bins_x = std::max(1, settings.n_bins_x);
    const int n_bins_y = std::max(1, settings.n_bins_y);
    const int n_regions = n_bins_x * n_bins_y;

    // XDS-style: every spot is learned and fitted at its predicted
    // sub-pixel position (no per-spot re-centring), so positional scatter
    // blurs learners and fitted spots alike; the oversampled profile keeps
    // sharp spots from being fitted with a sub-pixel-averaged (broader)
    // shape. Integer centring read thaumatin's ~1 px Eiger spots 15% high
    // at low resolution and its weak high-resolution spots ~45% low.
    const int S = std::max(1, settings.oversample);

    // Width normalisation (``settings.width_norm``): learn and fit in units
    // of the local spot σ, so the grid holds one shape instead of one per
    // width. The reference σ and the grid extent must not move between
    // frames or the pooled learners would be incoherent, so both come from
    // a curve measured once for the run, never from this frame's spots.
    const auto* radial = settings.width_norm && settings.radial_sigma &&
                                 !settings.radial_sigma->empty()
                             ? &*settings.radial_sigma
                             : nullptr;
    double ref_sigma = 0.0;
    // The grid has to reach as far as the sharpest spot stretches its box in
    // normalised units, or ``FineGrid::sample`` would clamp that spot's rim
    // onto the edge cell and hand it a pedestal. Clamping the stretch bounds
    // the grid, and so the memory a pooled accumulator costs; a measured σ
    // curve stays well inside it.
    constexpr double kMaxStretch = 2.0;
    constexpr double kMinStretch = 0.5;
    const double gamma = std::clamp(settings.width_gamma, 0.0, 2.0);
    double max_scale = 1.0;
    if (radial != nullptr) {
        ref_sigma = radial->sigma_overall;
        for (const double sg : radial->sigma) {
            if (sg > 0.0) {
                max_scale =
                    std::max(max_scale, std::pow(ref_sigma / sg, gamma));
            }
        }
        max_scale = std::min(max_scale, kMaxStretch);
    }
    // A rotated square box reaches its corners, so the grid needs the
    // diagonal; without the margin ``FineGrid::sample`` would clamp those
    // corners onto the edge cells.
    const double rot_margin = settings.radial_frame ? std::sqrt(2.0) : 1.0;
    const int grid_half =
        radial != nullptr || settings.radial_frame
            ? static_cast<int>(std::ceil(
                  (static_cast<double>(peak_half) + 0.5) * max_scale * rot_margin
              ))
            : peak_half;
    const FineGrid grid(grid_half, S);
    const std::size_t nf = grid.size();

    std::vector<int> col(static_cast<std::size_t>(n));
    std::vector<int> row(static_cast<std::size_t>(n));
    std::vector<double> fx(static_cast<std::size_t>(n));
    std::vector<double> fy(static_cast<std::size_t>(n));
    std::vector<int> region(static_cast<std::size_t>(n));
    // Offsets are multiplied by this (1 unless width-normalised).
    std::vector<double> scl(static_cast<std::size_t>(n), 1.0);
    // ...then rotated by this (identity unless in the radial frame).
    std::vector<double> ca(static_cast<std::size_t>(n), 1.0);
    std::vector<double> sa(static_cast<std::size_t>(n), 0.0);
    double beam_col = 0.0;
    double beam_row = 0.0;
    if (settings.radial_frame) {
        to_pixel_f(detector, iset, 0.0, 0.0, beam_col, beam_row);
    }
    // Rings of 2θ (8° wide) after the tiles: spot size varies mainly with
    // radius, so a tile short of learners falls back to its ring before the
    // global profile (dominated by sharp low-angle spots).
    constexpr int kRings = 6;
    std::vector<int> ring(static_cast<std::size_t>(n));
    std::vector<int> ring_idx(static_cast<std::size_t>(n));
    const int n_slots = n_regions + kRings;

    // Stage C: the eps3 slab each slice falls in; -1 means "outside the
    // range, use the collapsed profile". The slab arrays carry one extra
    // slot past n_slots for the global profile.
    const int n_slabs = std::max(1, settings.eps3_slabs);
    const double eps3_slab = settings.eps3_slab_deg;
    const int n_slab_slots = n_slots + 1;
    const int global_slab_slot = n_slots;
    const Eigen::Vector3d spindle =
        spindle_axis_unit(settings.spindle_ay, settings.spindle_az);
    const double phi_mid =
        0.5 * (settings.scan_phi_start_deg + settings.scan_phi_end_deg);
    std::vector<int> slab(static_cast<std::size_t>(n), -1);
    for (int i = 0; i < n; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        double xc = 0.0;
        double yc = 0.0;
        to_pixel_f(detector, iset, predictions[ui].x_mm, predictions[ui].y_mm, xc, yc);
        col[ui] = static_cast<int>(std::lround(xc));
        row[ui] = static_cast<int>(std::lround(yc));
        fx[ui] = xc - col[ui];
        fy[ui] = yc - row[ui];
        region[ui] = region_index(
            col[ui], row[ui], image.metadata.width, image.metadata.height,
            n_bins_x, n_bins_y
        );
        if (radial != nullptr) {
            scl[ui] = std::clamp(
                std::pow(ref_sigma / std::max(radial->at(xc, yc), 0.1), gamma),
                kMinStretch, kMaxStretch
            );
        }
        if (settings.radial_frame) {
            const double rx = xc - beam_col;
            const double ry = yc - beam_row;
            const double rr = std::hypot(rx, ry);
            // Azimuth is undefined at the beam centre; those few 20 Å
            // reflections keep the lab frame.
            if (rr > 1.0) {
                ca[ui] = rx / rr;
                sa[ui] = ry / rr;
            }
        }
        const double tth = detector.two_theta_deg(predictions[ui].x_mm, predictions[ui].y_mm);
        ring_idx[ui] = std::clamp(static_cast<int>(tth / 8.0), 0, kRings - 1);
        ring[ui] = n_regions + ring_idx[ui];
        if (n_slabs > 1) {
            // eps3 = zeta * (phi_mid - phi_calc): where on its own rocking
            // curve this frame cuts the reflection, in the coordinate §8.5b
            // measured flat. Slices outside the slab range (|eps3| beyond
            // ~1.9 sigma) keep slab -1 and are fitted with the collapsed
            // profile, which is the pre-Stage-C behaviour.
            const double phic = predictions[ui].phi_calc_deg;
            if (std::isfinite(phic) && eps3_slab > 0.0) {
                const ReflectionFrame rf = reflection_frame(
                    detector, spindle, predictions[ui].x_mm, predictions[ui].y_mm
                );
                if (rf.ok && rf.zeta > 1e-6) {
                    const double eps3 = rf.zeta * (phi_mid - phic);
                    const int k = static_cast<int>(
                        std::lround(eps3 / eps3_slab)
                    ) + n_slabs / 2;
                    if (k >= 0 && k < n_slabs) {
                        slab[ui] = k;
                    }
                }
            }
        }
    }

    const double sep_x_px =
        settings.box.separation_x_mm / std::max(detector.pixel_size_x_mm, 1e-9);
    const double sep_y_px =
        settings.box.separation_y_mm / std::max(detector.pixel_size_y_mm, 1e-9);
    const double neigh_x = std::max(sep_x_px, static_cast<double>(2 * outer + 1));
    const double neigh_y = std::max(sep_y_px, static_cast<double>(2 * outer + 1));
    std::vector<std::vector<int>> neighbours(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            const double dx = static_cast<double>(
                col[static_cast<std::size_t>(i)] - col[static_cast<std::size_t>(j)]
            );
            const double dy = static_cast<double>(
                row[static_cast<std::size_t>(i)] - row[static_cast<std::size_t>(j)]
            );
            if (std::fabs(dx) < neigh_x && std::fabs(dy) < neigh_y) {
                neighbours[static_cast<std::size_t>(i)].push_back(j);
                neighbours[static_cast<std::size_t>(j)].push_back(i);
            }
        }
    }
    const auto* tmask =
        (!settings.box.trusted_mask || settings.box.trusted_mask->empty())
            ? nullptr
            : settings.box.trusted_mask.get();
    // The fit's valid-pixel test has to match the predicate MeasIntegrator
    // counts in ``n_masked`` -- DEFPIX-untrusted *and* raw < 0 -- not just
    // raw < 0. A DEFPIX-untrusted pixel can hold a perfectly ordinary
    // non-negative count, so testing only the sign lets it into the fit as
    // real data. It is invisible while MeasurementBox omits every box with a
    // masked peak pixel, and a live bug the moment that guard is relaxed.
    const auto* dmask = settings.box.defpix_mask ? settings.box.defpix_mask.get() : nullptr;
    const int mask_w = settings.box.trusted_width;
    const auto defpix_ok = [&](int c, int r) {
        if (dmask == nullptr || mask_w <= 0) {
            return true;
        }
        if (c < 0 || r < 0 || c >= mask_w) {
            return true;  // out of the mask's reach; pixel_at() guards bounds
        }
        const std::size_t k =
            static_cast<std::size_t>(r) * static_cast<std::size_t>(mask_w) +
            static_cast<std::size_t>(c);
        return k >= dmask->size() || (*dmask)[k] != 0;
    };
    const auto background = [&](int i) {
        std::vector<int> nc;
        std::vector<int> nr;
        for (int j : neighbours[static_cast<std::size_t>(i)]) {
            nc.push_back(col[static_cast<std::size_t>(j)]);
            nr.push_back(row[static_cast<std::size_t>(j)]);
        }
        return fit_background_plane(
            image, col[static_cast<std::size_t>(i)], row[static_cast<std::size_t>(i)],
            peak_half, outer, nc, nr, settings.box.bg_reject_nsigma, tmask,
            settings.box.trusted_width
        );
    };

    // Accumulate per-region + global oversampled profiles.
    std::vector<double> region_sum(static_cast<std::size_t>(n_slots) * nf, 0.0);
    std::vector<double> region_w(static_cast<std::size_t>(n_slots) * nf, 0.0);
    std::vector<int> region_nlearn(static_cast<std::size_t>(n_slots), 0);
    std::vector<double> global_sum(nf, 0.0);
    std::vector<double> global_w(nf, 0.0);
    int global_nlearn = 0;
    const std::size_t slab_cells =
        n_slabs > 1 ? static_cast<std::size_t>(n_slab_slots) *
                          static_cast<std::size_t>(n_slabs) * nf
                    : 0;
    std::vector<double> slab_sum(slab_cells, 0.0);
    std::vector<double> slab_w(slab_cells, 0.0);
    std::vector<int> slab_nlearn(
        n_slabs > 1 ? static_cast<std::size_t>(n_slab_slots) *
                          static_cast<std::size_t>(n_slabs)
                    : 0,
        0
    );

    constexpr std::size_t kNoSlab = static_cast<std::size_t>(-1);
    std::vector<double> local(static_cast<std::size_t>(np), 0.0);
    for (int i = 0; i < n; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        const auto& m = meas[ui];
        // Overloaded spots have clipped peaks: never learn shapes from them.
        if (!m.ok || m.sigma <= 0.0 || m.n_overload > 0) {
            continue;
        }
        if (m.intensity / m.sigma < settings.learn_min_isigi) {
            continue;
        }
        const BackgroundPlane bg = background(i);
        if (!bg.ok) {
            continue;
        }
        // Signed bg-subtracted values: clipping at 0 turns background noise
        // into a positive pedestal over the whole box, and a profile with a
        // pedestal over-reads sharp spots by ~1/(1 − pedestal fraction).
        // Each learner is normalised to unit volume (not its noisy maximum).
        double volume = 0.0;
        for (int dr = -peak_half; dr <= peak_half; ++dr) {
            for (int dc = -peak_half; dc <= peak_half; ++dc) {
                const double od = static_cast<double>(pixel_at(image, col[ui] + dc, row[ui] + dr));
                const double v = od - bg.at(static_cast<double>(dc), static_cast<double>(dr));
                local[static_cast<std::size_t>((dr + peak_half) * side + (dc + peak_half))] = v;
                volume += v;
            }
        }
        if (volume < 1.0) {
            continue;
        }
        const std::size_t base = static_cast<std::size_t>(region[ui]) * nf;
        const std::size_t rbase = static_cast<std::size_t>(ring[ui]) * nf;
        const auto slab_base = [&](int slot) {
            return (static_cast<std::size_t>(slot) *
                        static_cast<std::size_t>(n_slabs) +
                    static_cast<std::size_t>(slab[ui])) *
                   nf;
        };
        const std::size_t sbase =
            slab[ui] >= 0 ? slab_base(region[ui]) : kNoSlab;
        const std::size_t sbase_ring =
            slab[ui] >= 0 ? slab_base(ring[ui]) : kNoSlab;
        const std::size_t sbase_glob =
            slab[ui] >= 0 ? slab_base(global_slab_slot) : kNoSlab;
        for (int dr = -peak_half; dr <= peak_half; ++dr) {
            for (int dc = -peak_half; dc <= peak_half; ++dc) {
                // Normalising the offsets shrinks a broad spot's footprint
                // in cells, so its per-pixel share of a unit volume is
                // 1/(σx·σy) of the shape value there: undo that, or the
                // outer cells -- which only sharp spots reach -- would read
                // high and the pooled shape would grow a tail.
                //
                // ``flux_weighted`` decides what the cell average *is*.
                // Dividing each learner by its own volume here and taking an
                // unweighted mean -- the original -- is biased: a weak
                // learner over a small noisy volume is a flat, noisy pattern
                // that counts for as much as a strong one, so the pooled
                // shape comes out too broad, and a profile broader than the
                // spot reads it high. Measured on thaumatin's central tile,
                // the profile read its *own learners* 9.7% high, its peak
                // 20% below their flux-weighted shape and its tails 20-25%
                // above. Accumulating ``Σ(od − bg)`` against ``Σvolume`` is
                // the unbiased estimator (COMPARISON_PLAN §2.6 item 16).
                const double raw_v =
                    local[static_cast<std::size_t>((dr + peak_half) * side + (dc + peak_half))] /
                    (scl[ui] * scl[ui]);
                const double v =
                    settings.flux_weighted ? raw_v : raw_v / volume;
                const double wnorm = settings.flux_weighted ? volume : 1.0;
                const double px = (dc - fx[ui]) * scl[ui];
                const double py = (dr - fy[ui]) * scl[ui];
                const double x = ca[ui] * px + sa[ui] * py;
                const double y = ca[ui] * py - sa[ui] * px;
                // Region and global grids share the splat weights.
                const double u = grid.cell(x);
                const double t = grid.cell(y);
                const int i0 = static_cast<int>(std::floor(u));
                const int j0 = static_cast<int>(std::floor(t));
                for (int dj = 0; dj <= 1; ++dj) {
                    for (int di = 0; di <= 1; ++di) {
                        const int ci = i0 + di;
                        const int cj = j0 + dj;
                        if (ci < 0 || cj < 0 || ci >= grid.side || cj >= grid.side) {
                            continue;
                        }
                        const double wt = (di ? u - i0 : 1.0 - (u - i0)) *
                                          (dj ? t - j0 : 1.0 - (t - j0));
                        const auto k = static_cast<std::size_t>(cj * grid.side + ci);
                        region_sum[base + k] += wt * v;
                        region_w[base + k] += wt * wnorm;
                        region_sum[rbase + k] += wt * v;
                        region_w[rbase + k] += wt * wnorm;
                        global_sum[k] += wt * v;
                        global_w[k] += wt * wnorm;
                        if (sbase != kNoSlab) {
                            slab_sum[sbase + k] += wt * v;
                            slab_w[sbase + k] += wt * wnorm;
                            slab_sum[sbase_ring + k] += wt * v;
                            slab_w[sbase_ring + k] += wt * wnorm;
                            slab_sum[sbase_glob + k] += wt * v;
                            slab_w[sbase_glob + k] += wt * wnorm;
                        }
                    }
                }
            }
        }
        ++region_nlearn[static_cast<std::size_t>(region[ui])];
        ++region_nlearn[static_cast<std::size_t>(ring[ui])];
        ++global_nlearn;
        if (slab[ui] >= 0) {
            const auto sn = [&](int slot) {
                return static_cast<std::size_t>(slot) *
                           static_cast<std::size_t>(n_slabs) +
                       static_cast<std::size_t>(slab[ui]);
            };
            ++slab_nlearn[sn(region[ui])];
            ++slab_nlearn[sn(ring[ui])];
            ++slab_nlearn[sn(global_slab_slot)];
        }
    }

    if (learned != nullptr) {
        learned->half = peak_half;
        learned->grid_half = grid_half;
        learned->ref_sigma = ref_sigma;
        learned->radial_frame = settings.radial_frame;
        learned->flux_weighted = settings.flux_weighted;
        learned->oversample = S;
        learned->n_bins_x = n_bins_x;
        learned->n_bins_y = n_bins_y;
        learned->region_sum = region_sum;
        learned->region_w = region_w;
        learned->region_n = region_nlearn;
        learned->global_sum = global_sum;
        learned->global_w = global_w;
        learned->global_n = global_nlearn;
        learned->eps3_slabs = n_slabs;
        learned->slab_sum = slab_sum;
        learned->slab_w = slab_w;
        learned->slab_n = slab_nlearn;
    }
    // Pool learners from earlier frames (same peak size, sampling, tiling).
    if (const auto& prior = settings.prior;
        prior && !prior->empty() && prior->half == peak_half &&
        prior->grid_half == grid_half && prior->oversample == S &&
        prior->ref_sigma == ref_sigma &&
        prior->radial_frame == settings.radial_frame &&
        prior->flux_weighted == settings.flux_weighted &&
        prior->n_bins_x == n_bins_x && prior->n_bins_y == n_bins_y &&
        prior->region_sum.size() == region_sum.size()) {
        for (std::size_t k = 0; k < region_sum.size(); ++k) {
            region_sum[k] += prior->region_sum[k];
            region_w[k] += prior->region_w[k];
        }
        for (int r = 0; r < n_slots; ++r) {
            region_nlearn[static_cast<std::size_t>(r)] += prior->region_n[static_cast<std::size_t>(r)];
        }
        for (std::size_t k = 0; k < nf; ++k) {
            global_sum[k] += prior->global_sum[k];
            global_w[k] += prior->global_w[k];
        }
        global_nlearn += prior->global_n;
        if (n_slabs > 1 && prior->eps3_slabs == n_slabs &&
            prior->slab_sum.size() == slab_sum.size()) {
            for (std::size_t k = 0; k < slab_sum.size(); ++k) {
                slab_sum[k] += prior->slab_sum[k];
                slab_w[k] += prior->slab_w[k];
            }
            for (std::size_t k = 0; k < slab_nlearn.size(); ++k) {
                slab_nlearn[k] += prior->slab_n[k];
            }
        }
    }

    // Oversampling needs ~S² more learners than an integer-pixel profile to
    // fill every cell; regions short of that use the global profile, and a
    // Gaussian seed stands in until enough learners exist at all.
    const int min_fine = std::max(settings.min_learners, settings.min_learners * S * S / 4);
    std::vector<double> seed_sum;
    std::vector<double> seed_w;
    if (global_nlearn < min_fine) {
        seed_sum.assign(nf, 0.0);
        seed_w.assign(nf, 1.0);
        // In normalised units the shape has σ = the reference σ by
        // construction, so seed with that rather than the generic default.
        const double sg = radial != nullptr
                              ? std::max(ref_sigma, 0.3)
                              : std::max(settings.fallback_sigma_px, 0.3);
        for (int j = 0; j < grid.side; ++j) {
            for (int ci = 0; ci < grid.side; ++ci) {
                const double x = (ci + 0.5) / S - grid_half - 0.5;
                const double y = (j + 0.5) / S - grid_half - 0.5;
                seed_sum[static_cast<std::size_t>(j * grid.side + ci)] =
                    std::exp(-(x * x + y * y) / (2.0 * sg * sg)) /
                    (2.0 * 3.14159265358979323846 * sg * sg);
            }
        }
    }
    std::vector<double> P(static_cast<std::size_t>(np));

    for (int i = 0; i < n; ++i) {
        const auto ui = static_cast<std::size_t>(i);
        ProfileObservation obs;
        static_cast<MeasObservation&>(obs) = meas[ui];
        obs.summation_intensity = obs.intensity;
        obs.summation_sigma = obs.sigma;
        obs.profile_region = region[ui];

        if (!obs.ok) {
            out.push_back(obs);
            continue;
        }
        const int c0 = col[ui];
        const int r0 = row[ui];
        const int reg = region[ui];
        const std::vector<double>* psum = &global_sum;
        const std::vector<double>* pw = &global_w;
        std::size_t off = 0;
        ProfileSource source = ProfileSource::Global;
        int nlearn = global_nlearn;
        if (global_nlearn < min_fine) {
            psum = &seed_sum;
            pw = &seed_w;
            source = ProfileSource::Seed;
            nlearn = global_nlearn;
        } else if (region_nlearn[static_cast<std::size_t>(reg)] >= min_fine) {
            psum = &region_sum;
            pw = &region_w;
            off = static_cast<std::size_t>(reg) * nf;
            source = ProfileSource::Local;
            nlearn = region_nlearn[static_cast<std::size_t>(reg)];
        } else if (region_nlearn[static_cast<std::size_t>(ring[ui])] >= min_fine) {
            psum = &region_sum;
            pw = &region_w;
            off = static_cast<std::size_t>(ring[ui]) * nf;
            source = ProfileSource::Ring;
            nlearn = region_nlearn[static_cast<std::size_t>(ring[ui])];
        } else {
            // Nearest populated 2θ ring before the global profile.
            //
            // Beyond ~1.8 Å learners all but run out on thaumatin (at
            // learn_min_isigi = 3 the rate is 1.57 per frame at 1.65-1.50 Å,
            // 0.14 at 1.50-1.40 Å and 0.01 past 1.4 Å, against the 32 a
            // slot needs), so those reflections used to be fitted
            // with the global profile, which averages ~3.5 Å spots and is
            // far too broad for them: ΣIPR/ΣI read 0.815 at 1.4-1.3 Å. The
            // adjacent ring is the closest shape anyone has actually
            // measured, so prefer it over the whole-detector average
            // (COMPARISON_PLAN Stage 4 step 1).
            int best = -1;
            for (int d = 1; d < kRings && best < 0; ++d) {
                for (const int cand : {ring_idx[ui] - d, ring_idx[ui] + d}) {
                    if (cand < 0 || cand >= kRings) {
                        continue;
                    }
                    const auto slot = static_cast<std::size_t>(
                        n_regions + cand
                    );
                    if (region_nlearn[slot] >= min_fine) {
                        best = static_cast<int>(slot);
                        break;
                    }
                }
            }
            if (best >= 0) {
                psum = &region_sum;
                pw = &region_w;
                off = static_cast<std::size_t>(best) * nf;
                source = ProfileSource::NearestRing;
                nlearn = region_nlearn[static_cast<std::size_t>(best)];
            }
        }
        // Stage C: within the slot already chosen, prefer the shape learned
        // at this slice's own point on the rocking curve. Slot *selection* is
        // untouched, so a thin slab or an out-of-range slice falls back to
        // exactly the pre-Stage-C profile rather than to a different tile.
        if (n_slabs > 1 && slab[ui] >= 0 && source != ProfileSource::Seed) {
            int slab_slot = global_slab_slot;
            switch (source) {
                case ProfileSource::Local:
                    slab_slot = reg;
                    break;
                case ProfileSource::Ring:
                    slab_slot = ring[ui];
                    break;
                case ProfileSource::NearestRing:
                    slab_slot = static_cast<int>(off / nf);
                    break;
                default:
                    slab_slot = global_slab_slot;
                    break;
            }
            const auto sidx = static_cast<std::size_t>(slab_slot) *
                                  static_cast<std::size_t>(n_slabs) +
                              static_cast<std::size_t>(slab[ui]);
            if (slab_nlearn[sidx] >= min_fine) {
                psum = &slab_sum;
                pw = &slab_w;
                off = sidx * nf;
                nlearn = slab_nlearn[sidx];
            }
        }
        obs.profile_source = source;
        obs.profile_nlearn = nlearn;
        const double* rs = psum->data() + off;
        const double* rw = pw->data() + off;
        double pr3 = 0.0;
        double pr4 = 0.0;
        for (int dr = -peak_half; dr <= peak_half; ++dr) {
            for (int dc = -peak_half; dc <= peak_half; ++dc) {
                const double px = (dc - fx[ui]) * scl[ui];
                const double py = (dr - fy[ui]) * scl[ui];
                const double v = grid.sample(
                    rs, rw, ca[ui] * px + sa[ui] * py, ca[ui] * py - sa[ui] * px
                );
                P[static_cast<std::size_t>((dr + peak_half) * side + (dc + peak_half))] = v;
                pr3 += v;
                pr4 += v * v;
            }
        }

        const BackgroundPlane bg = background(i);
        obs.bg_a = bg.a;
        obs.bg_b = bg.b;
        obs.bg_c = bg.c;
        obs.bg_rms = bg.rms;
        if (!bg.ok || pr4 < 1e-18) {
            obs.profile_ok = false;
            out.push_back(obs);
            continue;
        }

        // Least-squares profile fit over valid pixels only: overloaded
        // (−2) pixels are skipped, so saturated spots are recovered from
        // their unsaturated wings (MOSFLM profile-fitted overloads).
        double numer = 0.0;
        double pr4_valid = 0.0;
        double p_valid = 0.0;   // Σ P
        double p2b_valid = 0.0; // Σ P² b
        double p3_valid = 0.0;  // Σ P³
        double bg_under = 0.0;
        int n_peak = 0;
        for (int dr = -peak_half; dr <= peak_half; ++dr) {
            for (int dc = -peak_half; dc <= peak_half; ++dc) {
                const std::int32_t raw = pixel_at(image, c0 + dc, r0 + dr);
                const double b = bg.a * static_cast<double>(dc) +
                                 bg.b * static_cast<double>(dr) + bg.c;
                // Background plane under the peak (for Poisson σ model).
                bg_under += b;
                ++n_peak;
                if (raw < 0 || !defpix_ok(c0 + dc, r0 + dr)) {
                    continue;
                }
                const double Pk = P[static_cast<std::size_t>((dr + peak_half) * side + (dc + peak_half))];
                numer += Pk * (static_cast<double>(raw) - b);
                pr4_valid += Pk * Pk;
                p_valid += Pk;
                p2b_valid += Pk * Pk * std::max(b, 0.0);
                p3_valid += Pk * Pk * Pk;
            }
        }
        if (pr4_valid < 1e-18) {
            obs.profile_ok = false;
            obs.profile_pr3 = pr3;
            obs.profile_p_valid = p_valid;
            obs.profile_pr4_valid = pr4_valid;
            out.push_back(obs);
            continue;
        }
        obs.profile_pr3 = pr3;
        obs.profile_p_valid = p_valid;
        obs.profile_pr4_valid = pr4_valid;
        // I = k·ΣP: the volume inside the box of a profile normalised to the
        // whole spot (≈1 unless the box truncates it at this offset).
        // Full-box pr3 is historical MOSFLM; p_valid was gated on held-out
        // mate proxy (processing_20261206_212122) and did not improve IPR
        // vs I (Δ +0.057→+0.062 overall; low-res flat), so not adopted.
        const double volume = pr3;
        const double iprf = numer * volume / pr4_valid;
        obs.profile_intensity = iprf;
        // Poisson variance of the weighted LS fit (model pixel b + k·P):
        //   var(k) = Σ P² (b + k P) / (Σ P²)²,   I = k · ΣP
        // plus the error of the background estimate (mean over n_bg rim
        // pixels) propagated through the fit: δk = −δb · ΣP / ΣP².
        const double bg_mean =
            (n_peak > 0) ? (bg_under / static_cast<double>(n_peak)) : 0.0;
        const int n_bg = std::max(1, obs.npix_bg);
        // Signed k keeps E[var] unbiased for weak spots; max(k, 0) overstates
        // σ when the true I is ~0.
        const double k_fit = numer / pr4_valid;
        // A negative k from a weak fluctuation must not cancel the
        // background term and drive var to the 1e-6 floor (SIGIPR then
        // reads as a few percent of SIGI).
        const double var_k_peak =
            std::max(p2b_valid + std::max(k_fit, 0.0) * p3_valid, 0.0) /
            (pr4_valid * pr4_valid);
        const double dk_db = p_valid / pr4_valid;
        const double var_k_bg =
            dk_db * dk_db * std::fabs(bg_mean) / static_cast<double>(n_bg);
        double var = volume * volume * (var_k_peak + var_k_bg);
        // No unit floor: a sparse Eiger slice can have var < 1, and partial
        // slices are summed (≈7 per reflection), so a floor of 1 per slice
        // inflates σ of weak reflections. Keep σ > 0 only.
        var = std::max(var, 1e-6);
        obs.profile_sigma = std::sqrt(var);
        // MOSFLM PKRATIO = √(PEAKVAR / VARTOT), PEAKVAR = Σ (od − model)²
        // on valid peak pixels, VARTOT = |background under the peak| + |I|.
        // Gain and the instrument-error term are 1 and 0 (photon counts).
        double peakvar = 0.0;
        double bg_valid = 0.0;
        for (int dr = -peak_half; dr <= peak_half; ++dr) {
            for (int dc = -peak_half; dc <= peak_half; ++dc) {
                const std::int32_t raw = pixel_at(image, c0 + dc, r0 + dr);
                if (raw < 0) {
                    continue;
                }
                const double Pk = P[static_cast<std::size_t>(
                    (dr + peak_half) * side + (dc + peak_half)
                )];
                const double b = bg.a * static_cast<double>(dc) +
                                 bg.b * static_cast<double>(dr) + bg.c;
                const double delta =
                    static_cast<double>(raw) - (b + k_fit * Pk);
                peakvar += delta * delta;
                bg_valid += b;
            }
        }
        const double vartot = std::max(
            1.0, std::fabs(bg_valid) + std::fabs(obs.summation_intensity)
        );
        obs.profile_gof = std::sqrt(peakvar / vartot);
        obs.pkratio =
            std::fabs(obs.summation_intensity - iprf) /
            std::max(std::fabs(iprf), 1.0);
        obs.profile_ok = true;
        if (settings.shoebox_collector != nullptr) {
            ProfileShoeboxRecord box;
            box.h = obs.h;
            box.k = obs.k;
            box.l = obs.l;
            box.batch = settings.shoebox_batch;
            box.peak_frame = settings.shoebox_batch;
            box.x_mm = obs.x_mm;
            box.y_mm = obs.y_mm;
            box.xobs_px = obs.xobs_px;
            box.yobs_px = obs.yobs_px;
            box.col0 = c0;
            box.row0 = r0;
            box.side = side;
            box.I = obs.summation_intensity;
            box.SIGI = obs.summation_sigma;
            box.IPR = obs.profile_intensity;
            box.SIGIPR = obs.profile_sigma;
            box.source = source;
            box.nlearn = nlearn;
            box.gof = obs.profile_gof;
            box.pkratio = obs.pkratio;
            box.bg_a = bg.a;
            box.bg_b = bg.b;
            box.bg_c = bg.c;
            box.bg_rms = bg.rms;
            box.k_fit = k_fit;
            box.volume = volume;
            box.n_masked = obs.n_masked;
            box.n_overload = obs.n_overload;
            box.profile_ok = true;
            box.summation_invalid = obs.summation_invalid;
            if (ui < predictions.size()) {
                box.fraction = predictions[ui].fraction;
                box.phi_deg = predictions[ui].phi_calc_deg;
                if (!std::isfinite(box.phi_deg)) {
                    box.phi_deg = 0.5 * (predictions[ui].phi_begin_deg +
                                         predictions[ui].phi_end_deg);
                }
            }
            const std::size_t npix = static_cast<std::size_t>(side * side);
            box.D.resize(npix);
            box.mask.resize(npix);
            box.P.resize(npix);
            for (int dr = -peak_half; dr <= peak_half; ++dr) {
                for (int dc = -peak_half; dc <= peak_half; ++dc) {
                    const std::size_t j = static_cast<std::size_t>(
                        (dr + peak_half) * side + (dc + peak_half)
                    );
                    const std::int32_t raw = pixel_at(image, c0 + dc, r0 + dr);
                    box.D[j] = static_cast<float>(raw);
                    box.P[j] = static_cast<float>(P[j]);
                    const bool ok_px = raw >= 0 && defpix_ok(c0 + dc, r0 + dr);
                    box.mask[j] = ok_px ? 1 : 0;
                }
            }
            (void)settings.shoebox_collector->try_add(std::move(box));
        }
        if (settings.prefer_profile &&
            obs.pkratio <= settings.max_pkratio_for_profile) {
            obs.intensity = obs.profile_intensity;
            obs.sigma = obs.profile_sigma;
        }
        if (iset.apply_lp) {
            const double rho = iset.polarization_fraction;
            apply_lp_inplace(
                detector, obs.x_mm, obs.y_mm, obs.intensity, obs.sigma, rho
            );
            apply_lp_inplace(
                detector, obs.x_mm, obs.y_mm, obs.profile_intensity,
                obs.profile_sigma, rho
            );
            apply_lp_inplace(
                detector, obs.x_mm, obs.y_mm, obs.summation_intensity,
                obs.summation_sigma, rho
            );
        }
        out.push_back(obs);
    }
    return out;
}

}  // namespace mosflm::diffraction
