#include "mosflm/diffraction/ProcessPipeline.hpp"

#include "mosflm/diffraction/LpCorrection.hpp"
#include "mosflm/geometry/LabFrame.hpp"
#include "mosflm/geometry/ReflectionFrame.hpp"
#include "mosflm/util/StageAccount.hpp"

#include <algorithm>
#include <ostream>
#include <numeric>
#include <iomanip>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <sstream>
#include <string>

namespace mosflm::diffraction {
namespace {

/// F77 IGFLAG / IBAD bit mask (WRMTZ write policy). Aimless rejects FLAG
/// bits 1, 2, 4, 8, 16 and 32 (only); any other bit is kept.
constexpr int kIbadBgratio = 1;
constexpr int kIbadPkratio = 2;
/// Set when the profile intensity is below −5σ (MOSFLM
/// ``ISPOTPRO < -5*ISIGPRO``). A merely negative I is a weak measurement.
/// CORRECT symmetry-mate outliers also use this bit (``kIbadSymmetryOutlier``)
/// so Aimless rejects them; there is no ``KEEP`` override for bit 4.
constexpr int kIbadNegProfile = 4;
constexpr int kIbadBgGradient = 8;
/// MOSFLM OVRLFIT: a saturated pixel under the peak. Aimless reports bit
/// 16 as "Profile-fitted overloads".
constexpr int kIbadOverload = 16;
constexpr int kIbadEdge = 32;
constexpr int kIbadFewBg = 64;
constexpr int kOmitOffDetector = 128;
/// Kept on the per-frame row so the mosaicity sample sees the peak.
/// sum_partial_slices strips these slices; Aimless never sees the bit.
constexpr int kFlagSpatialOverlap = 512;
/// MOSFLM default PKRAT (``control.f``): √(Σ residual² / counting variance).
constexpr double kPkratioLimit = 5.0;
constexpr double kNegProfileSigma = 5.0;


/// MOSFLM ``GOODFIT`` packing (PROCESS, ``unoptimizable.f``):
/// ``INT(MIN(BGRATIO·10, 99)) + NINT(PKRATIO·100)·100 + gradient``, the
/// gradient (< 1) in the fraction. Aimless/Pointless unpack it the same way.
float encode_bgpkratios(double bgratio, double pkratio, double gradient) {
    const int ia = static_cast<int>(std::min(std::max(bgratio, 0.0) * 10.0, 99.0)) +
                   static_cast<int>(std::lround(std::max(pkratio, 0.0) * 100.0)) * 100;
    return static_cast<float>(static_cast<double>(ia) + std::clamp(gradient, 0.0, 0.99));
}

/// MOSFLM BGRATIO: background RMS about its plane over the counting-statistics
/// value, ``RMSBG / √(GAIN·BGND/TPEAK)`` (gain 1: photon counts). A zero or
/// negative background is taken as 0.01 under the whole peak, as MOSFLM does.
double background_ratio(const MeasObservation& m) {
    const int n_peak = std::max(1, m.npix_peak);
    const double per_pixel = m.bg_c > 0.0 ? m.bg_c : 0.01 / static_cast<double>(n_peak);
    return m.bg_rms / std::sqrt(per_pixel);
}

/// MOSFLM background gradient: ``max(|A/C|, |B/C|)`` per pixel, capped at
/// 0.99; 0 without a positive background level.
double background_gradient(const MeasObservation& m) {
    if (!(m.bg_c > 0.0)) {
        return 0.0;
    }
    return std::min(0.99, std::max(std::fabs(m.bg_a / m.bg_c), std::fabs(m.bg_b / m.bg_c)));
}

/// Add one strong slice to ``log``: background-subtracted pixels around the
/// predicted pixel (``xdet``, ``ydet``) in φ section ``dphi_images``.
void accumulate_profile(
    ProfileLog& log,
    const image::DiffractionImage& image,
    double xdet,
    double ydet,
    int half,
    const MeasObservation& m,
    double dphi_images,
    double osc_deg
) {
    constexpr int kNphi = ProfileLog::kNphi;
    constexpr int kGrid = ProfileLog::kGrid;
    const int ip = static_cast<int>(std::lround(dphi_images)) + kNphi / 2;
    if (half < 1 || ip < 0 || ip >= kNphi) {
        return;
    }
    const int w = image.metadata.width;
    const int h = image.metadata.height;
    const int c0 = static_cast<int>(std::lround(xdet));
    const int r0 = static_cast<int>(std::lround(ydet));
    if (c0 - half < 0 || r0 - half < 0 || c0 + half >= w || r0 + half >= h) {
        return;
    }
    if (log.sum.empty()) {
        const int side = 2 * half + 1;
        log.half = half;
        log.width = w;
        log.height = h;
        log.osc_deg = osc_deg;
        log.sum.assign(
            static_cast<std::size_t>(kGrid * kGrid * kNphi * side * side), 0.0
        );
        log.n.assign(static_cast<std::size_t>(kGrid * kGrid), 0);
    } else if (half != log.half) {
        return;
    }
    const auto px = [&](int c, int r) {
        return image.pixels[static_cast<std::size_t>(r) * static_cast<std::size_t>(w) +
                            static_cast<std::size_t>(c)];
    };
    for (int dr = -half; dr <= half; ++dr) {
        for (int dc = -half; dc <= half; ++dc) {
            if (px(c0 + dc, r0 + dr) < 0) {
                return;  // masked / overloaded pixel in the box
            }
        }
    }
    const int side = 2 * half + 1;
    const int reg = std::min(kGrid - 1, c0 * kGrid / w) +
                    kGrid * std::min(kGrid - 1, r0 * kGrid / h);
    double* dst = &log.sum[static_cast<std::size_t>((reg * kNphi + ip) * side * side)];
    for (int dr = -half; dr <= half; ++dr) {
        for (int dc = -half; dc <= half; ++dc) {
            const double b = m.bg_a * dc + m.bg_b * dr + m.bg_c;
            dst[(dr + half) * side + (dc + half)] +=
                static_cast<double>(px(c0 + dc, r0 + dr)) - b;
        }
    }
    ++log.n[static_cast<std::size_t>(reg)];
}

/// Pack (h, k, l, quantised phi_calc) into one key.
///
/// Indices get 10 bits each (+-511); phi_calc is quantised to 1/16 degree in
/// 14 bits, which separates two Ewald crossings of the same hkl in a
/// 360-degree sweep while keeping every slice of one crossing together --
/// phi_calc comes from the geometry, so it is identical on each frame the
/// rocking curve touches.
bool pack_rock_key(int h, int k, int l, double phi_calc, std::uint64_t& key) {
    if (h < -511 || h > 511 || k < -511 || k > 511 || l < -511 || l > 511) {
        return false;
    }
    const long pq = std::lround(phi_calc * 16.0);
    if (pq < -8192 || pq > 8191) {
        return false;
    }
    key = ((static_cast<std::uint64_t>(h + 512) << 48) &
           UINT64_C(0x03FF000000000000)) |
          ((static_cast<std::uint64_t>(k + 512) << 38) &
           UINT64_C(0x0000FFC000000000)) |
          ((static_cast<std::uint64_t>(l + 512) << 28) &
           UINT64_C(0x0000003FF0000000)) |
          ((static_cast<std::uint64_t>(pq + 8192) << 0) &
           UINT64_C(0x0000000000003FFF));
    return true;
}

/// Add one strong slice to ``log`` in standard reflection coordinates.
///
/// ``pm_x_mm``/``pm_y_mm`` are the predicted position in the same
/// beam-relative frame ``det.lab_to_detector_mm`` produced them in, so
/// ``detector_mm_to_lab`` inverts them exactly whatever ``det.beam_*`` holds.
void accumulate_eps(
    EpsLog& log,
    const image::DiffractionImage& image,
    const DetectorGeometry& det,
    const Eigen::Vector3d& axis,
    int hkl_h,
    int hkl_k,
    int hkl_l,
    double pm_x_mm,
    double pm_y_mm,
    double phi_calc_deg,
    double phi_mid_deg,
    double osc_deg,
    double xdet,
    double ydet,
    int half,
    double slice_sigma,
    const MeasObservation& m
) {
    if (half < 1) {
        return;
    }
    const int w = image.metadata.width;
    const int h = image.metadata.height;
    const int c0 = static_cast<int>(std::lround(xdet));
    const int r0 = static_cast<int>(std::lround(ydet));
    if (c0 - half < 0 || r0 - half < 0 || c0 + half >= w || r0 + half >= h) {
        return;
    }
    const double lambda = det.wavelength_A;
    const ReflectionFrame f = reflection_frame(det, axis, pm_x_mm, pm_y_mm);
    if (!f.ok) {
        return;
    }
    // zeta -> 0 is the reflection travelling parallel to the Ewald sphere:
    // eps3 diverges there. Those slices are counted and skipped, never culled
    // from the data -- the inverted-cusp cull is a standing non-goal.
    if (f.zeta < log.zeta_floor) {
        ++log.n_zeta_skipped;
        return;
    }
    if (log.w.empty()) {
        const auto n = static_cast<std::size_t>(EpsLog::kSlots);
        log.w.assign(n, 0.0);
        log.s1.assign(n * 3, 0.0);
        log.s2.assign(n * 3, 0.0);
        log.q2.assign(n * 3, 0.0);
        log.nvox.assign(n, 0);
        log.nslice.assign(n, 0);
    }

    // Pixel offsets map back to mm on the *swapped* axes: XDET carries y_mm at
    // the fast pitch, YDET carries x_mm at the YSCALE-stretched slow pitch
    // (cpp_mm_to_mosflm_xdet_yscale).
    const double step_y_mm = det.pixel_size_x_mm;
    const double step_x_mm =
        (std::fabs(det.yscale) > 1e-15) ? (det.pixel_size_y_mm / det.yscale)
                                       : det.pixel_size_y_mm;

    const double kRad2Deg = 180.0 / 3.14159265358979323846;
    const double s_norm = f.s.norm();
    if (s_norm < 1e-12) {
        return;
    }
    const double scale = kRad2Deg / s_norm;

    const auto eps12 = [&](int dc, int dr, double& e1v, double& e2v) {
        Eigen::Vector3d sv = Eigen::Vector3d::Zero();
        const bool ok = det.detector_mm_to_lab(
            pm_x_mm + static_cast<double>(dr) * step_x_mm,
            pm_y_mm + static_cast<double>(dc) * step_y_mm,
            sv
        );
        if (!ok) {
            e1v = e2v = std::numeric_limits<double>::quiet_NaN();
            return false;
        }
        const Eigen::Vector3d d = sv / lambda - f.s;
        e1v = f.e1.dot(d) * scale;
        e2v = f.e2.dot(d) * scale;
        return true;
    };

    // One frame is one eps3: every voxel on it shares phi'.
    const double eps3 = f.zeta * (phi_mid_deg - phi_calc_deg);

    // Quantisation steps, measured rather than assumed: a pixel subtends less
    // angle where the detector is oblique, so this varies with 2theta.
    double a1 = 0.0;
    double a2 = 0.0;
    double b1 = 0.0;
    double b2 = 0.0;
    double z1 = 0.0;
    double z2 = 0.0;
    if (!eps12(0, 0, z1, z2) || !eps12(1, 0, a1, a2) || !eps12(0, 1, b1, b2)) {
        return;
    }
    const double j11 = a1 - z1;
    const double j21 = a2 - z2;
    const double j12 = b1 - z1;
    const double j22 = b2 - z2;
    const double q_e1 = (j11 * j11 + j12 * j12) / 12.0;
    const double q_e2 = (j21 * j21 + j22 * j22) / 12.0;
    const double q_e3 = (f.zeta * osc_deg) * (f.zeta * osc_deg) / 12.0;

    const double tth = det.two_theta_deg(pm_x_mm, pm_y_mm);
    const int tslot = std::clamp(
        static_cast<int>(tth / EpsLog::kTthStep), 0, EpsLog::kTth - 1
    );
    const int reg = std::min(EpsLog::kGrid - 1, c0 * EpsLog::kGrid / w) +
                    EpsLog::kGrid *
                        std::min(EpsLog::kGrid - 1, r0 * EpsLog::kGrid / h);
    const int rslot = EpsLog::kTth + reg;
    const int slots[2] = {tslot, rslot};

    const auto pxv = [&](int c, int r) {
        return image.pixels[static_cast<std::size_t>(r) * static_cast<std::size_t>(w) +
                            static_cast<std::size_t>(c)];
    };
    for (int dr = -half; dr <= half; ++dr) {
        for (int dc = -half; dc <= half; ++dc) {
            if (pxv(c0 + dc, r0 + dr) < 0) {
                return;  // masked or overloaded pixel in the box
            }
        }
    }

    double w_slice = 0.0;
    double acc_e1s = 0.0;
    double acc_e1ss = 0.0;
    double acc_e2s = 0.0;
    double acc_e2ss = 0.0;
    for (int dr = -half; dr <= half; ++dr) {
        for (int dc = -half; dc <= half; ++dc) {
            double e1v = 0.0;
            double e2v = 0.0;
            if (!eps12(dc, dr, e1v, e2v)) {
                continue;
            }
            const double b = m.bg_a * dc + m.bg_b * dr + m.bg_c;
            const double v = static_cast<double>(pxv(c0 + dc, r0 + dr)) - b;
            w_slice += v;
            acc_e1s += v * e1v;
            acc_e1ss += v * e1v * e1v;
            acc_e2s += v * e2v;
            acc_e2ss += v * e2v * e2v;
            const double e[3] = {e1v, e2v, eps3};
            const double q[3] = {q_e1, q_e2, q_e3};
            for (const int sl : slots) {
                const auto us = static_cast<std::size_t>(sl);
                log.w[us] += v;
                ++log.nvox[us];
                for (int ax = 0; ax < 3; ++ax) {
                    const std::size_t k = us * 3 + static_cast<std::size_t>(ax);
                    log.s1[k] += v * e[ax];
                    log.s2[k] += v * e[ax] * e[ax];
                    log.q2[k] += v * q[ax];
                }
            }
        }
    }
    for (const int sl : slots) {
        ++log.nslice[static_cast<std::size_t>(sl)];
    }

    // §9.3: the same slice's in-plane moments, keyed by its eps3 slab.
    if (w_slice > 0.0 && slice_sigma > 0.0) {
        const int k = static_cast<int>(std::lround(eps3 / EpsLog::kSlabDeg)) +
                      EpsLog::kSlab / 2;
        if (k >= 0 && k < EpsLog::kSlab) {
            if (log.shape_w.empty()) {
                const auto nslot = static_cast<std::size_t>(EpsLog::kTth) *
                                   EpsLog::kSlab * EpsLog::kShapeCls;
                log.shape_w.assign(nslot, 0.0);
                log.shape_s.assign(nslot * 2, 0.0);
                log.shape_ss.assign(nslot * 2, 0.0);
                log.shape_q.assign(nslot * 2, 0.0);
                log.shape_n.assign(nslot, 0);
                log.shape_tth.assign(nslot, 0.0);
            }
            const double isig_slice = w_slice / slice_sigma;
            const int cls = isig_slice < 8.0 ? 0 : (isig_slice < 25.0 ? 1 : 2);
            const auto slot =
                (static_cast<std::size_t>(tslot) * EpsLog::kSlab +
                 static_cast<std::size_t>(k)) *
                    EpsLog::kShapeCls +
                static_cast<std::size_t>(cls);
            log.shape_w[slot] += w_slice;
            log.shape_tth[slot] += w_slice * tth;
            ++log.shape_n[slot];
            log.shape_s[slot * 2 + 0] += acc_e1s;
            log.shape_ss[slot * 2 + 0] += acc_e1ss;
            log.shape_q[slot * 2 + 0] += w_slice * q_e1;
            log.shape_s[slot * 2 + 1] += acc_e2s;
            log.shape_ss[slot * 2 + 1] += acc_e2ss;
            log.shape_q[slot * 2 + 1] += w_slice * q_e2;
        }
    }

    // Stage B.2: one phi per slice, pooled per reflection across frames. A
    // slice with a non-positive weight carries no centroid information and
    // would drag the mean, so it is left out.
    std::uint64_t key = 0;
    if (w_slice > 0.0 &&
        pack_rock_key(hkl_h, hkl_k, hkl_l, phi_calc_deg, key)) {
        EpsLog::Rock& rk = log.rock[key];
        rk.w += w_slice;
        rk.wphi += w_slice * phi_mid_deg;
        rk.wphi2 += w_slice * phi_mid_deg * phi_mid_deg;
        rk.sig2 += slice_sigma * slice_sigma;
        rk.e1s += acc_e1s;
        rk.e1ss += acc_e1ss;
        rk.e1q += w_slice * q_e1;
        rk.e2s += acc_e2s;
        rk.e2ss += acc_e2ss;
        rk.e2q += w_slice * q_e2;
        rk.zeta = f.zeta;
        rk.phi_calc = phi_calc_deg;
        rk.osc = osc_deg;
        rk.tslot = tslot;
        ++rk.n;
    }
}

}  // namespace

void EpsLog::add(const EpsLog& other) {
    if (other.w.empty()) {
        n_zeta_skipped += other.n_zeta_skipped;
        return;
    }
    if (w.empty()) {
        w.assign(other.w.size(), 0.0);
        s1.assign(other.s1.size(), 0.0);
        s2.assign(other.s2.size(), 0.0);
        q2.assign(other.q2.size(), 0.0);
        nvox.assign(other.nvox.size(), 0);
        nslice.assign(other.nslice.size(), 0);
        zeta_floor = other.zeta_floor;
    }
    for (std::size_t i = 0; i < w.size(); ++i) {
        w[i] += other.w[i];
        nvox[i] += other.nvox[i];
        nslice[i] += other.nslice[i];
    }
    for (std::size_t i = 0; i < s1.size(); ++i) {
        s1[i] += other.s1[i];
        s2[i] += other.s2[i];
        q2[i] += other.q2[i];
    }
    n_zeta_skipped += other.n_zeta_skipped;
    if (!other.shape_w.empty()) {
        if (shape_w.empty()) {
            shape_w.assign(other.shape_w.size(), 0.0);
            shape_s.assign(other.shape_s.size(), 0.0);
            shape_ss.assign(other.shape_ss.size(), 0.0);
            shape_q.assign(other.shape_q.size(), 0.0);
            shape_n.assign(other.shape_n.size(), 0);
            shape_tth.assign(other.shape_tth.size(), 0.0);
        }
        for (std::size_t i = 0; i < shape_w.size(); ++i) {
            shape_w[i] += other.shape_w[i];
            shape_tth[i] += other.shape_tth[i];
            shape_n[i] += other.shape_n[i];
        }
        for (std::size_t i = 0; i < shape_s.size(); ++i) {
            shape_s[i] += other.shape_s[i];
            shape_ss[i] += other.shape_ss[i];
            shape_q[i] += other.shape_q[i];
        }
    }
    for (const auto& [key, src] : other.rock) {
        Rock& dst = rock[key];
        dst.w += src.w;
        dst.wphi += src.wphi;
        dst.wphi2 += src.wphi2;
        dst.sig2 += src.sig2;
        dst.e1s += src.e1s;
        dst.e1ss += src.e1ss;
        dst.e1q += src.e1q;
        dst.e2s += src.e2s;
        dst.e2ss += src.e2ss;
        dst.e2q += src.e2q;
        dst.n += src.n;
        dst.zeta = src.zeta;
        dst.phi_calc = src.phi_calc;
        dst.osc = src.osc;
        dst.tslot = src.tslot;
    }
}

bool EpsLog::empty() const {
    if (w.empty()) {
        return true;
    }
    for (const int n : nslice) {
        if (n > 0) {
            return false;
        }
    }
    return true;
}

void write_eps_log(std::ostream& os, const EpsLog& log) {
    if (log.empty()) {
        return;
    }
    const auto sigma = [&](int slot, int ax, double& raw, double& corr) {
        const auto us = static_cast<std::size_t>(slot);
        const std::size_t k = us * 3 + static_cast<std::size_t>(ax);
        raw = std::numeric_limits<double>::quiet_NaN();
        corr = raw;
        // Signed weights: a slot whose weight sum is not clearly positive has
        // no meaningful width, so it is left blank rather than guessed at.
        if (log.w[us] <= 1.0) {
            return;
        }
        const double mean = log.s1[k] / log.w[us];
        const double var = log.s2[k] / log.w[us] - mean * mean;
        if (var <= 0.0) {
            return;
        }
        raw = std::sqrt(var);
        const double qm = log.q2[k] / log.w[us];
        corr = var > qm ? std::sqrt(var - qm) : 0.0;
    };
    const auto row = [&](const std::string& label, int slot) {
        if (log.nslice[static_cast<std::size_t>(slot)] <= 0) {
            return;
        }
        std::ostringstream line;
        line << "  " << std::left << std::setw(14) << label << std::right;
        for (int ax = 0; ax < 3; ++ax) {
            double raw = 0.0;
            double corr = 0.0;
            sigma(slot, ax, raw, corr);
            if (std::isfinite(raw)) {
                line << std::fixed << std::setprecision(4) << std::setw(9)
                     << raw << std::setw(9) << corr;
            } else {
                line << std::setw(9) << "-" << std::setw(9) << "-";
            }
        }
        line << std::setw(11) << log.nslice[static_cast<std::size_t>(slot)];
        os << line.str() << '\n';
    };

    os << "EPS_PROBE\n";
    os << "  Spot width in standard reflection coordinates (degrees).\n";
    os << "  raw = intensity-weighted sigma; cor = boxcar-quantisation "
          "removed.\n";
    os << "  Kabsch's premise holds here only if these are FLAT in 2theta.\n";
    os << "  " << std::left << std::setw(14) << "bin" << std::right
       << std::setw(9) << "e1 raw" << std::setw(9) << "e1 cor" << std::setw(9)
       << "e2 raw" << std::setw(9) << "e2 cor" << std::setw(9) << "e3 raw"
       << std::setw(9) << "e3 cor" << std::setw(11) << "slices" << '\n';
    for (int t = 0; t < EpsLog::kTth; ++t) {
        std::ostringstream lab;
        lab << std::fixed << std::setprecision(0)
            << static_cast<double>(t) * EpsLog::kTthStep << "-"
            << static_cast<double>(t + 1) * EpsLog::kTthStep;
        row(lab.str(), t);
    }
    os << "  --\n";
    for (int r = 0; r < EpsLog::kGrid * EpsLog::kGrid; ++r) {
        std::ostringstream lab;
        lab << "tile " << (r % EpsLog::kGrid) << "," << (r / EpsLog::kGrid);
        row(lab.str(), EpsLog::kTth + r);
    }
    if (log.n_zeta_skipped > 0) {
        os << "  slices below |zeta| floor " << std::fixed
           << std::setprecision(3) << log.zeta_floor << ": "
           << log.n_zeta_skipped << " (counted, not culled)\n";
    }

    // Stage B.2: split the eps3 width into the rocking width about each
    // reflection's own observed centroid and the prediction offset. The
    // identity is exact, so "tot" below reproduces the eps3 column above
    // for reflections with two or more slices.
    if (!log.rock.empty()) {
        struct Agg {
            double w{0.0};
            double w_var{0.0};   ///< sum w * var about the observed centroid
            double w_off2{0.0};  ///< sum w * (phi_obs - phi_calc)^2
            long long nref{0};
            long long n1{0};  ///< single-slice reflections (no centroid)
            // A centroid needs two slices, and a broader reflection is more
            // likely to reach two, so the n >= 2 subset is biased toward
            // broad ones wherever singles dominate. Splitting it is the test:
            // if slice count tracks width, these two columns separate.
            double w2{0.0};
            double w2_var{0.0};
            double w3{0.0};
            double w3_var{0.0};
        };
        std::vector<Agg> agg(static_cast<std::size_t>(EpsLog::kTth));
        for (const auto& [key, rk] : log.rock) {
            (void)key;
            const auto us = static_cast<std::size_t>(
                std::clamp(rk.tslot, 0, EpsLog::kTth - 1)
            );
            if (rk.w <= 0.0) {
                continue;
            }
            if (rk.n < 2) {
                ++agg[us].n1;
                continue;
            }
            const double mean = rk.wphi / rk.w;
            // Boxcar: each slice places its whole weight at the frame centre,
            // so the frame width has to come back out of the rocking variance.
            double var = rk.wphi2 / rk.w - mean * mean - rk.osc * rk.osc / 12.0;
            if (var < 0.0) {
                var = 0.0;
            }
            const double off = mean - rk.phi_calc;
            const double z2 = rk.zeta * rk.zeta;
            agg[us].w += rk.w;
            agg[us].w_var += rk.w * z2 * var;
            agg[us].w_off2 += rk.w * z2 * off * off;
            ++agg[us].nref;
            if (rk.n == 2) {
                agg[us].w2 += rk.w;
                agg[us].w2_var += rk.w * z2 * var;
            } else {
                agg[us].w3 += rk.w;
                agg[us].w3_var += rk.w * z2 * var;
            }
        }
        os << "  --\n";
        os << "  eps3 split: rocking width about each reflection's own "
              "observed\n";
        os << "  centroid, vs the offset of that centroid from phi_calc.\n";
        os << "  A geometry defect sits entirely in off; mosaicity growth "
              "is in obs.\n";
        os << "  " << std::left << std::setw(14) << "bin" << std::right
           << std::setw(10) << "e3 obs" << std::setw(10) << "e3 off"
           << std::setw(10) << "e3 tot" << std::setw(10) << "obs n=2"
           << std::setw(10) << "obs n>2" << std::setw(11) << "refs"
           << std::setw(11) << "1-slice" << '\n';
        for (int t = 0; t < EpsLog::kTth; ++t) {
            const Agg& a = agg[static_cast<std::size_t>(t)];
            if (a.nref == 0) {
                continue;
            }
            const double s_obs = std::sqrt(std::max(0.0, a.w_var / a.w));
            const double s_off = std::sqrt(std::max(0.0, a.w_off2 / a.w));
            std::ostringstream lab;
            lab << std::fixed << std::setprecision(0)
                << static_cast<double>(t) * EpsLog::kTthStep << "-"
                << static_cast<double>(t + 1) * EpsLog::kTthStep;
            const double s2 =
                a.w2 > 0.0 ? std::sqrt(std::max(0.0, a.w2_var / a.w2)) : -1.0;
            const double s3 =
                a.w3 > 0.0 ? std::sqrt(std::max(0.0, a.w3_var / a.w3)) : -1.0;
            os << "  " << std::left << std::setw(14) << lab.str() << std::right
               << std::fixed << std::setprecision(4) << std::setw(10) << s_obs
               << std::setw(10) << s_off << std::setw(10)
               << std::sqrt(s_obs * s_obs + s_off * s_off);
            if (s2 >= 0.0) {
                os << std::setw(10) << s2;
            } else {
                os << std::setw(10) << "-";
            }
            if (s3 >= 0.0) {
                os << std::setw(10) << s3;
            } else {
                os << std::setw(10) << "-";
            }
            os << std::setw(11) << a.nref << std::setw(11) << a.n1 << '\n';
        }
    }

    // Stage B.2b: the same split stratified by the reflection's own I/sigma.
    // Noise inflates a second moment, so if centroid noise drives the
    // outer-shell ramp the strong class ramps less than the weak one. If all
    // three classes ramp alike, the ramp is not noise.
    if (!log.rock.empty()) {
        constexpr int kCls = 3;
        struct Agg {
            double w{0.0};
            double w_var{0.0};
            double w_off2{0.0};
            long long nref{0};
        };
        std::vector<Agg> agg(
            static_cast<std::size_t>(EpsLog::kTth) * kCls
        );
        for (const auto& [key, rk] : log.rock) {
            (void)key;
            if (rk.w <= 0.0 || rk.n < 2 || rk.sig2 <= 0.0) {
                continue;
            }
            const double isig = rk.w / std::sqrt(rk.sig2);
            const int cls = isig < 8.0 ? 0 : (isig < 25.0 ? 1 : 2);
            const auto us =
                static_cast<std::size_t>(
                    std::clamp(rk.tslot, 0, EpsLog::kTth - 1)
                ) * kCls + static_cast<std::size_t>(cls);
            const double mean = rk.wphi / rk.w;
            double var =
                rk.wphi2 / rk.w - mean * mean - rk.osc * rk.osc / 12.0;
            if (var < 0.0) {
                var = 0.0;
            }
            const double off = mean - rk.phi_calc;
            const double z2 = rk.zeta * rk.zeta;
            agg[us].w += rk.w;
            agg[us].w_var += rk.w * z2 * var;
            agg[us].w_off2 += rk.w * z2 * off * off;
            ++agg[us].nref;
        }
        os << "  --\n";
        os << "  eps3 split by the reflection's own I/sigma "
              "(lo < 8, mid 8-25, hi >= 25).\n";
        os << "  Centroid noise inflates a second moment, so noise shows as "
              "the hi class\n";
        os << "  ramping less than the lo class; equal ramps mean the ramp "
              "is not noise.\n";
        os << "  " << std::left << std::setw(10) << "bin" << std::right
           << std::setw(9) << "obs lo" << std::setw(9) << "obs mid"
           << std::setw(9) << "obs hi" << std::setw(9) << "off lo"
           << std::setw(9) << "off mid" << std::setw(9) << "off hi"
           << std::setw(10) << "n lo" << std::setw(10) << "n mid"
           << std::setw(10) << "n hi" << '\n';
        for (int t = 0; t < EpsLog::kTth; ++t) {
            long long total = 0;
            for (int c = 0; c < kCls; ++c) {
                total += agg[static_cast<std::size_t>(t) * kCls +
                             static_cast<std::size_t>(c)]
                             .nref;
            }
            if (total == 0) {
                continue;
            }
            std::ostringstream lab;
            lab << std::fixed << std::setprecision(0)
                << static_cast<double>(t) * EpsLog::kTthStep << "-"
                << static_cast<double>(t + 1) * EpsLog::kTthStep;
            os << "  " << std::left << std::setw(10) << lab.str()
               << std::right << std::fixed << std::setprecision(4);
            for (int pass = 0; pass < 2; ++pass) {
                for (int c = 0; c < kCls; ++c) {
                    const Agg& a = agg[static_cast<std::size_t>(t) * kCls +
                                       static_cast<std::size_t>(c)];
                    if (a.nref == 0 || a.w <= 0.0) {
                        os << std::setw(9) << "-";
                        continue;
                    }
                    const double num = pass == 0 ? a.w_var : a.w_off2;
                    os << std::setw(9) << std::sqrt(std::max(0.0, num / a.w));
                }
            }
            for (int c = 0; c < kCls; ++c) {
                os << std::setw(10)
                   << agg[static_cast<std::size_t>(t) * kCls +
                          static_cast<std::size_t>(c)]
                          .nref;
            }
            os << '\n';
        }
    }

    // Stage B.2c: eps1 / eps2 stratified by the same I/sigma. Section 8.2's
    // pooled 2.4x ramps are the numbers that rule out Stage D, and the
    // equivalent pooled eps3 ramp turned out to be population mix, so they
    // have to be re-read the same way before that conclusion can stand.
    //
    // Unlike eps3 these are within-slice spatial moments, so the raw sums are
    // pooled across the reflections of a class and the width taken from the
    // pooled moments -- the same estimator as the 2theta table above, only
    // split by class.
    if (!log.rock.empty()) {
        constexpr int kCls = 3;
        struct Agg {
            double w{0.0};
            double s[2]{0.0, 0.0};
            double ss[2]{0.0, 0.0};
            double q[2]{0.0, 0.0};
            long long nref{0};
        };
        std::vector<Agg> agg(
            static_cast<std::size_t>(EpsLog::kTth) * kCls
        );
        for (const auto& [key, rk] : log.rock) {
            (void)key;
            if (rk.w <= 0.0 || rk.sig2 <= 0.0) {
                continue;
            }
            const double isig = rk.w / std::sqrt(rk.sig2);
            const int cls = isig < 8.0 ? 0 : (isig < 25.0 ? 1 : 2);
            const auto us =
                static_cast<std::size_t>(
                    std::clamp(rk.tslot, 0, EpsLog::kTth - 1)
                ) * kCls + static_cast<std::size_t>(cls);
            Agg& a = agg[us];
            a.w += rk.w;
            a.s[0] += rk.e1s;
            a.ss[0] += rk.e1ss;
            a.q[0] += rk.e1q;
            a.s[1] += rk.e2s;
            a.ss[1] += rk.e2ss;
            a.q[1] += rk.e2q;
            ++a.nref;
        }
        os << "  --\n";
        os << "  eps1 / eps2 by the same I/sigma classes, "
              "quantisation removed.\n";
        os << "  " << std::left << std::setw(10) << "bin" << std::right
           << std::setw(9) << "e1 lo" << std::setw(9) << "e1 mid"
           << std::setw(9) << "e1 hi" << std::setw(9) << "e2 lo"
           << std::setw(9) << "e2 mid" << std::setw(9) << "e2 hi"
           << std::setw(10) << "n lo" << std::setw(10) << "n mid"
           << std::setw(10) << "n hi" << '\n';
        for (int t = 0; t < EpsLog::kTth; ++t) {
            long long total = 0;
            for (int c = 0; c < kCls; ++c) {
                total += agg[static_cast<std::size_t>(t) * kCls +
                             static_cast<std::size_t>(c)]
                             .nref;
            }
            if (total == 0) {
                continue;
            }
            std::ostringstream lab;
            lab << std::fixed << std::setprecision(0)
                << static_cast<double>(t) * EpsLog::kTthStep << "-"
                << static_cast<double>(t + 1) * EpsLog::kTthStep;
            os << "  " << std::left << std::setw(10) << lab.str()
               << std::right << std::fixed << std::setprecision(4);
            for (int ax = 0; ax < 2; ++ax) {
                for (int c = 0; c < kCls; ++c) {
                    const Agg& a = agg[static_cast<std::size_t>(t) * kCls +
                                       static_cast<std::size_t>(c)];
                    if (a.nref == 0 || a.w <= 1.0) {
                        os << std::setw(9) << "-";
                        continue;
                    }
                    const double mean = a.s[ax] / a.w;
                    const double var =
                        a.ss[ax] / a.w - mean * mean - a.q[ax] / a.w;
                    if (var <= 0.0) {
                        os << std::setw(9) << "-";
                        continue;
                    }
                    os << std::setw(9) << std::sqrt(var);
                }
            }
            for (int c = 0; c < kCls; ++c) {
                os << std::setw(10)
                   << agg[static_cast<std::size_t>(t) * kCls +
                          static_cast<std::size_t>(c)]
                          .nref;
            }
            os << '\n';
        }
    }

    // §9.3: the discriminating test for Stage C. If the in-plane width does
    // not change along the rocking curve, an eps3-slabbed profile has nothing
    // to model and its 5.0-sigma loss needs no further explanation.
    if (!log.shape_w.empty()) {
        os << "  --\n";
        os << "  eps1 / eps2 vs position along the rocking curve (eps3 slab),"
              "\n";
        os << "  at fixed *slice* I/sigma -- a tail slice is weaker by "
              "construction,\n";
        os << "  so classing by the parent reflection would leave that "
              "confound in.\n";
        os << "  Flat along the slab axis = Stage C had nothing to model.\n";
        for (int cls = 0; cls < EpsLog::kShapeCls; ++cls) {
            const char* name = cls == 0 ? "lo (<8)"
                                        : (cls == 1 ? "mid (8-25)" : "hi (>=25)");
            // Pool over 2theta within the class; also report the
            // weighted-mean 2theta per slab so a composition shift along the
            // slab axis cannot be mistaken for a shape change.
            double w[EpsLog::kSlab] = {};
            double tth[EpsLog::kSlab] = {};
            double s1[EpsLog::kSlab] = {};
            double ss1[EpsLog::kSlab] = {};
            double q1[EpsLog::kSlab] = {};
            double s2[EpsLog::kSlab] = {};
            double ss2[EpsLog::kSlab] = {};
            double q2[EpsLog::kSlab] = {};
            long long nn[EpsLog::kSlab] = {};
            for (int t = 0; t < EpsLog::kTth; ++t) {
                for (int k = 0; k < EpsLog::kSlab; ++k) {
                    const auto slot =
                        (static_cast<std::size_t>(t) * EpsLog::kSlab +
                         static_cast<std::size_t>(k)) *
                            EpsLog::kShapeCls +
                        static_cast<std::size_t>(cls);
                    w[k] += log.shape_w[slot];
                    tth[k] += log.shape_tth[slot];
                    nn[k] += log.shape_n[slot];
                    s1[k] += log.shape_s[slot * 2 + 0];
                    ss1[k] += log.shape_ss[slot * 2 + 0];
                    q1[k] += log.shape_q[slot * 2 + 0];
                    s2[k] += log.shape_s[slot * 2 + 1];
                    ss2[k] += log.shape_ss[slot * 2 + 1];
                    q2[k] += log.shape_q[slot * 2 + 1];
                }
            }
            long long tot = 0;
            for (const long long v : nn) {
                tot += v;
            }
            if (tot == 0) {
                continue;
            }
            os << "  slice I/sigma " << name << '\n';
            os << "  " << std::left << std::setw(12) << "slab" << std::right;
            for (int k = 0; k < EpsLog::kSlab; ++k) {
                std::ostringstream lab;
                lab << std::showpos << (k - EpsLog::kSlab / 2);
                os << std::setw(11) << lab.str();
            }
            os << '\n';
            const auto line = [&](const char* tag, const double* ss,
                                  const double* sm, const double* qq) {
                os << "  " << std::left << std::setw(12) << tag << std::right
                   << std::fixed << std::setprecision(4);
                for (int k = 0; k < EpsLog::kSlab; ++k) {
                    if (w[k] <= 1.0) {
                        os << std::setw(11) << "-";
                        continue;
                    }
                    const double mean = sm[k] / w[k];
                    const double var = ss[k] / w[k] - mean * mean - qq[k] / w[k];
                    if (var <= 0.0) {
                        os << std::setw(11) << "-";
                        continue;
                    }
                    os << std::setw(11) << std::sqrt(var);
                }
                os << '\n';
            };
            line("eps1", ss1, s1, q1);
            line("eps2", ss2, s2, q2);
            os << "  " << std::left << std::setw(12) << "mean 2theta"
               << std::right << std::fixed << std::setprecision(2);
            for (int k = 0; k < EpsLog::kSlab; ++k) {
                if (w[k] <= 1.0) {
                    os << std::setw(11) << "-";
                } else {
                    os << std::setw(11) << tth[k] / w[k];
                }
            }
            os << '\n';
            os << "  " << std::left << std::setw(12) << "slices"
               << std::right;
            for (int k = 0; k < EpsLog::kSlab; ++k) {
                os << std::setw(11) << nn[k];
            }
            os << '\n';
        }
    }
    os << "EPS_PROBE_END\n";
}

void ProfileLog::add(const ProfileLog& other) {
    if (other.sum.empty()) {
        return;
    }
    if (sum.empty()) {
        *this = other;
        return;
    }
    if (other.half != half) {
        return;
    }
    for (std::size_t i = 0; i < sum.size(); ++i) {
        sum[i] += other.sum[i];
    }
    for (std::size_t i = 0; i < n.size(); ++i) {
        n[i] += other.n[i];
    }
}

bool ProfileLog::empty() const {
    return sum.empty() || std::accumulate(n.begin(), n.end(), 0) == 0;
}

namespace {

/// Per-region spot σ_xy (px) and σ_φ (deg) from a profile log.
void profile_region_sigmas(
    const ProfileLog& log,
    std::array<double, ProfileLog::kGrid * ProfileLog::kGrid>& sxy,
    std::array<double, ProfileLog::kGrid * ProfileLog::kGrid>& sphi
) {
    constexpr int kNphi = ProfileLog::kNphi;
    constexpr int kRegions = ProfileLog::kGrid * ProfileLog::kGrid;
    const int side = 2 * log.half + 1;
    const int np = side * side;
    const auto at = [&](int reg, int ip, int k) {
        return log.sum[static_cast<std::size_t>((reg * kNphi + ip) * np + k)];
    };
    sxy = {};
    sphi = {};
    for (int reg = 0; reg < kRegions; ++reg) {
        double w = 0.0, mx = 0.0, my = 0.0, mp = 0.0;
        double vx = 0.0, vy = 0.0, vp = 0.0;
        for (int pass = 0; pass < 2; ++pass) {
            for (int ip = 0; ip < kNphi; ++ip) {
                for (int k = 0; k < np; ++k) {
                    const double v = std::max(0.0, at(reg, ip, k));
                    const double x = k % side - log.half;
                    const double y = k / side - log.half;
                    const double f = ip - kNphi / 2;
                    if (pass == 0) {
                        w += v;
                        mx += v * x;
                        my += v * y;
                        mp += v * f;
                    } else {
                        vx += v * (x - mx) * (x - mx);
                        vy += v * (y - my) * (y - my);
                        vp += v * (f - mp) * (f - mp);
                    }
                }
            }
            if (pass == 0) {
                if (!(w > 0.0)) {
                    break;
                }
                mx /= w;
                my /= w;
                mp /= w;
            }
        }
        if (w > 0.0) {
            sxy[static_cast<std::size_t>(reg)] = std::sqrt(0.5 * (vx + vy) / w);
            sphi[static_cast<std::size_t>(reg)] = std::sqrt(vp / w) * log.osc_deg;
        }
    }
}

}  // namespace

std::optional<HalfBoxMap> half_box_map_from_profile_log(
    const ProfileLog& log, int min_slices_per_tile
) {
    if (log.empty() || log.width < 1 || log.height < 1) {
        return std::nullopt;
    }
    constexpr int kGrid = ProfileLog::kGrid;
    constexpr int kRegions = kGrid * kGrid;
    std::array<double, kRegions> sxy{};
    std::array<double, kRegions> sphi{};
    profile_region_sigmas(log, sxy, sphi);
    HalfBoxMap map;
    map.n_bins_x = kGrid;
    map.n_bins_y = kGrid;
    map.detector_width = log.width;
    map.detector_height = log.height;
    map.fallback = std::clamp(log.half, 2, 14);
    map.half_box.assign(static_cast<std::size_t>(kRegions), -1);
    int n_ok = 0;
    double sum_half = 0.0;
    for (int reg = 0; reg < kRegions; ++reg) {
        if (log.n[static_cast<std::size_t>(reg)] < min_slices_per_tile ||
            !(sxy[static_cast<std::size_t>(reg)] > 0.0)) {
            continue;
        }
        // Same box rule as SpotExtentEstimator: ⌈2σ⌉ + 1.
        const int half = static_cast<int>(std::ceil(
                             2.0 * sxy[static_cast<std::size_t>(reg)]
                         )) +
                         1;
        map.half_box[static_cast<std::size_t>(reg)] =
            std::clamp(half, 2, 14);
        sum_half += map.half_box[static_cast<std::size_t>(reg)];
        ++n_ok;
    }
    if (n_ok == 0) {
        return std::nullopt;
    }
    map.fallback = std::clamp(
        static_cast<int>(std::lround(sum_half / static_cast<double>(n_ok))),
        2, 14
    );
    // Nearest measured tile for empty cells (same fill as SpotExtentEstimator).
    std::vector<int> measured;
    for (int reg = 0; reg < kRegions; ++reg) {
        if (map.half_box[static_cast<std::size_t>(reg)] >= 0) {
            measured.push_back(reg);
        }
    }
    for (int reg = 0; reg < kRegions; ++reg) {
        if (map.half_box[static_cast<std::size_t>(reg)] >= 0) {
            continue;
        }
        const int ix = reg % kGrid;
        const int iy = reg / kGrid;
        const int near = *std::min_element(
            measured.begin(), measured.end(), [&](int a, int b) {
                const int ax = a % kGrid;
                const int ay = a / kGrid;
                const int bx = b % kGrid;
                const int by = b / kGrid;
                return std::abs(ax - ix) + std::abs(ay - iy) <
                       std::abs(bx - ix) + std::abs(by - iy);
            }
        );
        map.half_box[static_cast<std::size_t>(reg)] =
            map.half_box[static_cast<std::size_t>(near)];
    }
    return map;
}

void write_profile_log(std::ostream& os, const ProfileLog& log) {
    if (log.empty()) {
        return;
    }
    constexpr int kNphi = ProfileLog::kNphi;
    constexpr int kGrid = ProfileLog::kGrid;
    constexpr int kRegions = kGrid * kGrid;
    const int side = 2 * log.half + 1;
    const int np = side * side;
    const auto at = [&](int reg, int ip, int k) {
        return log.sum[static_cast<std::size_t>((reg * kNphi + ip) * np + k)];
    };
    const int n_total = std::accumulate(log.n.begin(), log.n.end(), 0);

    std::array<double, kRegions> sxy{};
    std::array<double, kRegions> sphi{};
    profile_region_sigmas(log, sxy, sphi);

    os << "\n SPOT SIZE AND ROCKING WIDTH FROM " << std::setw(7) << n_total
       << " STRONG REFLECTION SLICES AT " << kRegions
       << " POSITIONS ON THE DETECTOR SURFACE.\n"
       << " (SIGMA_XY in pixels; SIGMA_PHI in degrees, phi binned in whole"
          " images of " << std::fixed << std::setprecision(3) << log.osc_deg
       << " deg)\n";
    os << " POSITION NUMBER     ";
    for (int reg = 0; reg < kRegions; ++reg) {
        os << std::setw(7) << reg + 1;
    }
    os << "\n X-COORDINATE (pixel)" << std::setprecision(1);
    for (int reg = 0; reg < kRegions; ++reg) {
        os << std::setw(7) << (reg % kGrid + 0.5) * log.width / kGrid;
    }
    os << "\n Y-COORDINATE (pixel)";
    for (int reg = 0; reg < kRegions; ++reg) {
        os << std::setw(7) << (reg / kGrid + 0.5) * log.height / kGrid;
    }
    os << "\n NUMBER              ";
    for (int reg = 0; reg < kRegions; ++reg) {
        os << std::setw(7) << log.n[static_cast<std::size_t>(reg)];
    }
    os << "\n SIGMA_XY (pixel)    " << std::setprecision(2);
    for (int reg = 0; reg < kRegions; ++reg) {
        os << std::setw(7) << sxy[static_cast<std::size_t>(reg)];
    }
    os << "\n SIGMA_PHI (degree)  " << std::setprecision(3);
    for (int reg = 0; reg < kRegions; ++reg) {
        os << std::setw(7) << sphi[static_cast<std::size_t>(reg)];
    }
    os << "\n";

    // Average profile over all regions, scaled to a maximum of 100.
    std::vector<double> avg(static_cast<std::size_t>(kNphi * np), 0.0);
    for (int reg = 0; reg < kRegions; ++reg) {
        for (int i = 0; i < kNphi * np; ++i) {
            avg[static_cast<std::size_t>(i)] += at(reg, i / np, i % np);
        }
    }
    const double peak = *std::max_element(avg.begin(), avg.end());
    // One φ section per block. Width-4 fields stay separated at the scale
    // peak (100); the old width-3 dump glued 41 and 100 into "41100".
    // PROFILE_MAP / PROFILE_MAP_END bracket the block for a log scanner.
    os << "\n\n ***** AVERAGE THREE-DIMENSIONAL PROFILE OF " << std::setw(7)
       << n_total << " STRONG REFLECTION SLICES *****\n"
       << " (one section per image, " << -kNphi / 2 << " ... +" << kNphi / 2
       << " from the calculated phi; " << side << "x" << side
       << " pixels around the predicted position; scaled to 100)\n"
       << "PROFILE_MAP side=" << side << " nphi=" << kNphi << " scale=100\n";
    for (int ip = 0; ip < kNphi; ++ip) {
        os << "# phi=" << (ip - kNphi / 2) << '\n';
        for (int r = 0; r < side; ++r) {
            for (int c = 0; c < side; ++c) {
                const double v =
                    avg[static_cast<std::size_t>(ip * np + r * side + c)];
                const int scaled =
                    peak > 0.0
                        ? static_cast<int>(std::lround(100.0 * v / peak))
                        : 0;
                if (c != 0) {
                    os << ' ';
                }
                os << std::setw(4) << scaled;
            }
            os << '\n';
        }
    }
    os << "PROFILE_MAP_END\n";
    os << std::flush;
}

ProcessResult ProcessPipeline::run(const ProcessRequest& request) const {
    ProcessResult out;
    out.scan = request.scan;
    out.detector = request.detector;
    out.image_beam_x_mm = request.integration.image_beam_x_mm;
    out.image_beam_y_mm = request.integration.image_beam_y_mm;

    crystal::CrystalMetadata crystal = request.crystal;
    OrientationMatrix orientation = request.orientation;
    PredictionSettings prediction = request.prediction;

    if (request.enable_postrefinement) {
        const util::ScopedStage probe_stage(util::Stage::PostRefProbe);
        PredictionRequest probe = {
            crystal,
            orientation,
            request.detector,
            request.scan,
            prediction
        };
        const auto probe_spots =
            ReflectionPredictor{}.predict(probe).reflections;
        std::vector<refinement::PostRefObservation> obs;
        obs.reserve(probe_spots.size());
        for (const auto& s : probe_spots) {
            refinement::PostRefObservation o;
            o.h = s.h;
            o.k = s.k;
            o.l = s.l;
            o.phi_obs_deg = 0.5 * (s.phi_begin_deg + s.phi_end_deg);
            o.weight = s.full ? 0.5 : 1.5;
            obs.push_back(o);
        }
        out.postrefinement = refinement::PostRefiner{}.refine(
            crystal,
            orientation,
            request.detector.wavelength_A,
            prediction.mosaic_spread_deg,
            obs,
            request.postrefinement
        );
        if (out.postrefinement.ok) {
            orientation = out.postrefinement.orientation;
            prediction.mosaic_spread_deg =
                out.postrefinement.parameters.mosaic_spread_deg;
        }
    }

    PredictionRequest pred_req;
    pred_req.crystal = crystal;
    pred_req.orientation = orientation;
    pred_req.detector = request.detector;
    pred_req.scan = request.scan;
    pred_req.settings = prediction;
    {
        const util::ScopedStage predict_stage(util::Stage::Predict);
        out.predictions = ReflectionPredictor{}.predict(pred_req).reflections;
    }

    // Size the MEAS peak box from the image (MOSFLM raster / CONTROL
    // SpotExtent) when the caller left peak_half unset. SEPARATION alone
    // yields ±3 px on CCP4 insulin (~7×7) around ~11–13 px spots; wings
    // then sit in the background rim and summation I falls ~5× vs F77.
    MeasurementBoxSettings measurement = request.measurement;
    if ((request.use_meas || request.use_profile) &&
        measurement.peak_half_px < 0 &&
        !(measurement.half_box_map &&
          !measurement.half_box_map->half_box.empty())) {
        const util::ScopedStage box_stage(util::Stage::BoxSize);
        const double beam_x = request.integration.image_beam_x_mm;
        const double beam_y = request.integration.image_beam_y_mm;
        const double px = std::max(request.detector.pixel_size_x_mm, 1e-9);
        const double py = std::max(request.detector.pixel_size_y_mm, 1e-9);
        std::vector<std::pair<double, double>> centres;
        centres.reserve(out.predictions.size());
        for (const auto& p : out.predictions) {
            double xdet = 0.0;
            double ydet = 0.0;
            cpp_mm_to_mosflm_xdet_yscale(
                p.x_mm, p.y_mm, beam_x, beam_y, px, py,
                request.detector.yscale, xdet, ydet
            );
            centres.emplace_back(xdet, ydet);
        }
        SpotExtentEstimator est;
        est.set_grid(
            5, 5, request.image.metadata.width, request.image.metadata.height
        );
        est.add(request.image, centres);
        if (const auto ext = est.result()) {
            const int half = std::clamp(
                ext->half_box_max > 0 ? ext->half_box_max : ext->half_box,
                2, 14
            );
            measurement.peak_half_px = half;
            if (measurement.bg_rim_px < 3) {
                measurement.bg_rim_px = 3;
            }
            if (const auto hb = est.half_box_map()) {
                measurement.half_box_map = hb;
            }
        }
    }

    IntegrationRequest ireq{
        request.image,
        request.detector,
        out.predictions,
        request.integration
    };

    {
    const util::ScopedStage fit_stage(util::Stage::Fit);
    if (request.use_profile) {
        StandardProfileSettings ps = request.profile;
        ps.box = measurement;
        out.profile_observations =
            StandardProfileFitter{}.fit(ireq, ps, &out.profile_learned);
        out.integrated.reserve(out.profile_observations.size());
        out.meas_observations.reserve(out.profile_observations.size());
        for (const auto& p : out.profile_observations) {
            if (p.overlapped) {
                ++out.n_overlapped;
            }
            if (p.profile_ok) {
                ++out.n_profile_ok;
            }
            out.meas_observations.push_back(p);
            out.integrated.push_back(p);
        }
    } else if (request.use_meas) {
        out.meas_observations =
            MeasIntegrator{}.integrate(ireq, measurement);
        out.integrated.reserve(out.meas_observations.size());
        for (const auto& m : out.meas_observations) {
            if (m.overlapped) {
                ++out.n_overlapped;
            }
            out.integrated.push_back(m);
        }
    } else {
        out.integrated = SummationIntegrator{}.integrate(ireq);
    }
    }

    const util::ScopedStage rows_stage(util::Stage::Rows);

    // Index predictions by (h,k,l) for φ / partial metadata.
    struct PredMeta {
        double phi_begin{};
        double phi_end{};
        bool full{true};
        double x_mm{};
        double y_mm{};
        double phi_calc{std::numeric_limits<double>::quiet_NaN()};
        double fraction{1.0};
    };
    std::vector<PredMeta> pred_meta;
    pred_meta.reserve(out.predictions.size());
    for (const auto& p : out.predictions) {
        pred_meta.push_back(
            {p.phi_begin_deg, p.phi_end_deg, p.full, p.x_mm, p.y_mm,
             p.phi_calc_deg, p.fraction}
        );
    }

    const double beam_x = request.integration.mosflm_detector_axes
                              ? request.integration.image_beam_x_mm
                              : request.image.metadata.beam_x_mm;
    const double beam_y = request.integration.mosflm_detector_axes
                              ? request.integration.image_beam_y_mm
                              : request.image.metadata.beam_y_mm;
    const double px = request.detector.pixel_size_x_mm > 0.0
                          ? request.detector.pixel_size_x_mm
                          : 0.0816;
    const double py = request.detector.pixel_size_y_mm > 0.0
                          ? request.detector.pixel_size_y_mm
                          : 0.0816;
    // The spindle the predictions were made about; zeta is measured against it.
    const Eigen::Vector3d spindle =
        spindle_axis_unit(prediction.spindle_ay, prediction.spindle_az);

    const std::size_t n = out.integrated.size();
    out.mosflm_reflections.reserve(n);
    out.mtz_reflections.reserve(n);
    out.omit_events.reserve(out.omit_events.size() + n / 8);

    const auto record_omit = [&](const PredMeta& pm, std::uint8_t reason) {
        double xdet = 0.0;
        double ydet = 0.0;
        cpp_mm_to_mosflm_xdet_yscale(
            pm.x_mm, pm.y_mm, beam_x, beam_y, px, py,
            request.detector.yscale, xdet, ydet
        );
        out.omit_events.push_back(
            {static_cast<float>(xdet), static_cast<float>(ydet), 0, reason}
        );
    };

    for (std::size_t i = 0; i < n; ++i) {
        const auto& r = out.integrated[i];
        const PredMeta& pm =
            (i < pred_meta.size())
                ? pred_meta[i]
                : PredMeta{0.0, 0.0, true, r.x_mm, r.y_mm};

        // Unmeasured / failed box → omit (IGFLAG 0 / −128 stand-in).
        if (!r.ok) {
            ++out.n_omitted;
            ++out.n_omit_not_ok;
            record_omit(pm, 1);
            continue;
        }

        const ProfileObservation* po = nullptr;
        if (request.use_profile && i < out.profile_observations.size()) {
            po = &out.profile_observations[i];
        }
        // A neighbour inside the measurement box mixes the two intensities.
        // The row is kept with an internal bit so the mosaicity sample can
        // see the peak frame; the summed MTZ drops these slices.
        const bool overlapped =
            po != nullptr
                ? po->overlapped
                : (i < out.meas_observations.size() &&
                   out.meas_observations[i].overlapped);

        int ibad = 0;
        if (po != nullptr) {
            if (po->profile_ok && po->profile_sigma > 0.0 &&
                po->profile_intensity <
                    -kNegProfileSigma * po->profile_sigma) {
                ibad |= kIbadNegProfile;
            }
            // Non-flat background: many rim pixels rejected. Relative to the
            // rim size (Eiger rims hold ~240 px, where 8 is only ~3%).
            if (po->n_bg_rejected > std::max(8, po->npix_bg / 10)) {
                ibad |= kIbadBgratio;
            }
            if (po->npix_bg < 4) {
                ibad |= kIbadFewBg;
            }
            if (po->n_overload > 0) {
                ibad |= kIbadOverload;
            }
        } else if (i < out.meas_observations.size()) {
            const auto& m = out.meas_observations[i];
            if (m.n_bg_rejected > std::max(8, m.npix_bg / 10)) {
                ibad |= kIbadBgratio;
            }
            if (m.npix_bg < 4) {
                ibad |= kIbadFewBg;
            }
            if (m.n_overload > 0) {
                ibad |= kIbadOverload;
            }
        }

        // Too-few-bg (−64) is omitted by WRMTZ.
        if ((ibad & kIbadFewBg) != 0 && (ibad & ~kIbadFewBg) == 0) {
            ++out.n_omitted;
            ++out.n_omit_few_bg;
            record_omit(pm, 2);
            continue;
        }

        crystal::MosflmReflection row;
        row.h = r.h;
        row.k = r.k;
        row.l = r.l;
        row.h0 = r.h;
        row.k0 = r.k;
        row.l0 = r.l;
        row.batch = 1;
        // MOSFLM convention: I/SIGI = summation, IPR/SIGIPR = profile fit
        // (summation when the fit failed). The per-slice 2D profile fit
        // scatters ~15% vs pixel sums on fine-sliced Eiger data, while
        // summation agrees to ~2%, so I must not be overwritten by IPR
        // unless ``intensity_from_profile`` (CONTROL ``INTENSITY PROFILE``).
        row.intensity = static_cast<float>(r.intensity);
        row.sigma = static_cast<float>(r.sigma);
        // A box clipped by a module gap has no usable summation -- part of
        // the sum is simply missing -- but the profile fit measured it from
        // the pixels that survived. Take the profile for both columns, so
        // nothing downstream has to know the slice was clipped, and omit the
        // slice if the fit it depends on did not succeed.
        const bool summation_invalid =
            i < out.meas_observations.size() &&
            out.meas_observations[i].summation_invalid;
        if (summation_invalid) {
            if (po == nullptr || !po->profile_ok) {
                ++out.n_omitted;
                ++out.n_omit_not_ok;
                record_omit(pm, 1);
                continue;
            }
            row.intensity = static_cast<float>(po->profile_intensity);
            row.sigma = static_cast<float>(po->profile_sigma);
            row.ipr = row.intensity;
            row.sigipr = row.sigma;
        } else if (po != nullptr) {
            const bool use_prf =
                request.intensity_from_profile && po->profile_ok;
            row.intensity = static_cast<float>(
                use_prf ? po->profile_intensity : po->summation_intensity
            );
            row.sigma = static_cast<float>(
                use_prf ? po->profile_sigma : po->summation_sigma
            );
            row.ipr = static_cast<float>(
                po->profile_ok ? po->profile_intensity : po->summation_intensity
            );
            row.sigipr = static_cast<float>(
                po->profile_ok ? po->profile_sigma : po->summation_sigma
            );
        } else {
            row.ipr = row.intensity;
            row.sigipr = row.sigma;
        }

        const bool rocking = request.prediction.rocking_model &&
                             std::isfinite(pm.phi_calc);
        // φ at which the reflection is in diffracting position.
        const double mid =
            rocking ? pm.phi_calc : 0.5 * (pm.phi_begin + pm.phi_end);
        if (rocking) {
            // mosaic_spread_deg is σ_M here: width = 6 σφ = 6 σ_M / ζ.
            // The non-rocking branch below still treats it as a φ width.
            row.rot = static_cast<float>(pm.phi_calc);
            row.width = static_cast<float>(pm.phi_end - pm.phi_begin);
            row.fractioncalc = static_cast<float>(pm.fraction);
            row.mpart = pm.fraction < 0.99 ? 1 : 0;
            row.phi_obs = static_cast<float>(
                0.5 * (request.scan.phi_start_deg + request.scan.phi_end_deg)
            );
        } else {
            const double phi0 = pm.phi_begin;
            const double phi1 = pm.phi_end;
            const double width = std::max(0.0, phi1 - phi0);
            row.rot = static_cast<float>(0.5 * (phi0 + phi1));
            row.width = static_cast<float>(width);

            // FRACTIONCALC: fraction of the *intrinsic* rocking width on this
            // image (mosaic+divergence). Mid-frame Bragg hits are treated as
            // full even if Ewald sampling touched an osc endpoint.
            //
            // Important: when mosaic ≳ osc (default MOSAIC was 0.30° on 0.15°
            // frames), margin = 0.5·rocking eats the whole frame and every
            // whole-osc observation collapses to osc/mosaic = 0.5 — emptying
            // "fully recorded" zone views (e.g. hk0). Cap the mid-frame margin
            // to a fraction of the oscillation and treat whole-frame interior
            // hits as full.
            const double osc0 = request.scan.phi_start_deg;
            const double osc1 = request.scan.phi_end_deg;
            const double osc_w = std::max(1e-6, osc1 - osc0);
            const double mosaic = std::max(0.0, request.prediction.mosaic_spread_deg);
            const double div = std::max(
                request.prediction.divh_deg, request.prediction.divv_deg
            );
            const double phi_step =
                std::max(1e-6, request.prediction.phi_step_deg);
            const double rocking = std::max(mosaic + div, phi_step);
            const double margin = std::min(0.5 * rocking, 0.35 * osc_w);
            bool treat_full = pm.full;
            if (!treat_full && mid - osc0 > margin && osc1 - mid > margin) {
                treat_full = true;
            }
            const double lo = std::max(phi0, osc0);
            const double hi = std::min(phi1, osc1);
            const double overlap = std::max(0.0, hi - lo);
            // Reflection spans (almost) the whole frame with Bragg mid interior.
            if (!treat_full && overlap >= 0.98 * osc_w &&
                mid - osc0 > 0.05 * osc_w && osc1 - mid > 0.05 * osc_w) {
                treat_full = true;
            }
            if (treat_full) {
                row.fractioncalc = 1.0f;
            } else {
                row.fractioncalc = static_cast<float>(
                    std::min(1.0, overlap / rocking)
                );
            }
            row.mpart = treat_full ? 0 : 1;

            if (request.min_fractioncalc > 0.0 &&
                static_cast<double>(row.fractioncalc) < request.min_fractioncalc) {
                ++out.n_omitted;
                ++out.n_omit_minfrac;
                record_omit(pm, 3);
                continue;
            }

            // Full-equivalent intensities: scale partials by 1/FRACTIONCALC so
            // mean-I over HKL matches DIALS-style full-obs comparisons.
            if (request.scale_by_partiality) {
                const double frac =
                    std::max(0.05, static_cast<double>(row.fractioncalc));
                if (frac < 0.999) {
                    const double inv = 1.0 / frac;
                    row.intensity = static_cast<float>(
                        static_cast<double>(row.intensity) * inv
                    );
                    row.sigma = static_cast<float>(
                        static_cast<double>(row.sigma) * inv
                    );
                    row.ipr = static_cast<float>(
                        static_cast<double>(row.ipr) * inv
                    );
                    row.sigipr = static_cast<float>(
                        static_cast<double>(row.sigipr) * inv
                    );
                }
            }
        }

        // CORRECT-lite AIR absorption: path length through air beyond the
        // crystal–detector baseline (XDS AIR= stand-in).
        if (request.air_absorption_mm_inv > 0.0 &&
            request.detector.distance_mm > 0.0) {
            const double dx = pm.x_mm - request.detector.beam_x_mm;
            const double dy = pm.y_mm - request.detector.beam_y_mm;
            const double rad = std::hypot(dx, dy);
            const double path =
                std::hypot(request.detector.distance_mm, rad);
            const double extra =
                std::max(0.0, path - request.detector.distance_mm);
            const double corr =
                std::exp(request.air_absorption_mm_inv * extra);
            row.intensity = static_cast<float>(
                static_cast<double>(row.intensity) * corr
            );
            row.sigma = static_cast<float>(
                static_cast<double>(row.sigma) * corr
            );
            row.ipr = static_cast<float>(
                static_cast<double>(row.ipr) * corr
            );
            row.sigipr = static_cast<float>(
                static_cast<double>(row.sigipr) * corr
            );
        }

        double xdet = 0.0;
        double ydet = 0.0;
        // Same YSCALE-aware map as MeasurementBox / StandardProfile.
        cpp_mm_to_mosflm_xdet_yscale(
            pm.x_mm,
            pm.y_mm,
            beam_x,
            beam_y,
            px,
            py,
            request.detector.yscale,
            xdet,
            ydet
        );
        row.xdet = static_cast<float>(xdet);
        row.ydet = static_cast<float>(ydet);
        // XDS-style average 3D profile of strong slices (logged per batch).
        if (request.integration.mosflm_detector_axes && rocking &&
            po != nullptr && ibad == 0 && po->summation_sigma > 0.0 &&
            po->summation_intensity >= 3.0 * po->summation_sigma) {
            const double osc =
                request.scan.phi_end_deg - request.scan.phi_start_deg;
            if (osc > 0.0) {
                accumulate_profile(
                    out.profile_log, request.image, xdet, ydet,
                    po->box_half_px, *po,
                    (0.5 * (request.scan.phi_start_deg + request.scan.phi_end_deg) -
                     pm.phi_calc) / osc,
                    osc
                );
            }
        }

        // Stage B of doc/PL_3D_EWALD_PROFILE_PLAN.md: the same slices in
        // standard reflection coordinates.
        //
        // The gate is deliberately NOT the profile log's ``I >= 3 sigma``.
        // That is a test on the *slice*, and it is satisfied only near the
        // rocking maximum for anything but the strongest reflections, so the
        // eps3 distribution it feeds is truncated -- the measured width would
        // report how many slices per reflection clear the cut, not sigma_M.
        // With ``I_slice = fraction * I_total``, asking whether the whole
        // reflection is strong is ``I_slice >= 3 sigma * fraction``, which
        // admits a strong reflection's tail slices and spans the curve.
        if (request.integration.eps_probe &&
            request.integration.mosflm_detector_axes && rocking &&
            po != nullptr && ibad == 0 && po->summation_sigma > 0.0 &&
            std::isfinite(pm.phi_calc) &&
            po->summation_intensity >=
                3.0 * po->summation_sigma * std::max(pm.fraction, 0.02)) {
            const double osc =
                request.scan.phi_end_deg - request.scan.phi_start_deg;
            if (osc > 0.0) {
                out.eps_log.zeta_floor = std::max(prediction.min_zeta, 1e-6);
                accumulate_eps(
                    out.eps_log, request.image, request.detector, spindle,
                    row.h, row.k, row.l,
                    pm.x_mm, pm.y_mm, pm.phi_calc,
                    0.5 * (request.scan.phi_start_deg +
                           request.scan.phi_end_deg),
                    osc, xdet, ydet, po->box_half_px,
                    po->summation_sigma, *po
                );
            }
        }

        // Observed centroid: pixel (col,row) == XDET/YDET on MOSFLM axes.
        if (request.integration.mosflm_detector_axes && po != nullptr &&
            std::isfinite(po->xobs_px) && std::isfinite(po->yobs_px)) {
            row.xdet_obs = static_cast<float>(po->xobs_px);
            row.ydet_obs = static_cast<float>(po->yobs_px);
        }

        // Aperture correction: the peak box holds only this fraction of a
        // spot with long tails (measured on strong spots at this distance
        // from the rotation axis). Floor f at 0.5 so 1/f ≤ 2× — a lower
        // stored fraction (high-2θ) no longer over-scales weak spots by ~3×.
        if (request.measurement.aperture) {
            const double f_raw = request.measurement.aperture->at(xdet, ydet);
            const double f = std::max(f_raw, 0.5);
            if (f > 0.0 && f < 1.0) {
                row.intensity = static_cast<float>(row.intensity / f);
                row.sigma = static_cast<float>(row.sigma / f);
                row.ipr = static_cast<float>(row.ipr / f);
                row.sigipr = static_cast<float>(row.sigipr / f);
            }
        }

        if (request.integration.rotation_lp) {
            // Rotation-method LP: s1 from UB·h rotated to the reflecting φ.
            const double lam = request.detector.wavelength_A;
            const Eigen::Vector3d s0(0.0, 0.0, lam > 0.0 ? 1.0 / lam : 1.0);
            const Eigen::Vector3d axis = spindle_axis_unit(
                request.prediction.spindle_ay, request.prediction.spindle_az
            );
            const Eigen::Vector3d s1 =
                s0 + rotation_about_axis_deg(axis, mid) *
                         orientation.miller_to_lab(r.h, r.k, r.l);
            const double corr = rotation_lp_correction(
                s0, s1, axis, Eigen::Vector3d::UnitY(),
                request.integration.polarization_fraction
            );
            row.intensity = static_cast<float>(row.intensity * corr);
            row.sigma = static_cast<float>(row.sigma * corr);
            row.ipr = static_cast<float>(row.ipr * corr);
            row.sigipr = static_cast<float>(row.sigipr * corr);
            // Intensity-unit floor after LP (raw counts were floored before
            // corr; without this, tiny 1/L undoes that floor near the axis).
            if (!(row.sigma >= static_cast<float>(kPostLpSigmaFloor))) {
                row.sigma = static_cast<float>(kPostLpSigmaFloor);
            }
            if (!(row.sigipr >= static_cast<float>(kPostLpSigmaFloor))) {
                row.sigipr = static_cast<float>(kPostLpSigmaFloor);
            }
            // LP column = factor the raw intensity was divided by (L·P).
            row.lp = static_cast<float>(1.0 / corr);
        } else {
            row.lp = static_cast<float>(lp_factor(
                request.detector, pm.x_mm, pm.y_mm,
                request.integration.polarization_fraction
            ));
        }

        // BGPKRATIOS, as MOSFLM: PKRATIO only for a fully recorded spot with
        // no overloaded pixel (0 for partials, so FLAG bit 2 never rejects a
        // partial slice), BGRATIO and the gradient from the background plane.
        const MeasObservation* mo =
            po != nullptr ? static_cast<const MeasObservation*>(po)
            : i < out.meas_observations.size() ? &out.meas_observations[i]
                                               : nullptr;
        if (mo != nullptr) {
            const bool full_fit = po != nullptr && po->profile_ok && row.mpart == 0 && po->n_overload == 0;
            const double pkratio = full_fit ? po->profile_gof : 0.0;
            if (pkratio > kPkratioLimit) {
                ibad |= kIbadPkratio;
            }
            row.bgpkratios = encode_bgpkratios(background_ratio(*mo), pkratio, background_gradient(*mo));
        }

        // FLAG: 0 good; else IBAD bits (Aimless rejects non-zero by default).
        // Bit 4 is I_prf < −5σ. Bit 2 is PKRATIO above 5 on a full. Bit 16
        // is a saturated peak pixel. Bit 512 marks a spatial overlap for the
        // in-memory mosaicity sample and is stripped by the partial sum.
        row.flag = ibad;
        if (overlapped) {
            row.flag |= kFlagSpatialOverlap;
            ++out.n_overlap_flagged;
        }

        // ASUPUT-style ASU packing for output indices.
        crystal::MtzAdapter::reduce_to_asu(
            crystal.spacegroup, row.h, row.k, row.l, row.misym
        );

        out.mosflm_reflections.push_back(row);
        out.mtz_reflections.push_back(
            {row.h, row.k, row.l, row.intensity, row.sigma}
        );
    }

    // Silence unused constant warning if edge bit unused for now.
    (void)kIbadBgGradient;
    (void)kIbadEdge;
    (void)kOmitOffDetector;

    return out;
}

void ProcessPipeline::write_mtz(
    const std::filesystem::path& path,
    const crystal::CrystalMetadata& crystal,
    const ProcessResult& result,
    double wavelength_A,
    bool reindex_to_asu
) {
    if (!result.mosflm_reflections.empty()) {
        crystal::MtzAdapter::write_mosflm(
            path, crystal, result.mosflm_reflections, wavelength_A,
            result.batch_scans, reindex_to_asu
        );
    } else {
        crystal::MtzAdapter::write_simple(
            path, crystal, result.mtz_reflections
        );
    }
}

ProcessRequest ProcessPipeline::known_indexed_insulin(
    const image::DiffractionImage& image
) {
    Eigen::Matrix3d A;
    A << -0.012237, -0.000358, -0.002626, 0.002191, 0.005616, -0.010974,
        0.001492, -0.011185, -0.005426;

    DetectorGeometry det = image.metadata.to_detector_geometry();
    det.beam_x_mm = 0.0;
    det.beam_y_mm = 0.0;
    if (det.distance_mm <= 0.0) {
        det.distance_mm = 160.0;
    }
    if (det.wavelength_A <= 0.0) {
        det.wavelength_A = 0.9790;
    }
    if (det.pixel_size_x_mm <= 0.0) {
        det.pixel_size_x_mm = 0.0816;
        det.pixel_size_y_mm = 0.0816;
    }
    det.yscale = 0.9921;
    det.tilt_mrad = -83.0;
    det.twist_mrad = -140.0;
    det.use_rotmat2 = true;

    ScanRange scan;
    scan.phi_start_deg = image.metadata.oscillation_start_deg;
    scan.phi_end_deg = image.metadata.oscillation_start_deg +
                       image.metadata.oscillation_range_deg;
    if (scan.phi_end_deg <= scan.phi_start_deg) {
        scan.phi_start_deg = 0.0;
        scan.phi_end_deg = 1.0;
    }

    PredictionSettings prediction;
    prediction.dmin_A = 1.45;
    prediction.dmax_A = 200.0;
    prediction.ewald_tolerance_Ainv = 0.0025;
    prediction.mosaic_spread_deg = 0.30;
    prediction.phi_step_deg = 0.025;
    prediction.apply_systematic_absences = true;
    prediction.exclude_ice_rings = false;
    // The blind cone is resolution-dependent: a reflection is reachable while
    // |axis·q̂| ≤ sqrt(1 − (λ/2d)²), which is 0.945 at 1.5 Å but 0.9988 at
    // 10 Å, so any fixed cusp_fraction over-culls at low resolution. min_zeta
    // already guards the blind region with the geometry's own ζ, and the Ewald
    // solver returns nothing for reflections that never reach the sphere.
    prediction.exclude_cusp = false;
    prediction.cusp_fraction = 0.035;
    prediction.max_phi_width_deg = 5.0;
    prediction.apply_reek_detector_margin = true;
    prediction.detector_margin_px = 24.0;
    prediction.widen_ewald_with_mosaic = true;
    prediction.mosaic_ewald_scale = 0.55;

    IntegrationSettings integration;
    integration.box_half_px = 3;
    integration.bg_frame_px = 2;
    // Match PROCESS: rotation LP correction, not multiply-by-L·P.
    integration.apply_lp = false;
    integration.rotation_lp = true;
    integration.mosflm_detector_axes = true;
    integration.image_beam_x_mm = image.metadata.beam_x_mm;
    integration.image_beam_y_mm = image.metadata.beam_y_mm;

    MeasurementBoxSettings measurement;
    measurement.separation_x_mm = 0.57;
    measurement.separation_y_mm = 0.57;
    measurement.bg_rim_px = 2;
    measurement.bg_reject_nsigma = 3.0;
    measurement.mark_overlaps = true;
    measurement.integrate_overlaps = true;

    StandardProfileSettings profile;
    profile.box = measurement;
    profile.learn_min_isigi = 5.0;
    profile.min_learners = 8;
    profile.fallback_sigma_px = 1.5;
    profile.prefer_profile = true;
    profile.n_bins_x = 5;
    profile.n_bins_y = 5;

    refinement::PostRefinementSettings postref;
    const bool enable_postref = false;

    return ProcessRequest{
        crystal::CrystalMetadata::from_parameters(
            78.190, 78.190, 78.190, 90.0, 90.0, 90.0, "I 2 3"
        ),
        OrientationMatrix::from_mosflm_orientation_matrix(A),
        det,
        scan,
        prediction,
        integration,
        measurement,
        profile,
        /*use_profile=*/true,
        /*intensity_from_profile=*/false,
        /*use_meas=*/true,
        enable_postref,
        postref,
        // Oracle differentials keep all fractions; CONTROL default is 0.5.
        0.0,
        true,   // scale_by_partiality
        0.0,    // air_absorption_mm_inv
        image
    };
}

}  // namespace mosflm::diffraction
