#include "mosflm/diffraction/ReflectionPredictor.hpp"

#include "mosflm/crystal/SpaceGroupInfo.hpp"
#include "mosflm/util/StageAccount.hpp"

#include "mosflm/geometry/LabFrame.hpp"
#include "mosflm/geometry/ReciprocalLattice.hpp"
#include "mosflm/geometry/UnitCell.hpp"

#include <gemmi/symmetry.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <mutex>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace mosflm::diffraction {

namespace {

/// d-spacing from a precomputed reciprocal orthogonalization matrix.
/// Arithmetically identical to ReciprocalLattice::d_spacing, which rebuilds
/// that matrix -- four trig calls plus volume() -- on every call. The
/// prediction loops below run (2*max_h+1)(2*max_k+1)(2*max_l+1) iterations
/// per frame, about 2.0 M for thaumatin at 1.30 A, so rebuilding it per
/// candidate made it one of the hottest paths in a profile of PROCESS.
[[nodiscard]] inline double d_from_matrix(
    const Eigen::Matrix3d& a_recip, int h, int k, int l
) {
    const Eigen::Vector3d r =
        a_recip * Eigen::Vector3d(h, k, l);
    const double len = r.norm();
    if (len <= 0.0) {
        return 0.0;
    }
    return 1.0 / len;
}

}  // namespace
namespace {

bool on_detector(
    const DetectorGeometry& det,
    double x_mm,
    double y_mm,
    double margin_px,
    bool use_panel_beam,
    double panel_beam_x_mm,
    double panel_beam_y_mm
) {
    return spot_on_panel(
        det,
        x_mm,
        y_mm,
        margin_px,
        use_panel_beam,
        panel_beam_x_mm,
        panel_beam_y_mm
    );
}

/// Wrap x into the solver's canonical (-180, 180].
double wrap180(double x) {
    return x - 360.0 * std::floor((x + 180.0) / 360.0);
}

/// MOSFLM DPSCHOOSE / REEK ice-ring resolution bands (Å), high→low inclusive.
bool in_ice_ring_shell(double d_A) {
    static constexpr double kBands[][2] = {
        {3.940, 3.860}, {3.705, 3.635}, {3.465, 3.415}, {2.690, 2.650},
        {2.265, 2.235}, {2.090, 2.070}, {1.960, 1.940}, {1.925, 1.915},
        {1.895, 1.885}, {1.730, 1.720}, {1.532, 1.522}, {1.480, 1.470},
        {1.450, 1.440}, {1.380, 1.365}, {1.305, 1.298}, {1.267, 1.260},
        {1.228, 1.222}, {1.175, 1.170}, {1.128, 1.124},
    };
    for (const auto& b : kBands) {
        if (d_A <= b[0] && d_A >= b[1]) {
            return true;
        }
    }
    return false;
}

struct EvalPhi {
    bool ok{false};
    double x_mm{0.0};
    double y_mm{0.0};
};

EvalPhi evaluate_phi(
    const Eigen::Vector3d& q0,
    double phi_deg,
    const Eigen::Vector3d& s0,
    double inv_lambda,
    double ewald_tol,
    const DetectorGeometry& det,
    double margin_px,
    bool use_panel_beam,
    double panel_beam_x_mm,
    double panel_beam_y_mm,
    const Eigen::Vector3d& axis
) {
    EvalPhi out;
    const Eigen::Vector3d q = rotation_about_axis_deg(axis, phi_deg) * q0;
    const Eigen::Vector3d s1 = s0 + q;
    if (std::fabs(s1.norm() - inv_lambda) > ewald_tol) {
        return out;
    }
    if (!det.lab_to_detector_mm(s1, out.x_mm, out.y_mm)) {
        return out;
    }
    if (!on_detector(
            det,
            out.x_mm,
            out.y_mm,
            margin_px,
            use_panel_beam,
            panel_beam_x_mm,
            panel_beam_y_mm
        )) {
        return out;
    }
    out.ok = true;
    return out;
}

/// Standard normal CDF.
double norm_cdf(double z) {
    return 0.5 * std::erfc(-z / std::sqrt(2.0));
}

/// Rocking-curve prediction: analytic Ewald φc + Gaussian rocking curve.
/// Everything the per-root body needs that one frame cannot change, plus
/// the three numbers that it can.
///
/// The body below is the ONLY implementation of "turn a raw Ewald root into
/// zero or one PredictedReflection". Both the per-frame enumeration and the
/// table lookup call it, so they cannot drift: byte-identity between them is
/// structural rather than a property to be re-verified after every edit.
struct RootContext {
    const DetectorGeometry* det{nullptr};
    Eigen::Vector3d s0{};
    Eigen::Vector3d axis{};
    double lambda{0.0};
    double sigma_m{0.0};
    double sigma_d{0.0};
    double min_zeta{0.0};
    double margin_px{0.0};
    bool use_panel_beam{false};
    double panel_beam_x_mm{0.0};
    double panel_beam_y_mm{0.0};
    // Per frame.
    double f0{0.0};
    double f1{0.0};
    double fmid{0.0};
};

/// Append the reflection for one raw root, or nothing if it misses.
void emit_root(
    const RootContext& cx,
    int h,
    int k,
    int l,
    const Eigen::Vector3d& q0,
    double phic_raw,
    std::vector<PredictedReflection>& spots
) {
    // Unwrap phi_c to the period nearest this frame.
    const double phic = phic_raw +
                        360.0 * std::round((cx.fmid - phic_raw) / 360.0);
    const Eigen::Vector3d s1 =
        cx.s0 + rotation_about_axis_deg(cx.axis, phic) * q0;
    // XDS zeta = |m2.e1| with unit e1 = s1 x s0/|s1 x s0|. Without the
    // normalisation zeta carries an extra sin2theta and low-resolution
    // widths come out ~10x too wide.
    const Eigen::Vector3d e1 = s1.cross(cx.s0);
    const double e1n = e1.norm();
    if (e1n < 1e-12) {
        return;
    }
    const double zeta = std::fabs(cx.axis.dot(e1) / e1n);
    if (zeta < std::max(cx.min_zeta, 1e-6)) {
        return;
    }
    // sigma_phi combines mosaicity (sigma_M/zeta) and beam divergence so the
    // domain is not mosaicity-only when SIGMAB is set.
    const double sigma_m_phi = cx.sigma_m / zeta;
    const double sigma = std::hypot(sigma_m_phi, cx.sigma_d);
    // Predict only within the +/-2 sigma core (+ one osc), not the old
    // 4 sigma + 2.osc skirts that filled NEWALD with background-only slices
    // (thaumatin: ~9k -> target ~4k). Stage 3 tried +/-4 sigma + osc: preds
    // rose 11M->14M but integrated stayed flat -- the extras were all !ok.
    // Priority 2: 3 sigma + osc -> 2.5 sigma + osc reached 1.15x XDS.
    // Follow-on (2026-12-06): 2.0 sigma + osc toward <=1.10x after GAPFIT
    // left NEWALD still ~1.14x on the gated product.
    const double osc = std::max(cx.f1 - cx.f0, 0.0);
    const double reach = 2.0 * sigma + osc;
    if (phic + reach < cx.f0 || phic - reach > cx.f1) {
        return;
    }
    const double frac = norm_cdf((cx.f1 - phic) / sigma) -
                        norm_cdf((cx.f0 - phic) / sigma);
    PredictedReflection spot;
    if (!cx.det->lab_to_detector_mm(s1, spot.x_mm, spot.y_mm) ||
        !on_detector(
            *cx.det,
            spot.x_mm,
            spot.y_mm,
            cx.margin_px,
            cx.use_panel_beam,
            cx.panel_beam_x_mm,
            cx.panel_beam_y_mm
        )) {
        return;
    }
    spot.h = h;
    spot.k = k;
    spot.l = l;
    spot.phi_calc_deg = phic;
    // Mosaicity-only +/-3 sigma width for AUTOSIGMA zeta recovery;
    // divergence widens the on-frame fraction above.
    spot.phi_begin_deg = phic - 3.0 * sigma_m_phi;
    spot.phi_end_deg = phic + 3.0 * sigma_m_phi;
    spot.fraction = frac;
    spot.full = frac > 0.99;
    spots.push_back(spot);
}

/// One Ewald root, stripped to what no frame can change.
///
/// `phic` is the solver's RAW output, in its canonical (-180, 180]. Storing
/// it unmodified is what keeps the table path bit-exact: `emit_root` applies
/// the same period unwrap to the same bits it would have seen without a
/// table. Everything downstream of the unwrap -- s1, zeta, sigma, the
/// detector position -- is recomputed per frame rather than cached, because
/// all of it depends on the unwrapped angle and therefore on the frame.
struct InvariantRoot {
    int h{};
    int k{};
    int l{};
    double phic{};
};

/// The frame-invariant roots for one frozen geometry, sorted by `phic`.
struct PredictionTable {
    std::vector<InvariantRoot> roots;
    /// Widest 2.sigma any root can claim, used to bound the frame window.
    double reach_max{0.0};
};

/// Enumerate every root the frame-independent filters admit.
///
/// Only resolution, systematic absences and the cusp test run here: each
/// depends solely on (h, k, l) and the frozen geometry. The zeta cut and the
/// detector test are deliberately NOT applied, even though they would shrink
/// the table, because both read s1, which depends on the per-frame period
/// unwrap. Applying them here could differ from the enumeration path by an
/// ulp at a boundary, and a boundary flip is a changed reflection.
PredictionTable build_prediction_table(
    const PredictionRequest& request,
    const UnitCell& cell,
    const ReciprocalLattice& recip,
    double inv_lambda,
    std::size_t size_hint
) {
    const auto& st = request.settings;
    const double lambda = 1.0 / inv_lambda;
    const Eigen::Matrix3d& UB = request.orientation.ub();
    const Eigen::Vector3d axis =
        spindle_axis_unit(st.spindle_ay, st.spindle_az);

    gemmi::GroupOps gops;
    bool filter_abs =
        st.apply_systematic_absences && request.crystal.spacegroup != nullptr;
    if (filter_abs) {
        gops = request.crystal.spacegroup->operations();
        if (crystal::SpaceGroupInfo::has_no_systematic_absences(gops)) {
            filter_abs = false;
        }
    }
    const int max_h = static_cast<int>(std::ceil(cell.a / st.dmin_A)) + 1;
    const int max_k = static_cast<int>(std::ceil(cell.b / st.dmin_A)) + 1;
    const int max_l = static_cast<int>(std::ceil(cell.c / st.dmin_A)) + 1;
    const Eigen::Matrix3d a_recip = recip.cell.orthogonalization_matrix();

    PredictionTable table;
    // Growth doubling on a few million roots is the table's whole memory
    // cost: without a hint the vector transiently holds two copies, and the
    // old table is still alive while this one is built. The previous build's
    // size is an exact hint for every rebuild after the first.
    if (size_hint > 0) {
        table.roots.reserve(size_hint);
    }
    for (int h = -max_h; h <= max_h; ++h) {
        for (int k = -max_k; k <= max_k; ++k) {
            for (int l = -max_l; l <= max_l; ++l) {
                if (h == 0 && k == 0 && l == 0) {
                    continue;
                }
                const double d_A = d_from_matrix(a_recip, h, k, l);
                if (d_A < st.dmin_A || d_A > st.dmax_A ||
                    (st.exclude_ice_rings && in_ice_ring_shell(d_A))) {
                    continue;
                }
                if (filter_abs && gops.is_systematically_absent({h, k, l})) {
                    continue;
                }
                const Eigen::Vector3d q0 = UB * Eigen::Vector3d(h, k, l);
                const double qn = q0.norm();
                if (st.exclude_cusp && qn > 1e-12 &&
                    std::fabs(axis.dot(q0)) / qn > 1.0 - st.cusp_fraction) {
                    continue;
                }
                for (double phic :
                     ewald_phi_solutions_about_axis_deg(q0, lambda, axis)) {
                    table.roots.push_back({h, k, l, phic});
                }
            }
        }
    }
    std::sort(
        table.roots.begin(),
        table.roots.end(),
        [](const InvariantRoot& a, const InvariantRoot& b) {
            return a.phic < b.phic;
        }
    );
    // reach = 2.sigma + osc, and sigma = hypot(sigma_M/zeta, sigma_D) is
    // largest at the smallest zeta a root may have. The caller adds osc.
    const double sigma_m = std::max(st.mosaic_spread_deg, 1e-4);
    const double sigma_d = 0.5 * std::max({st.divh_deg, st.divv_deg, 0.0});
    const double zeta_min = std::max(st.min_zeta, 1e-6);
    table.reach_max = 2.0 * std::hypot(sigma_m / zeta_min, sigma_d);
    return table;
}

/// Bit pattern of a double, so the cache key compares exactly.
std::uint64_t bits_of(double v) {
    std::uint64_t u = 0;
    std::memcpy(&u, &v, sizeof(u));
    return u;
}

/// Everything the table depends on. A miss rebuilds, so correctness never
/// rests on the claim that geometry is frozen per chunk -- only speed does.
std::string prediction_table_key(
    const PredictionRequest& request,
    const UnitCell& cell
) {
    const auto& st = request.settings;
    const auto& det = request.detector;
    std::ostringstream ks;
    const Eigen::Matrix3d& UB = request.orientation.ub();
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            ks << bits_of(UB(i, j)) << ':';
        }
    }
    ks << bits_of(cell.a) << ':' << bits_of(cell.b) << ':'
       << bits_of(cell.c) << ':' << bits_of(cell.alpha_deg) << ':'
       << bits_of(cell.beta_deg) << ':' << bits_of(cell.gamma_deg) << ':'
       << bits_of(det.wavelength_A) << ':'
       << bits_of(st.spindle_ay) << ':' << bits_of(st.spindle_az) << ':'
       << bits_of(st.dmin_A) << ':' << bits_of(st.dmax_A) << ':'
       << bits_of(st.mosaic_spread_deg) << ':'
       << bits_of(st.divh_deg) << ':' << bits_of(st.divv_deg) << ':'
       << bits_of(st.min_zeta) << ':' << bits_of(st.cusp_fraction) << ':'
       << st.exclude_cusp << ':' << st.exclude_ice_rings << ':'
       << st.apply_systematic_absences << ':'
       << static_cast<const void*>(request.crystal.spacegroup) << ':';
    return ks.str();
}

std::mutex& prediction_table_mu() {
    static std::mutex m;
    return m;
}

/// The table for this geometry, built once and shared.
///
/// Built under the lock so ten threads cannot all miss and all rebuild. The
/// blocking that costs (section 16.5) is measured in rebuilds per chunk, and
/// there are twelve of those in a 300-frame run against 300 frames of saved
/// enumeration.
std::shared_ptr<const PredictionTable> prediction_table_for(
    const PredictionRequest& request,
    const UnitCell& cell,
    const ReciprocalLattice& recip,
    double inv_lambda
) {
    const std::string key = prediction_table_key(request, cell);
    std::lock_guard<std::mutex> lock(prediction_table_mu());
    static std::string cached_key;
    static std::shared_ptr<const PredictionTable> cached;
    if (cached && cached_key == key) {
        return cached;
    }
    const std::size_t hint = cached ? cached->roots.size() : 0;
    auto built = std::make_shared<const PredictionTable>(
        build_prediction_table(request, cell, recip, inv_lambda, hint)
    );
    cached_key = key;
    cached = built;
    return built;
}

PredictionResult predict_rocking(
    const PredictionRequest& request,
    const UnitCell& cell,
    const ReciprocalLattice& recip,
    const Eigen::Vector3d& s0,
    double inv_lambda
) {
    const auto& st = request.settings;
    const double f0 = request.scan.phi_start_deg;
    const double f1 = request.scan.phi_end_deg;
    const double fmid = 0.5 * (f0 + f1);
    // σ_M: standard deviation of ε = ζ Δφ (XDS REFLECTING_RANGE_E.S.D.).
    // σ_D: beam-divergence e.s.d. (half of MOSFLM DIVH/DIVV full-angles).
    // φ width combines both so the domain is not mosaicity-only when SIGMAB
    // has been seeded from spot widths.
    const double sigma_m = std::max(st.mosaic_spread_deg, 1e-4);
    const double sigma_d =
        0.5 * std::max({st.divh_deg, st.divv_deg, 0.0});
    const double lambda = 1.0 / inv_lambda;
    const Eigen::Matrix3d& UB = request.orientation.ub();
    const Eigen::Vector3d axis = spindle_axis_unit(st.spindle_ay, st.spindle_az);
    const double margin_px =
        st.apply_reek_detector_margin ? st.detector_margin_px : 0.0;

    gemmi::GroupOps gops;
    bool filter_abs =
        st.apply_systematic_absences && request.crystal.spacegroup != nullptr;
    if (filter_abs) {
        gops = request.crystal.spacegroup->operations();
        // A group with no absences at all (P1, P4, ...) would have the test
        // called once per resolution survivor -- 505.7M times over 300
        // thaumatin frames -- and reject none of them. Decide once.
        if (crystal::SpaceGroupInfo::has_no_systematic_absences(gops)) {
            filter_abs = false;
        }
    }
    const int max_h = static_cast<int>(std::ceil(cell.a / st.dmin_A)) + 1;
    const int max_k = static_cast<int>(std::ceil(cell.b / st.dmin_A)) + 1;
    const int max_l = static_cast<int>(std::ceil(cell.c / st.dmin_A)) + 1;

    const Eigen::Matrix3d a_recip = recip.cell.orthogonalization_matrix();

    RootContext cx;
    cx.det = &request.detector;
    // (filled below; also used by the table path)
    cx.s0 = s0;
    cx.axis = axis;
    cx.lambda = lambda;
    cx.sigma_m = sigma_m;
    cx.sigma_d = sigma_d;
    cx.min_zeta = st.min_zeta;
    cx.margin_px = margin_px;
    cx.use_panel_beam = st.use_panel_beam;
    cx.panel_beam_x_mm = st.panel_beam_x_mm;
    cx.panel_beam_y_mm = st.panel_beam_y_mm;
    cx.f0 = f0;
    cx.f1 = f1;
    cx.fmid = fmid;

    if (st.use_prediction_table) {
        const auto table =
            prediction_table_for(request, cell, recip, inv_lambda);
        const double osc = std::max(f1 - f0, 0.0);
        const double pad = table->reach_max + osc;
        const PhiWindow w = phi_window_canonical(f0 - pad, f1 + pad);
        std::vector<PredictedReflection> spots;
        std::int64_t n_roots = 0;
        const auto scan = [&](double lo, double hi) {
            const auto begin = std::lower_bound(
                table->roots.begin(),
                table->roots.end(),
                lo,
                [](const InvariantRoot& r, double v) { return r.phic < v; }
            );
            const auto end = std::upper_bound(
                begin,
                table->roots.end(),
                hi,
                [](double v, const InvariantRoot& r) { return v < r.phic; }
            );
            for (auto it = begin; it != end; ++it) {
                ++n_roots;
                const Eigen::Vector3d q0 =
                    UB * Eigen::Vector3d(it->h, it->k, it->l);
                emit_root(cx, it->h, it->k, it->l, q0, it->phic, spots);
            }
        };
        if (w.all) {
            scan(-180.0, 180.0);
        } else {
            scan(w.lo0, w.hi0);
            if (w.split) {
                scan(w.lo1, w.hi1);
            }
        }
        if (util::StageAccount::enabled()) {
            util::StageTally::add(util::Tally::PredCalls, 1);
            util::StageTally::add(
                util::Tally::PredCandidates,
                static_cast<std::int64_t>(table->roots.size())
            );
            util::StageTally::add(util::Tally::PredPhiRoots, n_roots);
            util::StageTally::add(
                util::Tally::PredAccepted,
                static_cast<std::int64_t>(spots.size())
            );
        }
        std::sort(
            spots.begin(),
            spots.end(),
            [](const auto& a, const auto& b) {
                return std::tie(a.h, a.k, a.l, a.phi_calc_deg) <
                       std::tie(b.h, b.k, b.l, b.phi_calc_deg);
            }
        );
        PredictionResult result;
        result.reflections = std::move(spots);
        return result;
    }

    std::vector<PredictedReflection> spots;
    std::int64_t n_cand = 0;
    std::int64_t n_res = 0;
    std::int64_t n_abs = 0;
    std::int64_t n_cusp = 0;
    std::int64_t n_roots = 0;
    for (int h = -max_h; h <= max_h; ++h) {
        for (int k = -max_k; k <= max_k; ++k) {
            for (int l = -max_l; l <= max_l; ++l) {
                if (h == 0 && k == 0 && l == 0) {
                    continue;
                }
                ++n_cand;
                // Resolution first: it rejects the corners of the h/k/l box,
                // the large majority of candidates, for one 3x3 matvec. The
                // systematic-absence test walks the group operations, so
                // running it on survivors only is much cheaper. Both are pure
                // predicates that skip the candidate, so the accepted set is
                // unchanged.
                const double d_A = d_from_matrix(a_recip, h, k, l);
                if (d_A < st.dmin_A || d_A > st.dmax_A ||
                    (st.exclude_ice_rings && in_ice_ring_shell(d_A))) {
                    continue;
                }
                ++n_res;
                if (filter_abs && gops.is_systematically_absent({h, k, l})) {
                    continue;
                }
                ++n_abs;
                const Eigen::Vector3d q0 = UB * Eigen::Vector3d(h, k, l);
                const double qn = q0.norm();
                // Near-spindle (cusp) means q nearly PARALLEL to the axis,
                // |axis·q̂| → 1: those never satisfy the Ewald condition. This
                // test read "< cusp_fraction", which instead discarded the
                // zero layer q ⊥ axis — the best-recorded reflections. On
                // thaumatin that band held 3.0% of XDS's observations, PL was
                // missing 94.8% of them, and it was 55% of PL's in-gate
                // observation deficit (COMPARISON_PLAN Stage 3).
                if (st.exclude_cusp && qn > 1e-12 &&
                    std::fabs(axis.dot(q0)) / qn > 1.0 - st.cusp_fraction) {
                    continue;
                }
                ++n_cusp;
                for (double phic_raw :
                     ewald_phi_solutions_about_axis_deg(q0, lambda, axis)) {
                    ++n_roots;
                    emit_root(cx, h, k, l, q0, phic_raw, spots);
                }
            }
        }
    }
    if (util::StageAccount::enabled()) {
        util::StageTally::add(util::Tally::PredCalls, 1);
        util::StageTally::add(util::Tally::PredCandidates, n_cand);
        util::StageTally::add(util::Tally::PredPastResolution, n_res);
        util::StageTally::add(util::Tally::PredPastAbsence, n_abs);
        util::StageTally::add(util::Tally::PredPastCusp, n_cusp);
        util::StageTally::add(util::Tally::PredPhiRoots, n_roots);
        util::StageTally::add(
            util::Tally::PredAccepted,
            static_cast<std::int64_t>(spots.size())
        );
    }
    std::sort(spots.begin(), spots.end(), [](const auto& a, const auto& b) {
        return std::tie(a.h, a.k, a.l, a.phi_calc_deg) <
               std::tie(b.h, b.k, b.l, b.phi_calc_deg);
    });
    PredictionResult result;
    result.reflections = std::move(spots);
    return result;
}

PredictionRequest base_analytical_fixture() {
    PredictionRequest req;
    const UnitCell cell{58.0, 58.0, 150.0, 90.0, 90.0, 90.0};
    req.crystal = crystal::CrystalMetadata::from_mosflm_cell(cell, "P 1");
    req.orientation = OrientationMatrix::from_cell_and_rotation(cell);
    req.detector.wavelength_A = 1.0;
    req.detector.distance_mm = 250.0;
    req.detector.beam_x_mm = 0.0;
    req.detector.beam_y_mm = 0.0;
    req.detector.pixel_size_x_mm = 0.172;
    req.detector.pixel_size_y_mm = 0.172;
    req.detector.nfast = 1475;
    req.detector.nslow = 1679;
    req.settings.ewald_tolerance_Ainv = 0.0025;
    req.settings.phi_step_deg = 0.05;
    return req;
}

}  // namespace

PredictionRequest ReflectionPredictor::analytical_still_fixture() {
    auto req = base_analytical_fixture();
    req.scan.phi_start_deg = 0.0;
    req.scan.phi_end_deg = 0.0;
    req.settings.dmin_A = 3.5;
    return req;
}

PredictionRequest ReflectionPredictor::analytical_oscillation_fixture() {
    auto req = base_analytical_fixture();
    req.scan.phi_start_deg = 0.0;
    req.scan.phi_end_deg = 0.5;
    req.settings.dmin_A = 5.0;
    req.settings.phi_step_deg = 0.05;
    return req;
}

PhiWindow phi_window_canonical(double lo, double hi) {
    PhiWindow w;
    const double width = hi - lo;
    if (!(width >= 0.0)) {
        // Empty interval: nothing can be in it. An empty window is expressed
        // as a degenerate first range that lower_bound will reject.
        w.lo0 = 1.0;
        w.hi0 = 0.0;
        return w;
    }
    if (width >= 360.0) {
        w.all = true;
        return w;
    }
    const double a = wrap180(lo);
    const double b = a + width;
    if (b <= 180.0) {
        w.lo0 = a;
        w.hi0 = b;
        return w;
    }
    // Straddles +180: the tail continues from the bottom of the range.
    w.lo0 = a;
    w.hi0 = 180.0;
    w.lo1 = -180.0;
    w.hi1 = b - 360.0;
    w.split = true;
    return w;
}

PredictionResult ReflectionPredictor::predict(
    const PredictionRequest& request
) const {
    const double lambda = request.detector.wavelength_A;
    if (!(lambda > 0.0) || !(request.settings.dmin_A > 0.0)) {
        throw std::invalid_argument(
            "ReflectionPredictor::predict: invalid wavelength or dmin"
        );
    }
    if (request.scan.phi_end_deg < request.scan.phi_start_deg) {
        throw std::invalid_argument(
            "ReflectionPredictor::predict: phi_end < phi_start"
        );
    }

    const UnitCell cell = request.crystal.to_mosflm_cell();
    const ReciprocalLattice recip = ReciprocalLattice::from_direct(cell);
    const double inv_lambda = 1.0 / lambda;
    const Eigen::Vector3d s0(0.0, 0.0, inv_lambda);
    const Eigen::Matrix3d& UB = request.orientation.ub();
    const Eigen::Vector3d axis = spindle_axis_unit(
        request.settings.spindle_ay, request.settings.spindle_az
    );
    const bool still = std::fabs(
                           request.scan.phi_end_deg - request.scan.phi_start_deg
                       ) < 1e-12;

    // Mosaic + beam divergence widen the Ewald shell (Å⁻¹ ≈ angle_rad / λ).
    // MOSFLM REEK combines η with DIVH/DIVV; E0 uses isotropic max(DIVH,DIVV).
    constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;
    const double mosaic_rad = request.settings.mosaic_spread_deg * kDeg2Rad;
    const double div_rad =
        std::max(request.settings.divh_deg, request.settings.divv_deg) *
        kDeg2Rad;
    const double angle_tol =
        (mosaic_rad + div_rad) * inv_lambda *
        std::max(0.0, request.settings.mosaic_ewald_scale);
    const double ewald_tol =
        request.settings.widen_ewald_with_mosaic
            ? std::max(request.settings.ewald_tolerance_Ainv, angle_tol)
            : request.settings.ewald_tolerance_Ainv;

    gemmi::GroupOps gops;
    bool filter_abs =
        request.settings.apply_systematic_absences &&
        request.crystal.spacegroup != nullptr;
    if (filter_abs) {
        gops = request.crystal.spacegroup->operations();
        // Same hoist as the rocking path above.
        if (crystal::SpaceGroupInfo::has_no_systematic_absences(gops)) {
            filter_abs = false;
        }
    }

    const int max_h =
        static_cast<int>(std::ceil(cell.a / request.settings.dmin_A)) + 1;
    const int max_k =
        static_cast<int>(std::ceil(cell.b / request.settings.dmin_A)) + 1;
    const int max_l =
        static_cast<int>(std::ceil(cell.c / request.settings.dmin_A)) + 1;

    if (request.settings.rocking_model && !still) {
        return predict_rocking(request, cell, recip, s0, inv_lambda);
    }

    // Build φ samples (inclusive endpoints).
    std::vector<double> phis;
    if (still) {
        phis.push_back(request.scan.phi_start_deg);
    } else {
        const double step = std::max(request.settings.phi_step_deg, 1e-6);
        for (double phi = request.scan.phi_start_deg;
             phi <= request.scan.phi_end_deg + 1e-9; phi += step) {
            phis.push_back(std::min(phi, request.scan.phi_end_deg));
        }
        if (phis.empty() ||
            std::fabs(phis.back() - request.scan.phi_end_deg) > 1e-9) {
            phis.push_back(request.scan.phi_end_deg);
        }
    }

    const Eigen::Matrix3d a_recip = recip.cell.orthogonalization_matrix();

    std::vector<PredictedReflection> spots;
    for (int h = -max_h; h <= max_h; ++h) {
        for (int k = -max_k; k <= max_k; ++k) {
            for (int l = -max_l; l <= max_l; ++l) {
                if (h == 0 && k == 0 && l == 0) {
                    continue;
                }
                // Resolution before absences: see the note at the rocking
                // loop. The accepted set is unchanged.
                const double d_A = d_from_matrix(a_recip, h, k, l);
                if (d_A < request.settings.dmin_A) {
                    continue;
                }
                if (d_A > request.settings.dmax_A) {
                    continue;
                }
                if (filter_abs &&
                    gops.is_systematically_absent({h, k, l})) {
                    continue;
                }
                if (request.settings.exclude_ice_rings &&
                    in_ice_ring_shell(d_A)) {
                    continue;
                }
                const Eigen::Vector3d q0 = UB * Eigen::Vector3d(h, k, l);
                if (request.settings.exclude_cusp) {
                    const double qn = q0.norm();
                    // Same inversion as the rocking path above.
                    if (qn > 1e-12 &&
                        std::fabs(axis.dot(q0)) / qn >
                            1.0 - request.settings.cusp_fraction) {
                        continue;
                    }
                }
                const double margin_px =
                    request.settings.apply_reek_detector_margin
                        ? request.settings.detector_margin_px
                        : 0.0;

                double phi_first = 0.0;
                double phi_last = 0.0;
                double x_mid = 0.0;
                double y_mid = 0.0;
                int n_on = 0;
                bool first_on = false;
                bool last_on = false;

                for (std::size_t ip = 0; ip < phis.size(); ++ip) {
                    const EvalPhi ev = evaluate_phi(
                        q0,
                        phis[ip],
                        s0,
                        inv_lambda,
                        ewald_tol,
                        request.detector,
                        margin_px,
                        request.settings.use_panel_beam,
                        request.settings.panel_beam_x_mm,
                        request.settings.panel_beam_y_mm,
                        axis
                    );
                    if (!ev.ok) {
                        continue;
                    }
                    if (n_on == 0) {
                        phi_first = phis[ip];
                        x_mid = ev.x_mm;
                        y_mid = ev.y_mm;
                    }
                    phi_last = phis[ip];
                    // Refresh mid coords toward centre of observed interval.
                    if (n_on > 0) {
                        x_mid = 0.5 * (x_mid + ev.x_mm);
                        y_mid = 0.5 * (y_mid + ev.y_mm);
                    }
                    if (ip == 0) {
                        first_on = true;
                    }
                    if (ip + 1 == phis.size()) {
                        last_on = true;
                    }
                    ++n_on;
                }
                if (n_on == 0) {
                    continue;
                }
                const double phi_width = phi_last - phi_first;
                if (request.settings.max_phi_width_deg > 0.0 &&
                    phi_width > request.settings.max_phi_width_deg) {
                    continue;
                }

                PredictedReflection spot;
                spot.h = h;
                spot.k = k;
                spot.l = l;
                spot.x_mm = x_mid;
                spot.y_mm = y_mid;
                spot.phi_begin_deg = phi_first;
                spot.phi_end_deg = phi_last;
                if (still) {
                    spot.full = true;
                } else {
                    // Partial if rocking touches either oscillation endpoint.
                    spot.full = !(first_on || last_on);
                }
                spots.push_back(spot);
            }
        }
    }

    std::sort(spots.begin(), spots.end(), [](const auto& a, const auto& b) {
        if (a.h != b.h) {
            return a.h < b.h;
        }
        if (a.k != b.k) {
            return a.k < b.k;
        }
        return a.l < b.l;
    });
    PredictionResult result;
    result.reflections = std::move(spots);
    return result;
}

void ReflectionPredictor::write_dump(
    const std::filesystem::path& path,
    const std::vector<PredictedReflection>& spots
) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error(
            "ReflectionPredictor::write_dump: cannot open " + path.string()
        );
    }
    out << "PREDICT_DUMP n=" << spots.size() << '\n';
    out.setf(std::ios::fixed);
    for (const auto& s : spots) {
        out.precision(6);
        out << s.h << ' ' << s.k << ' ' << s.l << ' ' << s.x_mm << ' ' << s.y_mm
            << ' ';
        out.precision(4);
        out << s.phi_begin_deg << ' ' << s.phi_end_deg << ' '
            << (s.full ? 1 : 0) << '\n';
    }
}

std::vector<PredictedReflection> ReflectionPredictor::read_dump(
    const std::filesystem::path& path
) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error(
            "ReflectionPredictor::read_dump: cannot open " + path.string()
        );
    }
    std::string header;
    if (!std::getline(in, header)) {
        throw std::runtime_error("ReflectionPredictor::read_dump: empty file");
    }
    if (header.rfind("PREDICT_DUMP", 0) != 0) {
        throw std::runtime_error(
            "ReflectionPredictor::read_dump: missing PREDICT_DUMP header"
        );
    }

    std::vector<PredictedReflection> spots;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        std::istringstream iss(line);
        PredictedReflection s;
        int full_flag = 1;
        if (!(iss >> s.h >> s.k >> s.l >> s.x_mm >> s.y_mm >> s.phi_begin_deg >>
              s.phi_end_deg >> full_flag)) {
            throw std::runtime_error(
                "ReflectionPredictor::read_dump: bad line: " + line
            );
        }
        s.full = (full_flag != 0);
        spots.push_back(s);
    }
    return spots;
}

}  // namespace mosflm::diffraction
