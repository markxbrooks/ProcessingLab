#include "mosflm/diffraction/ReflectionPredictor.hpp"

#include "mosflm/crystal/SpaceGroupInfo.hpp"
#include "mosflm/util/StageAccount.hpp"

#include "mosflm/geometry/LabFrame.hpp"
#include "mosflm/geometry/ReciprocalLattice.hpp"
#include "mosflm/geometry/UnitCell.hpp"

#include <gemmi/symmetry.hpp>

#include <algorithm>
#include <cmath>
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
                for (double phic : ewald_phi_solutions_about_axis_deg(q0, lambda, axis)) {
                    ++n_roots;
                    // Unwrap φc to the period nearest this frame.
                    phic += 360.0 * std::round((fmid - phic) / 360.0);
                    const Eigen::Vector3d s1 = s0 + rotation_about_axis_deg(axis, phic) * q0;
                    // XDS ζ = |m2·e1| with unit e1 = s1×s0/|s1×s0|. Without
                    // the normalisation ζ carries an extra sin2θ and low-
                    // resolution widths come out ~10× too wide.
                    const Eigen::Vector3d e1 = s1.cross(s0);
                    const double e1n = e1.norm();
                    if (e1n < 1e-12) {
                        continue;
                    }
                    const double zeta = std::fabs(axis.dot(e1) / e1n);
                    if (zeta < std::max(st.min_zeta, 1e-6)) {
                        continue;
                    }
                    // σφ combines mosaicity (σ_M/ζ) and beam divergence so
                    // the domain is not mosaicity-only when SIGMAB is set.
                    const double sigma_m_phi = sigma_m / zeta;
                    const double sigma = std::hypot(sigma_m_phi, sigma_d);
                    // Predict only within the ±2σ core (+ one osc), not the
                    // old 4σ+2·osc skirts that filled NEWALD with
                    // background-only slices (thaumatin: ~9k → target ~4k).
                    // Stage 3 tried ±4σ+osc: preds rose 11M→14M but
                    // integrated stayed flat — the extras were all !ok.
                    // Priority 2: 3σ+osc → 2.5σ+osc reached 1.15× XDS.
                    // Follow-on (2026-12-06): 2.0σ+osc toward ≤1.10× after
                    // GAPFIT left NEWALD still ~1.14× on the gated product.
                    const double osc = std::max(f1 - f0, 0.0);
                    const double reach = 2.0 * sigma + osc;
                    if (phic + reach < f0 || phic - reach > f1) {
                        continue;
                    }
                    const double frac = norm_cdf((f1 - phic) / sigma) -
                                        norm_cdf((f0 - phic) / sigma);
                    PredictedReflection spot;
                    if (!request.detector.lab_to_detector_mm(s1, spot.x_mm, spot.y_mm) ||
                        !on_detector(
                            request.detector,
                            spot.x_mm,
                            spot.y_mm,
                            margin_px,
                            st.use_panel_beam,
                            st.panel_beam_x_mm,
                            st.panel_beam_y_mm
                        )) {
                        continue;
                    }
                    spot.h = h;
                    spot.k = k;
                    spot.l = l;
                    spot.phi_calc_deg = phic;
                    // Mosaicity-only ±3σ width for AUTOSIGMA ζ recovery;
                    // divergence widens the on-frame fraction above.
                    spot.phi_begin_deg = phic - 3.0 * sigma_m_phi;
                    spot.phi_end_deg = phic + 3.0 * sigma_m_phi;
                    spot.fraction = frac;
                    spot.full = frac > 0.99;
                    spots.push_back(spot);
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
