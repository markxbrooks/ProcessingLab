/**
 * The cusp (near-spindle) cull must act on |axis·q̂| → 1, not → 0.
 *
 * ``|axis·q̂| → 0`` is the zero layer — reflections whose scattering vector
 * is perpendicular to the spindle, which sweep cleanly through the Ewald
 * sphere and are the best recorded of the sweep. The blind region is the
 * other end, q nearly parallel to the axis. The test in
 * ``ReflectionPredictor`` compared ``|axis·q̂| < cusp_fraction`` and so threw
 * the zero layer away: on thaumatin that was 3.0% of XDS's observations and
 * 55% of PL's in-gate observation deficit (COMPARISON_PLAN Stage 3).
 *
 * Note the blind cone is resolution-dependent — a reflection is reachable
 * while ``|q⊥| ≥ |q|²λ/2``, i.e. ``|axis·q̂| ≤ sqrt(1 − (λ/2d)²)``, which is
 * 0.945 at 1.5 Å but 0.9988 at 10 Å. A fixed ``cusp_fraction`` therefore
 * over-culls at low resolution, which is why the PROCESS paths leave
 * ``exclude_cusp`` off and rely on ``min_zeta`` instead.
 */

#include "mosflm/diffraction/ReflectionPredictor.hpp"
#include "test_util.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <tuple>

using mosflm::diffraction::PredictionResult;
using mosflm::diffraction::ReflectionPredictor;

namespace {

/// Largest |axis·q̂| over a prediction list (0 if empty).
double max_axial(
    const PredictionResult& r, const Eigen::Matrix3d& ub,
    const Eigen::Vector3d& axis
) {
    double worst = 0.0;
    for (const auto& p : r.reflections) {
        const Eigen::Vector3d q = ub * Eigen::Vector3d(p.h, p.k, p.l);
        const double qn = q.norm();
        if (qn > 1e-12) {
            worst = std::max(worst, std::fabs(axis.dot(q)) / qn);
        }
    }
    return worst;
}

std::set<std::tuple<int, int, int>> keys(const PredictionResult& r) {
    std::set<std::tuple<int, int, int>> s;
    for (const auto& p : r.reflections) {
        s.emplace(p.h, p.k, p.l);
    }
    return s;
}

}  // namespace

int main() {
    auto req = ReflectionPredictor::analytical_oscillation_fixture();
    const Eigen::Matrix3d ub = req.orientation.ub();
    // Fixture default spindle is +X.
    const Eigen::Vector3d axis = Eigen::Vector3d::UnitX();

    req.settings.exclude_cusp = false;
    const auto off = ReflectionPredictor{}.predict(req);
    CHECK(!off.reflections.empty());

    constexpr double kFraction = 0.2;
    req.settings.exclude_cusp = true;
    req.settings.cusp_fraction = kFraction;
    const auto on = ReflectionPredictor{}.predict(req);

    std::cout << "predict_cusp: off=" << off.reflections.size()
              << " on=" << on.reflections.size()
              << " max|axis.qhat| off=" << max_axial(off, ub, axis)
              << " on=" << max_axial(on, ub, axis) << '\n';

    // The cull only ever removes.
    CHECK(on.reflections.size() <= off.reflections.size());
    CHECK(!on.reflections.empty());

    // Everything surviving sits below the near-spindle threshold, and the
    // zero layer (|axis·q̂| ≈ 0) survives. Under the inverted sense the
    // survivors were the ones ABOVE the threshold, so this bound failed.
    CHECK(max_axial(on, ub, axis) <= 1.0 - kFraction + 1e-9);

    const auto on_keys = keys(on);
    std::size_t zero_layer_kept = 0;
    std::size_t zero_layer_total = 0;
    for (const auto& p : off.reflections) {
        const Eigen::Vector3d q = ub * Eigen::Vector3d(p.h, p.k, p.l);
        const double qn = q.norm();
        if (qn <= 1e-12 || std::fabs(axis.dot(q)) / qn >= 0.05) {
            continue;
        }
        ++zero_layer_total;
        if (on_keys.count({p.h, p.k, p.l}) != 0) {
            ++zero_layer_kept;
        }
    }
    std::cout << "predict_cusp: zero layer kept " << zero_layer_kept << "/"
              << zero_layer_total << '\n';
    CHECK(zero_layer_total > 0);
    CHECK(zero_layer_kept == zero_layer_total);

    return mosflm_test::finish("predict_cusp");
}
