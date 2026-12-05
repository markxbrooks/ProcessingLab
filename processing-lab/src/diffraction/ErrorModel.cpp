#include "mosflm/diffraction/ErrorModel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <vector>

namespace mosflm::diffraction {
namespace {

using Miller = std::array<int, 3>;

/// One leave-one-out residual, with the denominator terms it must be
/// compared against.
///
/// ``δ = I_j − Ī_loo`` is a deviation from a *mean*, so its variance includes
/// the mean's own. For the model ``σ'² = a(σ² + b·I²)`` and an unweighted LOO
/// mean over the other ``n−1`` mates,
///
///   ``Var(δ) = a[(σ_j² + b·I_j²) + (1/(n−1)²) Σ_{k≠j} (σ_k² + b·I_k²)]``
///
/// which factorises into ``a(var_eff + b·i2_eff)``. Comparing δ² against
/// ``a(σ_j² + b·I_j²)`` instead makes ``a`` absorb the missing
/// ``n/(n−1)`` — for equal σ this is 2.0 on a pair and 1.09 on a twelve-fold,
/// so the fitted ``a`` reports a σ deficiency that is really a multiplicity
/// artefact.
struct Sample {
    double i2_eff{0.0};
    double var_eff{0.0};
    double delta2{0.0};
};

}  // namespace

ErrorModelFit fit_error_model(
    const crystal::CrystalMetadata& crystal,
    const std::vector<crystal::MosflmReflection>& reflections,
    const ErrorModelSettings& settings
) {
    ErrorModelFit out;
    if (crystal.spacegroup == nullptr) {
        out.reason = "no space group";
        return out;
    }
    std::map<Miller, std::vector<std::size_t>> groups;
    for (std::size_t i = 0; i < reflections.size(); ++i) {
        const auto& r = reflections[i];
        if (settings.skip_flagged && r.flag != 0) {
            continue;
        }
        if (!(r.sigma > 0.0f) || !std::isfinite(r.intensity) ||
            !std::isfinite(r.sigma)) {
            continue;
        }
        int h = r.h;
        int k = r.k;
        int l = r.l;
        int misym = 0;
        crystal::MtzAdapter::reduce_to_asu(crystal.spacegroup, h, k, l, misym);
        groups[Miller{h, k, l}].push_back(i);
    }
    std::vector<Sample> samples;
    samples.reserve(reflections.size());
    for (const auto& kv : groups) {
        const auto& idxs = kv.second;
        if (idxs.size() < 2) {
            continue;
        }
        double sum = 0.0;
        double sum_var = 0.0;
        double sum_i2 = 0.0;
        for (std::size_t i : idxs) {
            const double I = static_cast<double>(reflections[i].intensity);
            const double s = static_cast<double>(reflections[i].sigma);
            sum += I;
            sum_var += s * s;
            sum_i2 += I * I;
        }
        const double nm1 = static_cast<double>(idxs.size() - 1);
        const double nm1sq = nm1 * nm1;
        for (std::size_t i : idxs) {
            const auto& r = reflections[i];
            const double I = static_cast<double>(r.intensity);
            const double s = static_cast<double>(r.sigma);
            const double var = s * s;
            const double mean_loo = (sum - I) / nm1;
            const double d = I - mean_loo;
            // Own variance plus the LOO mean's, so that a = 1 means "sigma
            // already describes the scatter" rather than "sigma describes it
            // up to the multiplicity factor".
            const double var_eff = var + (sum_var - var) / nm1sq;
            const double i2_eff = I * I + (sum_i2 - I * I) / nm1sq;
            samples.push_back({i2_eff, var_eff, d * d});
        }
        ++out.n_groups_used;
    }
    out.n_obs_used = samples.size();
    if (samples.size() < 50) {
        out.reason = "too few symmetry-mate observations";
        return out;
    }

    const auto score = [&](double b) {
        double sum_d2 = 0.0;
        double sum_den = 0.0;
        for (const auto& s : samples) {
            const double den = s.var_eff + b * s.i2_eff;
            if (!(den > 0.0)) {
                continue;
            }
            sum_d2 += s.delta2;
            sum_den += den;
        }
        if (!(sum_den > 0.0)) {
            return std::pair{1.0, 1e300};
        }
        const double a = sum_d2 / sum_den;
        double chi = 0.0;
        int n = 0;
        for (const auto& s : samples) {
            const double den = a * (s.var_eff + b * s.i2_eff);
            if (!(den > 0.0)) {
                continue;
            }
            const double c = s.delta2 / den;
            chi += (c - 1.0) * (c - 1.0);
            ++n;
        }
        return std::pair{a, n > 0 ? chi / n : 1e300};
    };

    double best_b = settings.b_min;
    double best_a = 1.0;
    double best_chi = 1e300;
    const double log_lo = std::log(settings.b_min);
    const double log_hi = std::log(settings.b_max);
    const int steps = std::max(4, settings.b_steps);
    for (int i = 0; i <= steps; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(steps);
        const double b = std::exp(log_lo + t * (log_hi - log_lo));
        const auto [a, chi] = score(b);
        if (chi < best_chi && a > 0.0 && std::isfinite(a)) {
            best_chi = chi;
            best_a = a;
            best_b = b;
        }
    }
    // Also try b = 0 (pure scaled counting stats).
    {
        const auto [a, chi] = score(0.0);
        if (chi < best_chi && a > 0.0 && std::isfinite(a)) {
            best_chi = chi;
            best_a = a;
            best_b = 0.0;
        }
    }
    out.a = best_a;
    out.b = best_b;
    out.ok = true;
    double sum_c = 0.0;
    int n_c = 0;
    for (const auto& s : samples) {
        const double den = out.a * (s.var_eff + out.b * s.i2_eff);
        if (!(den > 0.0)) {
            continue;
        }
        sum_c += s.delta2 / den;
        ++n_c;
    }
    out.mean_chi2 = n_c > 0 ? sum_c / static_cast<double>(n_c) : 0.0;
    return out;
}

std::size_t apply_error_model(
    std::vector<crystal::MosflmReflection>& reflections,
    const ErrorModelFit& fit
) {
    if (!fit.ok || !(fit.a > 0.0)) {
        return 0;
    }
    std::size_t n = 0;
    for (auto& r : reflections) {
        if (!(r.sigma > 0.0f) || !std::isfinite(r.intensity) ||
            !std::isfinite(r.sigma)) {
            continue;
        }
        const double I = static_cast<double>(r.intensity);
        const double var =
            fit.a * (static_cast<double>(r.sigma) * r.sigma + fit.b * I * I);
        r.sigma = static_cast<float>(std::sqrt(std::max(var, 1e-12)));
        ++n;
    }
    return n;
}

}  // namespace mosflm::diffraction
