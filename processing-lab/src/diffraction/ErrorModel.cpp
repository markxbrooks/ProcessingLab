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
    double inv_d2{0.0};  ///< 1/d², for resolution binning.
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
    const bool prf = settings.column == ErrorModelColumn::Profile;
    const auto val = [prf](const crystal::MosflmReflection& r) {
        return static_cast<double>(prf ? r.ipr : r.intensity);
    };
    const auto sig = [prf](const crystal::MosflmReflection& r) {
        return static_cast<double>(prf ? r.sigipr : r.sigma);
    };
    std::map<Miller, std::vector<std::size_t>> groups;
    for (std::size_t i = 0; i < reflections.size(); ++i) {
        const auto& r = reflections[i];
        if (settings.skip_flagged && r.flag != 0) {
            continue;
        }
        if (!(sig(r) > 0.0) || !std::isfinite(val(r)) ||
            !std::isfinite(sig(r))) {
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
            const double I = val(reflections[i]);
            const double s = sig(reflections[i]);
            sum += I;
            sum_var += s * s;
            sum_i2 += I * I;
        }
        const double nm1 = static_cast<double>(idxs.size() - 1);
        const double nm1sq = nm1 * nm1;
        // Group key is the ASU index, so one resolution serves the group.
        const double inv_d2 = crystal.cell.calculate_1_d2(
            gemmi::Op::Miller{kv.first[0], kv.first[1], kv.first[2]}
        );
        for (std::size_t i : idxs) {
            const auto& r = reflections[i];
            const double I = val(r);
            const double s = sig(r);
            const double var = s * s;
            const double mean_loo = (sum - I) / nm1;
            const double d = I - mean_loo;
            // Own variance plus the LOO mean's, so that a = 1 means "sigma
            // already describes the scatter" rather than "sigma describes it
            // up to the multiplicity factor".
            const double var_eff = var + (sum_var - var) / nm1sq;
            const double i2_eff = I * I + (sum_i2 - I * I) / nm1sq;
            samples.push_back({i2_eff, var_eff, d * d, inv_d2});
        }
        ++out.n_groups_used;
    }
    out.n_obs_used = samples.size();
    if (samples.size() < 50) {
        out.reason = "too few symmetry-mate observations";
        return out;
    }

    const std::vector<Sample>* active = &samples;
    const auto score = [&](double b) {
        double sum_d2 = 0.0;
        double sum_den = 0.0;
        for (const auto& s : *active) {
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
        for (const auto& s : *active) {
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

    const double log_lo = std::log(settings.b_min);
    const double log_hi = std::log(settings.b_max);
    const int steps = std::max(4, settings.b_steps);
    // Best (a, b) for whatever `active` currently points at.
    const auto fit_active = [&]() {
        double best_b = settings.b_min;
        double best_a = 1.0;
        double best_chi = 1e300;
        for (int i = 0; i <= steps; ++i) {
            const double t =
                static_cast<double>(i) / static_cast<double>(steps);
            const double b = std::exp(log_lo + t * (log_hi - log_lo));
            const auto [a, chi] = score(b);
            if (chi < best_chi && a > 0.0 && std::isfinite(a)) {
                best_chi = chi;
                best_a = a;
                best_b = b;
            }
        }
        // Also try b = 0 (pure scaled counting stats).
        const auto [a0, chi0] = score(0.0);
        if (chi0 < best_chi && a0 > 0.0 && std::isfinite(a0)) {
            best_chi = chi0;
            best_a = a0;
            best_b = 0.0;
        }
        return std::pair{best_a, best_b};
    };

    const auto [best_a, best_b] = fit_active();
    out.a = best_a;
    out.b = best_b;
    out.ok = true;

    // Independent fits in equal-count resolution bins. A single (a, b)
    // cannot follow a σ error that changes with resolution: it corrects the
    // populous strong shells and leaves the outer ones worse.
    const int nbins = std::max(1, settings.n_resolution_bins);
    if (nbins > 1 && samples.size() >= settings.min_bin_samples * 2) {
        std::vector<Sample> sorted = samples;
        std::sort(
            sorted.begin(), sorted.end(),
            [](const Sample& x, const Sample& y) {
                return x.inv_d2 < y.inv_d2;
            }
        );
        const std::size_t per =
            std::max(settings.min_bin_samples, sorted.size() / static_cast<std::size_t>(nbins));
        std::vector<Sample> bin;
        for (std::size_t start = 0; start < sorted.size(); start += per) {
            const std::size_t stop = std::min(start + per, sorted.size());
            if (stop - start < settings.min_bin_samples) {
                break;
            }
            bin.assign(sorted.begin() + static_cast<std::ptrdiff_t>(start),
                       sorted.begin() + static_cast<std::ptrdiff_t>(stop));
            active = &bin;
            const auto [ba, bb] = fit_active();
            active = &samples;
            if (!(ba > 0.0) || !std::isfinite(ba)) {
                continue;
            }
            const double hi_inv_d2 = sorted[stop - 1].inv_d2;
            out.bin_dmin_A.push_back(
                hi_inv_d2 > 0.0 ? 1.0 / std::sqrt(hi_inv_d2) : 0.0
            );
            out.bin_a.push_back(ba);
            out.bin_b.push_back(bb);
            out.bin_n.push_back(stop - start);
        }
    }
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
    const ErrorModelFit& fit,
    ErrorModelColumn column,
    const crystal::CrystalMetadata* cryst
) {
    const bool prf = column == ErrorModelColumn::Profile;
    // bin_dmin_A is ascending in 1/d², i.e. descending in d: entry i covers
    // everything down to bin_dmin_A[i]. Pick the first bin a reflection
    // still fits inside, else the last.
    const bool binned = cryst != nullptr && cryst->spacegroup != nullptr &&
                        !fit.bin_a.empty() &&
                        fit.bin_a.size() == fit.bin_dmin_A.size();
    const auto params = [&](const crystal::MosflmReflection& r) {
        if (!binned) {
            return std::pair{fit.a, fit.b};
        }
        const double d = cryst->cell.calculate_d(
            gemmi::Op::Miller{r.h, r.k, r.l}
        );
        for (std::size_t i = 0; i < fit.bin_dmin_A.size(); ++i) {
            if (d >= fit.bin_dmin_A[i]) {
                return std::pair{fit.bin_a[i], fit.bin_b[i]};
            }
        }
        return std::pair{fit.bin_a.back(), fit.bin_b.back()};
    };
    if (!fit.ok || !(fit.a > 0.0)) {
        return 0;
    }
    std::size_t n = 0;
    for (auto& r : reflections) {
        float& rsig = prf ? r.sigipr : r.sigma;
        const float rval = prf ? r.ipr : r.intensity;
        if (!(rsig > 0.0f) || !std::isfinite(rval) || !std::isfinite(rsig)) {
            continue;
        }
        const double I = static_cast<double>(rval);
        const auto [pa, pb] = params(r);
        const double var =
            pa * (static_cast<double>(rsig) * rsig + pb * I * I);
        rsig = static_cast<float>(std::sqrt(std::max(var, 1e-12)));
        ++n;
    }
    return n;
}

}  // namespace mosflm::diffraction
