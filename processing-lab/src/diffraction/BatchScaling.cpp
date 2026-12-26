#include "mosflm/diffraction/BatchScaling.hpp"

#include <gemmi/symmetry.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <unordered_map>

namespace mosflm::diffraction {
namespace {

using Miller = std::array<int, 3>;

/// One observation that constrains the fit.
struct FitObs {
    std::size_t frame{};  ///< Index into the sorted distinct-batch list.
    std::size_t group{};  ///< Index into the group list.
    double intensity{};
    double weight{};  ///< 1/σ²
    double s2{};      ///< (1/2d)², for the decay term.
    double dose{};    ///< Fraction of the sweep elapsed, 0 at the first frame.
};

/// Radiation-damage attenuation of one observation: ``exp(−2 B t s²)``.
[[nodiscard]] inline double decay_factor(const FitObs& o, double b_total) {
    return b_total == 0.0
               ? 1.0
               : std::exp(-2.0 * b_total * o.dose * o.s2);
}

/// Weighted residual ``Σ w (I − K·Ī)² / Σ w I²``, scale-free so the before
/// and after numbers are comparable.
[[nodiscard]] double weighted_residual(
    const std::vector<FitObs>& obs,
    const std::vector<double>& scale,
    const std::vector<double>& mean,
    double b_total = 0.0
) {
    double num = 0.0;
    double den = 0.0;
    for (const auto& o : obs) {
        const double model =
            scale[o.frame] * decay_factor(o, b_total) * mean[o.group];
        const double d = o.intensity - model;
        num += o.weight * d * d;
        den += o.weight * o.intensity * o.intensity;
    }
    return den > 0.0 ? num / den : 0.0;
}

}  // namespace

BatchScalingResult refine_batch_scales(
    const crystal::CrystalMetadata& crystal,
    const std::vector<crystal::MosflmReflection>& reflections,
    const BatchScalingSettings& settings
) {
    BatchScalingResult out;

    // Every batch in the input gets an entry, fitted or not, so callers can
    // apply the result without checking membership.
    std::vector<int> batches;
    batches.reserve(reflections.size());
    for (const auto& r : reflections) {
        batches.push_back(r.batch);
    }
    std::sort(batches.begin(), batches.end());
    batches.erase(std::unique(batches.begin(), batches.end()), batches.end());
    out.n_batches = batches.size();
    for (const int b : batches) {
        out.scale_by_batch[b] = 1.0;
    }

    if (crystal.spacegroup == nullptr) {
        out.reason = "no space group: symmetry mates cannot be grouped";
        return out;
    }
    if (batches.empty()) {
        out.reason = "no observations";
        return out;
    }

    std::unordered_map<int, std::size_t> frame_of;
    frame_of.reserve(batches.size() * 2);
    for (std::size_t i = 0; i < batches.size(); ++i) {
        frame_of[batches[i]] = i;
    }
    // Dose is modelled as the fraction of the sweep elapsed, by position in
    // the batch list rather than by batch number, so a gap in numbering does
    // not read as a jump in dose.
    const std::size_t n_frames_total = batches.size();

    // Group accepted observations by ASU index, as DataQualityStats does.
    const gemmi::GroupOps gops = crystal.spacegroup->operations();
    std::map<Miller, std::vector<FitObs>> grouped;
    for (const auto& row : reflections) {
        if (row.flag != 0) {
            continue;
        }
        if (!(row.sigma > 0.0F) || !std::isfinite(row.intensity) ||
            !std::isfinite(row.sigma)) {
            continue;
        }
        const double isigi =
            static_cast<double>(row.intensity) / static_cast<double>(row.sigma);
        if (isigi < settings.min_isigma_for_fit) {
            continue;
        }
        int h = row.h;
        int k = row.k;
        int l = row.l;
        int misym = 0;
        crystal::MtzAdapter::reduce_to_asu(crystal.spacegroup, h, k, l, misym);
        if (gops.is_systematically_absent(gemmi::Op::Miller{h, k, l})) {
            continue;
        }
        const double sigma = static_cast<double>(row.sigma);
        FitObs o;
        o.frame = frame_of[row.batch];
        o.intensity = static_cast<double>(row.intensity);
        o.weight = 1.0 / (sigma * sigma);
        // s = 1/2d, so s² = (1/d²)/4. Uses the original indices: the ASU
        // reduction above is symmetry, which does not change resolution.
        const double inv_d2 =
            crystal.cell.calculate_1_d2(gemmi::Op::Miller{row.h, row.k, row.l});
        o.s2 = std::isfinite(inv_d2) && inv_d2 > 0.0 ? 0.25 * inv_d2 : 0.0;
        o.dose = n_frames_total > 1
                     ? static_cast<double>(o.frame) /
                           static_cast<double>(n_frames_total - 1)
                     : 0.0;
        grouped[Miller{h, k, l}].push_back(o);
    }

    // Flatten the groups that can constrain a scale.
    std::vector<FitObs> obs;
    std::size_t n_groups = 0;
    for (auto& [hkl, rows] : grouped) {
        if (rows.size() < settings.min_group_size) {
            continue;
        }
        for (auto& o : rows) {
            o.group = n_groups;
            obs.push_back(o);
        }
        ++n_groups;
    }
    out.n_groups_used = n_groups;
    out.n_obs_used = obs.size();
    if (n_groups == 0 || obs.empty()) {
        out.reason = "no symmetry-mate group large enough to constrain a scale";
        return out;
    }

    const std::size_t n_frames = batches.size();
    std::vector<double> scale(n_frames, 1.0);
    std::vector<double> mean(n_groups, 0.0);

    // λ is scaled by the mean per-frame normal-equation weight so that the
    // setting is dimensionless: without this, λ's useful range depends on the
    // data's absolute intensity scale.
    double sum_a = 0.0;
    for (const auto& o : obs) {
        sum_a += o.weight * o.intensity * o.intensity;
    }
    const double lambda =
        settings.smoothness_lambda * (sum_a / static_cast<double>(n_frames));

    // Step 1 once up front, so initial_residual is measured against real
    // means rather than zeros.
    double b_total = 0.0;
    auto update_means = [&]() {
        std::vector<double> num(n_groups, 0.0);
        std::vector<double> den(n_groups, 0.0);
        for (const auto& o : obs) {
            const double k = scale[o.frame] * decay_factor(o, b_total);
            num[o.group] += o.weight * k * o.intensity;
            den[o.group] += o.weight * k * k;
        }
        for (std::size_t g = 0; g < n_groups; ++g) {
            mean[g] = den[g] > 0.0 ? num[g] / den[g] : 0.0;
        }
    };
    update_means();
    out.initial_residual = weighted_residual(obs, scale, mean, b_total);

    // Alternate: means from scales, then scales from means.
    int iter = 0;
    for (; iter < settings.max_iterations; ++iter) {
        // Normal-equation coefficients per frame: K_i = B_i / A_i, with the
        // smoothness penalty coupling each frame to its two neighbours.
        std::vector<double> coef_a(n_frames, 0.0);
        std::vector<double> coef_b(n_frames, 0.0);
        for (const auto& o : obs) {
            const double m = mean[o.group] * decay_factor(o, b_total);
            coef_a[o.frame] += o.weight * m * m;
            coef_b[o.frame] += o.weight * m * o.intensity;
        }

        // Gauss-Seidel: the penalty makes the system tridiagonal, and a few
        // sweeps are enough inside an outer iteration that repeats anyway.
        // Convergence is judged on the change across the *whole* outer
        // iteration, snapshotted here. Measuring it on the last inner sweep
        // instead understates it badly: with lambda = 0 the frames decouple,
        // the sweeps become idempotent, and the last one reports no change at
        // all -- declaring convergence before the means have been
        // re-estimated even once.
        const std::vector<double> previous = scale;
        for (int sweep = 0; sweep < std::max(1, settings.inner_sweeps); ++sweep) {
            for (std::size_t i = 0; i < n_frames; ++i) {
                double a = coef_a[i];
                double b = coef_b[i];
                if (i > 0) {
                    a += lambda;
                    b += lambda * scale[i - 1];
                }
                if (i + 1 < n_frames) {
                    a += lambda;
                    b += lambda * scale[i + 1];
                }
                if (!(a > 0.0)) {
                    continue;  // isolated frame with no data and no penalty
                }
                const double updated = b / a;
                if (!std::isfinite(updated) || updated <= 0.0) {
                    continue;  // keep the previous value rather than diverge
                }
                scale[i] = updated;
            }
        }

        // Fix the overall scale: without this the model drifts along the
        // degenerate direction K → cK, Ī → Ī/c.
        const double mean_scale =
            std::accumulate(scale.begin(), scale.end(), 0.0) /
            static_cast<double>(n_frames);
        if (mean_scale > 0.0) {
            for (double& k : scale) {
                k /= mean_scale;
            }
        }

        // The decay term is one parameter and the cost in it is smooth but
        // not quadratic, so solve it by golden-section search rather than a
        // normal equation. Done with the scales just updated and the means
        // from the previous round, which is the same alternating logic.
        if (settings.refine_decay) {
            const auto cost = [&](double b) {
                return weighted_residual(obs, scale, mean, b);
            };
            double lo = settings.decay_b_min;
            double hi = settings.decay_b_max;
            constexpr double kInvPhi = 0.6180339887498949;
            double c = hi - kInvPhi * (hi - lo);
            double d = lo + kInvPhi * (hi - lo);
            double fc = cost(c);
            double fd = cost(d);
            for (int step = 0; step < 60 && (hi - lo) > 1e-4; ++step) {
                if (fc < fd) {
                    hi = d;
                    d = c;
                    fd = fc;
                    c = hi - kInvPhi * (hi - lo);
                    fc = cost(c);
                } else {
                    lo = c;
                    c = d;
                    fc = fd;
                    d = lo + kInvPhi * (hi - lo);
                    fd = cost(d);
                }
            }
            b_total = 0.5 * (lo + hi);
            out.decay_refined = true;
        }

        update_means();

        // Measured after normalisation, against the previous iteration's
        // normalised scales, so it tracks the quantity actually reported.
        double max_change = 0.0;
        for (std::size_t i = 0; i < n_frames; ++i) {
            max_change = std::max(max_change, std::fabs(scale[i] - previous[i]));
        }
        out.final_max_change = max_change;
        if (max_change < settings.convergence_tol) {
            out.converged = true;
            ++iter;
            break;
        }
    }
    out.n_iterations = iter;
    out.final_residual = weighted_residual(obs, scale, mean, b_total);
    out.decay_b_total = b_total;

    // Frames that carried no usable observation were set by the penalty
    // alone. Report the count: a large number means the fit is mostly
    // interpolation and λ is doing the work.
    std::vector<bool> has_data(n_frames, false);
    for (const auto& o : obs) {
        has_data[o.frame] = true;
    }
    out.n_batches_interpolated = static_cast<std::size_t>(
        std::count(has_data.begin(), has_data.end(), false)
    );

    out.scale_min = *std::min_element(scale.begin(), scale.end());
    out.scale_max = *std::max_element(scale.begin(), scale.end());
    double abs_dev = 0.0;
    for (const double k : scale) {
        abs_dev += std::fabs(k - 1.0);  // already normalised to mean 1
    }
    out.mean_abs_deviation = abs_dev / static_cast<double>(n_frames);

    for (std::size_t i = 0; i < n_frames; ++i) {
        out.scale_by_batch[batches[i]] = scale[i];
    }
    out.ok = true;
    return out;
}

std::size_t apply_batch_scales(
    const crystal::CrystalMetadata& crystal,
    std::vector<crystal::MosflmReflection>& reflections,
    const BatchScalingResult& scales
) {
    if (!scales.ok) {
        return 0;
    }
    // Dose is the batch's position in the scaled batch list, matching how the
    // fit defined it, so the correction applied is the one that was refined.
    std::unordered_map<int, double> dose_of;
    if (scales.decay_b_total != 0.0 && scales.scale_by_batch.size() > 1) {
        const double last =
            static_cast<double>(scales.scale_by_batch.size() - 1);
        std::size_t i = 0;
        for (const auto& [batch, unused] : scales.scale_by_batch) {
            (void)unused;
            dose_of[batch] = static_cast<double>(i++) / last;
        }
    }
    std::size_t n = 0;
    for (auto& row : reflections) {
        const auto it = scales.scale_by_batch.find(row.batch);
        if (it == scales.scale_by_batch.end()) {
            continue;
        }
        double k = it->second;
        if (!(k > 0.0) || !std::isfinite(k)) {
            continue;
        }
        if (scales.decay_b_total != 0.0) {
            const auto dose = dose_of.find(row.batch);
            const double inv_d2 = crystal.cell.calculate_1_d2(
                gemmi::Op::Miller{row.h, row.k, row.l}
            );
            if (dose != dose_of.end() && std::isfinite(inv_d2) &&
                inv_d2 > 0.0) {
                k *= std::exp(
                    -2.0 * scales.decay_b_total * dose->second * 0.25 * inv_d2
                );
            }
        }
        if (!(k > 0.0) || !std::isfinite(k)) {
            continue;
        }
        const double inv = 1.0 / k;
        row.intensity = static_cast<float>(static_cast<double>(row.intensity) * inv);
        row.sigma = static_cast<float>(static_cast<double>(row.sigma) * inv);
        row.ipr = static_cast<float>(static_cast<double>(row.ipr) * inv);
        row.sigipr = static_cast<float>(static_cast<double>(row.sigipr) * inv);
        ++n;
    }
    return n;
}

}  // namespace mosflm::diffraction
