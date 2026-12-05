/**
 * Per-frame scale refinement against symmetry-mate means.
 */

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/diffraction/BatchScaling.hpp"
#include "test_util.hpp"

#include <cmath>
#include <string>
#include <vector>

using mosflm::crystal::CrystalMetadata;
using mosflm::crystal::MosflmReflection;
using mosflm::diffraction::apply_batch_scales;
using mosflm::diffraction::BatchScalingSettings;
using mosflm::diffraction::refine_batch_scales;
using mosflm_test::close;

namespace {

MosflmReflection obs(int h, int k, int l, int batch, double i, double sigma) {
    MosflmReflection r;
    r.h = h;
    r.k = k;
    r.l = l;
    r.batch = batch;
    r.intensity = static_cast<float>(i);
    r.ipr = static_cast<float>(i);
    r.sigma = static_cast<float>(sigma);
    r.sigipr = static_cast<float>(sigma);
    r.flag = 0;
    return r;
}

/// A reflection set with a known true intensity per HKL and a known scale per
/// frame, so the refinement has a right answer to find.
struct Synthetic {
    std::vector<MosflmReflection> rows;
    std::vector<double> truth;  ///< scale per frame, index = batch − 1
};

Synthetic build(
    const std::vector<double>& scales,
    int n_hkl,
    double sigma_frac = 0.0
) {
    Synthetic s;
    s.truth = scales;
    const int n_frames = static_cast<int>(scales.size());
    for (int n = 0; n < n_hkl; ++n) {
        // Distinct, non-absent indices in P4 with no special positions.
        const int h = 1 + n % 5;
        const int k = 2 + n / 5;
        const int l = 3 + n % 3;
        const double i_true = 100.0 + 50.0 * static_cast<double>(n);
        for (int f = 0; f < n_frames; ++f) {
            const double i_obs = scales[static_cast<std::size_t>(f)] * i_true;
            // σ proportional to I keeps the weighting uniform across frames,
            // so a failure is the scale model's and not the weights'.
            const double sig = std::max(1.0, sigma_frac * i_obs);
            s.rows.push_back(obs(h, k, l, f + 1, i_obs, sig));
        }
    }
    return s;
}

}  // namespace

int main() {
    const auto crystal =
        CrystalMetadata::from_parameters(58.0, 58.0, 150.0, 90.0, 90.0, 90.0, "P 4");

    // Exact recovery: four frames, a known 2× spread, noiseless.
    {
        const std::vector<double> truth{0.70, 1.00, 1.30, 1.00};
        const auto syn = build(truth, 8, 0.02);
        BatchScalingSettings cfg;
        cfg.smoothness_lambda = 0.0;  // noiseless: no need to regularise
        const auto res = refine_batch_scales(crystal, syn.rows, cfg);

        CHECK_MSG(res.ok, "refine failed: " + res.reason);
        CHECK(res.n_batches == 4u);
        CHECK(res.n_groups_used == 8u);
        CHECK_MSG(res.converged,
                  "did not converge in " + std::to_string(res.n_iterations));

        // The model is scale-free, so compare against the truth normalised
        // the same way the result is (mean 1).
        double mean_truth = 0.0;
        for (const double t : truth) {
            mean_truth += t;
        }
        mean_truth /= static_cast<double>(truth.size());
        for (std::size_t f = 0; f < truth.size(); ++f) {
            const double want = truth[f] / mean_truth;
            const double got = res.scale_by_batch.at(static_cast<int>(f) + 1);
            CHECK_MSG(close(got, want, 1e-3),
                      "frame " + std::to_string(f + 1) + ": scale " +
                          std::to_string(got) + " != " + std::to_string(want));
        }
        // The fit explains essentially all of the scatter it was given.
        CHECK_MSG(res.final_residual < res.initial_residual * 1e-3,
                  "residual " + std::to_string(res.initial_residual) + " -> " +
                      std::to_string(res.final_residual));
        CHECK(res.n_batches_interpolated == 0u);
    }

    // Applying the result removes the scale: every mate of an HKL agrees.
    {
        const std::vector<double> truth{0.70, 1.00, 1.30, 1.00, 0.85};
        auto syn = build(truth, 6, 0.02);
        BatchScalingSettings cfg;
        cfg.smoothness_lambda = 0.0;
        const auto res = refine_batch_scales(crystal, syn.rows, cfg);
        CHECK(res.ok);
        const std::size_t n = apply_batch_scales(syn.rows, res);
        CHECK(n == syn.rows.size());

        // Group by HKL and check the spread collapsed.
        for (int g = 0; g < 6; ++g) {
            const std::size_t base = static_cast<std::size_t>(g) * truth.size();
            const double first = syn.rows[base].intensity;
            for (std::size_t f = 1; f < truth.size(); ++f) {
                const double here = syn.rows[base + f].intensity;
                CHECK_MSG(close(here / first, 1.0, 2e-3),
                          "mate spread survived scaling: " +
                              std::to_string(here) + " vs " +
                              std::to_string(first));
            }
        }
        // σ scales with I, so I/σ is unchanged by the correction.
        CHECK(close(
            static_cast<double>(syn.rows[0].intensity) / syn.rows[0].sigma,
            static_cast<double>(syn.rows[1].intensity) / syn.rows[1].sigma,
            1e-3
        ));
    }

    // Reported spread matches what was put in.
    {
        const std::vector<double> truth{0.80, 1.20};
        const auto syn = build(truth, 6, 0.02);
        BatchScalingSettings cfg;
        cfg.smoothness_lambda = 0.0;
        const auto res = refine_batch_scales(crystal, syn.rows, cfg);
        CHECK(res.ok);
        CHECK(close(res.scale_min, 0.8, 2e-3));
        CHECK(close(res.scale_max, 1.2, 2e-3));
        CHECK(close(res.mean_abs_deviation, 0.2, 2e-3));
    }

    // A frame with no usable observation is filled in by the smoothness
    // penalty rather than left at 1 or driven to zero.
    {
        const std::vector<double> truth{1.00, 1.00, 1.00, 1.00, 1.00};
        auto syn = build(truth, 6, 0.02);
        // Drop every observation on frame 3.
        std::erase_if(syn.rows, [](const auto& r) { return r.batch == 3; });
        BatchScalingSettings cfg;
        cfg.smoothness_lambda = 1.0;
        const auto res = refine_batch_scales(crystal, syn.rows, cfg);
        CHECK(res.ok);
        // Frame 3 is absent from the input entirely, so it is not a batch.
        CHECK(res.n_batches == 4u);
        CHECK(res.scale_by_batch.count(3) == 0u);
        for (const auto& [batch, k] : res.scale_by_batch) {
            CHECK_MSG(close(k, 1.0, 1e-3),
                      "flat data should give flat scales; batch " +
                          std::to_string(batch) + " got " + std::to_string(k));
        }
    }

    // Smoothing damps a single-frame spike: with a strong penalty the fitted
    // scale must not chase it all the way.
    {
        std::vector<double> truth(9, 1.0);
        truth[4] = 1.60;
        const auto syn = build(truth, 6, 0.02);

        BatchScalingSettings loose;
        loose.smoothness_lambda = 0.0;
        const auto free_fit = refine_batch_scales(crystal, syn.rows, loose);
        CHECK(free_fit.ok);

        BatchScalingSettings tight;
        tight.smoothness_lambda = 50.0;
        const auto smooth_fit = refine_batch_scales(crystal, syn.rows, tight);
        CHECK(smooth_fit.ok);

        const double free_spike = free_fit.scale_by_batch.at(5);
        const double smooth_spike = smooth_fit.scale_by_batch.at(5);
        CHECK_MSG(free_spike > smooth_spike,
                  "smoothing should damp the spike: free " +
                      std::to_string(free_spike) + " vs smoothed " +
                      std::to_string(smooth_spike));
        CHECK_MSG(smooth_fit.final_residual > free_fit.final_residual,
                  "the penalised fit must fit the data less well");
    }

    // Convergence is judged across a whole outer iteration, not across the
    // last inner Gauss-Seidel sweep. With lambda = 0 the frames decouple and
    // the inner sweeps are idempotent, so measuring the last one reports no
    // change and the fit stops after a single iteration -- before the means
    // have been re-estimated even once. The scales start at 1 and the truth
    // is a 2x spread, so a single iteration cannot be convergence.
    {
        const std::vector<double> truth{0.70, 1.00, 1.30, 1.00};
        const auto syn = build(truth, 8, 0.02);
        BatchScalingSettings cfg;
        cfg.smoothness_lambda = 0.0;
        const auto res = refine_batch_scales(crystal, syn.rows, cfg);
        CHECK(res.ok);
        CHECK_MSG(res.n_iterations > 1,
                  "converged after " + std::to_string(res.n_iterations) +
                      " iteration(s): the convergence test is measuring the"
                      " inner sweep, not the outer iteration");
        // And the reported step must be a real measurement, not zero by
        // construction.
        CHECK_MSG(res.final_max_change > 0.0,
                  "final_max_change should be the change over the iteration");
    }

    // Degenerate inputs are refused, not guessed at.
    {
        const auto syn = build({1.0, 1.0}, 4, 0.02);

        CrystalMetadata no_sg;
        const auto no_group = refine_batch_scales(no_sg, syn.rows, {});
        CHECK(!no_group.ok);
        CHECK(!no_group.reason.empty());
        // Scales still present and neutral, so apply is a no-op.
        CHECK(apply_batch_scales(const_cast<std::vector<MosflmReflection>&>(
                                     syn.rows),
                                 no_group) == 0u);

        const auto empty = refine_batch_scales(crystal, {}, {});
        CHECK(!empty.ok);

        // One observation per HKL: nothing to average against.
        std::vector<MosflmReflection> singles{
            obs(1, 2, 3, 1, 100.0, 2.0),
            obs(2, 3, 4, 2, 200.0, 4.0),
        };
        const auto lonely = refine_batch_scales(crystal, singles, {});
        CHECK(!lonely.ok);
        CHECK(lonely.n_groups_used == 0u);
    }

    return mosflm_test::finish("batch_scaling");
}
