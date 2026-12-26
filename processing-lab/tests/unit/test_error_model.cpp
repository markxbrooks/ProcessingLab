#include "mosflm/diffraction/ErrorModel.hpp"
#include "test_util.hpp"

#include <cmath>
#include <vector>

int main() {
    using mosflm::crystal::CrystalMetadata;
    using mosflm::crystal::MosflmReflection;
    using mosflm::diffraction::apply_error_model;
    using mosflm::diffraction::fit_error_model;

    auto crystal = CrystalMetadata::from_mosflm_cell(
        {58.0, 58.0, 150.0, 90.0, 90.0, 90.0}, "P 4 2 1 2"
    );
    // Synthetic mates: true I=100, counting σ=10, plus a small I-proportional
    // term so the fit should recover a≈1, b>0.
    std::vector<MosflmReflection> rows;
    for (int h = 1; h <= 40; ++h) {
        for (int copy = 0; copy < 4; ++copy) {
            MosflmReflection r;
            r.h = h;
            r.k = 0;
            r.l = 0;
            const double noise = ((copy % 2) == 0 ? 1.0 : -1.0) *
                                 (5.0 + 0.02 * 100.0);
            r.intensity = static_cast<float>(100.0 + noise);
            r.sigma = 10.0f;
            r.flag = 0;
            rows.push_back(r);
        }
    }
    const auto fit = fit_error_model(crystal, rows);
    CHECK(fit.ok);
    CHECK(fit.a > 0.1 && fit.a < 50.0);
    CHECK(fit.mean_chi2 > 0.2 && fit.mean_chi2 < 5.0);

    auto scaled = rows;
    const auto n = apply_error_model(scaled, fit);
    CHECK(n == scaled.size());
    {
        const double i0 = static_cast<double>(rows[0].intensity);
        const double s0 = static_cast<double>(rows[0].sigma);
        const double expect =
            std::sqrt(fit.a * (s0 * s0 + fit.b * i0 * i0));
        CHECK_CLOSE(static_cast<double>(scaled[0].sigma), expect, 1e-5);
    }

    // --- calibration: a == 1 when sigma already describes the scatter -----
    //
    // Deterministic construction. Pairs with sigma = 10, so the leave-one-out
    // deviation of either member is I1 - I2 and
    //
    //   Var(I1 - I2) = sigma^2 + sigma^2 = 200
    //
    // Placing the pair at C +/- sigma*sqrt(2)/2 makes delta^2 exactly 200,
    // i.e. sigma describes the scatter perfectly: the honest fit is
    // a = 1, b = 0, chi2 = 1.
    //
    // Comparing delta^2 against sigma^2 alone instead (ignoring the LOO
    // mean's own variance) yields a = 200/100 = 2.0 -- the fit would report a
    // 2x sigma deficiency that is purely the n/(n-1) multiplicity factor.
    // The pair centres are spread over 100..3000 so that a non-zero b cannot
    // mimic the flat chi2, which would otherwise be degenerate at constant I.
    {
        auto p1 = CrystalMetadata::from_mosflm_cell(
            {58.0, 58.0, 150.0, 90.0, 90.0, 90.0}, "P 1"
        );
        const double sig = 10.0;
        const double half = sig * std::sqrt(2.0) / 2.0;
        std::vector<MosflmReflection> pairs;
        for (int g = 1; g <= 30; ++g) {
            const double centre = 100.0 * static_cast<double>(g);
            for (int copy = 0; copy < 2; ++copy) {
                MosflmReflection r;
                r.h = g;
                r.k = 1;
                r.l = 2;
                r.intensity = static_cast<float>(
                    centre + (copy == 0 ? -half : half)
                );
                r.sigma = static_cast<float>(sig);
                r.flag = 0;
                pairs.push_back(r);
            }
        }
        const auto cal = fit_error_model(p1, pairs);
        CHECK_MSG(cal.ok, cal.reason);
        CHECK(cal.n_obs_used == 60u);
        CHECK(cal.n_groups_used == 30u);
        CHECK_CLOSE(cal.a, 1.0, 1e-3);
        CHECK(cal.b == 0.0);
        CHECK_CLOSE(cal.mean_chi2, 1.0, 1e-3);
    }

    // --- the profile column is fitted and applied independently ----------
    //
    // apply_error_model used to rewrite r.sigma unconditionally, so SIGIPR
    // kept raw counting statistics however the model was configured. Here
    // the profile column carries the honest-sigma construction above
    // (a = 1) while the summation column is given deliberate nonsense: a
    // fit that read the wrong column could not come out at a = 1, and an
    // apply that wrote the wrong column would move r.sigma.
    {
        auto p1 = CrystalMetadata::from_mosflm_cell(
            {58.0, 58.0, 150.0, 90.0, 90.0, 90.0}, "P 1"
        );
        const double sig = 10.0;
        const double half = sig * std::sqrt(2.0) / 2.0;
        std::vector<MosflmReflection> rows2;
        for (int g = 1; g <= 30; ++g) {
            const double centre = 100.0 * static_cast<double>(g);
            for (int copy = 0; copy < 2; ++copy) {
                MosflmReflection r;
                r.h = g;
                r.k = 1;
                r.l = 2;
                r.ipr = static_cast<float>(
                    centre + (copy == 0 ? -half : half)
                );
                r.sigipr = static_cast<float>(sig);
                // Nonsense in the summation column.
                r.intensity = static_cast<float>(1.0e4 * (copy + 1));
                r.sigma = 1.0f;
                r.flag = 0;
                rows2.push_back(r);
            }
        }
        mosflm::diffraction::ErrorModelSettings ps;
        ps.column = mosflm::diffraction::ErrorModelColumn::Profile;
        const auto pf = fit_error_model(p1, rows2, ps);
        CHECK_MSG(pf.ok, pf.reason);
        CHECK(pf.n_groups_used == 30u);
        CHECK_CLOSE(pf.a, 1.0, 1e-3);
        CHECK(pf.b == 0.0);

        auto applied = rows2;
        const auto np = apply_error_model(
            applied, pf, mosflm::diffraction::ErrorModelColumn::Profile, &p1
        );
        CHECK(np == applied.size());
        // sigipr rewritten, sigma untouched.
        CHECK_CLOSE(
            static_cast<double>(applied[0].sigipr),
            std::sqrt(pf.a) * sig, 1e-4
        );
        CHECK_CLOSE(static_cast<double>(applied[0].sigma), 1.0, 1e-9);
    }

    // --- resolution binning follows a sigma error that varies with d ------
    //
    // One global (a, b) cannot describe a sigma that is 2x too small at low
    // resolution and 2x too large at high. Pairs built as above with stated
    // sigma 10 and a half-separation scaled by f give a = f^2 exactly, so
    // f = 2 below the midpoint and f = 0.5 above asks the binned fit for
    // a = 4 at low resolution and a = 0.25 at high. 600 samples at
    // min_bin_samples = 200 give three equal-count bins.
    //
    // The pair centres must be spread, for the same reason the calibration
    // case above spreads them: at constant I the b term is a constant that
    // a can absorb, so (a, b) is degenerate and the search walks off to
    // b = b_max with a tiny a. Here the scatter is independent of I while
    // i2_eff is not, so b = 0 is the only consistent answer and a carries
    // the whole effect.
    {
        auto p1 = CrystalMetadata::from_mosflm_cell(
            {58.0, 58.0, 150.0, 90.0, 90.0, 90.0}, "P 1"
        );
        const double sig = 10.0;
        const double base = sig * std::sqrt(2.0) / 2.0;
        std::vector<MosflmReflection> rows3;
        for (int g = 1; g <= 300; ++g) {
            const double f = g <= 150 ? 2.0 : 0.5;
            const double half = base * f;
            const double centre = 100.0 * static_cast<double>(g);
            for (int copy = 0; copy < 2; ++copy) {
                MosflmReflection r;
                r.h = g;
                r.k = 1;
                r.l = 2;
                r.intensity = static_cast<float>(
                    centre + (copy == 0 ? -half : half)
                );
                r.sigma = static_cast<float>(sig);
                r.flag = 0;
                rows3.push_back(r);
            }
        }
        const auto bf = fit_error_model(p1, rows3);
        CHECK_MSG(bf.ok, bf.reason);
        CHECK(bf.n_obs_used == 600u);
        CHECK(bf.bin_a.size() == 3u);
        CHECK(bf.bin_n[0] == 200u);
        // bin_dmin_A descends in d: entry 0 is the low-resolution bin.
        CHECK(bf.bin_dmin_A[0] > bf.bin_dmin_A.back());
        CHECK_CLOSE(bf.bin_a[0], 4.0, 0.2);
        CHECK_CLOSE(bf.bin_a.back(), 0.25, 0.05);
        CHECK(bf.bin_b[0] == 0.0);
        CHECK(bf.bin_b.back() == 0.0);
        // The global fit sits between the extremes, which is the whole
        // point: on its own it is wrong at both ends.
        CHECK(bf.a < bf.bin_a[0] && bf.a > bf.bin_a.back());

        auto applied = rows3;
        CHECK(applied.size() == 600u);
        const auto nb = apply_error_model(
            applied, bf, mosflm::diffraction::ErrorModelColumn::Summation, &p1
        );
        CHECK(nb == applied.size());
        // Row 0 is the lowest-resolution group, row 598 the highest.
        {
            const double i0 = static_cast<double>(rows3[0].intensity);
            CHECK_CLOSE(
                static_cast<double>(applied[0].sigma),
                std::sqrt(bf.bin_a[0] * (sig * sig + bf.bin_b[0] * i0 * i0)),
                1e-3
            );
        }
        CHECK(applied[598].sigma < applied[0].sigma);
    }

    return mosflm_test::finish("error_model");
}
