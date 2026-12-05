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

    return mosflm_test::finish("error_model");
}
