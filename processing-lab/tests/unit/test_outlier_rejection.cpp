/**
 * Leave-one-out |z| symmetry-mate outlier rejection.
 */

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/diffraction/OutlierRejection.hpp"
#include "test_util.hpp"

#include <cmath>
#include <string>
#include <vector>

using mosflm::crystal::CrystalMetadata;
using mosflm::crystal::MosflmReflection;
using mosflm::diffraction::kIbadSymmetryOutlier;
using mosflm::diffraction::OutlierRejectionSettings;
using mosflm::diffraction::reject_symmetry_outliers;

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

}  // namespace

int main() {
    const auto crystal =
        CrystalMetadata::from_parameters(58.0, 58.0, 150.0, 90.0, 90.0, 90.0, "P 4");

    // One HKL with four mates near 100 and one planted 10σ outlier.
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(1, 2, 3, 1, 100.0, 1.0));
        rows.push_back(obs(1, 2, 3, 2, 101.0, 1.0));
        rows.push_back(obs(1, 2, 3, 3, 99.0, 1.0));
        rows.push_back(obs(1, 2, 3, 4, 100.5, 1.0));
        rows.push_back(obs(1, 2, 3, 5, 200.0, 1.0));  // planted

        OutlierRejectionSettings cfg;
        cfg.z_cut = 3.0;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK_MSG(res.ok, res.reason);
        CHECK(res.n_rejected == 1u);
        CHECK(res.n_scored == 5u);
        CHECK((rows[4].flag & kIbadSymmetryOutlier) != 0);
        CHECK(rows[0].flag == 0);
        CHECK(rows[1].flag == 0);
        CHECK(rows[2].flag == 0);
        CHECK(rows[3].flag == 0);
        // Intensities unchanged.
        CHECK(std::fabs(rows[4].intensity - 200.0f) < 1e-6f);
    }

    // Groups of size 2 are not scored (need ≥3 for LOO).
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(2, 1, 4, 1, 50.0, 1.0));
        rows.push_back(obs(2, 1, 4, 2, 500.0, 1.0));
        OutlierRejectionSettings cfg;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK(res.ok);
        CHECK(res.n_rejected == 0u);
        CHECK(res.n_scored == 0u);
        CHECK(rows[0].flag == 0);
        CHECK(rows[1].flag == 0);
    }

    // Existing FLAG is left alone and not re-scored when skip_existing_flags.
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(1, 3, 2, 1, 100.0, 1.0));
        rows.push_back(obs(1, 3, 2, 2, 100.0, 1.0));
        rows.push_back(obs(1, 3, 2, 3, 100.0, 1.0));
        rows.push_back(obs(1, 3, 2, 4, 400.0, 1.0));
        rows[3].flag = 4;  // already a misfit
        OutlierRejectionSettings cfg;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK(res.ok);
        CHECK(res.n_already_flagged == 1u);
        CHECK(res.n_rejected == 0u);
        CHECK(rows[3].flag == 4);
    }

    // OFF-scale z_cut rejects nothing on a tight group.
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(3, 1, 1, 1, 10.0, 1.0));
        rows.push_back(obs(3, 1, 1, 2, 10.5, 1.0));
        rows.push_back(obs(3, 1, 1, 3, 9.5, 1.0));
        OutlierRejectionSettings cfg;
        cfg.z_cut = 40.0;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK(res.ok);
        CHECK(res.n_rejected == 0u);
        CHECK(res.n_scored == 3u);
    }

    // The z-score must account for the variance of the leave-one-out MEAN,
    // not just the observation's own sigma. A triplet of sigma = 10 with one
    // mate 33 above its two companions:
    //
    //   sigma-only   : 33 / 10                     = 3.30  -> would reject
    //   correct      : 33 / sqrt(100 + 1/w_loo)
    //                  w_loo = 1/100 + 1/100 = 0.02, so 1/w_loo = 50
    //                  33 / sqrt(150)              = 2.69  -> must keep
    //
    // Without the mean's variance the nominal 3.0 cut is really 2.45 on a
    // triplet, so the threshold would depend on multiplicity.
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(1, 2, 7, 1, 100.0, 10.0));
        rows.push_back(obs(1, 2, 7, 2, 100.0, 10.0));
        rows.push_back(obs(1, 2, 7, 3, 133.0, 10.0));

        OutlierRejectionSettings cfg;
        cfg.z_cut = 3.0;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK_MSG(res.ok, res.reason);
        CHECK(res.n_rejected == 0u);
        CHECK(rows[2].flag == 0);
    }

    // Same geometry, but far enough out that it is an outlier on the correct
    // scale too: 100 / sqrt(150) = 8.2. This pins that the fix did not simply
    // make rejection insensitive.
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(1, 2, 8, 1, 100.0, 10.0));
        rows.push_back(obs(1, 2, 8, 2, 100.0, 10.0));
        rows.push_back(obs(1, 2, 8, 3, 200.0, 10.0));

        OutlierRejectionSettings cfg;
        cfg.z_cut = 3.0;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK_MSG(res.ok, res.reason);
        CHECK(res.n_rejected == 1u);
        CHECK((rows[2].flag & kIbadSymmetryOutlier) != 0);
        CHECK(std::fabs(res.max_abs_z - 100.0 / std::sqrt(150.0)) < 1e-3);
    }

    // NOTE: must return finish(), not 0 -- CHECK only increments a counter,
    // so returning 0 makes every assertion in this file cosmetic and the
    // test reports "Passed" to ctest however many checks failed.
    return mosflm_test::finish("outlier_rejection");
}
