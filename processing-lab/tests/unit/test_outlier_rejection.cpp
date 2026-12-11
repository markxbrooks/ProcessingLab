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
    // Aimless rejects Mosflm FLAG bits 1, 2, 4, 8, 16, 32 only. Bit 128 was
    // kept, so CORRECT outliers were merged; lock the constant to that set.
    CHECK((kIbadSymmetryOutlier & 0x3F) != 0);
    CHECK((kIbadSymmetryOutlier & ~0x3F) == 0);
    CHECK(kIbadSymmetryOutlier == 4);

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

    // Groups of size 2 cannot be scored by leave-one-out, but they ARE
    // screened symmetrically (D12). This case -- 50 against 500 at sigma 1,
    // a 318-sigma disagreement -- used to pass through untouched, which is
    // the behaviour the fix removes.
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(2, 1, 4, 1, 50.0, 1.0));
        rows.push_back(obs(2, 1, 4, 2, 500.0, 1.0));
        OutlierRejectionSettings cfg;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK(res.ok);
        CHECK(res.n_groups_used == 0u);  // no LOO group here
        CHECK(res.n_groups_pairs == 1u);
        CHECK(res.n_scored == 2u);
        CHECK(res.n_rejected == 2u);
        CHECK((rows[0].flag & kIbadSymmetryOutlier) != 0);
        CHECK((rows[1].flag & kIbadSymmetryOutlier) != 0);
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
    // mate 33 above its two companions (equal weights, all σ equal so
    // Var(Ī_loo) = σ²/n_loo = 50):
    //
    //   sigma-only   : 33 / 10                     = 3.30  -> would reject
    //   correct      : 33 / sqrt(100 + 50)          = 2.69  -> must keep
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

    // D12: multiplicity-2 groups are reachable. Leave-one-out cannot see a
    // pair -- dropping one member leaves a singleton -- so before the fix a
    // doublet of any disagreement shipped unflagged. On thaumatin that let a
    // single beamstop-shadow pair disagreeing by ~760 sigma carry 99.95% of
    // the inner shell's reported chi^2.
    //
    // The symmetric score is |I1 - I2| / sqrt(s1^2 + s2^2). Both members are
    // flagged: a pair has no majority, so neither can be called the wrong one.
    {
        std::vector<MosflmReflection> rows;
        // 100 vs 200 at sigma 10: 100 / sqrt(200) = 7.07 -> reject both.
        rows.push_back(obs(1, 3, 1, 1, 100.0, 10.0));
        rows.push_back(obs(1, 3, 1, 2, 200.0, 10.0));

        OutlierRejectionSettings cfg;
        cfg.z_cut = 3.0;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK_MSG(res.ok, res.reason);
        CHECK(res.n_groups_pairs == 1u);
        CHECK(res.n_rejected == 2u);
        CHECK(res.n_rejected_pairs == 2u);
        CHECK((rows[0].flag & kIbadSymmetryOutlier) != 0);
        CHECK((rows[1].flag & kIbadSymmetryOutlier) != 0);
        CHECK(std::fabs(res.max_abs_z - 100.0 / std::sqrt(200.0)) < 1e-3);
    }

    // A pair that agrees must survive, and the denominator must be the joint
    // one: 40 / sqrt(200) = 2.83 keeps, where 40 / 10 = 4.0 would reject.
    // This pins that the pair test uses sqrt(s1^2 + s2^2), not a single sigma.
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(1, 3, 2, 1, 100.0, 10.0));
        rows.push_back(obs(1, 3, 2, 2, 140.0, 10.0));

        OutlierRejectionSettings cfg;
        cfg.z_cut = 3.0;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK_MSG(res.ok, res.reason);
        CHECK(res.n_groups_pairs == 1u);
        CHECK(res.n_rejected == 0u);
        CHECK(rows[0].flag == 0);
        CHECK(rows[1].flag == 0);
    }

    // screen_pairs = false restores the old behaviour, so a caller that wants
    // multiplicity-2 groups untouched can still have it.
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(1, 3, 3, 1, 100.0, 10.0));
        rows.push_back(obs(1, 3, 3, 2, 900.0, 10.0));

        OutlierRejectionSettings cfg;
        cfg.z_cut = 3.0;
        cfg.screen_pairs = false;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK_MSG(res.ok, res.reason);
        CHECK(res.n_groups_pairs == 0u);
        CHECK(res.n_rejected == 0u);
        CHECK(rows[0].flag == 0);
    }

    // A triplet still rejects via leave-one-out first. After the outlier is
    // removed, n_alive==2 so the residual pair screen examines the two
    // survivors; when they agree it flags nothing.
    {
        std::vector<MosflmReflection> rows;
        rows.push_back(obs(1, 3, 4, 1, 100.0, 10.0));
        rows.push_back(obs(1, 3, 4, 2, 100.0, 10.0));
        rows.push_back(obs(1, 3, 4, 3, 200.0, 10.0));

        OutlierRejectionSettings cfg;
        cfg.z_cut = 3.0;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK_MSG(res.ok, res.reason);
        CHECK(res.n_groups_pairs == 1u);
        CHECK(res.n_rejected_pairs == 0u);
        CHECK(res.n_rejected == 1u);
        CHECK(rows[0].flag == 0);
        CHECK(rows[1].flag == 0);
        CHECK((rows[2].flag & kIbadSymmetryOutlier) != 0);
    }

    // Residual pair after LOO: a group larger than 2 can be peeled to two
    // discordant survivors that the initial size==2 branch never sees. On
    // thaumatin ASU (3,1,1) LOO flagged 23 of 25 and left a GAPFIT doublet
    // at z≈10.6 unflagged — the whole soft inner CC½≈0.77. After LOO stops
    // at n_alive < min_group_size, the same symmetric pair screen must run.
    {
        std::vector<MosflmReflection> rows;
        // Triplet: LOO rejects the gross 1267 first (n→2), then the residual
        // pair screen must flag 100 vs 270 (joint z ≈ 6.2 > 3).
        rows.push_back(obs(2, 1, 1, 1, 100.0, 10.0));
        rows.push_back(obs(2, 1, 1, 2, 270.0, 25.7));
        rows.push_back(obs(2, 1, 1, 3, 1267.0, 90.0));

        OutlierRejectionSettings cfg;
        cfg.z_cut = 3.0;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK_MSG(res.ok, res.reason);
        CHECK(res.n_rejected == 3u);
        CHECK(res.n_rejected_pairs == 2u);
        CHECK(res.n_groups_pairs == 1u);
        for (const auto& r : rows)
            CHECK((r.flag & kIbadSymmetryOutlier) != 0);
    }

    // Tiny-σ beamstop zeros must not poison the mean and flag the strong
    // mates. Inverse-variance weighting did that on thaumatin once OUTLIER
    // ran in P4₁2₁2: two I ≈ 0, σ ≈ 0.03 observations dominated Ī, and the
    // I ≈ 180 mates were rejected instead. Equal-weight LOO rejects the
    // zeros and keeps the strong ones.
    {
        std::vector<MosflmReflection> rows;
        for (int b = 1; b <= 8; ++b)
            rows.push_back(obs(5, 2, 6, b, 180.0, 4.0));
        rows.push_back(obs(5, 2, 6, 9, 0.0, 0.03));
        rows.push_back(obs(5, 2, 6, 10, 0.01, 0.03));

        OutlierRejectionSettings cfg;
        cfg.z_cut = 3.0;
        const auto res = reject_symmetry_outliers(crystal, rows, cfg);
        CHECK_MSG(res.ok, res.reason);
        CHECK(res.n_rejected == 2u);
        for (int i = 0; i < 8; ++i)
            CHECK(rows[static_cast<std::size_t>(i)].flag == 0);
        CHECK((rows[8].flag & kIbadSymmetryOutlier) != 0);
        CHECK((rows[9].flag & kIbadSymmetryOutlier) != 0);
    }

    // NOTE: must return finish(), not 0 -- CHECK only increments a counter,
    // so returning 0 makes every assertion in this file cosmetic and the
    // test reports "Passed" to ctest however many checks failed.
    return mosflm_test::finish("outlier_rejection");
}
