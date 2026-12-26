/**
 * XDS-style completeness / quality table from unmerged PROCESS rows.
 */

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/diffraction/DataQualityStats.hpp"
#include "test_util.hpp"

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

using mosflm::crystal::CrystalMetadata;
using mosflm::crystal::MosflmReflection;
using mosflm::diffraction::compute_data_quality;
using mosflm::diffraction::write_data_quality_table;

namespace {

MosflmReflection make_ref(int h, int k, int l, float i, float s) {
    MosflmReflection r;
    r.h = h;
    r.k = k;
    r.l = l;
    r.intensity = i;
    r.sigma = s;
    r.flag = 0;
    return r;
}

}  // namespace

int main() {
    const auto crystal = CrystalMetadata::from_parameters(
        78.19, 78.19, 78.19, 90.0, 90.0, 90.0, "I 2 3"
    );

    // I23 requires h+k+l even. Multiplicity ≥ 2 → R-factor / R-meas / CC.
    std::vector<MosflmReflection> refs = {
        make_ref(2, 0, 0, 100.0f, 5.0f),
        make_ref(2, 0, 0, 110.0f, 5.0f),
        make_ref(0, 2, 0, 105.0f, 5.0f),  // ASU mate of (2,0,0) under I23
        make_ref(4, 0, 0, 50.0f, 4.0f),
        make_ref(4, 0, 0, 40.0f, 4.0f),
        make_ref(3, 1, 0, 20.0f, 2.0f),
        make_ref(3, 1, 0, 24.0f, 2.0f),
    };

    const auto report =
        compute_data_quality(crystal, refs, 200.0, 1.45, 9, -3.0);
    CHECK(report.n_accepted_obs >= 5);
    CHECK(report.n_unique_accepted >= 2);
    CHECK(report.total.observed == report.n_accepted_obs);
    CHECK(report.total.possible > 0);
    CHECK(report.total.compared >= 4);
    CHECK(report.total.r_obs_pct > 0.0);
    CHECK(report.total.r_obs_pct < 100.0);
    CHECK(report.total.rmeas_pct > 0.0);
    CHECK(static_cast<int>(report.shells.size()) == 9);

    std::ostringstream os;
    write_data_quality_table(os, report);
    const std::string text = os.str();
    CHECK_MSG(
        text.find("COMPLETENESS AND QUALITY OF DATA SET") != std::string::npos,
        "missing completeness header"
    );
    CHECK_MSG(
        text.find("CC(1/2)") != std::string::npos, "missing CC(1/2) legend"
    );
    CHECK_MSG(text.find("R-meas") != std::string::npos, "missing R-meas");
    CHECK_MSG(
        text.find("NUMBER OF UNIQUE ACCEPTED REFLECTIONS") !=
            std::string::npos,
        "missing unique count footer"
    );
    CHECK_MSG(text.find("total") != std::string::npos, "missing total row");

    // A weak negative with flag 0 is kept. Bit 4 now means I < −5σ and is
    // rejected, as are overload (16) and any other non-zero flag.
    auto weak = make_ref(4, 2, 0, -3.0f, 2.0f);
    auto neg5 = make_ref(6, 2, 0, -30.0f, 2.0f);
    neg5.flag = 4;
    auto overload = make_ref(4, 2, 0, 30.0f, 2.0f);
    overload.flag = 16;
    const auto flagged = compute_data_quality(
        crystal, {weak, neg5, overload}, 200.0, 1.45, 9, -3.0
    );
    CHECK_EQ(flagged.n_accepted_obs, 1);
    CHECK_EQ(flagged.n_rejected_misfits, 2);

    // D11: the R-factor denominator is the SIGNED sum, as the table header
    // states. Summing |I| instead silently shrinks the weak shells, where
    // about half the intensities are negative -- on thaumatin the 1.16 A
    // shell read 94.7% where XDS's definition gives 278.4%.
    //
    // Two mates at +40 and -20, sigma 1. Unweighted mean 10, so
    //   numerator   = |40-10| + |-20-10|    = 60
    //   sum I       = 40 + (-20)            = 20   -> R_obs = 300%
    //   sum |I|     = 40 + 20               = 60   -> R_obs = 100%  (wrong)
    // The weighted mean is also 10 here (equal sigma), so the two conventions
    // are separated by the denominator alone.
    {
        const auto neg = compute_data_quality(
            crystal,
            {make_ref(2, 0, 0, 40.0f, 1.0f), make_ref(2, 0, 0, -20.0f, 1.0f)},
            200.0, 1.45, 1, -1e9
        );
        CHECK_EQ(neg.total.compared, 2);
        CHECK(std::fabs(neg.total.r_obs_pct - 300.0) < 1.0);
        // R-meas carries the sqrt(n/(n-1)) factor: sqrt(2) * 60 / 20.
        CHECK(std::fabs(neg.total.rmeas_pct - 100.0 * std::sqrt(2.0) * 3.0) < 1.0);
    }

    // Where the signed sum is not positive the ratio has no meaning, so the
    // -99.9 sentinel is reported rather than a number of the wrong sign.
    {
        const auto nonpos = compute_data_quality(
            crystal,
            {make_ref(2, 0, 0, 20.0f, 1.0f), make_ref(2, 0, 0, -20.0f, 1.0f)},
            200.0, 1.45, 1, -1e9
        );
        CHECK(nonpos.total.r_obs_pct < 0.0);
        CHECK(nonpos.total.rmeas_pct < 0.0);
        CHECK(nonpos.total.r_exp_pct < 0.0);
    }

    return mosflm_test::finish("data_quality_stats");
}
