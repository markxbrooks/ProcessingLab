/**
 * SpaceGroupInfo::has_no_systematic_absences -- the predicate that lets the
 * prediction loop skip gemmi's per-reflection absence test.
 *
 * The property that matters is the IMPLICATION, not the classification: when
 * the predicate says a group has no absences, gemmi must agree for every
 * reflection. If that ever fails, the predictor silently emits reflections
 * that should have been filtered, so the test checks it exhaustively over an
 * h/k/l box rather than asserting a list of group names.
 *
 * The predicate is deliberately sufficient-not-necessary: a false answer only
 * costs the per-reflection test, which is always correct. So the reverse
 * direction is checked loosely -- a group it rejects should contain at least
 * one genuinely absent reflection, which is what makes rejecting it useful.
 */
#include "mosflm/crystal/SpaceGroupInfo.hpp"
#include "test_util.hpp"

#include <vector>

using mosflm::crystal::SpaceGroupInfo;

namespace {

/// Count reflections gemmi calls systematically absent in |h|,|k|,|l| <= r.
int count_absences(const gemmi::GroupOps& gops, int r) {
    int n = 0;
    for (int h = -r; h <= r; ++h) {
        for (int k = -r; k <= r; ++k) {
            for (int l = -r; l <= r; ++l) {
                if (h == 0 && k == 0 && l == 0) {
                    continue;
                }
                if (gops.is_systematically_absent({h, k, l})) {
                    ++n;
                }
            }
        }
    }
    return n;
}

gemmi::GroupOps ops_of(int number) {
    const gemmi::SpaceGroup* sg = SpaceGroupInfo::find_by_number(number);
    CHECK(sg != nullptr);
    return sg->operations();
}

}  // namespace

int main() {
    // 1. The implication, checked exhaustively: predicate true => gemmi finds
    //    no absence anywhere in the box. This is the only direction that can
    //    break correctness, so it is checked over every space group number
    //    gemmi knows, not a hand-picked few.
    {
        int n_clean = 0;
        for (int number = 1; number <= 230; ++number) {
            const gemmi::SpaceGroup* sg =
                SpaceGroupInfo::find_by_number(number);
            if (sg == nullptr) {
                continue;
            }
            const gemmi::GroupOps gops = sg->operations();
            if (!SpaceGroupInfo::has_no_systematic_absences(gops)) {
                continue;
            }
            ++n_clean;
            // 8 is enough to reach the axial and zonal conditions that every
            // screw axis and glide plane imposes.
            CHECK_EQ(count_absences(gops, 8), 0);
        }
        // Guard against the predicate having become vacuously false.
        CHECK(n_clean > 10);
    }

    // 2. P1 and P4 -- the two groups this hoist was written for. P4 is a pure
    //    4-fold: primitive, no screw axis, no glide. SYMMETRY 75 on thaumatin
    //    called the absence test 505.7M times and rejected nothing.
    {
        CHECK(SpaceGroupInfo::has_no_systematic_absences(ops_of(1)));
        CHECK(SpaceGroupInfo::has_no_systematic_absences(ops_of(75)));
        CHECK_EQ(count_absences(ops_of(75), 8), 0);
    }

    // 3. Groups the predicate must reject, each for a different reason, and
    //    each with absences that really exist.
    {
        // P2_1 (#4): screw axis along b -> 0k0 absent for odd k.
        const gemmi::GroupOps p21 = ops_of(4);
        CHECK(!SpaceGroupInfo::has_no_systematic_absences(p21));
        CHECK(p21.is_systematically_absent({0, 1, 0}));
        CHECK(!p21.is_systematically_absent({0, 2, 0}));

        // P4_1 2_1 2 (#92): the thaumatin merging group, screw axes on all
        // three directions.
        const gemmi::GroupOps p41212 = ops_of(92);
        CHECK(!SpaceGroupInfo::has_no_systematic_absences(p41212));
        CHECK(p41212.is_systematically_absent({0, 0, 1}));
        CHECK(!p41212.is_systematically_absent({0, 0, 4}));

        // C2 (#5): C-centred -> hkl absent for odd h+k.
        const gemmi::GroupOps c2 = ops_of(5);
        CHECK(!SpaceGroupInfo::has_no_systematic_absences(c2));
        CHECK(c2.is_systematically_absent({1, 0, 0}));
        CHECK(!c2.is_systematically_absent({1, 1, 0}));

        // F23 (#196): face-centred.
        const gemmi::GroupOps f23 = ops_of(196);
        CHECK(!SpaceGroupInfo::has_no_systematic_absences(f23));
        CHECK(f23.is_systematically_absent({1, 1, 0}));
        CHECK(!f23.is_systematically_absent({2, 2, 0}));
    }

    // 4. Every rejected group should have a real absence to justify the cost
    //    of the per-reflection test. Not a correctness requirement -- a group
    //    rejected without absences only wastes time -- but if this ever fires
    //    the predicate has become needlessly conservative.
    {
        int rejected = 0;
        int rejected_without_absences = 0;
        for (int number = 1; number <= 230; ++number) {
            const gemmi::SpaceGroup* sg =
                SpaceGroupInfo::find_by_number(number);
            if (sg == nullptr) {
                continue;
            }
            const gemmi::GroupOps gops = sg->operations();
            if (SpaceGroupInfo::has_no_systematic_absences(gops)) {
                continue;
            }
            ++rejected;
            if (count_absences(gops, 8) == 0) {
                ++rejected_without_absences;
            }
        }
        CHECK(rejected > 0);
        CHECK_EQ(rejected_without_absences, 0);
    }

    return mosflm_test::finish("absence_hoist");
}
