/**
 * phi_window_canonical -- the wrap arithmetic behind the frame-invariant
 * prediction table (PL_XDS_PAIRED_PLAN section 17).
 *
 * The table stores each Ewald root at the solver's raw phi, canonical in
 * (-180, 180]. A frame asks for every root whose 360-degree period lands in
 * [lo, hi], which near +/-180 is two sub-ranges rather than one.
 *
 * The only property that can break correctness is COMPLETENESS: a root that
 * belongs in the window must be returned. Returning extra roots cannot change
 * anything, because the caller then applies the exact per-root test. So the
 * test checks completeness exhaustively and checks tightness only loosely --
 * a window that is too wide costs time, not correctness.
 */
#include "mosflm/diffraction/ReflectionPredictor.hpp"
#include "test_util.hpp"

#include <cmath>
#include <random>

using mosflm::diffraction::PhiWindow;
using mosflm::diffraction::phi_window_canonical;

namespace {

bool in_window(const PhiWindow& w, double p) {
    if (w.all) {
        return true;
    }
    if (p >= w.lo0 && p <= w.hi0) {
        return true;
    }
    return w.split && p >= w.lo1 && p <= w.hi1;
}

/// Does some 360-degree period of p land in [lo, hi]?
bool period_lands(double p, double lo, double hi) {
    for (int n = -3; n <= 3; ++n) {
        const double v = p + 360.0 * n;
        if (v >= lo && v <= hi) {
            return true;
        }
    }
    return false;
}

double window_width(const PhiWindow& w) {
    if (w.all) {
        return 360.0;
    }
    double n = std::max(0.0, w.hi0 - w.lo0);
    if (w.split) {
        n += std::max(0.0, w.hi1 - w.lo1);
    }
    return n;
}

}  // namespace

int main() {
    // 1. Completeness, randomised: every canonical phi whose period lands in
    //    [lo, hi] must be inside the window. This is the property the table
    //    path depends on.
    {
        std::mt19937 rng(20261225u);
        std::uniform_real_distribution<double> centre(-900.0, 900.0);
        std::uniform_real_distribution<double> width(0.0, 40.0);
        std::uniform_real_distribution<double> phi(-180.0, 180.0);
        for (int trial = 0; trial < 20000; ++trial) {
            const double c = centre(rng);
            const double half = 0.5 * width(rng);
            const double lo = c - half;
            const double hi = c + half;
            const PhiWindow w = phi_window_canonical(lo, hi);
            const double p = phi(rng);
            if (period_lands(p, lo, hi)) {
                CHECK(in_window(w, p));
            }
        }
    }

    // 2. The window straddling +180 really does split, and both halves are
    //    needed. A frame at 179.5 +/- 1 reaches roots at 180.4, which the
    //    solver reports as -179.6.
    {
        const PhiWindow w = phi_window_canonical(178.5, 180.5);
        CHECK(w.split);
        CHECK(!w.all);
        CHECK(in_window(w, 179.0));
        CHECK(in_window(w, -179.6));
        CHECK(!in_window(w, 0.0));
        CHECK(!in_window(w, -170.0));
    }

    // 3. A window well inside the range does not split, and excludes what it
    //    should.
    {
        const PhiWindow w = phi_window_canonical(10.0, 20.0);
        CHECK(!w.split);
        CHECK(!w.all);
        CHECK(in_window(w, 10.0));
        CHECK(in_window(w, 15.0));
        CHECK(in_window(w, 20.0));
        CHECK(!in_window(w, 9.9));
        CHECK(!in_window(w, 20.1));
    }

    // 4. A frame past one turn is reduced, not lost: 365-375 must find the
    //    same roots as 5-15.
    {
        const PhiWindow a = phi_window_canonical(5.0, 15.0);
        const PhiWindow b = phi_window_canonical(365.0, 375.0);
        CHECK_CLOSE(a.lo0, b.lo0, 1e-9);
        CHECK_CLOSE(a.hi0, b.hi0, 1e-9);
        CHECK_EQ(a.split, b.split);
    }

    // 5. A whole turn or more takes everything, so no root can be missed when
    //    mosaicity is large enough to make reach_max exceed 180.
    {
        CHECK(phi_window_canonical(-10.0, 400.0).all);
        CHECK(phi_window_canonical(0.0, 360.0).all);
        CHECK(!phi_window_canonical(0.0, 359.0).all);
    }

    // 6. Tightness: the window is no wider than the interval it covers, so
    //    the binary search is actually worth doing. 2 degrees out of 360 must
    //    not come back as the whole table.
    {
        const PhiWindow w = phi_window_canonical(100.0, 102.0);
        CHECK(window_width(w) < 2.0 + 1e-9);
        const PhiWindow sp = phi_window_canonical(179.0, 181.0);
        CHECK(sp.split);
        CHECK(window_width(sp) < 2.0 + 1e-9);
    }

    // 7. A degenerate (empty or inverted) interval yields a range no phi can
    //    satisfy, rather than one that silently matches everything.
    {
        const PhiWindow w = phi_window_canonical(5.0, 4.0);
        CHECK(!w.all);
        CHECK(!in_window(w, 4.5));
        CHECK(!in_window(w, 0.0));
        CHECK(!in_window(w, 180.0));
    }

    return mosflm_test::finish("phi_window");
}
