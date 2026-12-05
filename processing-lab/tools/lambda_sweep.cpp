/**
 * Sweep the batch-scaling smoothness λ over an already-integrated MOSFLM MTZ.
 *
 * Re-running PROCESS for each λ costs ~20 minutes a value; this reads the
 * reflections back from an MTZ and calls the same production
 * ``refine_batch_scales`` / ``apply_batch_scales`` / ``compute_data_quality``,
 * so a ten-value sweep takes seconds and the numbers are directly comparable
 * with a real CORRECT run. On thaumatin it reproduces one to the digit.
 *
 * Build (not part of ``all``):
 *
 *     cmake --build processing-lab/build --target lambda_sweep
 *
 * Usage:
 *
 *     lambda_sweep MTZ [options] [λ ...]
 *
 *       --cell A B C AL BE GA   unit cell (default 58.085 58.047 149.953 90 90 90)
 *       --spacegroup SYMBOL     e.g. "P 4" (default) or a number
 *       --resolution DMAX DMIN  shell range in Å (default 200 1.16)
 *       --shells N              number of shells (default 9)
 *       --decay                 also refine a relative B against dose
 *       --per-shell             print every shell for each lambda, not just
 *                               the two lowest-resolution ones
 *
 * The cell and space group must match the data: they decide which
 * observations are symmetry mates, and therefore what the scales mean. The
 * resolution range sets the shell edges — match them to the run you are
 * comparing against, or the per-shell columns will not line up.
 *
 * Reported per λ: R-meas overall and for the two lowest-resolution shells,
 * I/σ, CC(1/2), the fitted scales' mean |K−1| and minimum, and the iteration
 * count. Watch CC(1/2), not R-meas, for the over-fitting collapse that sets in
 * below λ ≈ 0.1: R-meas understates it.
 */

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/crystal/MtzAdapter.hpp"
#include "mosflm/diffraction/BatchScaling.hpp"
#include "mosflm/diffraction/DataQualityStats.hpp"

#include <gemmi/mtz.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

using mosflm::crystal::CrystalMetadata;
using mosflm::crystal::MosflmReflection;

namespace {

/// Read the columns per-frame scaling needs out of a MOSFLM PROCESS MTZ.
/// BATCH is required: without it there are no frames to scale.
std::vector<MosflmReflection> read_mosflm_rows(const std::string& path) {
    const gemmi::Mtz mtz = gemmi::read_mtz_file(path);
    const auto* h = mtz.column_with_label("H");
    const auto* k = mtz.column_with_label("K");
    const auto* l = mtz.column_with_label("L");
    const auto* i = mtz.column_with_label("I");
    const auto* s = mtz.column_with_label("SIGI");
    const auto* b = mtz.column_with_label("BATCH");
    const auto* f = mtz.column_with_label("FLAG");
    if (h == nullptr || k == nullptr || l == nullptr || i == nullptr ||
        s == nullptr || b == nullptr) {
        std::cerr << "lambda_sweep: " << path
                  << " needs columns H K L I SIGI BATCH\n";
        return {};
    }
    std::vector<MosflmReflection> rows;
    rows.reserve(mtz.nreflections);
    for (std::size_t r = 0; r < mtz.nreflections; ++r) {
        MosflmReflection row;
        row.h = static_cast<int>(h->at(r));
        row.k = static_cast<int>(k->at(r));
        row.l = static_cast<int>(l->at(r));
        row.intensity = i->at(r);
        row.ipr = i->at(r);
        row.sigma = s->at(r);
        row.sigipr = s->at(r);
        row.batch = static_cast<int>(b->at(r));
        row.flag = f != nullptr ? static_cast<int>(f->at(r)) : 0;
        rows.push_back(row);
    }
    return rows;
}

/// R-meas of the shell whose high-resolution edge is nearest ``d``.
double rmeas_at(const mosflm::diffraction::DataQualityReport& q, double d) {
    double best = -99.9;
    double gap = 1e9;
    for (const auto& sh : q.shells) {
        const double g = std::fabs(sh.d_limit_A - d);
        if (g < gap) {
            gap = g;
            best = sh.rmeas_pct;
        }
    }
    return best;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: lambda_sweep MTZ [--cell A B C AL BE GA]"
                     " [--spacegroup SYM] [--resolution DMAX DMIN]"
                     " [--shells N] [lambda ...]\n";
        return 2;
    }
    const std::string mtz_path = argv[1];

    double cell[6] = {58.085, 58.047, 149.953, 90.0, 90.0, 90.0};
    std::string spacegroup = "P 4";
    double dmax = 200.0;
    double dmin = 1.16;
    int n_shells = 9;
    bool refine_decay = false;
    bool per_shell = false;
    std::vector<double> lambdas;

    for (int a = 2; a < argc; ++a) {
        const std::string opt = argv[a];
        auto need = [&](int n) {
            if (a + n >= argc) {
                std::cerr << "lambda_sweep: " << opt << " needs " << n
                          << " value(s)\n";
                std::exit(2);
            }
        };
        if (opt == "--cell") {
            need(6);
            for (double& c : cell) {
                c = std::atof(argv[++a]);
            }
        } else if (opt == "--spacegroup") {
            need(1);
            spacegroup = argv[++a];
        } else if (opt == "--resolution") {
            need(2);
            dmax = std::atof(argv[++a]);
            dmin = std::atof(argv[++a]);
        } else if (opt == "--shells") {
            need(1);
            n_shells = std::atoi(argv[++a]);
        } else if (opt == "--decay") {
            refine_decay = true;
        } else if (opt == "--per-shell") {
            per_shell = true;
        } else if (!opt.empty() && opt[0] == '-') {
            std::cerr << "lambda_sweep: unknown option " << opt << '\n';
            return 2;
        } else {
            lambdas.push_back(std::atof(argv[a]));
        }
    }
    if (lambdas.empty()) {
        lambdas = {0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 100.0};
    }

    const auto rows = read_mosflm_rows(mtz_path);
    if (rows.empty()) {
        return 1;
    }
    const auto crystal = CrystalMetadata::from_parameters(
        cell[0], cell[1], cell[2], cell[3], cell[4], cell[5], spacegroup.c_str()
    );

    std::printf("%zu observations, %s, shells %.3g-%.3g A in %d bins\n\n",
                rows.size(), spacegroup.c_str(), dmax, dmin, n_shells);

    const auto base = mosflm::diffraction::compute_data_quality(
        crystal, rows, dmax, dmin, n_shells
    );
    const double d_lo =
        base.shells.empty() ? 0.0 : base.shells.front().d_limit_A;
    const double d_lo2 = base.shells.size() > 1 ? base.shells[1].d_limit_A : 0.0;

    std::printf("%8s %8s %8s %8s %8s %8s %10s %7s %8s %s\n", "lambda",
                "Rmeas", "R(hi-d)", "R(next)", "I/sig", "CC12", "mean|K-1|",
                "Kmin", "B(A^2)", "iters");
    std::printf("%8s %8.2f %8.2f %8.2f %8.2f %8.2f %10s %7s %8s %s\n", "off",
                base.total.rmeas_pct, rmeas_at(base, d_lo),
                rmeas_at(base, d_lo2), base.total.mean_isigma,
                base.total.cc_half_pct, "-", "-", "-", "-");

    for (const double lam : lambdas) {
        mosflm::diffraction::BatchScalingSettings cfg;
        cfg.smoothness_lambda = lam;
        cfg.refine_decay = refine_decay;
        const auto sc =
            mosflm::diffraction::refine_batch_scales(crystal, rows, cfg);
        if (!sc.ok) {
            std::printf("%8.3f  refused: %s\n", lam, sc.reason.c_str());
            continue;
        }
        auto scaled = rows;
        mosflm::diffraction::apply_batch_scales(crystal, scaled, sc);
        const auto q = mosflm::diffraction::compute_data_quality(
            crystal, scaled, dmax, dmin, n_shells
        );
        std::printf(
            "%8.3f %8.2f %8.2f %8.2f %8.2f %8.2f %10.4f %7.3f %8.2f %d%s\n",
            lam, q.total.rmeas_pct, rmeas_at(q, d_lo), rmeas_at(q, d_lo2),
            q.total.mean_isigma, q.total.cc_half_pct, sc.mean_abs_deviation,
            sc.scale_min, sc.decay_b_total, sc.n_iterations,
            sc.converged ? "" : "*");
    }
    if (per_shell) {
        std::printf("\nR-meas by shell (high-resolution edge, A)\n%10s", "d");
        for (const auto& sh : base.shells) {
            std::printf(" %7.2f", sh.d_limit_A);
        }
        std::printf("\n%10s", "off");
        for (const auto& sh : base.shells) {
            std::printf(" %7.2f", sh.rmeas_pct);
        }
        std::printf("\n");
        for (const double lam : lambdas) {
            mosflm::diffraction::BatchScalingSettings cfg;
            cfg.smoothness_lambda = lam;
            cfg.refine_decay = refine_decay;
            const auto sc =
                mosflm::diffraction::refine_batch_scales(crystal, rows, cfg);
            if (!sc.ok) {
                continue;
            }
            auto scaled = rows;
            mosflm::diffraction::apply_batch_scales(crystal, scaled, sc);
            const auto q = mosflm::diffraction::compute_data_quality(
                crystal, scaled, dmax, dmin, n_shells
            );
            std::printf("%10.3g", lam);
            for (const auto& sh : q.shells) {
                std::printf(" %7.2f", sh.rmeas_pct);
            }
            std::printf("\n");
        }
    }

    std::printf("\n* hit the iteration limit."
                " R(hi-d) is the %.3g A shell, R(next) the %.3g A shell.\n",
                d_lo, d_lo2);
    return 0;
}
