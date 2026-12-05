#include "mosflm/diffraction/OutlierRejection.hpp"

#include <gemmi/symmetry.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace mosflm::diffraction {
namespace {

using Miller = std::array<int, 3>;

struct Member {
    std::size_t index{0};
    double intensity{0.0};
    double weight{0.0};
    double sigma{0.0};
};

}  // namespace

OutlierRejectionResult reject_symmetry_outliers(
    const crystal::CrystalMetadata& crystal,
    std::vector<crystal::MosflmReflection>& reflections,
    const OutlierRejectionSettings& settings
) {
    OutlierRejectionResult out;
    out.n_input = reflections.size();
    out.z_cut = settings.z_cut;
    out.max_abs_z = std::numeric_limits<double>::quiet_NaN();

    if (crystal.spacegroup == nullptr) {
        out.reason = "no space group";
        return out;
    }
    if (!(settings.z_cut > 0.0) || !std::isfinite(settings.z_cut)) {
        out.reason = "z_cut must be finite and > 0";
        return out;
    }
    if (settings.min_group_size < 3) {
        out.reason = "min_group_size must be >= 3 for leave-one-out";
        return out;
    }

    const auto& gops = crystal.spacegroup->operations();
    std::map<Miller, std::vector<Member>> groups;

    for (std::size_t i = 0; i < reflections.size(); ++i) {
        auto& row = reflections[i];
        if (settings.skip_existing_flags && row.flag != 0) {
            ++out.n_already_flagged;
            continue;
        }
        if (!(row.sigma > 0.0f) || !std::isfinite(row.intensity) ||
            !std::isfinite(row.sigma)) {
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
        const double sig = static_cast<double>(row.sigma);
        Member m;
        m.index = i;
        m.intensity = static_cast<double>(row.intensity);
        m.sigma = sig;
        m.weight = 1.0 / (sig * sig);
        groups[Miller{h, k, l}].push_back(m);
    }

    double max_z = 0.0;
    bool any_z = false;

    for (auto& [hkl, members] : groups) {
        (void) hkl;
        // Multiplicity 2: leave-one-out degenerates (the "mean" of the other
        // mates is just the other observation), and dropping one member would
        // leave a singleton that no later pass can check. Test the two
        // against each other instead and flag them together, since nothing in
        // the group says which one is wrong.
        if (members.size() == 2) {
            if (!settings.screen_pairs) {
                continue;
            }
            ++out.n_groups_pairs;
            const double s0 = members[0].sigma;
            const double s1 = members[1].sigma;
            const double denom = std::sqrt(s0 * s0 + s1 * s1);
            if (!(denom > 0.0)) {
                continue;
            }
            const double z =
                std::fabs(members[0].intensity - members[1].intensity) / denom;
            if (!std::isfinite(z) || z <= settings.z_cut) {
                continue;
            }
            for (const auto& m : members) {
                reflections[m.index].flag |= kIbadSymmetryOutlier;
                ++out.n_rejected;
                ++out.n_rejected_pairs;
            }
            if (!any_z || z > max_z) {
                max_z = z;
                any_z = true;
            }
            continue;
        }
        if (members.size() < settings.min_group_size) {
            continue;
        }
        ++out.n_groups_used;

        // Iterative leave-one-out: a single gross outlier would otherwise
        // pull the LOO mean of every good mate and flag the whole group.
        // Remove the worst |z| above the cut, recompute, repeat.
        std::vector<char> alive(members.size(), 1);
        std::size_t n_alive = members.size();
        for (;;) {
            if (n_alive < settings.min_group_size) {
                break;
            }
            double sum_w = 0.0;
            double sum_wi = 0.0;
            for (std::size_t j = 0; j < members.size(); ++j) {
                if (!alive[j]) {
                    continue;
                }
                sum_w += members[j].weight;
                sum_wi += members[j].weight * members[j].intensity;
            }
            std::size_t worst = members.size();
            double worst_z = -1.0;
            for (std::size_t j = 0; j < members.size(); ++j) {
                if (!alive[j]) {
                    continue;
                }
                const double w_loo = sum_w - members[j].weight;
                if (!(w_loo > 0.0)) {
                    continue;
                }
                const double mean_loo =
                    (sum_wi - members[j].weight * members[j].intensity) / w_loo;
                if (!std::isfinite(mean_loo)) {
                    continue;
                }
                // The deviation is measured against a *mean*, which carries
                // its own variance: Var(I_j - Ibar_loo) = sigma_j^2 + 1/w_loo
                // for inverse-variance weights. Dividing by sigma_j alone
                // inflates z by sqrt(n/(n-1)) -- 1.22x at n=3, 1.04x at
                // n=12 -- so a nominal 3.0 cut would really be 2.45 on a
                // triplet and 2.87 on a twelve-fold, i.e. a multiplicity-
                // dependent threshold.
                const double var_j = members[j].sigma * members[j].sigma;
                const double var_loo_mean = 1.0 / w_loo;
                const double denom = std::sqrt(var_j + var_loo_mean);
                if (!(denom > 0.0)) {
                    continue;
                }
                const double z =
                    std::fabs(members[j].intensity - mean_loo) / denom;
                ++out.n_scored;
                if (z > settings.z_cut && z > worst_z) {
                    worst_z = z;
                    worst = j;
                }
            }
            if (worst >= members.size()) {
                break;
            }
            reflections[members[worst].index].flag |= kIbadSymmetryOutlier;
            ++out.n_rejected;
            alive[worst] = 0;
            --n_alive;
            if (!any_z || worst_z > max_z) {
                max_z = worst_z;
                any_z = true;
            }
        }
    }

    if (any_z) {
        out.max_abs_z = max_z;
    }
    // n_scored counted every LOO evaluation across iterations; report unique
    // eligible observations instead for the log.
    out.n_scored = 0;
    for (const auto& [hkl, members] : groups) {
        (void) hkl;
        if (members.size() == 2) {
            if (settings.screen_pairs) {
                out.n_scored += members.size();
            }
            continue;
        }
        if (members.size() >= settings.min_group_size) {
            out.n_scored += members.size();
        }
    }

    out.ok = true;
    return out;
}

}  // namespace mosflm::diffraction
