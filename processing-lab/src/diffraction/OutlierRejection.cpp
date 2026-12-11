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
        // Equal weight for the LOO mean. Inverse-variance (1/σ²) lets a
        // pathologically small σ — I ≈ 0 with σ ≈ 0.03 from a beamstop
        // shadow — dominate the mean, so the strong mates look like the
        // outliers and get flagged instead (COMPARISON_PLAN Stage 2).
        m.weight = 1.0;
        groups[Miller{h, k, l}].push_back(m);
    }

    double max_z = 0.0;
    bool any_z = false;

    // Symmetric pair screen: |I1 − I2| / √(σ1² + σ2²). Used for groups that
    // arrive with size 2, and for the residual pair left when iterative LOO
    // stops at n_alive < min_group_size (thaumatin soft-CC½: ASU (3,1,1) had
    // 25 mates, LOO flagged 23, and the surviving GAPFIT doublet at z≈10.6
    // bypassed the size==2 branch because that branch only saw the initial
    // size).
    const auto screen_alive_pair =
        [&](const std::vector<Member>& members, const std::vector<char>* alive) {
            if (!settings.screen_pairs) {
                return;
            }
            std::array<std::size_t, 2> idx{};
            std::size_t n = 0;
            for (std::size_t j = 0; j < members.size(); ++j) {
                if (alive != nullptr && !(*alive)[j]) {
                    continue;
                }
                if (n < 2) {
                    idx[n] = j;
                }
                ++n;
            }
            if (n != 2) {
                return;
            }
            ++out.n_groups_pairs;
            const Member& a = members[idx[0]];
            const Member& b = members[idx[1]];
            const double denom = std::sqrt(a.sigma * a.sigma + b.sigma * b.sigma);
            if (!(denom > 0.0)) {
                return;
            }
            const double z = std::fabs(a.intensity - b.intensity) / denom;
            if (!std::isfinite(z) || z <= settings.z_cut) {
                return;
            }
            for (std::size_t k = 0; k < 2; ++k) {
                reflections[members[idx[k]].index].flag |= kIbadSymmetryOutlier;
                ++out.n_rejected;
                ++out.n_rejected_pairs;
            }
            if (!any_z || z > max_z) {
                max_z = z;
                any_z = true;
            }
        };

    for (auto& [hkl, members] : groups) {
        (void) hkl;
        // Multiplicity 2: leave-one-out degenerates (the "mean" of the other
        // mates is just the other observation), and dropping one member would
        // leave a singleton that no later pass can check. Test the two
        // against each other instead and flag them together, since nothing in
        // the group says which one is wrong.
        if (members.size() == 2) {
            screen_alive_pair(members, nullptr);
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
                // Equal-weight mean: Var(Ī_loo) = Σ_{k≠j} σ_k² / n_loo².
                // (Inverse-variance would be 1/Σ w_k, but see the weight
                // assignment above.)
                const double n_loo = w_loo;
                double sum_var_loo = 0.0;
                for (std::size_t k = 0; k < members.size(); ++k) {
                    if (!alive[k] || k == j) {
                        continue;
                    }
                    sum_var_loo += members[k].sigma * members[k].sigma;
                }
                const double var_j = members[j].sigma * members[j].sigma;
                const double var_loo_mean =
                    sum_var_loo / (n_loo * n_loo);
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
        // Residual pair after LOO: same irreconcilable-doublet screen as the
        // initial size==2 branch. Without this, LOO can peel a large group
        // down to two discordant survivors that never face the pair test.
        if (n_alive == 2) {
            screen_alive_pair(members, &alive);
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
