#pragma once

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/crystal/MtzAdapter.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace mosflm::diffraction {

/// FLAG bit for a symmetry-mate outlier.
///
/// Aimless only rejects the Mosflm FLAG bits 1, 2, 4, 8, 16 and 32 (and XDS
/// misfits from ``XDS_ASCII.HKL``). Any other bit — including the previous
/// choice of 128 — is kept, so CORRECT outliers were merged back in. Bit 4
/// is MOSFLM ``Negative < 5σ``: Aimless rejects it and has no ``KEEP``
/// override for it. PROCESS also uses bit 4 for a profile intensity below
/// −5σ; OR-ing the two meanings is fine (both are rejects).
constexpr int kIbadSymmetryOutlier = 4;

/// Controls for :func:`reject_symmetry_outliers`.
struct OutlierRejectionSettings {
    /// Reject when the leave-one-out normalised deviation
    /// ``|I − Ī_loo| / √(σ_j² + Var(Ī_loo))`` exceeds this. XDS-like 3.
    ///
    /// ``Ī_loo`` is the equal-weight mean of the other mates;
    /// ``Var(Ī_loo) = Σ_{k≠j} σ_k² / n_loo²``. Inverse-variance weights
    /// look attractive but a pathologically small σ (beamstop I ≈ 0 with
    /// σ ≈ 0.03) then dominates the mean and the strong mates get flagged
    /// instead. Without the mean-variance term the cut is
    /// multiplicity-dependent: dividing by ``σ`` alone inflates the score
    /// by ``√(n/(n−1))``, turning a nominal 3.0 into 2.45 on a triplet.
    double z_cut{3.0};
    /// Groups smaller than this are left alone (leave-one-out needs ≥2 mates
    /// remaining, so the group must have had ≥3 before the cut).
    std::size_t min_group_size{3};
    /// Also screen multiplicity-2 groups, which leave-one-out cannot reach.
    ///
    /// A pair has no majority to appeal to, so neither member can be
    /// identified as the wrong one; the symmetric test
    /// ``|I₁ − I₂| / √(σ₁² + σ₂²)`` only says the two are irreconcilable,
    /// and both are flagged when it fires. Without this, pairs bypass
    /// rejection entirely: on thaumatin a single beamstop-shadow doublet
    /// disagreeing by ~760σ shipped unflagged and carried 99.95% of the
    /// inner shell's reported χ².
    ///
    /// Applies to groups that *arrive* with size 2 and to the residual pair
    /// left when iterative leave-one-out stops at ``n_alive < min_group_size``
    /// (a large group can peel down to two discordant survivors that the
    /// size==2 branch never saw). ``min_group_size`` still governs only the
    /// leave-one-out path.
    bool screen_pairs{true};
    /// Observations already carrying a non-zero FLAG are skipped.
    bool skip_existing_flags{true};
};

/// Outcome of :func:`reject_symmetry_outliers`.
struct OutlierRejectionResult {
    bool ok{false};
    std::string reason;
    std::size_t n_input{0};
    std::size_t n_scored{0};     ///< Observations with a valid LOO |z|
    std::size_t n_rejected{0};   ///< Newly flagged this pass
    /// Of ``n_rejected``, those flagged by the symmetric multiplicity-2 test
    /// rather than by leave-one-out. Always even: pairs are flagged together.
    std::size_t n_rejected_pairs{0};
    /// Multiplicity-2 groups examined (0 when ``screen_pairs`` is off).
    std::size_t n_groups_pairs{0};
    std::size_t n_already_flagged{0};
    std::size_t n_groups_used{0};
    double z_cut{3.0};
    /// Max |z| among rejected observations (NaN if none).
    double max_abs_z{0.0};
};

/// Flag symmetry-mate outliers in place.
///
/// For each ASU group with at least ``min_group_size`` good observations,
/// iteratively reject the worst leave-one-out
/// ``|I − Ī_loo| / √(σ_j² + Var(Ī_loo))`` above ``z_cut`` (recomputing the
/// equal-weight mean after each rejection). A single-pass LOO would flag
/// good mates once a gross outlier pulls every other mean.
/// Groups of exactly 2, which leave-one-out cannot reach, are screened by the
/// symmetric test described on ``screen_pairs`` and flagged as a unit. The
/// same pair screen runs on any residual doublet left after iterative
/// leave-one-out stops below ``min_group_size``.
/// Sets ``flag |= kIbadSymmetryOutlier``. Intensities and σ are unchanged.
/// ``compute_data_quality`` skips any non-zero FLAG; Aimless rejects bit 4.
[[nodiscard]] OutlierRejectionResult reject_symmetry_outliers(
    const crystal::CrystalMetadata& crystal,
    std::vector<crystal::MosflmReflection>& reflections,
    const OutlierRejectionSettings& settings = {}
);

}  // namespace mosflm::diffraction
