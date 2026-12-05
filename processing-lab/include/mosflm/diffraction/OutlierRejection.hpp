#pragma once

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/crystal/MtzAdapter.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace mosflm::diffraction {

/// IBAD-style FLAG bit for a symmetry-mate outlier (Aimless rejects any
/// non-zero FLAG). Chosen outside the PROCESS measurement bits (1..64).
constexpr int kIbadSymmetryOutlier = 128;

/// Controls for :func:`reject_symmetry_outliers`.
struct OutlierRejectionSettings {
    /// Reject when the leave-one-out normalised deviation
    /// ``|I − Ī_loo| / √(σ² + 1/w_loo)`` exceeds this. XDS-like 3.
    ///
    /// The ``1/w_loo`` term is the variance of the leave-one-out mean itself
    /// (``w = 1/σ²``, so ``1/w_loo = 1/Σ_{k≠j} w_k``). Without it the cut is
    /// multiplicity-dependent: dividing by ``σ`` alone inflates the score by
    /// ``√(n/(n−1))``, turning a nominal 3.0 into 2.45 on a triplet.
    double z_cut{3.0};
    /// Groups smaller than this are left alone (leave-one-out needs ≥2 mates
    /// remaining, so the group must have had ≥3 before the cut).
    std::size_t min_group_size{3};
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
    std::size_t n_already_flagged{0};
    std::size_t n_groups_used{0};
    double z_cut{3.0};
    /// Max |z| among rejected observations (NaN if none).
    double max_abs_z{0.0};
};

/// Flag symmetry-mate outliers in place.
///
/// For each ASU group with at least ``min_group_size`` good observations,
/// iteratively reject the worst leave-one-out ``|I − Ī_loo| / √(σ² + 1/w_loo)``
/// above ``z_cut`` (recomputing the mean after each rejection). A single-pass
/// LOO would flag good mates once a gross outlier pulls every other mean.
/// Sets ``flag |= kIbadSymmetryOutlier``. Intensities and σ are unchanged.
/// ``compute_data_quality`` and Aimless both treat non-zero FLAG as rejected.
[[nodiscard]] OutlierRejectionResult reject_symmetry_outliers(
    const crystal::CrystalMetadata& crystal,
    std::vector<crystal::MosflmReflection>& reflections,
    const OutlierRejectionSettings& settings = {}
);

}  // namespace mosflm::diffraction
