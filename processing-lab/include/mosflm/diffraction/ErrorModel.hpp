#pragma once

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/crystal/MtzAdapter.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace mosflm::diffraction {

/// Fitted two-parameter error model ``σ'² = a (σ² + b · I²)``.
struct ErrorModelFit {
    double a{1.0};
    double b{0.0};
    bool ok{false};
    std::string reason;
    std::size_t n_obs_used{0};
    std::size_t n_groups_used{0};
    /// Mean ``(I − Ī_loo)² / σ'²`` after the fit (should be ~1).
    double mean_chi2{0.0};
};

struct ErrorModelSettings {
    /// Log-spaced search for ``b`` (relative intensity term).
    double b_min{1e-8};
    double b_max{1e-2};
    int b_steps{24};
    /// Skip FLAG ≠ 0 and σ ≤ 0.
    bool skip_flagged{true};
};

/// Fit ``a, b`` so leave-one-out symmetry-mate scatter matches
/// ``a (σ² + b I²)``. Uses a 1-D search over ``b`` with ``a`` closed-form
/// for each trial (XDS-like SDCORRECTION stand-in for CORRECT).
[[nodiscard]] ErrorModelFit fit_error_model(
    const crystal::CrystalMetadata& crystal,
    const std::vector<crystal::MosflmReflection>& reflections,
    const ErrorModelSettings& settings = {}
);

/// Replace each row's ``sigma`` with ``√(a (σ² + b I²))`` (FLAG unchanged).
/// \return Number of rows updated.
std::size_t apply_error_model(
    std::vector<crystal::MosflmReflection>& reflections,
    const ErrorModelFit& fit
);

}  // namespace mosflm::diffraction
