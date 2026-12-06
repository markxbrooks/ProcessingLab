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
    /// Per-resolution-bin parameters, high-resolution limit first. Empty
    /// when the fit was unbinned, in which case ``a`` / ``b`` apply to
    /// every reflection.
    ///
    /// One global ``(a, b)`` cannot follow a σ error that varies with
    /// resolution. On thaumatin a single fit on the profile column pulled
    /// χ²(IPR) from 4.28 to 1.04 at 20-6 Å while pushing 0.13 to 0.10 at
    /// 1.4-1.3 Å, because ``a > 1`` inflates σ everywhere and the outer
    /// shells need it cut (COMPARISON_PLAN Stage 4 step 3, critique §D5).
    std::vector<double> bin_dmin_A;
    std::vector<double> bin_a;
    std::vector<double> bin_b;
    std::vector<std::size_t> bin_n;
};

/// Which intensity column an error model is fitted to and applied on.
enum class ErrorModelColumn {
    Summation,  ///< ``intensity`` / ``sigma`` (I, SIGI)
    Profile,    ///< ``ipr`` / ``sigipr`` (IPR, SIGIPR)
};

struct ErrorModelSettings {
    /// Log-spaced search for ``b`` (relative intensity term).
    double b_min{1e-8};
    double b_max{1e-2};
    int b_steps{24};
    /// Skip FLAG ≠ 0 and σ ≤ 0.
    bool skip_flagged{true};
    /// The profile column needs its own fit, not the summation one's.
    /// Profile σ comes from counting statistics alone, so it misses both
    /// model inadequacy at low resolution and whatever makes it too
    /// pessimistic at high: on thaumatin χ²(IPR) ran 7.15 at 20-6 Å to 0.22
    /// at 1.4-1.3 Å while the corrected χ²(I) stayed inside 0.54-1.30
    /// (COMPARISON_PLAN Stage 4 step 3).
    ErrorModelColumn column{ErrorModelColumn::Summation};
    /// Fit ``(a, b)`` independently in this many equal-count resolution
    /// bins. 1 keeps the single global fit.
    int n_resolution_bins{8};
    /// Minimum leave-one-out samples for a bin to get its own fit; a
    /// thinner bin falls back to the global pair.
    std::size_t min_bin_samples{200};
};

/// Fit ``a, b`` so leave-one-out symmetry-mate scatter matches
/// ``a (σ² + b I²)``. Uses a 1-D search over ``b`` with ``a`` closed-form
/// for each trial (XDS-like SDCORRECTION stand-in for CORRECT).
[[nodiscard]] ErrorModelFit fit_error_model(
    const crystal::CrystalMetadata& crystal,
    const std::vector<crystal::MosflmReflection>& reflections,
    const ErrorModelSettings& settings = {}
);

/// Replace each row's σ with ``√(a (σ² + b I²))`` (FLAG unchanged), on the
/// column named by ``column``.
/// \return Number of rows updated.
std::size_t apply_error_model(
    std::vector<crystal::MosflmReflection>& reflections,
    const ErrorModelFit& fit,
    ErrorModelColumn column = ErrorModelColumn::Summation,
    const crystal::CrystalMetadata* crystal = nullptr
);

}  // namespace mosflm::diffraction
