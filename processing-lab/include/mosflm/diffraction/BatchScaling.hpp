#pragma once

#include "mosflm/crystal/CrystalMetadata.hpp"
#include "mosflm/crystal/MtzAdapter.hpp"

#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace mosflm::diffraction {

/// Controls for :func:`refine_batch_scales`.
struct BatchScalingSettings {
    /// Roughness penalty weight on adjacent-frame scale differences
    /// (``λ Σ (K_i − K_{i+1})²``). Adjacent frames are physically similar, so
    /// a free parameter per frame over-fits where completeness is low. λ is
    /// scaled internally by the mean per-frame normal-equation weight, so a
    /// value near 1 is a sensible starting point regardless of the data's
    /// absolute intensity scale.
    double smoothness_lambda{1.0};
    /// Maximum alternating (mean ↔ scale) iterations. A short sweep needs
    /// ~15; a 2400-frame sweep couples 2400 parameters through the smoothness
    /// penalty and needs far more, so this is generous by default and the
    /// result reports whether it was reached.
    int max_iterations{300};
    /// Converged when the largest absolute scale change in an iteration falls
    /// below this.
    double convergence_tol{1e-5};
    /// Observations below this I/σ do not constrain the fit. They are still
    /// corrected by the result.
    double min_isigma_for_fit{1.0};
    /// A group with fewer accepted mates than this cannot constrain a scale
    /// and is left out of the fit.
    std::size_t min_group_size{2};
    /// Gauss-Seidel sweeps per scale update (the smoothness penalty couples
    /// neighbouring frames, so one pass under-relaxes).
    int inner_sweeps{4};
    /// Also refine a single relative B against accumulated dose, modelling
    /// radiation damage as ``exp(−2 B t s²)`` with ``t`` the fraction of the
    /// sweep elapsed and ``s = 1/2d``. One extra parameter for the whole
    /// dataset. Off by default, so a result is bit-for-bit what Stage 1
    /// produced unless asked for.
    bool refine_decay{false};
    /// Bracket for the 1-D decay search (Å²). The lower bound is slightly
    /// negative so the fit can report "no decay, and if anything the opposite"
    /// rather than being pinned at zero and looking converged.
    double decay_b_min{-20.0};
    double decay_b_max{200.0};
};

/// Outcome of :func:`refine_batch_scales`.
struct BatchScalingResult {
    /// Refined scale per batch. The model is
    /// ``I_observed = K_batch · I_true``, so correcting divides by K.
    /// Normalised to mean 1 over the batches that carry observations.
    std::map<int, double> scale_by_batch;
    int n_iterations{0};
    std::size_t n_batches{0};
    /// Groups (unique ASU reflections) that constrained the fit.
    std::size_t n_groups_used{0};
    /// Observations that constrained the fit.
    std::size_t n_obs_used{0};
    /// Batches that carried no usable observation; their scale came from the
    /// smoothness penalty alone (the mean of their neighbours).
    std::size_t n_batches_interpolated{0};
    /// Weighted residual ``Σ w (I − K·Ī)² / Σ w I²`` before and after.
    double initial_residual{0.0};
    double final_residual{0.0};
    /// Spread of the refined scales, as a diagnostic against XDS's SCALE
    /// column: min, max, and mean |K/K̄ − 1|.
    double scale_min{1.0};
    double scale_max{1.0};
    double mean_abs_deviation{0.0};
    /// Relative B (Å²) accumulated from the first frame to the last, so an
    /// observation at sweep fraction ``t`` is attenuated by
    /// ``exp(−2 · decay_b_total · t · s²)``. Zero when decay was not
    /// refined. A value pinned at a bracket bound means the search ran out of
    /// room and should not be trusted.
    double decay_b_total{0.0};
    bool decay_refined{false};
    bool converged{false};
    /// Largest absolute scale change in the final iteration. Compare against
    /// ``convergence_tol`` to see how close a non-converged fit came: the
    /// flag alone does not distinguish "nearly there" from "diverging".
    double final_max_change{0.0};
    /// Empty when ``ok``.
    std::string reason;
    bool ok{false};
};

/// Refine one multiplicative scale per batch against symmetry-mate means.
///
/// Alternates two closed-form steps on the model ``I_hj = K_i · Ī_h``:
///
/// 1. with the scales held, each ``Ī_h`` is the weighted mean of its mates;
/// 2. with the means held, each ``K_i`` solves its normal equation, coupled to
///    its neighbours by the smoothness penalty and swept Gauss-Seidel.
///
/// Weights are ``1/σ²``. The overall scale is fixed by normalising to mean 1,
/// without which the model is degenerate (``K → cK``, ``Ī → Ī/c``).
///
/// Only ``flag == 0`` observations with finite ``I``, ``σ > 0`` and
/// ``I/σ ≥ min_isigma_for_fit`` in groups of at least ``min_group_size``
/// constrain the fit; systematic absences are excluded. Every batch present
/// in the input gets an entry in the result.
///
/// **Batch adjacency** for the smoothness penalty is consecutive position in
/// the sorted list of distinct batches, not arithmetic difference. For a
/// contiguous sweep these agree. For a batch list with gaps, frames either
/// side of a gap are treated as neighbours, which is wrong but conservative:
/// it over-smooths rather than inventing structure.
///
/// :param crystal: Cell and space group (the space group groups the mates; a
///     null space group is an error — there is nothing to average over).
/// :param reflections: Unmerged observations, as PROCESS produces them.
/// :param settings: Options.
/// :return: The scales and fit diagnostics. ``ok`` is false, with ``reason``
///     set and all scales 1, when the data cannot constrain a fit.
[[nodiscard]] BatchScalingResult refine_batch_scales(
    const crystal::CrystalMetadata& crystal,
    const std::vector<crystal::MosflmReflection>& reflections,
    const BatchScalingSettings& settings = {}
);

/// Divide ``intensity``, ``sigma``, ``ipr`` and ``sigipr`` by each row's batch
/// scale — and by its decay factor when one was refined — in place.
///
/// ``crystal`` is needed for the decay term only, which is a function of
/// resolution; it is unused when ``scales.decay_b_total`` is zero.
///
/// A multiplicative scale error affects the measurement and its uncertainty
/// alike, so σ is scaled with I and the relative weights inside a group are
/// unchanged. Rows whose batch is absent from ``scales`` are left untouched.
/// Does nothing when ``!scales.ok``.
///
/// :return: Rows modified.
std::size_t apply_batch_scales(
    const crystal::CrystalMetadata& crystal,
    std::vector<crystal::MosflmReflection>& reflections,
    const BatchScalingResult& scales
);

}  // namespace mosflm::diffraction
