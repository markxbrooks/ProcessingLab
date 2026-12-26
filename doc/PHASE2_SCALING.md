# Phase 2 — scaling: scope

Scoping document for the per-frame scale, decay and absorption model.
Companion to `CURRENT_STATUS.md` §3.2 and §4 Phase 2. Written 2026-12-04,
after the Phase 1 refinement fix landed (commit `7005d25`).

Nothing here is implemented yet. This fixes *what* to build, *where*, and
*how we will know it worked*.

---

## 1. The target, recalibrated

`CURRENT_STATUS.md` set Phase 2's goal as "57.7% → 20–25%". That was written
before Phase 1, when the scale term was entangled with the refinement bug.
The post-fix baseline is **31.6%**, so the headroom is ~11 points, not ~33.
The endpoint target is roughly unchanged; the size of the win is not.

The case for doing it is now *stronger*, not weaker, because the signal is
clean. The 9.99 Å shell in the post-fix full sweep
(`session_20261204_sweepfix/03-integrate-full`):

| Frames | R-meas @ 9.99 Å | R-meas overall | I/σ @ 9.99 Å |
| --- | --- | --- | --- |
| 25 | 8.7% | 24.7% | 20.19 |
| 325 | 17.8% | 26.8% | 26.43 |
| 1025 | 27.4% | 30.5% | 39.88 |
| 1825 | 28.2% | 30.9% | 50.36 |
| 2400 | **29.6%** | **31.6%** | 59.35 |

At I/σ 59 counting noise accounts for under 2% of R, so essentially all of
that 29.6% is systematic. Two things follow:

1. The growth is **8.7% → 29.6%** on data where nothing but a multiplicative
   error can plausibly produce it. Quadrature-subtracting the wedge floor
   gives ~28% of systematic error to recover.
2. The low-resolution shell and the overall statistic have **converged**
   (29.6% vs 31.6%). Before Phase 1 they were far apart, because the
   refinement bug hit mid/high resolution hardest. Now one mechanism explains
   nearly all the remaining excess, and §3.2 identifies it.

**Success criterion** (from Phase 2's own "Measure"): full-sweep R-meas minus
25-frame-wedge R-meas approaches zero. Concretely — 31.6% → low 20s overall,
and 29.6% → ~10% at 9.99 Å. The second is the sharper test: it is the shell
where the model should do nearly all its work.

## 2. What the data says the model must contain

From XDS's `INTEGRATE.LP` SCALE column for this dataset (§3.2):

- range 0.676–1.367, a factor of 2.0
- mean 1.081, relative SD 21.5%, mean |S/S̄ − 1| = 19.1%
- **~1200-frame (180°) periodicity**: 0.973 → 1.286 → 1.322 → 1.099 → 0.685
  → 0.967 → 1.296 → 1.333 → 1.103 → 0.691

A 180° period is a path-length signature — a plate-like crystal or loop
shadowing. In P4 the symmetry mates sit 90°, 180° and 270° apart in φ, which
is exactly where this modulation peaks, so two mates of one reflection can
differ by ~2× in recorded intensity. **A per-frame scalar alone will absorb
most of this**, because the modulation is a function of φ and each frame is
one φ. The absorption surface matters for the residual that varies *across
the detector* within a frame.

Implication for ordering: ship K_i first and measure. It may get most of the
11 points on its own.

## 3. Where it goes

Everything needed is already in place; this is additive.

**Insertion point: `ControlSession.cpp:2803`**, the `correct_pending` block.
It already takes `state_.last_integrated_reflections` (the full unmerged
list, ~1.38 M rows for 2400 frames), does absence analysis, writes the MTZ
and recomputes the quality table. Scaling slots in before the MTZ write and
before the quality recompute, so both automatically report scaled numbers.

**Reuse, do not rebuild:**

| Need | Already exists |
| --- | --- |
| ASU reduction | `crystal::MtzAdapter::reduce_to_asu(sg, h, k, l, misym)` |
| Grouping mates | `DataQualityStats.cpp:389`, `std::map<Miller, std::vector<Obs>> by_all` |
| Weighted group mean, CC½ | `accumulate_group_stats`, `DataQualityStats.cpp:114` |
| Per-image aggregation | `compute_image_rmeas` — already groups by image and computes means over mates |
| Frame index per observation | `MosflmReflection::batch` |
| φ and detector position | `MosflmReflection::rot`, `xdet`, `ydet` |
| Rejection bits | `MosflmReflection::flag` |

`compute_image_rmeas` is close to the inner loop a scaler needs: it already
computes each image's observations against their mates' means. The scale
refinement is that same traversal with the per-image multiplier solved for
rather than assumed to be 1.

**New module: `src/diffraction/BatchScaling.cpp` +
`include/mosflm/diffraction/BatchScaling.hpp`.** It belongs beside
`DataQualityStats` (same inputs, same grouping) and not in `refinement/`,
which is geometry — `PostRefinement` refines missetting, cell and mosaicity
and touches no intensities. There is no existing scaling code of any kind.

## 4. The model

For observation *j* on frame *i*:

```
I_corrected = I_obs / (K_i · D(d_i) · A(φ_i, ψ_j))
```

- **K_i** — per-frame scalar, one parameter per frame (2400 for this sweep).
- **D(d_i)** — decay, `exp(−2B·d_i·s²)` with accumulated dose *d_i* ∝ frame
  index and *s* = 1/(2d). One or two parameters.
- **A(φ, ψ)** — absorption, low-order real spherical harmonics in φ and
  detector azimuth ψ. Order 4 ≈ 24 parameters.

σ scales with I (it is a multiplicative correction), so `σ → σ/(K·D·A)`.
This is a correction, not a reweighting; do not let the scale change relative
weights within a group.

**Refine by minimising** `Σ_h Σ_j w_hj (I_hj/(K·D·A) − Ī_h)²` with
`w = 1/σ²`, alternating:

1. Hold scales, recompute each `Ī_h` as the weighted mean of its mates.
2. Hold the means, solve for the scale parameters.

Iterate to convergence (expect < 20 rounds; monitor the weighted residual).
Two constraints are needed or the problem is degenerate:

- **Fix the overall scale** — `mean(K_i) = 1`, or the whole model drifts.
- **Regularise K_i smoothness.** Adjacent frames are physically similar and
  a free parameter per frame over-fits, especially where completeness is low.
  A roughness penalty `λ Σ (K_i − K_{i+1})²` is the cheapest fix. λ is the
  one tuning knob with real effect; pick it so 2400 frames are smoother than
  the 180° modulation but can still follow it.

**Degenerate with symmetry — watch this.** In P4, mates sit at 90° intervals
and the modulation has 180° period, so a per-frame scale and a 2-fold-periodic
absorption term are partially confounded. This is the main technical risk, and
the reason to stage K_i before A and measure in between.

## 5. Order of work

Each stage ends in a measurable state. Do not start the next until the
previous is measured on the full sweep.

**Stage 1 — K_i only, plus the test harness.** Grouping, alternating solve,
mean-1 constraint, roughness penalty. `CONTROL SCALE ON|OFF`, default off.
*Checkpoint:* 9.99 Å R-meas should fall substantially — this is where the
180° modulation lives and a per-frame scalar should absorb most of it. If it
does not move, the premise in §2 is wrong and stop to find out why before
building more.

**Stage 1 — K_i — DONE 2026-12-04.** `diffraction::BatchScaling`, wired into
CORRECT behind `CONTROL SCALE ON|OFF [λ]`, default off. Measured on the full
2400-frame sweep, same code path, only the keyword differing:

| | SCALE off | SCALE on | |
| --- | --- | --- | --- |
| R-meas | 31.6% | **23.9%** | −7.7 pts |
| R_obs | 30.2% | **22.7%** | −7.5 pts |
| R_exp | 27.0% | 27.6% | |
| I/σ | 6.87 | 7.00 | |
| CC½ | 98.3% | **99.2%** | |
| Completeness | 84.3% | 84.3% | unchanged |
| Observations | 1,382,914 | 1,382,914 | unchanged |

By shell, the gain is concentrated exactly where §2 predicted — the strong
low- and mid-resolution data — and vanishes in the noise-limited shells:

| Shell | R-meas off | R-meas on | Δ |
| --- | --- | --- | --- |
| 9.99 Å | 29.6% | **17.9%** | −11.7 |
| 5.12 Å | 20.2% | **9.1%** | −11.1 |
| 3.44 Å | 21.5% | **10.3%** | −11.2 |
| 2.59 Å | 21.0% | **10.9%** | −10.1 |
| 2.08 Å | 27.0% | **19.5%** | −7.5 |
| 1.74 Å | 38.1% | 33.3% | −4.8 |
| 1.49 Å | 62.9% | 61.0% | −1.9 |
| 1.31 Å | 85.6% | 85.5% | −0.1 |
| 1.16 Å | 96.1% | 96.3% | +0.2 |

**The §1 target is met overall and missed at 9.99 Å.** "31.6% → low 20s" —
achieved, 23.9%. "9.99 Å → ~10%" — not achieved, 17.9%. But 5.12 Å reached
9.1% and 3.44 Å 10.3%, *better* than the 9.99 Å shell, which suggests the
9.99 Å residual is not un-modelled scale but that shell's own weakness: it
holds only 276 unique reflections, so it has the fewest mates per group of any
shell and constrains a per-frame scale least well. The prediction that it
would do most of the work was right in direction and wrong in picking it as
the best probe — the same mistake §3.1 of `CURRENT_STATUS.md` made.

On the Phase 2 success criterion (full-sweep minus wedge-floor → 0): the
9.99 Å growth above the 25-frame floor of 8.7% went from 20.9 points to
**9.2 points**. Roughly halved, not eliminated.

**Fitted scales match XDS where it counts.** Range 0.393–1.368 with mean
|K−1| = 0.187, against XDS's 0.676–1.367 and 0.191. The mean deviation agrees
to within 2%, which is strong evidence the model is finding the real
modulation rather than fitting noise. The low end does not agree, and that is
the open question below.

**The λ sweep (2026-12-04) resolved both open questions and found a bug.**

Swept over an already-integrated reflection list rather than re-integrating,
so 11 values cost 24 seconds instead of ~4 hours. The harness reproduces a
production CORRECT run to the digit (31.65 / 29.63 / 20.17 unscaled;
23.86 / 17.89 / 9.11 at λ = 1), which is what makes the sweep trustworthy.

| λ | R-meas | 9.99 Å | 5.12 Å | CC½ | mean \|K−1\| | K_min | iters |
| --- | --- | --- | --- | --- | --- | --- | --- |
| off | 31.65 | 29.63 | 20.17 | 98.29 | — | — | — |
| 0.0 | 26.82 | 22.32 | 11.09 | **73.38** | 0.1889 | **0.009** | 42 |
| 0.05 | 26.48 | 21.77 | 10.83 | **76.90** | 0.1884 | **0.009** | 35 |
| 0.1 | 24.12 | 17.97 | 9.39 | 99.09 | 0.1876 | 0.249 | 110 |
| 0.25 | 24.01 | 17.92 | 9.27 | 99.14 | 0.1872 | 0.280 | 18 |
| 0.5 | 23.93 | 17.90 | 9.18 | 99.16 | 0.1869 | 0.323 | 18 |
| 1.0 | 23.86 | 17.89 | 9.11 | 99.19 | 0.1866 | 0.393 | 19 |
| 2.0 | 23.82 | 17.90 | 9.05 | 99.20 | 0.1864 | 0.483 | 18 |
| 5.0 | 23.78 | 17.91 | 9.01 | 99.20 | 0.1862 | 0.584 | 29 |
| 10 | 23.76 | 17.91 | 8.99 | 99.21 | 0.1860 | 0.631 | 48 |
| 25 | 23.74 | 17.91 | 8.97 | 99.21 | 0.1858 | 0.666 | 98 |
| 100 | 23.72 | 17.89 | 8.95 | 99.21 | 0.1851 | 0.698 | 300 |

**1. The smoothness penalty is load-bearing, not a refinement.** Below
λ ≈ 0.1 the fit collapses: frames with few observations are driven to
K = 0.009, inflating their intensities ~100×, and **CC½ falls from 98.3% to
73%**. R-meas alone understates this badly — 26.82 reads as merely poor — so
CC½ is the diagnostic to watch. There is a sharp transition between 0.05 and
0.1, not a gradual trade-off.

**2. Above λ ≈ 0.25 the result barely depends on λ.** R-meas moves 24.01 →
23.72 across a 400× range. The default of 1.0 is safely inside the flat
region, and tuning buys ~0.1 points. The earlier worry that λ = 1.0 might be
"too weak" was unfounded in the direction suspected: weaker is catastrophic,
stronger is nearly free.

**3. K_min 0.393 was not over-fitting.** It is the regularised value, and it
rises monotonically with λ toward XDS's 0.676 — λ = 25 gives 0.666 with
R-meas 23.74 and CC½ 99.21. So XDS's narrower scale range corresponds to a
more strongly regularised fit than our default, and matching it costs nothing
and gains ~0.1 points. **Recommendation: raise the default λ to 10–25.** Not
done here, because it would change the committed Stage 1 figure (23.86 →
23.74) for a gain smaller than the measurement's own precision; worth doing
when Stage 2 lands and the numbers are being restated anyway.

**4. A bug in the convergence test, found by the sweep.** `max_change` was
measured on the last inner Gauss-Seidel sweep, against the value the previous
*inner* sweep had just written — not against the previous outer iteration.
With λ = 0 the frames decouple, the inner sweeps become idempotent, and the
last one reported no change at all, so the fit declared convergence after one
outer iteration, before the means had been re-estimated even once. That
accidentally *masked* finding 1: the pre-fix λ = 0 row read R-meas 24.40 with
CC½ 99.14, because stopping early happened to produce a sane answer.

Fixed by snapshotting the scales at the top of each outer iteration and
comparing after normalisation. This also resolves the earlier "hit the
iteration limit" limitation: at λ = 1 the full sweep now **converges in 19
iterations** rather than running 300 without the flag. The fitted scales and
every statistic at λ = 1 are unchanged — 23.86 / 17.89 / 9.11, K_min 0.393 —
so the Stage 1 measurement stands exactly as committed; only the convergence
*reporting* was wrong.

Note that `convergence_tol` remains an absolute bound on the largest
per-frame step, which still does not scale with frame count (λ = 100 hits the
limit at 300 iterations). That is now a cosmetic issue rather than a
misleading one, since the fits that matter converge.

**Stage 2 — decay — DONE 2026-12-04. There is no detectable decay in this
dataset.** Implemented as one relative B against accumulated dose,
`exp(−2 B t s²)` with `t` the fraction of the sweep elapsed and `s = 1/2d`:
`BatchScalingSettings::refine_decay`, `CONTROL SCALE ON DECAY`, off by
default.

Measured on the full 2400-frame sweep: **B = 0.23 Å² over the whole sweep**,
and R-meas by shell is unchanged to within 0.02 points everywhere —

| | 9.98 | 5.12 | 3.44 | 2.59 | 2.08 | 1.73 | 1.49 | 1.30 | 1.16 Å |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| unscaled | 29.63 | 20.17 | 21.51 | 21.06 | 27.07 | 38.32 | 63.31 | 85.74 | 96.18 |
| K only | 17.91 | 8.97 | 10.18 | 10.70 | 19.50 | 33.41 | 61.36 | 85.59 | 96.33 |
| K + decay | 17.91 | 8.98 | 10.18 | 10.70 | 19.50 | 33.41 | 61.36 | 85.57 | 96.32 |

— including the high-resolution shells where the checkpoint predicted the
gain. Overall R-meas is marginally *worse* with it on (23.74 → 23.89 at
λ = 25) and the fit takes about twice as many iterations, so the extra
parameter costs a little and buys nothing.

**The null result is trustworthy, not a silent failure.** The unit test
recovers a planted B = 40 Å² to within 1 Å² from a synthetic dose series, so
the implementation is demonstrably sensitive to decay an order of magnitude
smaller than typical radiation damage. When it reports 0.23 Å², that is a
statement about the data.

It is also independently corroborated. §3.2's extract of XDS's own SCALE
column for this dataset oscillates without drifting — 0.973 → 1.286 → 1.322 →
1.099 → 0.685 → 0.967 → 1.296 → 1.333 → 1.103 → 0.691, returning to similar
levels each cycle. That is the signature of a 180° absorption modulation with
no monotone decline underneath it. XDS sees no decay here either.

**Consequence: keep `DECAY` off, and the remaining headroom is not in Stage
2.** The 9.98 Å shell still sits at 17.9% against the 8.7% wedge floor, and
that gap is now unexplained by either the per-frame scale or dose. Since a
per-frame scalar already absorbs anything varying with φ alone, what is left
can only be the *within-frame*, detector-position-dependent residual — so I
sized that before building anything. **It turned out not to be absorption at
all**: see the Stage 3 entry below. Most of the 9.98 Å gap is the
rotation-axis cusp, and it is an integration-model problem (Phase 3).

**Stage 3 — absorption surface — SIZED 2026-12-04. RULED OUT, AND
RE-SCOPED.** Order-4 harmonics in (φ, ψ) are not worth building. The
within-frame residual is real and sizeable, but it is a **rotation-axis
(Lorentz / cusp) artefact, not absorption** — and it is excess *variance*,
not a bias a smooth surface could remove.

*Method.* `absorb_probe2.cpp` and `cusp_size.cpp` (scratchpad), both driving
the production `refine_batch_scales` / `apply_batch_scales` /
`compute_data_quality` at λ = 25 on the full 2400-frame `correct.mtz`. Apply
the Stage 1 per-frame scale, form each observation's ratio to its
symmetry-mate mean (groups ≥ 2, I/σ ≥ 10 → 80,988 observations), then bin by
detector azimuth ψ and radius. Beam centre **(2214.816, 2306.099) px** —
XDET/YDET are in *pixels*; the first run used the mm values from the CONTROL
script and put every spot in one quadrant, which is why its "1.8%
peak-to-peak" is void.

*Crystal anisotropy cannot appear in this statistic at all.* It measures
scatter **within** a symmetry-mate group, and an anisotropic B tensor in P4
must have the form `diag(B11, B11, B33)` — identical for all four mates, so
it cancels exactly. Whatever this residual is, it is fixed in the
**laboratory** frame.

Four tests, all agreeing:

| Test | Absorption predicts | Measured |
|---|---|---|
| k = 1 azimuthal harmonic (path length) | the *leading* term | **0.3% p-p** — nothing |
| k = 2 azimuthal harmonic | minor | **6.9% p-p**, phase −81.1° (max at ψ ≈ 99°) |
| signature across φ wedges | must change (crystal frame) | **identical**: p-p 8.5 / 7.8 / 9.6 / 7.5% over four 90° wedges |
| growth with 2θ | — | matches `\|sin ψ\|`, not polarization |

**The harmonic spectrum is purely even, which is the tell.** Measured
amplitudes: k=1 **0.3%**, k=2 **6.9%**, k=3 **0.1%**, k=4 **2.9%**. The odd
harmonics vanish and the even ones do not. Any function of `|sin ψ|` is even
in ψ and π-periodic, so it can *only* have even harmonics — and its expansion
`|sin ψ| = 2/π − (4/π)Σ cos(2kψ)/(4k²−1)` puts k=4 at a fifth of k=2, the
same order as the observed 0.0145/0.0345 = 0.42 (not exact, because the
residual is monotonic in `|sin ψ|` but saturating rather than proportional).
Absorption, by contrast, is dominated by the *odd* k=1 path-length term. A
spectrum with nothing at k=1 or k=3 and everything at k=2 and k=4 is not an
absorption spectrum.

Polarization is excluded on magnitude and shape. A *fully uncorrected*
`ρ sin²2θ/(1+cos²2θ)` term would give 3.0 / 10.6 / 21.8% p-p in the three
populated radial bins (2θ ≈ 10.1 / 18.7 / 26.6°); observed is 8.3 / 6.8 /
11.8%, i.e. obs/pol = **2.73 / 0.64 / 0.54**. It is not a constant ≈ 1, and
at 2θ = 10° the residual is 2.7× larger than polarization can physically
produce — and polarization must vanish as 2θ → 0, which this does not. The
production path is in any case correct here: `apply_lp = false`,
`rotation_lp = true`, and `rotation_lp_correction` divides by P, whose values
I checked against the standard Kabsch form (0.755 / 0.995 at 2θ = 30°
horizontal / vertical, versus 0.7525 / 0.9975).

What it *is*: for a rotation about x with `s0 ∥ z`,
`1/L = |m·(s1×s0)| = sin 2θ·|sin ψ|`, so ψ is measured from the rotation
axis and L diverges as `|sin ψ| → 0`. The residual is **monotonic in
`|sin ψ|`**:

| `\|sin ψ\|` | 0–.12 | .12–.25 | .25–.38 | .38–.50 | .50–.62 | .62–.75 | .75–.88 | .88–1 |
|---|---|---|---|---|---|---|---|---|
| mean I/Ī | **0.872** | 0.971 | 0.976 | 0.979 | 0.987 | 0.997 | 1.006 | 1.019 |
| s.d. | **0.278** | 0.111 | 0.080 | 0.075 | 0.081 | 0.084 | 0.083 | 0.084 |
| n | 1134 | 4191 | 5874 | 6782 | 8309 | 10147 | 12926 | 31625 |

The apparent "2-fold azimuthal" pattern is just `|sin ψ|` re-expressed in
Fourier terms — hence the k = 2 phase putting the maximum at ψ ≈ 99°, where
`|sin ψ| = 1`, as it must. Near the axis reflections cross the Ewald sphere
tangentially, are broad in φ and heavily partial: the cusp. Note the s.d.
column — **3.4× the scatter** of the bulk, not just a 13% mean deficit.
`min_inverse_lorentz` is *not* the culprit: at 1e-3 it only binds within
~0.5° of the axis, far too narrow for an 8% effect across a 30° bin.

*What correcting it is worth* (baseline is λ = 25, so R-meas 23.74%, against
the §2 headline 23.9% at the shipped λ = 1):

| Treatment | R-meas | I/σ | CC½ | 9.98 Å shell R-meas |
|---|---|---|---|---|
| baseline (Stage 1 only) | 23.74% | 7.00 | 99.21% | 17.91% |
| + smooth C(`\|sin ψ\|`), 20 bins | 23.46% | 7.00 | 99.21% | 17.94% |
| drop `\|sin ψ\|` < 0.10 (0.27% of obs) | 23.25% | 6.97 | 99.23% | 16.06% |
| drop `\|sin ψ\|` < 0.15 (0.75%) | 23.02% | 6.91 | 99.22% | 14.62% |
| drop `\|sin ψ\|` < 0.20 (1.46%) | **22.93%** | 6.83 | 99.28% | **11.16%** |
| drop `\|sin ψ\|` < 0.30 (3.53%) | 22.96% | 6.61 | 99.29% | 10.18% |

The smooth correction was fitted on half the observations and evaluated on
the other half, so its gain is not in-sample: half B alone goes 23.23% →
22.97%, the same −0.26 points it gains overall. It is honest and it is
**small**.

**The key result is that rejection beats correction by 3×** (−0.81 vs −0.28
points), and by 6.75 points in the lowest shell. That is diagnostic: a
multiplicative correction can only fix the *mean* of a bin, and the cusp
bin's problem is its *variance* (s.d. 0.278 vs 0.084). These observations are
not systematically mis-scaled; they are individually unreliable. No
absorption surface, and no `|sin ψ|` surface either, can fix that.

The 9.98 Å shell result is not a count artefact: the 0.20 cut leaves all 278
unique reflections and 3162 of 3234 compared pairs — it removes **72
observations, 2.2%**, and takes 6.75 points off that shell's R-meas. A small,
geometrically-selected handful of observations carries most of the
disagreement in the shell where §4's gap was unexplained. The cut is on a
*geometric* criterion fixed in advance, not on each observation's own
residual, so it is not the circular test that rejecting-by-residual would be.

**Consequences.**

1. **Drop Stage 3 as scoped.** An absorption surface cannot earn its keep on
   this dataset: the term it would model is 0.3%. This does **not** contradict
   §3.2 of `CURRENT_STATUS.md`, which reads the 180° period in XDS's SCALE
   column as an absorption signature — that reading stands. Absorption is
   real and large here, but it is a function of **φ**, and a per-frame scalar
   absorbs a φ-dependent modulation *in full*. That is why Stage 1's mean
   |K−1| of 0.187 lands within 2% of XDS's 0.191. Stage 1 already took the
   absorption; a surface could only add what is left over *within* a frame,
   and that is the 0.3%.
2. **The cusp is an integration-model item (Phase 3), not a Phase 2
   rejector.** A geometric `|sin ψ| < 0.20` cut is worth ~0.8 points overall
   (and ~6.8 in the 9.98 Å shell) but costs I/σ, and — decisive additivity,
   2026-12-04 — **outlier rejection largely subsumes it**. On the scaled
   list, `|z| > 3` alone captures most of that win; adding the cusp cut on
   top buys only ~0.17 R-meas points, leaves shell-1 flat (3.81 → 3.80), and
   costs further I/σ. Outliers are ~9.8× enriched in the cusp, so a
   residual-based cut already removes most of that population. Keep cusp
   physics on the Phase 3 list (partiality / rocking near the axis); do
   **not** ship a geometric cusp rejector in CORRECT.
3. **The gap to XDS is still mostly unexplained.** 23.74% vs 14.6% is 9.1
   points; per-frame scale is done, decay measured at ~0, absorption ruled
   out, cusp sized at ~0.8 and then shown to be largely redundant with
   `|z|>3`. Roughly 8 points remain; the leading candidate is **outlier
   rejection** (XDS has it, PL had none) plus the integration model itself.

*Latent trap found while checking this, not a bug in the measured path:*
`lp_factor` returns `L·P` and `apply_lp_inplace` **multiplies** by it, so
that path multiplies by P where it should divide — doubling the polarization
error instead of removing it. It is switched off in PROCESS
(`integration.apply_lp = false`) and reachable only via the still-image /
C-API path, so no measurement here is affected. Worth fixing or documenting
before anyone enables `apply_lp`.

**Stage 4 — outlier rejection — shipped in CORRECT (`OUTLIER`, default ON).**
Iterative leave-one-out `|I − Ī_loo| / √(σ² + 1/w_loo) > 3` sets FLAG bit
**4**; intensities are unchanged so Aimless still sees unmerged batches.
(It set bit 128 until 2026-12-05. Aimless rejects only the Mosflm bits
1, 2, 4, 8, 16 and 32, so bit 128 was kept and these outliers were merged
back in — see `doc/COMPARISON_PLAN.md` §1.7.) Measured on the
Stage-1-scaled thaumatin list (λ=25):

| Case | obs | R-meas | I/σ | CC½ | shell-1 | Chi²~ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| neither | 1,382,917 | 23.74% | 7.00 | 99.21% | 17.91% | 1333 |
| cusp only | 1,362,673 | 22.93% | 6.83 | 99.28% | 11.16% | 1027 |
| `|z|>3` only | 1,370,522 | **21.47%** | 6.96 | **99.57%** | **3.72%** | **1.43** |
| both | 1,353,919 | 21.39% | 6.83 | 99.57% | 3.71% | 1.44 |

So Stage 4 closes ~2.3 overall R-meas points and collapses the inner-shell
Chi² claim; the geometric cusp cut remains non-additive. The remaining
~6.9 points to XDS CORRECT 14.6% are Phase 3 (integration model). Always
log **nrej + before/after I/σ + CC½** with the R-meas win.

**Stage 0 — the partiality test — DONE 2026-12-04. §3.8 is ruled out.**
The suspected 2× double-count cannot occur: the 1/FRACTIONCALC scaling at
`ProcessPipeline.cpp:583` lives in the *non-rocking* `else` branch (opened
line 526, closed 602), while `sum_partial_slices` runs only when
`rocking_model` is true. Mutually exclusive. Confirmed three ways — brace
structure, call sites, and an end-to-end `PARTIALSCALE ON`/`OFF` A/B on frames
1–40 that produced byte-identical MTZs despite ~15 slices per reflection.
`scale_by_partiality` is dead code on the default path.

Added to `test_partial_summation.cpp`: one reflection of full intensity 120
split over 1, 2, 3 and 4 slices with uneven shares, each asserted to sum back
to 120, plus a pin on the contract that `sum_partial_slices` never divides by
FRACTIONCALC — so moving that scaling into the rocking branch fails loudly.

**This changes Stage 1's premise.** Stage 0 was meant to clear a bug that
would otherwise be absorbed into K_i. It did, which is good — but it also
removes the only candidate explanation for the **8.7% R-meas floor at 25
frames**. That floor is not a scale effect: at 25 frames there is barely any
φ range for a scale to vary over. It is an integration-model error (Phase 3),
and it bounds what Phase 2 can achieve. Scaling can close the 8.7% → 29.6%
*growth*; it cannot touch the 8.7% itself. Revise the §1 target accordingly:
the realistic Stage 1 endpoint at 9.99 Å is **~10%, not lower**, and the
overall figure cannot beat the wedge floor by scaling alone.

## 6. Open decisions

1. **Does the written MTZ carry scaled intensities, or a separate scale
   column?** `MosflmReflection` has `lp` but no scale field, and the CORRECT
   MTZ is unmerged with batch headers — i.e. shaped for Aimless to scale.
   Writing pre-scaled I/σ means the "PL + Pointless/Aimless" path in §2 would
   double-scale, invalidating that comparison. Recommend adding a scale
   column and leaving written intensities unscaled, with the *reported*
   statistics scaled. Needs a decision before Stage 1 ships.
2. **Scaling in CORRECT, not INTEGRATE.** XDS computes per-frame SCALE in
   INTEGRATE, during streaming. We cannot, cheaply: K_i needs symmetry mates,
   and early frames have none until enough φ is covered. A post-pass over the
   complete list is far simpler and gets the same physics. Cost: no live
   scale in the streaming table, which keeps reading `SCALE 1.000`. Accept
   that, and fix the column header's promise rather than the architecture.
3. **Default off.** `CONTROL SCALE` off by default until Stage 1 is measured,
   so the Phase 1 measurement stays reproducible.
4. **λ for the roughness penalty** — needs a short sweep over values, judged
   on 9.99 Å R-meas, not on the fit residual (which λ trivially improves).

## 7. Effort

`CURRENT_STATUS.md` says "weeks". Stage 0 is an afternoon. Stage 1 is the
bulk of the value and is days, not weeks, because the grouping, ASU reduction
and per-image traversal already exist and are tested.

Measured outcome: Stage 0 an afternoon, Stage 1 days and worth −7.7 points,
Stage 2 a day and worth nothing (a trustworthy negative), Stage 3 **sized in
an afternoon and not built**, Stage 4 **shipped** and worth −2.3 overall
R-meas points (and collapses inner-shell Chi²). Phase 2 is complete on this
dataset: scaling + outlier rejection take 31.6% → 21.5%. The remaining
~6.9 points to XDS 14.6% are Phase 3 (SIGMAB/SIGMAR, box/aperture, cusp as
integration).
