# ProcessingLab — current status and critique

**Date:** 2026-12-04
**Repository state:** `main` @ 9d96424, clean working tree
**Reference dataset:** thaumatin, Eiger 16M, 2400 × 0.15°, λ = 0.9795 Å, 200 mm
**Evidence:** `~/Downloads/thaumatin_9_1-processinglab/session_20261029_055715` (ProcessingLab),
`session_20261028_200001/03-integrate/xds` (XDS control),
`session_20261028_200413/04-ccp4` (ProcessingLab + Pointless/Aimless)

---

## 1. Verdict

ProcessingLab is a credible, well-structured spot-finding, indexing and
integration engine. ~33 kLOC of C++20 across `processing-lab/src`, 77 test
files / 85 registered CTest cases, real provenance tracking, and a working
XDS/Xia2/MOSFLM interoperability layer. Indexing is in good shape: the
reference sweep indexes to tP with the correct cell, and block-level geometry
refinement reaches 0.45–0.5 px positional RMS, which is as good as XDS's
0.45–0.57 px.

The weak link is everything that happens **after** a reflection's pixels have
been summed. There is no scaling stage, no error model beyond raw counting
statistics, and one active refinement bug that mis-integrates roughly a
quarter of all frames. The headline 57.4% R-meas is not one problem; it is
four, and they are separable and separately fixable.

The honest summary of where the project is: **integration geometry is close
to XDS; integration *intensities* are not, and the correction stage does not
exist yet.**

---

## 2. Where the numbers actually stand

Full 2400-frame sweep, same images, same space group (P4):

| Statistic | PL before fix | PL after fix | PL + per-frame scale | XDS CORRECT |
| --- | --- | --- | --- | --- |
| Observations | 1,291,959 | 1,382,914 | 1,382,914 | 1,499,426 |
| Completeness | 84.1% | 84.3% | 84.3% | 84.4% |
| R_obs | 55.0% | 30.2% | 22.7% | 14.0% |
| R_exp | 30.2% | 27.0% | 27.6% | 14.2% |
| **R-meas** | **57.7%** | **31.6%** | **23.9%** | **14.6%** |
| I/σ | 4.72 | 6.87 | 7.00 | 7.99 |
| CC½ | 94.3% | 98.3% | 99.2% | 99.9% |

Column 1 is the Oct 29 baseline at 2225 frames, where that run stopped;
columns 2–4 are the full 2400. Two changes separate column 1 from column 3:
§4 Phase 1 (the refinement fix, 57.7% → 31.6% matched at 2225 frames) and
§4 Phase 2 Stage 1 (the per-frame scale, 31.6% → 23.9%). Of the terms that
were expected to stand between column 3 and a fair comparison with XDS, decay
is now **measured at 0.23 Å², i.e. absent**, and the absorption surface is
**ruled out** (the within-frame term it would model is 0.3% — see
`doc/PHASE2_SCALING.md` Stage 3). What remains is outlier rejection and the
integration model. I/σ is already within 13% of XDS.

That comparison is not like-for-like — XDS's column is post-correction — and
the report says so. But the gap survives a fair comparison. Frames 154–460
(46° wedge), ProcessingLab integration taken through CCP4:

| | PL unscaled | PL + Pointless/Aimless | XDS CORRECT |
| --- | --- | --- | --- |
| R-meas | 21.7% | 19.4% | 14.6% |
| R_merge | — | 16.1% | 14.0% |
| R_pim | — | 10.5% | — |
| I/σ | 3.76 | 2.4 | 7.99 |
| CC½ | 97.4% | 97.8% | 99.9% |

So after downstream scaling ProcessingLab lands within ~1.3× of XDS on a
short wedge. The catastrophic full-sweep number is something else, and the
next section identifies it.

---

## 3. Why R-meas is so much higher than XDS

### 3.1 The diagnostic that separates the causes

The cumulative data-quality table is printed every 25 frames, so R-meas can
be tracked as the sweep accumulates. Low-resolution shell (9.99 Å, I/σ 20–52,
i.e. pure systematic-error territory — counting noise is negligible here):

| Frames integrated | Rotation covered | R-meas @ 9.99 Å | R-meas overall |
| --- | --- | --- | --- |
| 25 | 3.75° | **8.7%** | 24.7% |
| 275 | 41° | 14.0% | 26.9% |
| 525 | 79° | 19.2% | 28.5% |
| 1025 | 154° | 27.2% | 38.1% |
| 1525 | 229° | 30.5% | 49.5% |
| 2025 | 304° | 28.5% | 57.1% |
| 2225 | 334° | — | 57.7% |

This splits the problem cleanly in two:

- **A floor of ~8.7%** present within a 3.75° wedge, where no beam drift,
  decay or absorption change can have occurred. XDS's equivalent is 5.3%
  (3.42 Å shell). This is the integration model.
- **A growth term of 8.7% → 28.5%** that tracks accumulated rotation and
  saturates once the full 360° has been sampled. This is an un-modelled
  monotone/periodic scale change. It is the dominant term.

### 3.2 Cause 1 — there is no scale factor (dominant)

Every row of ProcessingLab's integration table reads `SCALE 1.000`. The
column header even admits it: *"(1.0 until SCALE / postrefinement)"*.

XDS's own per-frame SCALE for this dataset is not flat. Extracted from all
2400 rows of `INTEGRATE.LP`:

- range **0.676 – 1.367** (a factor of 2.0)
- mean 1.081, relative standard deviation **21.5%**
- mean |S/S̄ − 1| = **19.1%**
- clearly periodic with a ~1200-frame (180°) period:
  0.973 → 1.286 → 1.322 → 1.099 → 0.685 → 0.967 → 1.296 → 1.333 → 1.103 → 0.691

A 180° period is a path-length/absorption signature — a plate-like crystal or
loop shadowing. In P4 the symmetry mates of a reflection sit 90°, 180° and
270° apart in φ, which is precisely where this modulation is at its extremes.
Two mates can genuinely differ by a factor of ~2 in recorded intensity.

Since R_obs = Σ|I − Ī|/ΣI, a multiplicative error with mean absolute relative
deviation 19% contributes ~19% R_obs on its own, on strong fully-recorded
reflections. That matches the observed growth (√(28.5² − 8.7²) ≈ 27%)
to within the precision of this kind of estimate.

**`CORRECT` now applies a per-frame scale** (`CONTROL SCALE ON`, Phase 2
Stage 1, added 2026-12-04). It was previously true that CORRECT corrected
nothing: it did systematic-absence analysis, picked a space group, wrote an
MTZ and reprinted the same unscaled table. There is still **no decay/B-factor
and no outlier rejection**; a decay term was built and measured at 0.23 Å²
(absent in this data, so it ships off), and the absorption/modulation surface
was sized and ruled out. Note the per-frame scale already absorbs the
φ-dependent absorption described just above — that is why its mean |K−1| of
0.187 matches XDS's 0.191. What a surface would add is only the *within-frame*
part, and that measures 0.3%.
XDS puts the per-frame SCALE in INTEGRATE and the rest in CORRECT (DECAY,
ABSORP, MODPIX).

The scale model confirms the diagnosis above. Fitted over the full sweep it
gives mean |K−1| = **0.187** against XDS's **0.191** — agreement to within 2%
on an independently measured quantity — and removes **7.7 points** of
full-sweep R-meas (31.6% → 23.9%). See §4 Phase 2 and `PHASE2_SCALING.md`.

### 3.3 Cause 2 — sweep-wide refinement is applied with a 6 px residual

This is a live bug, and it is the one identified in
[critique_integration.md](critique_integration.md) on 2026-10-28. None of the
five recommendations there has been implemented; the 2026-10-29 run still
shows it. From `03-integrate-2/process.log`:

```
POSITIONAL REFINE (sweep, frames 1-2200): n=34075/34077 rms=8.006→5.949 (xy 5.90 px) ... CELL 57.879 ... (applied)
POSITIONAL REFINE (frames 2201-2225): n=6470/6475 rms=6.663→0.507 (xy 0.44 px) ... (applied)
```

The sweep-scope fit pools observations from the whole rotation range into a
single static orientation. A real crystal drifts, so that fit *cannot*
converge: its residual is 5.9–8.4 px against the block fits' 0.45 px. It is
accepted anyway, because the acceptance test is in-sample improvement only
(`PositionalRefinement.cpp:351`: `out.improved = out.rms_px < out.rms_initial_px`).
The next 25 frames are then integrated with a ~6 px prediction error — and
the peak box is 7×7 px, i.e. ±3 px. **Those reflections miss the spot
entirely and are recorded as background.** The following block refinement
pulls the geometry back to 0.5 px, but the frames have already been
integrated.

This fires every 100 frames (`k_sweep_every_blocks = 4` × 25-frame period,
`ControlSession.cpp:3389`): **22 times over the sweep, so ~550 of 2400 frames
— 23% of the data — are integrated with a geometry that cannot predict spot
positions.** It also actively degrades the geometry the block fits had right:
the sweep fit drags the cell from 57.930 Å (which matches XDS's 57.929 Å) to
57.879 Å and the distance from 199.95 mm to 199.65 mm.

### 3.4 Cause 3 — the measurement box is sized from the wrong statistic

Two spot-width estimates are produced in the same run and they disagree by up
to 3×:

```
MEASUREMENT BOX: 604 strong spots on 10 frame(s), sigma 0.69 x 0.72 px → peak ±(2σ̄ + 1) = 7x7
SIGMA_XY (pixel)   1.96  1.47  1.67  1.54  1.00  1.33  1.69  1.34  1.62   (6688 slices, 9 detector positions)
```

The box is sized from σ ≈ 0.70 px measured on 604 spots over 10 frames — for
which ±3 px is ±4σ, generous. The integration-time statistic, from 6688
slices, says the real widths are 0.91–2.03 px. Where σ_xy = 2.0 px, ±3 px is
±1.5σ and the box captures only ~76% of a 2D Gaussian; where σ_xy = 1.0 px it
captures ~99.5%. **The peak box therefore loses between 0.5% and 24% of the
flux depending on where the spot lands on the detector** — and symmetry mates
land in different places. A position-dependent loss of that size translates
directly into R_obs on strong reflections and is resolution-independent,
which is exactly what the 8.7% wedge floor looks like.

There is an aperture correction, but it is one-dimensional: binned only by
distance from the rotation axis, with two of its six bins empty and reusing
the last populated value.

```
APERTURE CORRECTION: 0.975 (136) 0.954 (241) 0.928 (200) 0.834 (27) 0.834 (0) 0.834 (0); overall 0.946
```

The SIGMA_XY table shows the width varies along the other detector axis too
(1.96 / 1.47 / 1.67 at constant y), so a radial binning cannot capture it.

### 3.5 Cause 4 — the reflecting-range model is too wide, and the report is stale

| | ProcessingLab | XDS |
| --- | --- | --- |
| SIGMAB (beam divergence e.s.d.) | 0.0000° | 0.021–0.026° |
| SIGMAR (reflecting range e.s.d.) | 0.1500° printed | 0.045–0.057° |
| Crystal mosaicity | converges to 0.119° | 0.058–0.074° |
| NEWALD per frame | 9,030–9,760 | ~4,100 |
| NSTRONG per frame | 8,100–8,680 | ~140 |
| NREJ per frame | 950–1,100 | 0–7 |

Three distinct problems here:

1. **SIGMAB is structurally zero.** `sigmab` is non-zero only when
   `state_.has_divergence` is set, which happens only if the user gives
   `DIVERGENCE` (`ControlSession.cpp:2950-2953`). By default the reflecting
   domain has no beam-divergence term at all.
2. **SIGMAR is a reporting bug.** The per-frame columns print the initial
   `mosaic_deg{0.15}` for all 2400 frames, because the local `sigmar` is
   refreshed only in the `!state_.rocking_model` branch
   (`ControlSession.cpp:3310`) and `rocking_model` defaults to `true`. The
   model is in fact refining — the log shows `SIGMAR: 0.102 deg … MOSAIC
   0.126→0.119` — the column just never reflects it. Anyone reading the log
   is misled about what the integration actually used.
3. **The refined value is still ~1.7× XDS's.** `estimate_rocking_width`
   damps each step to 0.3×, clamps it to ±0.05° and stops when the change
   drops below 0.005° (`ControlSession.cpp:1431-1445`), so it crawls from the
   0.15° default to ~0.119° and halts well short of XDS's 0.058–0.074°. Note
   that 0.15° is also exactly the oscillation width — a suspicious default
   that happens to look plausible and so hides the problem.

The 2.2× excess in NEWALD per frame is the direct consequence: a φ domain
~2.5–3× too wide means each reflection is predicted on ~2.5–3× more frames
than contain signal. Extra background-only slices in a rocking-curve sum add
noise and background-plane error without adding signal, and they make the
partiality fractions wrong.

### 3.6 Cause 5 — the σ model is counting statistics only

`MeasurementBox.cpp:913-920`:

```
var = |peak_sum| + (n_peak² / n_bg) · |bg_under_peak / n_peak|
sigma = sqrt(max(var, 1.0))
```

No gain, no intensity-proportional term. XDS's final model for this dataset
is `σ² = 4.0 · [var_counting + 1.0e-4 · I²]`. The consequences are visible:

- ProcessingLab reports R_exp = 3.7% in the 9.99 Å shell. XDS reports 5.3% at
  3.42 Å. ProcessingLab's σ are smaller than XDS's where the data are strong.
- Aimless, run on the ProcessingLab MTZ, reports **Chi² = 75.08** in its 9 Å
  shell — the observed scatter is ~8.7× what the σ claim. Aimless's own
  SDCORRECTION then fixes it (overall Chi² 0.95), which is why the scaled
  numbers look reasonable.

This does not inflate R_obs, but it makes R_exp useless as a reference and
denies any downstream weighting scheme a usable error estimate.

### 3.7 A latent correctness trap (not currently firing)

`LpCorrection.hpp` exposes two functions with **opposite conventions**:
`lp_factor` returns L·P and `apply_lp_inplace` *multiplies* I by it, while
`rotation_lp_correction` returns (1/L)/P and is also multiplied. They cannot
both be right; they differ by (L·P)². The live PROCESS path is safe —
`ControlSession.cpp:2444-2445` sets `apply_lp = false, rotation_lp = true`,
and `StandardProfile.cpp:212` defensively zeroes `apply_lp` for its
measurement pass. But `ProcessPipeline::default_settings` sets
`apply_lp = true` (`ProcessPipeline.cpp:823`), and the C API
`mosflm_lp_factor` exports the multiply-by-L·P form. Any new call site that
picks the wrong one will be wrong by a large, smoothly varying,
resolution-dependent factor — the hardest kind of error to spot.

### 3.8 Partiality scaling followed by summation — **RULED OUT 2026-12-04**

The hypothesis was: `ProcessPipeline.cpp:583` scales each partial slice by
1/FRACTIONCALC to make it "full-equivalent" (`scale_by_partiality` defaults
to `true`), and `sum_partial_slices` then **adds** the core slices
(`PartialSummation.cpp:42`), so a reflection recorded over two half-slices
would contribute 2 × (2 × 0.5·I_full) = 2·I_full — bimodal, resolution
independent, and present even in a tiny wedge, which is what the 8.7% floor
looks like.

**It cannot happen: the two operations are in mutually exclusive branches.**
`ProcessPipeline.cpp:516` opens `if (rocking)`, and that branch closes at line
526 (`} else {`) having set only `rot`, `width`, `fractioncalc`, `mpart` and
`phi_obs`. The `treat_full` logic *and* the `scale_by_partiality` block at 583
are inside the non-rocking `else`, which closes at 602. Meanwhile
`sum_partial_slices` runs only when `rocking_model` is true
(`ControlSession.cpp:3452`). So in rocking mode the 1/FRACTIONCALC scaling is
never reached, and in non-rocking mode there is one row per reflection and
nothing to sum.

Three independent checks agree:

1. **Brace structure**, as above — verified by walking the nesting, not by eye.
2. **Call sites**: every `sum_partial_slices` call is gated on
   `state_.rocking_model`.
3. **End-to-end A/B**: frames 1–40 of thaumatin_9_1 run twice through the real
   binary, `PARTIALSCALE ON` vs `OFF`, identical in every other respect. The
   keyword parses (it is echoed in the log) and 340,192 slices are summed into
   23,045 reflections — ~15 slices each, so a per-slice double-count would
   inflate intensities by over an order of magnitude. The two runs produce
   **byte-identical MTZs** and identical statistics (R-meas 23.9%, I/σ 2.71,
   CC½ 97.0%). `scale_by_partiality` is dead code on the default path.

So the 8.7% low-resolution floor is *not* partiality double-counting. It
remains unexplained and is now the open question for Phase 3, not Phase 2.

A regression test is in place (`test_partial_summation.cpp`): one reflection of
full intensity 120 split over 1, 2, 3 and 4 slices with uneven shares, each
asserted to sum back to 120. It also pins the contract the absence of the bug
relies on — that `sum_partial_slices` adds slices as given and never divides by
FRACTIONCALC — so moving that scaling into the rocking branch fails loudly
instead of silently inflating every partial.

---

## 4. Phased plan

Each phase names the measurement that proves it worked. The two measurements
worth wiring in permanently are **R-meas on a fixed 25-frame wedge** (sees
only the integration model) and **R-meas on the full sweep** (sees the scale
model). Their ratio is the project's single best health indicator; it is
currently 8.7% : 28.5%.

### Phase 0 — stop reporting misleading numbers (days)

Cheap, no physics, and it stops the project from being judged on a number
that was never comparable.

1. Fix the stale `SIGMAB`/`SIGMAR` columns (`ControlSession.cpp:3310` — move
   the refresh out of the `!rocking_model` branch). Print the refined
   mosaicity per block, not the initial default.
2. Print `SCALE` as `n/a` rather than `1.000` until a scale model exists.
   "1.000" reads as a refined result.
3. Run Pointless + Aimless as a `04-ccp4` stage inside `run`, and put the
   scaled table beside the unscaled one in `process.md`. The unscaled
   R-factor is a useful integration diagnostic; it is not a data-quality
   statistic and should never appear next to an XDS CORRECT number without
   its scaled counterpart.
4. Add the wedge-vs-sweep R-meas pair to the run summary.

**Expected:** no change in the data; the reported comparison becomes 19.4% vs
14.6% instead of 57.4% vs 14.6%.

### Phase 1 — fix the sweep refinement bug — **DONE 2026-12-04**

This was a bug, not a missing feature, and ~23% of frames were affected.

Two changes, both in place:

1. **An acceptance limit on the residual.** `PositionalRefinementSettings`
   gained `max_accept_rms_px`, enforced in `PositionalRefiner::refine`: a fit
   is refused if its *final* residual exceeds the limit, however much it
   improved. The parameter caps already bounded how far the model may move;
   nothing bounded how well it had to end up fitting, which is why a 5.9 px
   fit was applied. `ControlSession` sets it to 1.5 px for every scope except
   `Global` — the bootstrap refinement starts from the indexing solution with
   nothing better to fall back on, and legitimately comes down from ~7 px.
   Default is infinity, so library callers and the existing tests are
   unaffected. A refused block still falls back to misset-and-beam-only.
2. **Sweep-scope updates are no longer applied while frames stream.**
   `refine_sweep_live` defaults to false (`REFINE … SWEEPLIVE` restores the
   old behaviour; `REFINE ALL` deliberately does not imply it, since it says
   which parameters may move, not when an update may be applied). The sweep
   pool spans the whole rotation range and no single static orientation can
   fit a crystal that has drifted, so that fit was structurally guaranteed to
   land far above the block residual. The block refinements already track the
   cell: they hold 57.930 Å against XDS's 57.929 Å, which the sweep fit
   dragged to 57.879 Å.

`PositionalRefinementResult` also gained `predicted_shift_px` — how far an
update moves the predicted centroids — now printed on every
`POSITIONAL REFINE` line as `moved N px`. It is **reported, not limited**: an
early draft capped it, and the new test showed the cap rejecting a perfectly
good fit (0.41 px final residual) purely because it had travelled 7.5 px from
a deliberately poor start. The residual limit is the correct gate; a movement
cap would refuse legitimate large corrections.

**Regression test:** `tests/unit/test_positional_refinement.cpp` builds a pool
whose orientation drifts continuously by up to 1.2° — the synthetic form of
the sweep failure, continuous rather than stepped so the misfit cannot simply
be rejected as outliers. It asserts the three behaviours that matter:

```
drift pool, no limit:     rms 8.07 -> 3.85 (moved 7.09 px) ok=1 improved=1
drift pool, limit 1.5 px: ok=0 reason="residual 3.846366 px exceeds the acceptance limit 1.500000 px"
clean pool, limit 1.5 px: rms 0.41 (moved 7.49 px) ok=1
```

**Still to do from this phase:** the wide-φ cell refinement is now simply off
rather than relocated. Doing it properly means refining the pooled cell after
the sweep completes and **reintegrating** with the result, which belongs with
Phase 2/3. It is not a regression — on this dataset the sweep fit was
degrading the cell, not improving it.

**Measured 2026-12-04**, reprocessing the same sweep from the same `XPARM.XDS`
with only the code changed (`session_20261204_sweepfix/03-integrate-full`).
All 2400 frames integrated, zero reader errors. The Oct 29 baseline stopped at
2225 frames, so the controlled comparison is matched there:

| At 2225 frames | before | after | |
| --- | --- | --- | --- |
| R-meas | 57.7% | **31.4%** | −26.3 pts |
| R_obs | 55.0% | **29.8%** | −25.2 pts |
| R_exp | 30.2% | 27.2% | |
| I/σ | 4.72 | **6.58** | +39% |
| CC½ | 94.3% | **98.3%** | +4.0 pts |
| Observations | 1,291,959 | 1,282,084 | −0.8% |
| Completeness | 84.1% | 84.1% | unchanged |

The fixed run then covers a further 175 frames the baseline never reached,
ending at **R-meas 31.6%, I/σ 6.87, CC½ 98.3%, 84.3% complete** on 1,382,914
observations.

The refinement behaves as intended: **0** sweep updates applied (22 before),
and the worst block starting residual is **0.619 px** against 6–8 px before.
The only larger figure in the new log is the 4.880 px bootstrap refinement on
the spot list, which legitimately starts there and converges to 0.522 px. No
update was refused by the new limit, because none now needs refusing.

The two runs are **identical at 25 frames** (24.7% both) and diverge
monotonically thereafter — the signature of damage that accumulated with each
sweep update:

| Frames | R-meas before | R-meas after | I/σ before | I/σ after |
| --- | --- | --- | --- | --- |
| 25 | 24.7% | 24.7% | 2.67 | 2.67 |
| 425 | 28.0% | 26.7% | 3.10 | 3.18 |
| 825 | 33.7% | 28.6% | 3.87 | 4.22 |
| 1225 | 42.4% | 30.6% | 4.33 | 5.09 |
| 1625 | 51.9% | 31.3% | 4.32 | 5.59 |
| 2025 | 57.1% | 30.8% | 4.52 | 6.24 |
| 2225 | 57.7% | 31.4% | 4.72 | 6.58 |
| 2400 | — | 31.6% | — | 6.87 |

The before curve climbs without limit. The after curve is **flat past frame
1200** — 30.6% to 31.6% over the last half of the sweep. The runaway is gone;
what remains is a modest early rise that levels off.

### Correction to §3.1 and §5: the attribution was wrong

§3.1 used the 9.99 Å shell to isolate systematic error and concluded that the
growth of R-meas through the sweep was driven mainly by the missing scale
model. **The measurement contradicts that.** Removing the refinement bug alone
takes the 2225-frame R-meas from 57.7% to 31.4%, so the bug — not the scale —
was the dominant driver of the *overall* growth.

The error in reasoning was the choice of probe. Low-resolution reflections sit
near the beam centre, where the cell and distance errors the sweep fit
introduced displace spots *least*; they were the least sensitive shell
available, not a clean isolate. By shell, matched at 2225 frames:

| Shell | R-meas before | R-meas after | Δ | I/σ before | I/σ after |
| --- | --- | --- | --- | --- | --- |
| 9.99 Å | 29.0% | 28.5% | −0.5 | 56.03 | 57.42 |
| 5.12 Å | 31.6% | **19.9%** | −11.7 | 38.51 | 43.43 |
| 3.44 Å | 48.1% | **21.0%** | −27.1 | 27.79 | 36.82 |
| 2.59 Å | 56.2% | **20.7%** | −35.5 | 18.22 | 26.89 |
| 2.08 Å | 56.7% | **26.7%** | −30.0 | 9.90 | 14.26 |
| 1.74 Å | 62.5% | **38.0%** | −24.5 | 4.86 | 6.97 |
| 1.49 Å | 78.3% | **62.6%** | −15.7 | 1.77 | 2.59 |
| 1.31 Å | 92.9% | 85.3% | −7.6 | 0.45 | 0.72 |
| 1.16 Å | 99.1% | 95.9% | −3.2 | 0.08 | 0.16 |

The gain peaks at 2.59 Å (−35.5 points) and falls away at both ends — towards
low resolution because cell and distance errors displace near-axial spots
least, and towards high resolution because those shells are noise-limited
(I/σ < 1) rather than systematics-limited. I/σ improves in *every* shell.

Both findings survive, applied to the right data: the **9.99 Å shell's** growth
from 8.7% to ~29% is still un-modelled scale, which this fix barely touched
(29.0% → 28.5%), so §3.2 stands for strong low-resolution data. But the
**overall** R-meas was dominated by the refinement bug acting on the mid- and
high-resolution bulk, where a 6 px prediction error against a ±3 px box
truncated spots outright. §5's ranking below is corrected accordingly.

### Phase 2 — the scale model (weeks; the dominant term)

1. **Per-frame scale K_i**, refined by minimising Σ w (K_i·I_hi − Ī_h)² over
   symmetry mates, iterated alongside the standard profile, exactly as XDS
   INTEGRATE does. Initialise from the running mean of strong reflections per
   frame. This alone addresses the 19% mean absolute scale deviation.
2. ~~**Smooth decay term** and a **low-order spherical-harmonic absorption
   surface** in (φ, detector azimuth).~~ **Both built-or-sized and both
   negative, 2026-12-04.** Decay refines to 0.23 Å² with no shell moving more
   than 0.02 points. The absorption surface is ruled out: the 180° modulation
   in XDS's SCALE column is a function of φ, and a per-frame scalar already
   absorbs it in full, so a surface can only add the within-frame part, which
   measures 0.3%. The prediction that "the absorption term is the big one for
   this crystal" was right about the *physics* and wrong about the *remedy* —
   it is big, and Stage 1 already took it.
3. **Outlier rejection** on symmetry mates once a scale exists — it is
   meaningless before. Now the leading remaining candidate.
4. While here, add the **partiality unit test** flagged in §3.8: integrate a
   synthetic reflection spanning 1, 2 and 3 frames and assert the summed
   intensity is the same in all three cases. This is a 30-line test that
   either rules out a 2× bug or finds one.

**Expected:** full-sweep unscaled R-meas falls from 57.7% toward the
wedge-level floor. On this dataset that means roughly 57.7% → 20–25%.
**Measure:** full-sweep R-meas minus 25-frame-wedge R-meas should approach
zero.

### Phase 3 — the integration model (weeks; the remaining ~2×)

This is the residual after scaling: PL+Aimless 10.0% inner-shell R-meas
against XDS's 5.3%.

1. **Size the measurement box from the integration-time statistic**, not the
   10-frame pre-pass (§3.4). Converge it once, per detector region, then fix
   it. A box of ±(2σ + 1) with σ taken from the right distribution would be
   11×11 in the detector corners rather than 7×7 everywhere.
2. **Make the aperture correction two-dimensional** — a surface over the
   detector, not six radial bins with two of them empty.
3. **Refine SIGMAB** instead of defaulting it to zero, and let the reflecting
   range converge properly: remove or widen the ±0.05° clamp and the 0.005°
   stopping rule, and seed the mosaicity from the observed rocking widths
   rather than from the oscillation width. Target XDS's 0.021–0.026° /
   0.045–0.057°.
4. **Retune the φ domain** once SIGMAR is right; NEWALD per frame should fall
   from ~9,000 toward ~4,100 and each rocking curve should stop carrying
   background-only slices.
5. **Reconcile the LP conventions** (§3.7): one function, one direction, the
   other deleted or renamed to make its direction explicit.

**Expected:** inner-shell R-meas from ~10% toward ~6%; I/σ should rise
materially, since this phase is mostly about not throwing away flux.

### Phase 4 — the error model and the correction stage proper (weeks)

1. **Gain** from the detector header (or fitted from background variance),
   and a fitted two-parameter error model σ'² = a(σ² + b·I²) refined per
   resolution shell against symmetry-mate scatter.
2. **Report Chi² by shell** so the error model's health is visible without
   running Aimless.
3. **Polarization.** `polarization_fraction` defaults to 0 and nothing sets
   it from the beamline; `rotation_lp_correction` clamps it to ≥ 0.5, so a
   98%-polarized synchrotron beam is treated as unpolarized. At 2θ = 38° that
   is a ±25% azimuth-dependent error. XDS also integrates unpolarized and
   applies polarization in CORRECT, so this belongs with the correction
   stage, not with integration.
4. **Resolve the beam-centre convention gap.** The earlier critique found a
   21 × 24 px difference against XDS's ORGX/ORGY. Either it is a convention
   mismatch, in which case document and test the mapping, or it is real, in
   which case it matters: at 1.16 Å a 0.1% cell error already displaces
   predictions by ~3 px, which is the whole box half-width.

**Expected:** R_exp becomes meaningful, Chi² approaches 1 per shell, and the
scaled statistics stop depending on Aimless's SDCORRECTION to rescue them.

### Phase 5 — infrastructure (ongoing, start now)

1. **The test suite now builds and passes — 85/85, in 68 s** (verified
   2026-12-04). This supersedes the earlier finding that it would not build at
   all: that was three separate environment faults, not a code problem. The
   Xcode licence had not been accepted; then once it was, 7 Fortran-linked
   targets failed to *build* because Homebrew GCC 15.1.0 passed
   `-mmacosx-version-min=18.0`, which Apple clang 21 rejects on macOS 27.2.1.
   The GCC 15.1.0 → 16.2.0 upgrade removed that flag mismatch and all 85 tests
   now run clean, including every `predict_*` and `fortran_*` target.

   **The Phase 5 recommendation stands undiminished.** For a period covering
   both bugs in §3.3 and §3.5, 85 registered tests were green on paper and not
   one of them had actually been executed here; the committed build tree held
   an Oct 29 binary and no test binaries, and the last `LastTest.log` (Oct 17)
   was empty. The suite's passing today is a property of this machine's
   toolchain, not of the repo. CI on a clean machine is what would make it a
   guarantee.
2. **Regression gates on the statistics**, not just on code paths: assert the
   25-frame-wedge low-resolution R-meas floor, the wedge-vs-sweep ratio, and
   the post-update block RMS. The two bugs in §3.3 and §3.5 both survived
   because nothing asserted on these numbers.
3. **Repo hygiene.** `doc/XDS1.md`, `XDS2.md` and `XDS3.md` are byte-identical
   (md5 `6b3066240ee1dbffbf1d9ceea4af2064`); `config.h`, `config.log`,
   `config.status` and `autom4te.cache/` are tracked in git along with their
   `third_party` equivalents; and the last 40 commits all carry the message
   "Pre Isosurface State refactor", which makes `git log` and `git bisect`
   useless on exactly the history where these regressions landed.
4. **Known open items** carried forward: FFT3D picks a 3× supercell on short
   sweeps, and multi-frame FINDSPOTS with NPROC > 1 segfaults on HDF5
   (libhdf5 is not thread-safe).

---

## 5. Summary of the decomposition

| Cause | Phase | Contribution, as measured or estimated |
| --- | --- | --- |
| ~~Sweep refinement applied with 6 px residual~~ **fixed** | 1 ✓ | **measured: R-meas 57.7% → 31.4% at 2225 frames**; was the dominant cause |
| ~~No per-frame scale~~ **done, Stage 1** | 2 ✓ | **measured: R-meas 31.6% → 23.9%** full sweep; mean \|K−1\| 0.187 vs XDS's 0.191 |
| ~~No decay~~ **measured, absent** | 2 ✓ | B = 0.23 Å² over the full sweep; no shell moves >0.02 points. Ships off |
| ~~No absorption surface~~ **ruled out** | 2 ✓ | within-frame term is 0.3% (k=1 harmonic); the φ-dependent part is already in K_i |
| Rotation-axis (Lorentz/cusp) residual | 3 | **measured: 1.46% of obs carry 3.4× the scatter**; worth 0.8 points overall and 6.8 in the 9.98 Å shell |
| No outlier rejection | 4 | now the leading unexplained term: ~8 of the 9.1-point gap to XDS |
| Peak box sized from the wrong σ; 1D aperture correction | 3 | up to 24% position-dependent flux loss |
| Reflecting range ~2.5× too wide; SIGMAB = 0 | 3 | 2.2× excess predictions, wrong partialities |
| σ from counting statistics only | 4 | R_exp unusable; Chi² = 75 at 9 Å |
| Unscaled vs scaled comparison | 0 | 57.7% vs 19.4% is a reporting artefact |

The first row is now measured rather than estimated, and it moved to the top:
the pre-fix ranking put the scale model first, which the reprocess disproved
for the overall statistic.

Phase 1 is done. Phase 0 is days of work. Phase 2 is the real engineering.
Phases 3 and 4 are what close the last factor of two.

---

## 6. Verification status

- **The full sweep is measured** (2400/2400 frames, zero reader errors). Two
  earlier attempts died at frames 706 and 1875 with `Hdf5ImageReader: failed
  to open`; I first attributed that to the disk being at 100%, but a Homebrew
  upgrade (HDF5 1.14.6 → 2.3.0, GCC 15.1.0 → 16.2.0) landed in the same
  window and left `bin/ProcessingLab` unable to load at all. Both conditions
  were present and they cannot now be separated. Either way it was
  environmental, not a regression.
- **The toolchain change is numerically neutral.** The rebuilt binary
  reproduces the Oct 29 baseline exactly at 25 frames on the same 1:2400
  range — 14,378 observations, R_obs 17.6%, I/σ 2.67, R-meas 24.7%, identical
  to the digit. (A 0.3-point discrepancy seen in a `--range 1:30` smoke test
  was an artefact of the shorter range changing block composition, not of the
  toolchain.)
- **HDF5 2.x compatibility, resolved.** HDF5 2.0 retired the 5-argument
  `H5Dread_chunk` in favour of `H5Dread_chunk2`, which takes the buffer's
  allocated size and refuses to overrun it. The measurement itself was run
  against the deprecated v1 API (pinned with `-DH5Dread_chunk_vers=1`) so the
  image-read path stayed identical to the Oct 29 baseline; the call in
  `src/image/Hdf5ImageReader.cpp` was then migrated to `H5Dread_chunk2` behind
  an `H5_VERSION_GE(2, 0, 0)` guard, so HDF5 1.14 still builds. The buffer is
  sized from `H5Dget_chunk_storage_size`, i.e. the chunk's exact on-disk size,
  so it always satisfies the new bound.

  The migration is **behaviour-preserving and verified as such**: on the same
  30 frames the v2 build reproduces the v1-pinned build exactly — 17,285
  observations, R_obs 17.0%, I/σ 2.69, R-meas 23.8%, CC½ 97.3% — so the
  decompressed pixels are identical and the measurement above is unaffected.
  `bin/ProcessingLab` has been rebuilt from `processing-lab/build` and links
  `libhdf5.320.dylib`; the in-repo and scratch trees produce a byte-identical
  binary.
- **All 85 tests pass** (`ctest -j4`, 68 s, zero failures), with every target
  building. This replaces the earlier note that 7 Fortran-linked tests could
  not build: the GCC 15.1.0 → 16.2.0 upgrade that broke the HDF5 ABI also
  fixed the `-mmacosx-version-min=18.0` flag mismatch that was blocking them.
  `positional_refinement` — the test covering the Phase 1 change — passes, as
  do `hdf5_reader`, `cbf_image_reader`, `smv_image_reader`, `image_io` and
  `integrationlab`.
- **§3.8 (partiality double-counting) is ruled out**, by brace-structure
  analysis, call-site inspection and an end-to-end `PARTIALSCALE ON`/`OFF` A/B
  that produced byte-identical MTZs. The 8.7% low-resolution floor it was
  offered to explain is therefore still unexplained.
- The quantitative attributions in §5 are order-of-magnitude estimates
  derived from the measured scale distribution and the wedge-vs-sweep split.
  They are good enough to rank the work; they are not a budget.
