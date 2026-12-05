# ProcessingLab — current status and critique

**Date:** 2026-12-04
**Repository state:** `fix/sweep-refinement-residual-gate`; the Phase 3/4 +
close-1.5Å + residual tranche and the review fixes below are committed together
**Review:** `doc/critique_phase3_phase4.md` — independent review of this
tranche (build/test state, two blocking defects, measured before/after)
**Reference dataset:** thaumatin, Eiger 16M, 2400 × 0.15°, λ = 0.9795 Å, 200 mm
**Evidence:** `~/Downloads/thaumatin_9_1-processinglab/session_20261029_055715` (ProcessingLab),
`session_20261028_200001/03-integrate/xds` (XDS control),
`session_20261028_200413/04-ccp4` (ProcessingLab + Pointless/Aimless),
`session_20261204_phase3_phidomain` (Phase 3),
`session_20261204_phase4_polish` (Phase 3 polish + Phase 4),
`session_20261204_close15a` (honest σ + mid-res levers),
`session_20261204_residual` (MOSAIC φ≥90 freeze, profile A/B, post-sweep cell)

---

## 1. Verdict

ProcessingLab is a credible, well-structured spot-finding, indexing and
integration engine. ~33 kLOC of C++20 across `processing-lab/src`, 80 test
files / 89 registered CTest cases, real provenance tracking, and a working
XDS/Xia2/MOSFLM interoperability layer. Indexing is in good shape: the
reference sweep indexes to tP with the correct cell, and block-level geometry
refinement reaches 0.45–0.5 px positional RMS, which is as good as XDS's
0.45–0.57 px.

Phases 1–4, close-1.5Å, and the residual tranche are in. Headline
SCALE+OUTLIER R-meas, **re-measured on the committed tree c596fe7**, is
**18.7%** after rejection (**20.6%** before, `nrej` **11,506 = 0.83%**) vs XDS
**14.6%** — gap **4.1 pts** on PL's own R-factor convention, **4.5 pts** when
both are put on XDS's (§2.1). The 1.49 Å shell is **+3.4** vs XDS (was +6.5 at
Phase 3). Phase 4’s thin-σ / 6.7% nrej regression stays fixed (nrej
**0.83%**, I/σ **7.48**). Residual levers (delayed MOSAIC freeze, profile A/B,
post-sweep cell) were measured and did not move the headline further on this
set.

The per-shell comparison in §2.1 relocates the remaining gap: PL is within
**4–8%** of XDS out to 1.73 Å and degrades to **1.5×** at 1.31 Å and **3.3×**
at the edge. The per-frame scale is effectively solved (r = 0.917 against
XDS's per-image SCALE, §2.2). The two open items are weak-data integration and
a mosaicity that does not grow with dose while XDS's grows 57%.

**Reviewed 2026-12-04 — three qualifications on the above**
(`doc/critique_phase3_phase4.md`):

1. **The suite is 87/89, not green.** `run_modes` fails on a stale
   `MOSAIC 0.15` literal (the seed deliberately moved to 0.05°);
   `insulin_isi` fails at `med_I_ratio = 0.191` against a 0.3–5.0 gate. The
   tranche also did not build until a mid-struct field insertion in
   `ProcessPipeline.hpp` was reconciled with the positional `ProcessRequest`
   initialiser in `test_cbf_process_compare.cpp`.
2. **The 18.5% headline, re-measured on the committed tree: 18.7%.**
   (The original concern — that the MOSAIC upward-freeze condition changed
   after the run, φ≈15° → φ≥90° — was overstated: the residual tranche already
   used the φ≥90 freeze. It applies only to the earlier Close-1.5Å run.)
   Full 2400 frames on c596fe7, with both CORRECT-module fixes:
   **before rejection 20.6%**, **after 18.7%**, `nrej` **11,506 (0.83%)**,
   I/σ 7.48, CC½ 99.7%, completeness 84.2%, error model
   **a = 0.914, b = 1.778e-3** (mean χ² 1.02). The LOO-variance fix cut
   rejections 15,117 → 11,506 (−24%) at a cost of +0.2 points, confirming the
   pre-fix figure was flattered by over-rejection. Gap to XDS **4.1 pts**
   on PL's own R-factor convention, **4.5 pts** on XDS's — see §2.1.
3. **The ≈1.5 Å attribution rests on a mismatched shell pair** — see the
   caveat under the Phase 3 shell table. It may invert when rebinned.

Two defects found in the new CORRECT modules are fixed in this commit: a
leave-one-out variance omission that made the outlier threshold
multiplicity-dependent and let the error model mistake a multiplicity factor
for a σ deficiency, and a `return 0;` in `test_outlier_rejection.cpp` that made
every assertion in that file cosmetic.

The honest summary: **geometry and CORRECT are close; the residual is
mid/high-res intensity quality, though its attribution to ≈1.5 Å specifically
is not yet established.**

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

### 2.1 Like-for-like against XDS on the committed tree (2026-12-04)

Both programs on the full 2400 frames, P4, from the same `XPARM.XDS`.
PL: `remeasure_out/` on c596fe7. XDS:
`session_20261028_200001/03-integrate/xds`, `DATA_RANGE=1 2400`.

**Two conventions must be separated first.** PL's `DataQualityStats` divides
its R-factors by **Σ|I|** while its own table header — copied verbatim from
XDS — states `SUM(I(h,i))`. Where most intensities are positive the two agree;
in the weak shells, where roughly half are negative, Σ|I| ≫ ΣI and PL's
R-factors come out **far smaller than the same data on XDS's convention**
(last shell: 94.7% reported, 278.4% on XDS's definition). Every per-shell
comparison below is therefore recomputed from `correct.mtz` on the signed
denominator, in XDS's own shell limits. The recomputation reproduces PL's
published table to ≤1 point when run with Σ|I|, which is what validates it.

| Statistic | ProcessingLab | XDS | difference |
| --- | --- | --- | --- |
| Observations | 1,372,096 | 1,499,426 | −8.5% |
| Unique | 142,877 | 145,542 | −1.8% |
| Multiplicity | 9.60 | 10.30 | −7% |
| Completeness | 84.2% | 84.4% | −0.2 pts |
| Rejected | 11,506 (0.83%) | 5,370 (0.36%) | 2.3× |
| **R-meas** (each program's own convention) | **18.7%** | **14.6%** | **+4.1 pts** |
| **R-meas** (both on XDS's convention) | **19.1%** | **14.6%** | **+4.5 pts** |
| I/σ | 6.99 | 7.99 | −13% |
| CC½ | 99.7% | 99.9% | −0.2 |

**By resolution, common bins and common convention.** The gap is not uniform —
it is negligible for strong data and grows monotonically as I/σ falls:

| d_hi (Å) | PL obs | XDS obs | PL mult | XDS mult | PL R-meas | XDS R-meas | ratio | PL I/σ | XDS I/σ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3.42 | 60,905 | 94,070 | 9.62 | 14.04 | 5.5% | 5.3% | 1.04 | 33.11 | 43.32 |
| 2.44 | 156,569 | 167,912 | 13.37 | 14.23 | 9.6% | 9.1% | 1.05 | 24.82 | 27.27 |
| 1.99 | 203,853 | 212,600 | 13.21 | 14.04 | 17.2% | 16.2% | 1.06 | 14.54 | 15.90 |
| 1.73 | 232,054 | 250,597 | 13.15 | 13.99 | 31.0% | 28.6% | 1.08 | 7.68 | 8.32 |
| 1.55 | 260,633 | 280,619 | 13.02 | 13.84 | 55.6% | 49.7% | 1.12 | 3.82 | 4.10 |
| 1.41 | 250,057 | 256,336 | 10.69 | 11.47 | 94.1% | 75.7% | **1.24** | 1.74 | 1.97 |
| 1.31 | 137,959 | 158,539 | 6.16 | 6.73 | 158.8% | 104.6% | **1.52** | 0.67 | 0.87 |
| 1.22 | 61,143 | 65,177 | 3.13 | 3.37 | 271.6% | 127.1% | **2.14** | 0.25 | 0.49 |
| 1.15 | 8,998 | 13,576 | 1.41 | 1.60 | 423.0% | 127.5% | **3.32** | 0.09 | 0.42 |
| total | 1,372,171 | 1,499,426 | 9.60 | 10.30 | 19.1% | 14.6% | 1.31 | 6.98 | 7.99 |

Two distinct deficits, not one:

1. **Weak data (d < 1.55 Å).** PL's integration degrades relative to XDS
   exactly where I/σ → 0, reaching 3.3× at the edge. Out to 1.73 Å PL is
   within 8% of XDS. This localises the remaining work to background
   estimation and profile fitting at low signal, not to the geometry.
2. **The lowest-resolution shell**, where PL records only **65%** of XDS's
   observations at 3.42 Å (60,905 vs 94,070; multiplicity 9.62 vs 14.04).
   PL's own `CHI2_BY_SHELL` also reports **χ² = 151.6** in the 9.99 Å shell
   against R-meas 3.8%, which looks like a gross σ failure. **It is not** — it
   is one reflection. Reproducing the figure exactly (151.62 over 2,898
   observations) and decomposing it:

   - Of the 19 multiplicity-2 groups in that shell, **(1,1,0) alone**
     contributes χ² = 218,046, i.e. **99.95%** of the shell's total. Its two
     observations are I = −0.0 and I = 15.3 with σ ≈ 0.02 — a beamstop-shadow
     reflection at d = 41 Å where the background model collapses and emits a
     physically impossible σ.
   - Drop the doublets and the same shell gives **χ² = 1.03** over 2,860
     observations. The delivered σ in that shell are well calibrated.

   The real defect is that `reject_symmetry_outliers` has
   `min_group_size = 3`, so **multiplicity-2 groups are never screened at
   all** — a 760σ disagreement passes straight through. A pair cannot support
   leave-one-out rejection, but it can support a symmetric test
   (`|I₁−I₂| / √(σ₁²+σ₂²)`), which is what should be added.

   This does **not** distort the error model: refitting with
   `min_group_size` 2 vs 3 moves `a` by 0.0006 and mean χ² by 0.005. Nor does
   it inflate `b` — refitting the committed model on `correct.mtz` returns
   `a = 1.000, b = 0, χ² = 1.02`, confirming the applied σ are self-consistent.

**Error model.** PL fits `a = 0.914, b = 1.778e-3`; XDS uses
`a = 4.0, b = 1.0e-4`. `a` is not commensurable between them (different
`var_counting`), but the asymptotic relative error at high intensity, √(a·b),
is: **4.0% for PL against 2.0% for XDS**.

Both models are describing their own data correctly — PL's 9.99 Å R-meas is
3.8%, which matches its own 4.0% asymptote almost exactly. The conclusion is
therefore about the data, not the fit: **ProcessingLab's strongest reflections
reproduce each other to ~4%, XDS's to ~2%.** There is a factor-of-two excess
in strong-data reproducibility that no σ model can remove, and it sits at low
resolution, alongside the 35% observation deficit in the same region.

**Geometry.** Agreement is good everywhere except the beam centre:

| Parameter | ProcessingLab | XDS | difference |
| --- | --- | --- | --- |
| Cell *a* (Å) | 57.938 | 57.929 | +0.009 (+0.016%) |
| Cell *c* (Å) | 150.268 | 150.239 | +0.029 (+0.019%) |
| Distance (mm) | 199.94 | 199.896 | +0.04 |
| Beam X (px) | 2214.9 | 2193.7 | **+21.2 (+1.59 mm)** |
| Beam Y (px) | 2305.8 | 2281.4 | **+24.4 (+1.83 mm)** |
| Detector tilt | 9.42 mrad (0.54°) | 0 (identity rotation) | +0.54° |
| Detector twist | −8.44 mrad (−0.48°) | 0 | −0.48° |
| Mosaicity (°) | 0.066–0.069 | 0.0527 global | +25% |
| Spot RMS (px) | 0.41–0.51 | 0.52 | PL slightly better |

The ~21 × 24 px beam discrepancy is **not** closed, and the earlier note that
it was is wrong in a specific way: PL's beam does match `XDS.INP`'s *input*
`ORGX/ORGY` (2214.82, 2306.10) — but that is the value PL was handed. XDS
*refines away from it* by 32 px radially; PL does not move. Both then reach
the same ~0.45–0.52 px spot RMS, so this is a genuine parameter degeneracy:
**XDS buys the fit with a shifted beam and zero detector rotation, PL buys it
with the header beam and a 0.5° tilt/twist.** Positional residual cannot
distinguish them; something that breaks the correlation (two distances, or φ
centroids weighted against radial position) is needed to say which is right.

### 2.2 Trends over image number

| Parameter | PL across the sweep | XDS across the sweep |
| --- | --- | --- |
| Cell *a*, *c* | fixed (by design) | fixed (`REFINE=POSITION BEAM ORIENTATION`) |
| Tilt / twist | fixed (by design) | not refined |
| Distance | range 0.100 mm, slope −0.015 mm/1000 img | range 0.07 mm |
| Beam X | range **0.15 px** | range **2.05 px** |
| Beam Y | range **0.29 px** | range **2.30 px** |
| Mosaicity | 0.066 → 0.069 (**+4%**) | 0.058 → 0.091 (**+57%**), +0.0046°/1000 img |
| Per-frame scale | 0.73–1.37, sd 0.219 | 0.68–1.37, sd 0.234 |
| Spot RMS | 0.41–0.51 px, no trend | 0.52 px |

The frozen cell and tilt/twist are intentional — per block PL refines the
misset, beam and distance only, as XDS INTEGRATE does
(see USAGE.md, "Geometry refinement during PROCESS"). Three real trends:

1. **The per-frame scale agrees well.** Recovered from
   `correct.mtz ÷ process.mtz` per batch, PL's *K* correlates with XDS's
   per-image `SCALE` at **r = 0.917** over 2,390 frames, with matching
   amplitude (sd 0.219 vs 0.234) and the same ~1200-frame (180°) period;
   rms difference 0.0995. Both programs see the same periodic illumination /
   absorption term and both remove it. This is the one correction that is
   essentially solved.
2. **PL does not track crystal degradation.** XDS's mosaicity grows 57% across
   the sweep (0.058 → 0.091°, a textbook radiation-damage signature); PL's is
   flat at 0.066–0.069° (±2%). PL therefore uses a reflecting range that is
   too wide early and too narrow late. This is a plausible contributor to the
   weak-shell deficit in §2.1, since SIGMAR sets the integration range.
3. **PL's beam refinement is ~10× stiffer than XDS's.** XDS lets the beam
   centre wander 2.05 × 2.30 px over the sweep; PL holds it to 0.15 × 0.29 px
   despite `REFINE … BEAM`. Combined with the 21 × 24 px static offset, PL's
   beam is effectively pinned at its input value.

**R-meas versus image number cannot yet be compared directly.** XDS's
cumulative `DATA_RANGE` tables are post-scaling and flat at **14.1–14.9%**
from 1–268 through 1–2400. PL only emits *unscaled* cumulative tables during
PROCESS, and those grow **20.5% → 28.6%**; the batch scale then brings the
full sweep to 18.7%. So the comparison establishes one thing only: PL's
integration-stage disagreement grows ~8 points over the sweep and the scale
model removes ~10 points of it at full sweep. To compare the curves properly
PL needs to emit a scaled cumulative table.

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

### 3.5 Cause 4 — the reflecting-range model (Phase 3: largely fixed)

| | Pre–Phase 3 | Phase 3 (measured) | XDS |
| --- | --- | --- | --- |
| SIGMAB (beam divergence e.s.d.) | 0.0000° | **0.015°** (from spot σ) | 0.021–0.026° |
| SIGMAR (IMAGE column) | 0.1500° stale | **tracks MOSAIC** (~0.076°) | 0.045–0.057° |
| Crystal mosaicity | stalled ~0.119° | **median ~0.074°** | 0.058–0.074° |
| NEWALD per frame | 9,030–9,760 | **~4,900** | ~4,100 |
| Predictions (full sweep) | 21.8 M | **11.7 M** | — |

Phase 3 changes (thaumatin 1–2400, `SCALE ON` + `OUTLIER ON`):

1. **SIGMAB seeded from spot widths** at measurement-box time
   (`σ_px · pixel / distance`); DIVH/DIVV full-angles, IMAGE column = e.s.d.
   Rocking σφ = hypot(σ_M/ζ, σ_D).
2. **SIGMAR converges:** first AUTOSIGMA hit adopts the fit; later steps take
   70% with a ±0.25° soft cap and a 0.001° stop. Provisional MOSAIC seed is
   0.05° (not the oscillation width). IMAGE `sigmar`/`sigmab` refresh after
   each update.
3. **φ-domain retune:** prediction reach tightened from `4σ+2·osc` to
   `3σ+osc`; mosaicity-only ±3σ written to `phi_begin`/`phi_end` so
   AUTOSIGMA ζ recovery is not biased by σ_D. NEWALD 9.1k → 4.9k.
4. **Box / aperture:** first-chunk probe (not 10 frames); regional σ on a
   3×3 grid can enlarge the box; aperture is a 2D detector surface.

**Measured CORRECT R-meas** (after SCALE+OUTLIER): **19.5%** (was 21.7%
in-product Stage 4; XDS 14.6%). I/σ 7.25, CC½ 99.7%, block xy RMS ~0.44 px.

**Shell gap vs XDS** (working baseline = close-1.5Å / residual CORRECT,
identical headline; bins differ slightly — nearest shell shown):

| d_limit (PL / XDS) | PL R-meas | XDS R-meas | Δ |
| --- | ---: | ---: | ---: |
| 9.99 / — | 3.8% | — | low-res healthy |
| 3.44 / 3.42 | 5.3% | 5.3% | 0.0 |
| 2.59 / 2.44 | 8.8% | 9.1% | −0.3 |
| 2.08 / 1.99 | 15.3% | 16.2% | −0.9 |
| 1.74 / 1.73 | 27.2% | 28.6% | −1.4 |
| **1.49 / 1.55** | **53.1%** | **49.7%** | **+3.4** |
| 1.31 / 1.31 | 79.8% | 104.6% | −24.8 (weak) |
| 1.16 / 1.15 | 94.4% | 127.5% | −33.1 (weak) |
| **total** | **18.5%** | **14.6%** | **+3.9** |

(Phase 3 table had total **19.5%** / 1.49 Å **+6.6**; that is historical.)

> **Caveat — the headline row is the worst-matched pair in the table.** The
> `1.49 / 1.55` row compares PL at *higher* resolution than XDS, and R-meas
> rises very steeply there (XDS: 49.7% at 1.55 Å → 104.6% at 1.31 Å).
> Interpolating XDS to 1.49 Å gives ≈ **63%**, against PL's 53.1% — on which
> reading PL is ~10 points *ahead*, not 3.4 behind. Only the `3.44/3.42`,
> `1.74/1.73` and `1.31/1.31` rows have closely matched edges. The 1.31 and
> 1.16 Å rows are shells where XDS R-meas exceeds 100% and PL's I/σ is ≈0.1;
> their Δ is not meaningful. `compute_data_quality` takes `dmax/dmin/n_shells`
> — rebin to XDS's own limits before doing further ≈1.5 Å work.

**Phase 3 polish** (`session_20261204_phase4_polish`, with Phase 4):
EMA + asymmetric MOSAIC; SIGMAB ×1.6 → **0.024°**; regional map wired
(then still uniform 7×7). MOSAIC climbed late; NEWALD ~5.3k. Headline
**18.9%** was partly outlier-inflated (nrej **6.7%**, I/σ **12** before
error-model `a`) — before-outlier R-meas **22.9%** was *worse* than Phase 3
**21.5%**.

**Close-1.5Å tranche** (`session_20261204_close15a`):

| | Phase 3 | Phase 4 polish | Close 1.5Å | XDS |
| --- | ---: | ---: | ---: | ---: |
| R-meas (SCALE+OUTLIER) | 19.5% | 18.9% | **18.5%** | 14.6% |
| nrej | 0.91% | 6.71% | **1.08%** | — |
| I/σ after outlier | 7.25 | 12.09 | **7.45** | 7.99 |
| 1.49 Å R-meas | 56.3% | 56.2% | **53.1%** | 49.7% |
| NEWALD median | ~4.9k | ~5.3k | **~4.6k** | ~4.1k |
| SIGMAR / MOSAIC | ~0.074° | ~0.085° climb | **0.067° frozen** | 0.045–0.057° |

Diagnosis: gain floor ≥1 restores honest σ; aperture 1/f capped at 2×;
5×5 `HalfBoxMap` now **[5..7]**; `core_min_fraction` 0.02; upward MOSAIC
frozen once block xy RMS ≤0.55 for 3 blocks (here from φ≈15°). Error model
**a=1.164, b=0**, Chi² total **1.22** — **superseded**: that fit omitted the
leave-one-out mean's variance, so `a` was absorbing a multiplicity factor.
Corrected, the same fit on the Stage-1-scaled list gives **a = 0.85,
b = 1.78e-3** (see §3.6).

Early PROCESS shell-1 R-meas with few mates is noisy (~13%); post-CORRECT
shell-1 **3.8%** is healthy. **That does not retire the 8.7% floor**, though:
the identical 3.75% follows from `|z|>3` rejection alone on the *unmodified*
binary, so it is attributable to rejection rather than to Phase 3; and the
floor was defined on a 25-frame wedge, where multiplicity is too low for
mate-based rejection to operate at all.

ORGX mapping unit-tested: PL `beam_mm/pixel_mm` matches XDS.INP ORGX/ORGY
when BEAM is shared; the old ~21×24 px story was the PROCESS REEK margin,
not a beam bug.

**Residual tranche** (`session_20261204_residual`):

| | Close 1.5Å | Residual | XDS |
| --- | ---: | ---: | ---: |
| R-meas (SCALE+OUTLIER) | **18.5%** | **18.5%** | 14.6% |
| 1.49 Å R-meas | **53.1%** | **53.1%** | 49.7% |
| nrej / I/σ | 1.08% / 7.45 | 1.08% / 7.45 | — / 7.99 |
| MOSAIC freeze φ | ≈15° | **≈101°** | — |
| MOSAIC / SIGMAR | 0.067° | **0.068°** | 0.045–0.057° |
| NEWALD (late) | ~4.6k | **~4.66k** | ~4.1k |

1.49 Å covariates (close-1.5Å MTZ mates): mean FRACTIONCALC ≈ **1.00**
(frac&lt;0.5 ≈ 0%); mean rocking width ≈ **0.61°**; mean detector radius
≈ **1912 px**; mean \|IPR−I\|/\|I\| ≈ **0.43** (profile vs summation disagree
strongly). Aperture enclosed fraction on the 5×5 map sits **0.87–0.98**,
not on the 0.5 apply-cap — no floor raise.

Obs-count gap is **not** a mid-res deficit: PL total accepted ≈ **1.37 M**
vs XDS ≈ **1.50 M** (~9% fewer overall), but the 1.49/1.55 Å shell has
**more** PL obs than XDS (bins differ; PL packs more into the outer shells).
The R-meas gap is intensity quality, not missing predictions.

Profile A/B (frames 1–400, `INTENSITY PROFILE|SUMMATION`): summation
**16.5%** R-meas / I/σ **2.68** vs profile **17.0%** / **1.46** — keep
summation as stored I. CONTROL keyword `INTENSITY` selects the path;
default unchanged.

MOSAIC: upward freeze requires φ ≳ **90°** (plus good-xy or φ≥180°);
downward updates always allowed. Freeze now at φ≈101° rather than ~15°,
but SIGMAR still settles ~**0.068°** (above the soft 0.050–0.060° target);
NEWALD did not drop into the XDS ~4.1k band.

Post-sweep cell + reintegrate: after PROCESS, one Sweep-scope refine;
reintegrate only if \|Δcell\| ≥ **0.05 Å**. On thaumatin the block cell is
already **57.938 Å** (XDS 57.929); smoke run logs
`REINTEGRATE: skipped (… |Δcell|=0.014 Å; block cell already stable)`.
Gap still ≥2.5 pts, but the cell lever has nothing left to move here.

### 3.6 Cause 5 — the σ model (Phase 4: largely addressed)

`MeasurementBox` now folds detector gain into the counting variance
(`g·|peak|` + background term). CORRECT fits
`σ'² = a(σ² + b·I²)` against leave-one-out symmetry-mate scatter and
rewrites SIGI. XDS's final model for this dataset was
`σ² = 4.0 · [var_counting + 1.0e-4 · I²]`. Historical consequences
(pre–Phase 4):

- ProcessingLab reports R_exp = 3.7% in the 9.99 Å shell. XDS reports 5.3% at
  3.42 Å. ProcessingLab's σ are smaller than XDS's where the data are strong.
- Aimless, run on the ProcessingLab MTZ, reports **Chi² = 75.08** in its 9 Å
  shell. That figure is **mostly outlier-driven, not a uniform σ failure**.
  On the Stage-1-scaled list, leave-one-out mean ``(I−Ī)²/σ²`` in the inner
  shell is ~1333 with no rejection, ~1027 after a geometric cusp cut, and
  **1.43 after `|z|>3` alone** (1.44 with both). Aimless's SDCORRECTION then
  brings overall Chi² to ~0.95 on the uncleaned file, which is why scaled
  numbers look reasonable even before Stage 4.

This still makes raw R_exp a poor reference until outliers are flagged or the
σ model is broadened, and it denies any downstream weighting scheme a usable
error estimate on the uncleaned list.

### 3.7 LP conventions — **reconciled**

Public split is now explicit: `lp_factor` = physical L·P (store in MTZ);
`apply_lp_inplace` and `rotation_lp_correction` both multiply raw I by the
**correction** `1/(L·P)` (rotation form for PROCESS).
`ProcessPipeline::default_settings` sets `apply_lp = false`,
`rotation_lp = true` (same as `ControlSession`). Still-image / C API paths
that set `apply_lp` get the correction direction.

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
14.6% instead of 57.7% vs 14.6%.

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

**Post-sweep cell (residual tranche):** live Sweep refine stays off during
streaming. After PROCESS finishes, one pooled Sweep-scope refine runs; a
full reintegrate fires only if \|Δcell\| ≥ 0.05 Å. On thaumatin the block
cell already matches XDS, so reintegrate is skipped — confirming the Phase 1
note that live sweep updates were degrading geometry rather than improving
the cell.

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
   meaningless before. Now the leading remaining candidate and **next to
   ship** (leave-one-out `|z|>3`). A geometric cusp cut is **not** additive
   with this and is demoted to Phase 3.
4. ~~While here, add the **partiality unit test** flagged in §3.8~~ **done**
   (`test_partial_summation.cpp`); §3.8 ruled out.

**Expected:** full-sweep unscaled R-meas falls from 57.7% toward the
wedge-level floor. On this dataset that means roughly 57.7% → 20–25%.
**Measure:** full-sweep R-meas minus 25-frame-wedge R-meas should approach
zero.

### Phase 3 — the integration model ✓ (measured)

After Stage 1 + Stage 4 the in-product CORRECT R-meas was **21.7%**
(harness 21.5%) against XDS **14.6%**. Phase 3 shipped:

| Step | Change | Result (thaumatin 1–2400) |
| --- | --- | --- |
| 0 | E2e `SCALE ON` + `OUTLIER ON` | R-meas **21.7%** (shell-1 3.8%) |
| 1–2 | SIGMAR clamps + SIGMAB from spots | → **20.3%**; SIGMAB 0.015°; NEWALD ~8.3k |
| 3 | φ reach `3σ+osc`; mosaicity-only width | → **19.5%**; NEWALD **~4.9k**; preds 11.7 M |
| 4 | First-chunk box + 3×3 aperture grid | aperture 2D; box still 7×7 on this set |

**Phase 3 polish (same tranche as Phase 4):** EMA + asymmetric MOSAIC
steps; SIGMAB ×1.6 → 0.024°; per-spot `HalfBoxMap` at integrate time
(thaumatin still logs `3×3 half-box map [7..7 px]`); LP trap closed (§3.7).

**Measured:** R-meas **21.7% → 19.5%** (Phase 3) → **18.9%** (Phase 4,
outlier-inflated) → **18.5%** (close-1.5Å, honest σ). Gap ≈ **3.9 pts**;
1.49 Å Δ **+3.4** (was +6.5).

### Phase 4 — the error model ✓ (measured; σ honesty fixed in close-1.5Å)

Shipped on thaumatin; honest-σ follow-up in `session_20261204_close15a`:

1. **Gain in variance** with **floor ≥ 1.0** (blank estimate may not thin
   counting σ). Bg-reject still tightens when estimated gain > 1.5.
2. **Two-parameter model** after SCALE+OUTLIER. The close-1.5Å fit reported
   **a = 1.164, b = 0**, mean Chi² **1.22**, but omitted the variance of the
   leave-one-out mean, so `a` absorbed the ~`n/(n−1)` multiplicity factor and
   `b` was left with nothing to explain. Corrected: **a = 0.85,
   b = 1.78e-3** — σ is if anything slightly *conservative* after scaling and
   rejection, and an intensity-proportional term does exist. Note `b` pins at
   `b_max = 1e-2` on the un-rejected list, which the fit should report rather
   than return; and `a` is still estimated as a ratio of means against an
   unbinned objective, which is not the standard method (`critique` §D5).
3. **Chi²-by-shell** logged; mid shells ~1.0–1.3; shell-1 still hot.
4. **Polarization** 0.98 in PROCESS (unchanged).
5. **ORGX:** unit test proves PL `beam/pixel` ≡ XDS.INP ORGX when BEAM
   matches; no geometry fix required.

**Also in close-1.5Å:** aperture 1/f capped at 2×; 5×5 HalfBoxMap **[5..7]**;
`core_min_fraction` 0.02; MOSAIC upward freeze (xy RMS ≤0.55); NEWALD ~4.6k;
preds 11.1 M.

**Residual tranche (measured, no further R-meas move):** φ ≳ 90° before
upward MOSAIC freeze + always-allow downward; `INTENSITY PROFILE|SUMMATION`
A/B (keep summation); obs-by-shell shows no mid-res deficit; post-sweep
cell refine with conditional reintegrate (skipped here). Headline stays
**18.5%**; MOSAIC **0.068°** still above XDS band.

### Phase 5 — infrastructure (ongoing, start now)

1. **The suite builds and runs 89 cases in 68 s; 87 pass** (verified
   2026-12-04 on a clean build — `run_modes` and `insulin_isi` fail, see §1).
   This supersedes the earlier finding that it would not build at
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
| Rotation-axis (Lorentz/cusp) residual | 3 | **measured: 1.46% of obs, 3.4× scatter**; geometric cut ~0.8 pts / 6.8 in 9.98 Å — **largely subsumed by `|z|>3`** (additivity: +0.17 pts, shell-1 flat). Phase 3 integration note, not a CORRECT rejector |
| ~~No outlier rejection~~ **shipped (CORRECT `OUTLIER`, default ON)** | 4 ✓ | **measured on Stage-1-scaled list, post-LOO-fix: R-meas 23.74% → 21.61%** (≈**2.1 pts**); shell-1 17.91% → 3.75%; nrej **0.685%**; CC½ 99.21 → 99.57. Pre-fix figures (21.47%, nrej 0.903%) over-rejected 3,013 observations on a mis-calibrated threshold |
| Peak box sized from the wrong σ; 1D aperture correction | 3 | up to 24% position-dependent flux loss |
| ~~Reflecting range too wide; SIGMAB = 0~~ **Phase 3 ✓** | 3 ✓ | SIGMAB **0.024°**; MOSAIC **0.068°** (freeze φ≈101°); NEWALD **~4.66k**; R-meas → **18.5%** |
| ~~σ from counting statistics only~~ **Phase 4 ✓** | 4 ✓ | Gain ≥1; corrected fit **`a=0.85, b=1.78e-3`** (the reported `a=1.164, b=0` was a leave-one-out artefact); nrej **0.685%**; 1.49 Å Δ **+3.4** but see the shell-binning caveat in §3.5 |
| Mid-res intensity / profile vs sum | residual | Obs gap not mid-res; profile A/B worse I/σ; aperture not on 0.5 floor; R-meas unchanged |
| ~~Post-sweep cell + reintegrate~~ **wired** | residual ✓ | Runs after PROCESS; skipped on thaumatin (\|Δcell\|=0.014 Å) |
| Unscaled vs scaled comparison | 0 | 57.7% vs 19.4% is a reporting artefact |

Phase 1–4 + close-1.5Å + residual are measured. Headline **18.5%** (XDS
14.6%); leftover ~3.9 pts still at ≈1.5 Å (profile/flux model, not
prediction count or cell). Phase 5 CI remains non-blocking.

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
- **87 of 89 tests pass** (`ctest -j8`, 68 s, on a build verified by `make`'s
  own exit status rather than a pipe's). `run_modes` and `insulin_isi` fail;
  both are defects of the Phase 3/4 tranche, analysed in
  `doc/critique_phase3_phase4.md` §2. This replaces the earlier note that 7
  Fortran-linked tests could not build: the GCC 15.1.0 → 16.2.0 upgrade that broke the HDF5 ABI also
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
