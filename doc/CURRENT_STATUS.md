# ProcessingLab — current status and critique

**Date:** 2026-12-05
**Repository state:** `fix/sweep-refinement-residual-gate`
**Head-to-head:** `doc/COMPARISON_PLAN.md` Stages 0–3 on
`session_20261204_headtohead`. Stage 2 cleared (`pl_lpfloor`: post-LP σ
floor; Rfree mean 0.1797 / 0.1951). Stage 3 partial: `!ok` mask policy
→ PL/XDS 0.937→0.967 (`pl_s3ok`); 0.98 shell gate not met (remaining
misses mostly unpredicted). Scan-varying mosaicity: Lever A (unfreeze)
failed R-meas gate; Lever B (block-local EMA schedule for prediction,
freeze kept) is in tree — Rfree/R-meas headline-neutral vs `pl_s3ok`
(§2.5b). Stage 4 next for the 1.30 Å Rfree/CC½ gap. Dec 6 paired
XDS/`run --xds-inp` logs and ranked next levers:
`doc/PL_XDS_IMPROVEMENT_20261206.md`.
**Review:** `doc/critique_phase3_phase4.md` — independent review of the
Phase 3/4 tranche (build/test state, two blocking defects, measured before/after)
**Reference dataset:** thaumatin, Eiger 16M, 2400 × 0.15°, λ = 0.9795 Å, 200 mm
**Evidence:** `~/Downloads/thaumatin_9_1-processinglab/session_20261029_055715` (ProcessingLab),
`session_20261028_200001/03-integrate/xds` (XDS control),
`session_20261028_200413/04-ccp4` (ProcessingLab + Pointless/Aimless),
`session_20261204_phase3_phidomain` (Phase 3),
`session_20261204_phase4_polish` (Phase 3 polish + Phase 4),
`session_20261204_close15a` (honest σ + mid-res levers),
`session_20261204_residual` (MOSAIC φ≥90 freeze, profile A/B, post-sweep cell),
`session_20261204_weakdose_final` (dose/SIGMA_XY A/Bs + scaled cumulative),
`session_20261204_ringmask` (DEFPIX inner-shadow, radius-stratified Global, spindle axis, profile σ),
`session_20261204_headtohead` (four-program DIMPLE comparison)

---

## 1. Verdict

ProcessingLab is a credible, well-structured spot-finding, indexing and
integration engine. ~33 kLOC of C++20 across `processing-lab/src`, 80 test
files / 89 registered CTest cases (**89/89**), real provenance tracking, and a working
XDS/Xia2/MOSFLM interoperability layer. Indexing is in good shape: the
reference sweep indexes to tP with the correct cell, and block-level geometry
refinement reaches 0.45–0.5 px positional RMS, which is as good as XDS's
0.45–0.57 px.

Phases 1–4, close-1.5Å, residual, weak-dose diagnostics, and the ring-mask /
edge-geometry tranche are in. Headline SCALE+OUTLIER R-meas on the current
tree is **17.5%** after rejection (**18.8%** before, `nrej` **9,591 =
0.68%**) against XDS **14.6%** — a gap of **2.9 pts**, like-for-like on
signed ΣI. The previously quoted 19.3% was the weak-dose baseline before
DEFPIX stopped masking the ice-ring band and Global refine gained a spindle
axis.

The per-shell comparison in §2.1 relocates the remaining gap: PL is within
**2–6%** of XDS out to 1.73 Å and degrades to **1.4×** at 1.31 Å and **2.7×**
at the edge. The 4.5–3.42 Å observation hole is closed (PL/XDS 0.92–0.93).
The per-frame scale is effectively solved (r = 0.917 against XDS's per-image
SCALE, §2.2). What remains is weak-data integration (matched I ratio still
falls from 1.36 at 1.55 Å to 0.80 at 1.22 Å) and a mosaicity that does not
grow with dose while XDS's grows 57%.

**Reviewed 2026-12-04 — qualifications on the above**
(`doc/critique_phase3_phase4.md`):

1. **`insulin_isi` passes again.** The ~5× I deficit vs F77 was a too-small
   MEAS peak box (SEPARATION → 7×7; spot wings in the bg plane), not LP
   polarity. `ProcessPipeline::run` now sizes the peak from `SpotExtent`
   when `peak_half` is unset (insulin → ~13×13; `med_ratio` ~0.35).
   `run_modes` emits the AUTOSIGMA-refined mosaicity when the previous run
   stored one, the 0.05° seed otherwise.
2. **Headline on signed-ΣI (XDS convention): 17.5%.** Full 2400 frames
   (`session_20261204_ringmask/03-integrate-full`): **after 17.5%**,
   **before 18.8%**, `nrej` **9,591 (0.68%)**, I/σ **8.18**, CC½ 99.8%,
   MOSAIC freeze **0.060°** at φ≈109°, AXIS **3.49/−0.90 mrad**. Gap to
   XDS **2.9 pts**, like-for-like. Compare-tool output is
   `03-integrate-full/compare_xds_obs.txt`.

   - LOO variance fix, D11 (ΣI denom), D12 (mult-2 screen) as before.
   - **`SCALED_CUMULATIVE_RMEAS`** now emits after SCALE+OUTLIER (image 1
     23.9%, final **17.5%** over 2400 images) for comparison with XDS’s
     flat 14.1–14.9% DATA_RANGE curve.
3. **Weak-data / dose-mosaic A/Bs.** The only clean early A/B is the
   post-φ=180 dose rise 0.068→0.075°: headline-neutral (19.3% both;
   NEWALD slightly higher). Head-to-head scan-varying follow-up
   (`COMPARISON_PLAN` §2.5b, `notes/mosaic_scanvary/`): unfreezing
   upward MOSAIC tracked XDS late rise but failed the R-meas gate;
   Lever B keeps the freeze for applied MOSAIC and feeds prediction from
   a φ-step EMA schedule — Rfree 0.0σ vs `pl_s3ok`, R-meas matched.
   Freeze-only applied policy + schedule kept; SIGMA_XY apply and the
   radial residual term remain removed.

Two defects found in the new CORRECT modules are fixed in this commit: a
leave-one-out variance omission that made the outlier threshold
multiplicity-dependent and let the error model mistake a multiplicity factor
for a σ deficiency, and a `return 0;` in `test_outlier_rejection.cpp` that made
every assertion in that file cosmetic.

The honest summary: **CORRECT is close; the ice-ring mask is closed; weak
shells still dominate the leftover 2.9 pts.** DEFPIX no longer shades the
4.2–3.5 Å band (0% Shaded at r = 620–760 px). Predicted-minus-observed rms
against XDS XOBS is 0.28 px beyond 3.42 Å, 0.79 px at 1.73 Å (gate 0.8)
and 1.42 px at 1.55 Å. Profile-fit σ (`max(k_fit, 0)`) keeps
`SIGIPR < 0.25·SIGI` under 1% through 1.41 Å; IPR χ² and the IPR/I scale
are still not usable as a stored intensity.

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

### 2.1 Like-for-like against XDS on the current tree (2026-12-04)

Both programs on the full 2400 frames, P4. PL:
`session_20261204_ringmask/03-integrate-full` (DEFPIX inner-shadow, radius-
stratified Global, spindle axis, `max(k_fit,0)`). XDS:
`session_20261028_200001/03-integrate/xds`, `DATA_RANGE=1 2400`.

**A convention mismatch had to be fixed first (D11).** PL's
`DataQualityStats` divided its R-factors by **Σ|I|** while its own table
header — copied verbatim from XDS — states `SUM(I(h,i))`. Where most
intensities are positive the two agree; in the weak shells, where roughly half
are negative, Σ|I| ≫ ΣI and PL's R-factors came out **far smaller than the
same data on XDS's convention** — the 1.16 Å shell read 94.7% where the signed
denominator gives 281.2%. Every PL-vs-XDS high-resolution comparison in this
repository was affected and all of them flattered PL. `finalize_shell` now
accumulates the signed sum, and reports the existing −99.9 sentinel where it
is non-positive. The figures below are on that convention on both sides.

| Statistic | ProcessingLab | XDS | difference |
| --- | --- | --- | --- |
| Observations | 1,399,552 | 1,499,426 | −6.7% |
| Unique | 143,331 | 145,542 | −1.5% |
| Completeness | 84.5% | 84.4% | +0.1 pts |
| Rejected | 9,591 (0.68%) | 5,370 (0.36%) | 1.8× |
| **R-meas** | **17.5%** | **14.6%** | **+2.9 pts** |
| R_obs | 16.7% | 14.0% | +2.7 pts |
| I/σ | 8.18 | 7.99 | +2% |
| CC½ | 99.8% | 99.9% | −0.1 |

**By resolution, common bins and common convention.** The gap is not uniform —
it is negligible for strong data and grows monotonically as I/σ falls:

| d_hi (Å) | PL obs | XDS obs | PL/XDS | PL R-meas | XDS R-meas | ratio | Rm(IPR) | tinyσ% |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3.42 | 87,179 | 94,070 | 0.93 | 5.4% | 5.3% | 1.02 | 11.8% | 0.04 |
| 2.44 | 157,336 | 167,912 | 0.94 | 9.5% | 9.1% | 1.04 | 13.4% | 0.01 |
| 1.99 | 204,416 | 212,600 | 0.96 | 17.0% | 16.2% | 1.05 | 21.3% | 0.02 |
| 1.73 | 232,400 | 250,597 | 0.93 | 30.4% | 28.6% | 1.06 | 32.3% | 0.03 |
| 1.55 | 260,715 | 280,619 | 0.93 | 54.1% | 49.7% | 1.09 | 53.1% | 0.14 |
| 1.41 | 249,917 | 256,336 | 0.98 | 90.2% | 75.7% | **1.19** | 85.1% | 0.72 |
| 1.31 | 137,636 | 158,539 | 0.87 | 146.7% | 104.6% | **1.40** | 145.5% | 5.58 |
| 1.22 | 61,036 | 65,177 | 0.94 | 232.9% | 127.1% | **1.83** | 241.2% | 11.45 |
| 1.15 | 8,944 | 13,576 | 0.66 | 349.0% | 127.5% | **2.74** | 401.6% | 19.89 |
| total | 1,399,579 | 1,499,426 | 0.93 | 17.31% | 14.6% | 1.19 | 19.43% | — |

(Recomputed from `correct.mtz` in XDS's shell limits, `compare_xds_obs.py`.
The total, 17.31%, differs from the 17.5% PL prints only by that rebinning.
`tinyσ%` is the fraction of observations with `SIGIPR < 0.25·SIGI`.)

Two distinct deficits, re-measured after this tranche:

1. **Weak data (d < 1.55 Å).** PL's integration still degrades relative to
   XDS where I/σ → 0, now **1.19×** at 1.41 Å (was 1.24), **1.40×** at
   1.31 Å (was 1.52) and **2.74×** at the edge (was 3.32). Out to 1.73 Å
   PL is within 6% of XDS. Predicted-minus-observed rms against XDS XOBS:
   0.28 px beyond 3.42 Å, 0.50 px at 1.99 Å, **0.79 px at 1.73 Å** (gate
   0.8; was 1.29), 1.42 px at 1.55 Å (was 2.2). Quadrant dy at 1.73 Å is
   still ±0.5 px. Matched ΣI(PL)/ΣI(XDS) is **1.36 at 1.55 Å falling to
   0.80 at 1.22 Å** — not flat within 10%. Global refine now includes the
   spindle axis (applied **3.49 / −0.90 mrad**); XDS's ROTATION_AXIS is
   5.8 and 6.9 mrad off +X in its own frame.
2. **The 4.5–3.42 Å ice-ring band is closed.** PL/XDS observation ratio is
   **0.93 / 0.92** in 4.5–3.90 and 3.90–3.42 Å (was 0.43–0.50). The 3.42 Å
   XDS-shell count is 87,179 vs XDS 94,070 (was 60,847). R-meas of that
   shell is **5.4%** (gate 6%; XDS 5.3%). Cause: DEFPIX substituted the
   median of a bright ice ring as `expected` for every inner ring, then
   seeded halo from that shade. Expected-ring substitution now walks
   outward only while rings are contiguous with the beam.

3. **Profile-fit σ.** `var_k_peak` uses `max(k_fit, 0)` so a negative
   fluctuation cannot drive the variance to the 1e-6 floor. On signed ΣI,
   `Rm(I)` beats `Rm(IPR)` in every shell through 1.73 Å (5.4 vs 11.8 at
   3.42 Å); they meet around 1.55 Å. `tinyσ%` is under 1% through 1.41 Å
   and 5.6–20% at 1.31–1.15 Å. IPR χ² is 7.0 at 3.42 Å and 1.45 at 1.73 Å
   — not 0.8–1.5 per shell. Stored intensity stays summation.

   PL's own `CHI2_BY_SHELL` on the previous tree reported **χ² = 151.6** in the 9.99 Å shell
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

   The defect was that `reject_symmetry_outliers` had `min_group_size = 3`,
   so **multiplicity-2 groups were never screened at all** — a 760σ
   disagreement passed straight through. A pair cannot support leave-one-out
   (dropping one member leaves a singleton no later pass can check), but it
   can support the symmetric test `|I₁−I₂| / √(σ₁²+σ₂²)`, flagging both
   members since nothing in the group says which one is wrong. **Fixed as
   D12** (`screen_pairs`, default on).

   **The measured effect is larger than expected, and in a place I had
   ruled out.** Of 12,949 multiplicity-2 groups dataset-wide the test fires on
   just **29** (58 observations, 0.004% of the data). R-meas does not move.
   But:

   - `CHI2_BY_SHELL` becomes readable for the first time. The 9.99 Å shell
     goes **151.6 → 1.64**, and the whole column is now 0.80–1.69 with a total
     of 1.10. Before the fix one reflection made the diagnostic useless.
   - The fitted **`b` collapses to zero**: `a = 0.914, b = 1.778e-3` becomes
     `a = 1.062, b = 0`. Those 58 observations were generating PL's entire
     intensity-proportional σ term. Batch scaling is byte-identical between
     the two runs and D11 does not touch `fit_error_model`, so the 58
     flagged observations (1,364,970 → 1,364,912 in the fit) are the only
     changed input — the attribution is direct.

   > **Correction.** An earlier version of this section said the doublets did
   > **not** inflate `b`, on the evidence that refitting the model on
   > `correct.mtz` returns `b = 0`. That test was circular: `correct.mtz`
   > holds σ that already have `b` folded in, so it could not have detected
   > the effect. The run above is the valid test, and it says the opposite.

   **Superseded on the current tree — the cause was DEFPIX, not the missing
   pair test.** Re-measured on 702888a (COMPARISON_PLAN Stage 0 item 3), the
   pair test screens 12,519 multiplicity-2 groups and flags **zero**. The
   9.99 Å shell's χ² is **1.60** with nothing rejected there, and the error
   model still fits `b = 0` (`a = 1.069`, mean χ² 0.92). So:

   - The (1,1,0) beamstop doublet that carried 99.95% of the inner shell's
     χ² **no longer exists as a pathology**. The DEFPIX inner-shadow fix
     changed which pixels near the beamstop are trusted, and that removed
     it at source.
   - Those 29 pairs were therefore a *symptom* of the DEFPIX defect, not an
     independent one, and the `b = 1.778e-3` they drove was a second-order
     consequence of the same thing. The two fixes were measured on different
     trees and only one of them was load-bearing.
   - **D12's measured effect on the current tree is nil.** It remains worth
     keeping as a safeguard — a 318σ doublet should not be able to ship
     unexamined, and nothing else in CORRECT would catch one — but it should
     not be credited with the χ² or the `b` improvement. The DEFPIX fix gets
     both.

**Error model.** With the doublets screened, PL fits **`a = 1.062, b = 0`**,
mean χ² **0.92**. XDS uses `a = 4.0, b = 1.0e-4`; `a` is not commensurable
between them (different `var_counting` definitions).

This closes a loop that ran through three wrong answers:

| Fit | `a` | `b` | why it was wrong |
| --- | --- | --- | --- |
| close-1.5Å (Grok) | 1.164 | 0 | omitted the LOO mean's variance, so `a` absorbed a multiplicity factor |
| after the LOO fix | 0.914 | 1.778e-3 | `b` was driven by 29 unscreened doublets, themselves a DEFPIX artefact |
| after LOO + D12 | 1.062 | 0 | measured before the ring-mask fix |
| current tree (702888a) | **1.069** | **0** | D12 flags nothing here; DEFPIX had removed the cause |

The LOO fix is vindicated quantitatively: at the dataset's mean multiplicity
of ~10 it should divide `a` by about `n/(n−1)` ≈ 1.11, and 1.164 / 1.11 =
1.05 against the 1.062 measured. And Grok's `b = 0` turns out to have been
the right answer, reached with an estimator that could not have justified it.
**PL's σ need no intensity-proportional term at all** once 58 pathological
observations are removed — which also retires the "PL's strongest reflections
are twice as noisy as XDS's" reading of the previous fit.

**Geometry.** Direct beam agrees with XDS to about 0.1 px once `ORGX/ORGY`
is read as the detector-normal foot (XDS GXPARM 2193.7, 2281.4 plus the
refined incident-beam direction lands at ~2215.9, 2306.8; PL 2214.95,
2305.66). The "21 × 24 px beam discrepancy" was a parameterisation
difference, not a degeneracy, and is retired. Cell, distance and
low-radius spot RMS still agree:

| Parameter | ProcessingLab | XDS | difference |
| --- | --- | --- | --- |
| Cell *a* (Å) | 57.949 | 57.929 | +0.020 (+0.035%) |
| Cell *c* (Å) | 150.313 | 150.239 | +0.074 (+0.049%) |
| Distance (mm) | 199.96 | 199.896 | +0.06 |
| Beam X (px, direct) | 2214.95 | ~2215.9 | −1.0 (indexing origin) |
| Beam Y (px, direct) | 2305.65 | ~2306.8 | −1.1 (indexing origin) |
| Detector tilt | 9.36 mrad (0.54°) | 0 (identity rotation) | +0.54° |
| Detector twist | −8.55 mrad (−0.49°) | 0 | −0.49° |
| Spindle axis (mrad, n≈(1, ay, az)) | 3.49 / −0.90 | 5.8 / −6.9 (XDS frame) | different frames |
| Mosaicity (°) | 0.060 (freeze φ≈109°) | 0.0527 global | +14% |
| Spot RMS (px), strong / inner | 0.35–0.54 | 0.52 | comparable |

High-radius predictions against XDS XOBS: 0.28 px beyond 3.42 Å, 0.50 px
at 1.99 Å, **0.79 px at 1.73 Å**, 1.42 px at 1.55 Å (XDS's own XCAL−XOBS
0.34–0.81 px). Global refine now draws equal counts per radius band and
refines the spindle-axis direction; block refine still holds tilt, twist
and the axis.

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
full sweep to 19.3%. So the comparison establishes one thing only: PL's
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
Corrected for that, and with multiplicity-2 groups screened (D12), the fit
on the full sweep gives **a = 1.062, b = 0**, mean χ² 0.92 — so `b = 0` was
right after all, though not for the reason originally given (see §3.6).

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
   `b` was left with nothing to explain. The LOO fix alone gave
   **a = 0.914, b = 1.778e-3**, but that `b` was an artefact of 29
   unscreened multiplicity-2 groups — which were themselves a DEFPIX
   inner-shadow artefact (§2.1). On the current tree the fit settles at
   **a = 1.069, b = 0**, mean χ² **0.92**, with the pair test flagging
   nothing. So σ is slightly *conservative*
   after scaling and rejection and needs **no** intensity-proportional term
   on this dataset. χ² by shell is now 0.80–1.69 (total 1.10) and readable;
   it was dominated by a single reflection before D12. Still open: `a` is
   estimated as a ratio of means against an unbinned objective, which is not
   the standard method (`critique` §D5).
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
cell refine with conditional reintegrate (skipped here). Headline **18.5%**
on Σ|I|; MOSAIC **0.068°** still above XDS band.

**Weak-data / dose tranche** (`session_20261204_weakdose_final`): scaled
cumulative diagnostic; freeze policy retained after the only clean A/B
(post-φ=180 rise) was headline-neutral (see §1). That run's headline was
**19.3%** on signed ΣI.

**Ring-mask / edge-geometry tranche** (`session_20261204_ringmask`):
DEFPIX inner-shadow (ice-ring obs ratio 0.43–0.50 → **0.92–0.93**; 3.42 Å
R-meas **5.4%**); radius-stratified Global + spindle axis (1.73 Å
pred−obs rms 1.29 → **0.79 px**); `max(k_fit, 0)` in profile variance
(`tinyσ%` < 1% through 1.41 Å; IPR χ² still 7 at 3.42 Å, so stored
intensity stays summation). Headline **19.3% → 17.5%**. `ctest` **89/89**
(`insulin_isi` fixed: SpotExtent peak box; see §1).

### Phase 5 — infrastructure (ongoing, start now)

1. **The suite builds.** `ctest` on this tree is **89/89**. `insulin_isi`
   passes after SpotExtent peak sizing in `ProcessPipeline` (see §1).
   `run_modes` emits the stored mosaicity rather than a literal
   `MOSAIC 0.05`. That 87 of 89 once passed supersedes the earlier
   finding that the suite would not build at all: that was three separate
   environment faults, not a code problem. The Xcode licence had not been
   accepted; then once it was, 7
   Fortran-linked targets failed to *build* because Homebrew GCC 15.1.0
   passed `-mmacosx-version-min=18.0`, which Apple clang 21 rejects on
   macOS 27.2.1. The GCC 15.1.0 → 16.2.0 upgrade removed that flag
   mismatch.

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
| ~~σ from counting statistics only~~ **Phase 4 ✓** | 4 ✓ | Gain ≥1; final fit **`a=1.069, b=0`**, mean χ² **0.92** on the current tree. The route there: `a=1.164, b=0` (LOO-variance artefact in `a`) → `a=0.914, b=1.778e-3` (`b` driven by 29 doublets that were a DEFPIX artefact) → `b=0` again once DEFPIX was fixed. No intensity-proportional σ term is needed on this data |
| Mid-res intensity / profile vs sum | residual | Obs gap not mid-res; profile A/B worse I/σ; aperture not on 0.5 floor; R-meas unchanged |
| ~~Post-sweep cell + reintegrate~~ **wired** | residual ✓ | Runs after PROCESS; skipped on thaumatin (\|Δcell\|=0.014 Å) |
| Dose-MOSAIC / SIGMA_XY→box / radial beam | weakdose | Only clean A/B (post-φ=180 rise) was headline-neutral. v1–v3 23–28% regressions were confounded. Freeze-only kept; SIGMA_XY apply and radial residual removed |
| ~~DEFPIX ice-ring over-mask~~ **fixed** | ringmask ✓ | Expected-ring `outer` only while contiguous with the beam. Mask at r 620–760 px 50–91% → **0%**. 4.5–3.42 Å PL/XDS obs **0.92–0.93**. 3.42 Å R-meas **5.4%** |
| High-radius prediction | ringmask ✓ | Radius-stratified Global + spindle axis 3.49/−0.90 mrad. Pred−obs vs XDS XOBS at 1.73 Å **0.79 px** (was 1.29). Matched I still falls 1.36 → 0.80 from 1.55 to 1.22 Å |
| Profile-fit σ floor | ringmask | `max(k_fit, 0)` in `var_k_peak`. `tinyσ%` < 1% through 1.41 Å; still 5.6–20% at 1.31–1.15 Å. IPR χ² 7 at 3.42 Å. Stored intensity stays summation |
| Unscaled vs scaled comparison | 0 | 57.7% vs 19.4% is a reporting artefact |

Phase 1–4 + close-1.5Å + residual + weak-dose diagnostics + ring-mask /
edge-geometry are measured. Headline **17.5%** against XDS **14.6%** on
signed ΣI (D11); leftover **2.9 pts** in weak shells. Dose-tracking MOSAIC
and live SIGMA_XY→box remain open but need a formulation that does not
inflate NEWALD or half-boxes. Phase 5 CI remains non-blocking.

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
- **Test count is `ctest` 89/89 on this tree.** `insulin_isi` passes
  (SpotExtent peak box; was ~5× low on SEPARATION-only 7×7). `run_modes`
  asserts the previous run's stored mosaicity, not a literal `MOSAIC 0.05`.
  `positional_refinement` recovers a synthetic 6/−7 mrad spindle axis and
  still covers the Phase 1 residual gate. This replaces the earlier note
  that 7 Fortran-linked tests could not build: the GCC 15.1.0 → 16.2.0
  upgrade that broke the HDF5 ABI also fixed the
  `-mmacosx-version-min=18.0` flag mismatch that was blocking them.
  `hdf5_reader`, `cbf_image_reader`, `smv_image_reader`, `image_io` and
  `integrationlab` pass.
- **§3.8 (partiality double-counting) is ruled out**, by brace-structure
  analysis, call-site inspection and an end-to-end `PARTIALSCALE ON`/`OFF` A/B
  that produced byte-identical MTZs. The 8.7% low-resolution floor it was
  offered to explain is therefore still unexplained.
- The quantitative attributions in §5 are order-of-magnitude estimates
  derived from the measured scale distribution and the wedge-vs-sweep split.
  They are good enough to rank the work; they are not a budget.
