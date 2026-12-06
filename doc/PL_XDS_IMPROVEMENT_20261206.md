# PL vs XDS improvement plan (2026-12-06)

Log-grounded comparison of a paired thaumatin run under the same
`XDS.INP`, and a ranked sequence of one-lever improvements for
ProcessingLab. Does not replace [`COMPARISON_PLAN.md`](COMPARISON_PLAN.md);
it records what this specific pair of logs shows and what to try next.

## 1. Paired-run provenance

| | XDS | ProcessingLab |
| --- | --- | --- |
| **Directory** | `~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead/xds/` | `…/xds/processing_20261206_065224/` |
| **When** | 2026-12-06 ~06:25–06:29 | Started 06:52:24, finished 07:30:49 (2305 s) |
| **Command** | `xds_par` on `XDS.INP` | `ProcessingLab run --run-mode xds --xds-inp XDS.INP` |
| **Primary logs** | `INTEGRATE.LP`, `CORRECT.LP` | `process.log`, `process.md`, `correct.log` |
| **Traces** | — | `mosaic_trace.csv`, `process_omits.csv` |
| **Output** | `XDS_ASCII.HKL` (~1.50 M accepted) | `process.mtz` / `correct.mtz` (~1.45 M integrated) |

Dataset: thaumatin Eiger 16M, `/Users/brooks/Downloads/thaumatin_9_1_master.h5`,
2400 × 0.15°, λ = 0.979499 Å, distance 200 mm, space group 75 (P4).
`XDS.INP` was written/used by both programs for the same cell, beam, and
frame range.

## 2. Metric table

| Quantity | XDS | PL | Note |
| --- | ---: | ---: | --- |
| Accepted / integrated observations | **1,499,426** | **1,452,881** integrated | PL/XDS = **0.969** |
| After PL CORRECT misfits | — | **1,402,678** | ratio vs XDS **0.935** |
| Predictions | — | **11,516,441** | ~7.9× integrate |
| IMAGE NEWALD (median) | **~3640** (late ~4110) | **~4750** (late ~4940) | PL ~**1.3×** XDS |
| Omit ledger | — | **1,046,080** | **99.8%** reason 1 (`!ok`) |
| Peak box | (profile-sized) | **9×9** SpotExtent | σ ~0.7 px; regional [5..9] |
| SIGMAB (°) | ~0.025 | **0.024** | Matched |
| Mosaicity early → trough → late (°) | **0.074 → 0.058 → 0.077** (max 0.091) | applied **0.071 → 0.066** (28 freezes); EMA → **0.077** | Schedule tracks XDS; applied freezes |
| Positional xy RMS (px) | ~0.45–0.57 | **~0.45–0.54** | Matched |
| CORRECT Rmeas total | **14.6%** | **24.1%** (unscaled) | **Not comparable** — see §2.1 |
| CORRECT I/σ total | **7.99** | **7.28** (unscaled) | Same caveat |
| Weak shell ~1.31 Å (XDS) | Rmeas 104.6%, CC½ 53%, I/σ 0.87 | PL unscaled Rmeas 122%, CC½ 77% | Need scaled merge for fair Rfree |

### 2.1 Fairness caveat (SCALE)

`process.json` reports `scaling_status: unscaled` and
`outlier_rejection_status: not_performed`. PL CORRECT on this run is a
symmetry / quality dump of raw integrated intensities. XDS CORRECT applied
`CORRECTIONS= DECAY MODULATION ABSORPTION` and reports Rmeas **14.6%**.
Do **not** treat 24.1% vs 14.6% as an integration gap. Priority 0 is to
make the comparison like-for-like (SCALE+OUTLIER on the XDS-import path,
or Aimless `native-sum` on `correct.mtz`).

### 2.2 What already looks good

- Spot-sized measurement box (9×9) and SIGMAB match XDS.
- Block positional refine stays at ~0.5 px xy RMS.
- Mosaicity EMA / Lever-B schedule ends at 0.077°, in line with XDS late
  INTEGRATE mosaicity; the applied freeze is intentional policy.
- Geometry (distance ~200 mm, beam, AXIS) is in the same band as XDS
  `GXPARM.XDS`.

## 3. Ranked improvement sequence

Standing rules (unchanged): **one lever per full 2400-frame run**; no live
Sweep / scan-varying orientation refine; stored `I` stays summation; no
re-opening the inverted cusp; no forced error-model `b`; aperture floor
≥0.5. Gate against this XDS pair and, for quality, against `pl_noa` /
`pl_cusp` in the same session where relevant. Context:
[`COMPARISON_PLAN.md`](COMPARISON_PLAN.md) (Stages 3–4), mosaicity §2.5b.

| Priority | Lever | Why (this pair of logs) | Gate |
| --- | --- | --- | --- |
| **0** | Enable SCALE+OUTLIER on the XDS-import `run` path (or always merge with Aimless `native-sum`) | This CORRECT is unscaled; XDS Rmeas includes decay/modulation/absorption | Aimless Rmeas / four-set Rfree within Stage-0 noise of prior best PL (`pl_noa` / Stage-4 cmb) vs this XDS |
| **1** | SCALE before OUTLIER on `run` (**gated PASS** on `processing_20261206_105930`) | Unscaled FLAG=4 was 3.4%; scaled product 0.31% ≈ pl_noa; Rfree matches pl_noa | FLAG≈pl_noa; obs/pl_noa≈1; no Rfree regression — **done** |
| **2** | Cut NEWALD (`2.5σ+osc`) — **gated PASS** on `processing_20261206_133738` | Was 1.31× XDS; now **1.15×**; omits −12%; Rfree flat vs scale | Median NEWALD ≤1.15× XDS; no Rfree/obs regression — **done** |
| **3** | Weak-shell profile / σ follow-through | XDS holds 1.31 Å better under scaled CORRECT; Stage 4 work exists but this run is summation+unscaled | Four-set Rfree at 1.30 Å ≤ this XDS; outer CC½ not worse than Stage-4 best |
| **4** | Detector edge / `detector_margin_px` beyond 1.5 Å | Completeness falls past 1.5 Å; plan already notes ~2% area cost from 24 px margin | Obs/completeness beyond 1.5 Å closer to XDS; no inner-shell regression |

### Priority 0 — fair CORRECT / merge

**Change:** default SCALE ON (+ OUTLIER) when `run --xds-inp` finishes
PROCESS, or document that headline Rmeas for this mode must come from
Aimless `native-sum` on `correct.mtz`, not from PL’s unscaled CORRECT
table.

**Measure:** `tools/headtohead/merge.sh` on
`processing_20261206_065224/correct.mtz` vs `XDS_ASCII.HKL`, tags
`r150` / `r130`; `dimple_sweep.sh` + `collect_rfree_noise.py`.

#### Priority 0 baseline (measured 2026-12-06)

Aimless `native-sum` / `native` + four-set DIMPLE on this pair. Notes under
`$S/notes/pl_xdsrun_20261206/`.

| | Rfree r150 mean | Rfree r130 mean | Aimless Rmeas r150 | obs to 1.5 Å |
| --- | ---: | ---: | ---: | ---: |
| **pl_xdsrun_20261206** | **0.1895** | **0.2010** | **0.215** | **1,029,812** |
| xds | 0.1919 | 0.2023 | ~0.131 (shell table) | 1,097,360 |
| pl_noa | **0.1795** | **0.1949** | **0.149** | 1,074,922 |

Paired four-set deltas:

- pl_xdsrun − xds: r150 **−0.0024 (1.0σ)**, r130 **−0.0013 (0.6σ)** — noise-flat / slightly ahead of XDS on Rfree.
- pl_xdsrun − pl_noa: r150 **+0.0100 (4.4σ)**, r130 **+0.0061 (3.4σ)** — clearly behind CONTROL `pl_noa`.

Obs ratios (`obs_ratio.py`, gate ≥0.98 every shell to 1.5 Å) — **FAIL**:

| shell (Å) | /xds | /pl_noa |
| --- | ---: | ---: |
| 20–6 | **0.818** | 0.828 |
| 6–4 | **0.736** | 0.757 |
| 4–3 | **0.784** | 0.803 |
| … | … | … |
| overall to 1.5 Å | **0.938** | 0.958 |

Worst shell is **6–4 Å** (0.736 vs XDS). Low-resolution Aimless Rmeas is
also the disaster (0.085 / 0.089 vs pl_noa 0.050 / 0.055); I/σ ~half of
`pl_noa` in the inner shells.

Omits: **1,046,080** total; **1,043,697 (99.8%)** reason 1 (`!ok`); 2,383
overlap_sum. `!ok` centroids span the detector; **58.8%** lie outside
half-diagonal from the beam (~edge-heavy, not a single hot ring).

**Verdict:** Aimless already makes Rfree comparable without PL SCALE — and
on that footing this `run --xds-inp` product **beats XDS Rfree within noise
but loses hard to `pl_noa`**, with a **low-resolution observation and
Rmeas hole**. Priority 0’s “turn on SCALE” alone will not close the gap to
`pl_noa`; next science lever is **Priority 1** (why so many `!ok`, especially
where strong low-res spots should be). Keep using Aimless/`show_stats` for
headlines; still worth enabling SCALE on the XDS-import path so PL’s own
CORRECT table is not misleading.

### Priority 1 — diagnosis (reframed) + SCALE-before-OUTLIER

#### What the Priority 0 obs hole actually was

Measuring against `process.mtz` (FLAG=0) vs `correct.mtz` (FLAG bit 4 from
OUTLIER) splits the hole cleanly. Notes under
`$S/notes/pl_xdsrun_20261206/` (`obs_ratio_process.txt`,
`classify_misses_process.txt`, `miss_geometry.txt`).

| | to 1.5 Å obs | /XDS overall | 6–4 Å /XDS | CORRECT FLAG=4 |
| --- | ---: | ---: | ---: | ---: |
| **process.mtz** (integration) | **1,079,418** | **0.984** | **0.990** | 0 |
| **correct.mtz** (after unscaled OUTLIER) | **1,029,812** | **0.938** | **0.736** | **49,733 (3.42%)** |
| pl_noa correct (SCALE then OUTLIER) | 1,074,922 | — | — | **4,419 (0.30%)** |

`process.mtz` already clears the ≥0.98 gate in every shell to 1.65 Å
(1.65–1.50 = 0.970). Low-res shells vs XDS are fine at the integrator.
CORRECT on this `run --xds-inp` product ran **OUTLIER ON with SCALE OFF**;
leave-one-out |z| against dose-/absorption-drifted group means flagged
**22.5% of the 6–3 Å shell** (18.7% of d>6). `pl_noa` CONTROL has
`SCALE ON` before the same OUTLIER and rejects an order of magnitude less.
Aimless then drops FLAG bit 4 — so the Priority 0 merge/Rmeas disaster was
**unscaled outlier flagging**, not integration `!ok`.

Proxy Aimless on `process.mtz` (`pl_xdsrun_proc`, = keep the 49.7k):
restores obs (1,079,408) but **worsens** Rmeas (0.260 vs 0.215 on
flagged `correct.mtz`) — those mates really are inconsistent until SCALE.
The fix is SCALE then OUTLIER, not OUTLIER OFF.

#### What `!ok` actually is on this pair

- Omit ledger: **1,046,080**; **99.8%** reason 1.
- Only **~10–19%** of `!ok` centres lie within a 4–8 px peak half of a
  module gap (median gap distance **58 px**). Gap-clipped boxes are real
  but not the bulk; over-prediction (NEWALD ~1.3× XDS → empty/failed
  boxes) is the larger ledger.
- Against XDS, on **process.mtz**: miss rate **4.64%** (was 7.85% on
  correct). Classes: `other_unmatched` 53%, `not_ok` 36%, `det_edge` 8%.
  Low-res (d>6 / 6–3) misses are tiny; `not_ok` that match XDS are mostly
  mid/outer shells. Match-window / ζ / cusp geometry are not the driver
  (`miss_geometry.txt`).
- `CONTROL GAPFIT` (profile-only for clipped boxes, default OFF) remains
  the right **future** `!ok`/gap lever — not Lever A (`n_peak==0`). It does
  not fix the Priority 0 obs gate.

#### Lever taken (one change)

1. **`run` injects `SCALE ON` + `OUTLIER ON`** before PROCESS/CORRECT
   (`ipmosflm_main.cpp`), matching `pl_noa` and Priority 0’s unfinished
   code change. Aimless `native-sum` / ONLYMERGE does not re-scale.
2. **CORRECT skips OUTLIER when SCALE is OFF** (`ControlSession.cpp`), so
   a script that sets OUTLIER alone cannot repeat the unscaled cull.

#### Priority 1 gate (measured 2026-12-06)

Full `run --xds-inp` with the SCALE-injected binary:
`$S/xds/processing_20261206_105930/` (tag **pl_xdsrun_scale**). Notes under
`$S/notes/pl_xdsrun_scale/`. CONTROL has `SCALE ON` / `OUTLIER ON`; log shows
`BATCH SCALING: 2400 frames…` then `OUTLIER REJECTION: … rejected 4472
(0.31%)` — no skip line.

| | FLAG=4 | Aimless Rmeas r150 | Rfree r150 mean | Rfree r130 mean | obs→1.5 Å |
| --- | ---: | ---: | ---: | ---: | ---: |
| **pl_xdsrun_scale** | **4472 (0.31%)** | **0.150** | **0.1792** | **0.1930** | **1,075,007** |
| pl_noa | 4419 (0.30%) | 0.149 | 0.1795 | 0.1949 | 1,074,922 |
| pl_xdsrun_20261206 (unscaled OUTLIER) | 49733 (3.42%) | 0.215 | 0.1895 | 0.2010 | 1,029,812 |
| xds | — | ~0.131 | 0.1919 | 0.2023 | 1,097,360 |

- FLAG shell profile matches pl_noa (6–3 Å **1.6%** vs unscaled **22.5%**).
- obs / pl_noa = **1.000** every shell; overall /XDS = **0.980**. Strict
  ≥0.98 every shell vs XDS still fails 6–4 (0.970), 4–3 (0.977), 1.65–1.50
  (0.970) — the **same residual deficit as pl_noa**, not a SCALE miss.
- Rfree vs pl_noa: r150 **−0.0003**, r130 **−0.0019** (noise-flat / slightly
  ahead). vs unscaled xdsrun: r150 **−0.0103**.

**Verdict: PASS.** SCALE-before-OUTLIER closes the Priority 0 hole to
`pl_noa`. Residual ~2% obs vs XDS and the 1.04 M `!ok` ledger are unchanged
(CORRECT-only lever). Next science lever is Priority 2 (NEWALD).

### Priority 2 — NEWALD

#### Baseline on the gated scaled product

From `processing_20261206_105930` IMAGE tables vs XDS `INTEGRATE.LP`
(first table per frame; `$S/notes/pl_xdsrun_scale/newald_vs_xds.txt`):

| | median NEWALD | early 1–25 | late 2376–2400 |
| --- | ---: | ---: | ---: |
| **PL** | **4754** | 4934 | 5087 |
| **XDS** | **3640** | 3824 | 3991 |
| PL/XDS | **1.31** | 1.29 | 1.27 |

`WIDEN_EWALD= OFF` on this run; mosaicity EMA / applied still track XDS
(~0.07°). Omits unchanged at **1,046,080** (99.8% `!ok`) — over-prediction
still feeds empty/failed boxes.

Already tried and retired: ±4σ+osc skirts (preds 11 M→14 M, integrated
flat; extras all `!ok`). Reach today is `3σ + osc` in
`ReflectionPredictor.cpp`.

#### Lever + gate (measured 2026-12-06)

**Change:** `ReflectionPredictor.cpp` φ reach `3.0*sigma+osc` →
`2.5*sigma+osc` (AUTOSIGMA `phi_begin/end` still ±3σ_M). Product:
`$S/xds/processing_20261206_133738/` (tag **pl_xdsrun_reach25**). Notes:
`$S/notes/pl_xdsrun_reach25/`.

| | median NEWALD | /XDS | omits (!ok) | Rmeas r150 | Rfree r150 | Rfree r130 | obs/scale |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **reach25** | **4188** | **1.151** | **914k** | **0.149** | **0.1792** | **0.1928** | **0.9997** |
| scale (3σ) | 4754 | 1.306 | 1044k | 0.150 | 0.1792 | 0.1930 | — |
| XDS | 3640 | 1 | — | ~0.131 | 0.1919 | 0.2023 | — |

Early 1–25 NEWALD 4368 (was 4934; XDS 3824) — no jump. Obs vs pl_noa
0.9997; Rfree identical to scale at r150, −0.0002 at r130.

**Verdict: PASS** (NEWALD on the 1.15× wire; quality flat). Residual ~0.15×
NEWALD and ~0.9 M `!ok` remain; next sequence item is Priority 3 (weak
shells / merge profile), not further reach cuts unless a later run needs
them. `GAPFIT` still deferred.

### Priority 3 — weak shells

Stage 4 already moved Rfree ahead of DIALS/Mosflm/XDS on earlier variants
(`COMPARISON_PLAN` §2.6). Re-verify on **this** binary after Priority 0
so outer-shell gaps are not confounded with missing SCALE. Prefer profile
at **merge** (`scale-cmb` / Aimless), not changing stored `I`.

### Priority 4 — edge coverage

Only after 1–3. Margin and high-angle completeness are secondary to
`!ok` and fair scaling.

## 4. Non-goals

- Live Sweep / scan-varying **orientation** refine (DIALS-style).
- Switching default stored intensity to profile.
- Re-introducing inverted `exclude_cusp` (zero-layer cull).
- Stacking multiple levers in one 2400-frame run.
- Widening soft CTest gates to hide scale or recall regressions.

## 5. Next measurement recipe

```bash
S=~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead
PL=$S/xds/processing_20261206_133738   # gated 2.5σ reach product
T=processing-lab/tools/headtohead

$T/merge.sh $S pl_xdsrun_reach25 r150 "HKLIN $PL/correct.mtz" native-sum 1.50 19.7
$T/merge.sh $S pl_xdsrun_reach25 r130 "HKLIN $PL/correct.mtz" native-sum 1.30 19.7
$T/dimple_sweep.sh $S pl_xdsrun_reach25 r150
$T/dimple_sweep.sh $S pl_xdsrun_reach25 r130
/Applications/ccp4-9/bin/ccp4-python $T/collect_rfree_noise.py $S \
  --names pl_xdsrun_reach25 pl_xdsrun_scale pl_noa xds --tags r150 r130
```

**Priority 0–2 done.** Best product: `processing_20261206_133738`
(`pl_xdsrun_reach25`). Notes in `$S/notes/pl_xdsrun_reach25/`. Next:
Priority 3 (weak-shell / merge profile follow-through at 1.30 Å); `GAPFIT`
only if a later obs/gap diagnosis warrants it.

Plot mosaicity anytime with
`tools/headtohead/plot_mosaic_trace.py --pl-csv $PL/mosaic_trace.csv --xds-lp $S/xds/INTEGRATE.LP`.

## 6. Success criteria for the sequence

1. Headline Rmeas/Rfree comparisons use **scaled** PL (or Aimless), never
   this run’s unscaled CORRECT table against XDS CORRECT.
2. Obs ratio to 1.5 Å ≥ 0.98 without bringing back Lever A’s quality loss.
3. NEWALD within ~15% of XDS without Rfree regression.
4. 1.30 Å four-set Rfree no worse than Stage-4 best and competitive with
   this XDS merge.
