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
| **2** | Cut NEWALD (`2.5σ` then **`2.0σ+osc`**) — **PASS** | 3σ→2.5σ→**2.0σ**: NEWALD **1.014×** XDS on `processing_20261206_174847` | ≤1.15× then ≤1.10×; no Rfree/obs regression — **done** |
| **3** | Weak-shell profile at merge (`scale-cmb`) — **PASS** | On reach25, cmb Rfree r130 **0.1878** vs XDS 0.2023; outer CC½ 0.440 (= Stage-4 cmb) | Rfree@1.30 ≤ XDS; outer CC½ ≥ Stage-4 — **done** |
| **4** | Detector edge / `detector_margin_px` — **closed, no PROCESS change** | Unique compl already 98.1 vs 98.5%; `det_edge` only ~5.4k of ~25k beyond-1.5 miss; Rfree already ≪ XDS | Not worth margin lever — **done** |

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

### Priority 3 — weak shells (merge profile)

**No PROCESS change.** Same gated product
`processing_20261206_133738`; lever is Aimless merge mode only (stored `I`
stays summation). Notes: `$S/notes/pl_xdsrun_p3/`.

| merge (reach25 MTZ) | Rmeas r130 | outer CC½@1.30 | Rfree r150 | Rfree r130 |
| --- | ---: | ---: | ---: | ---: |
| **scale-cmb** | **0.168** | **0.440** | **0.1763** | **0.1878** |
| native-sum | 0.173 | 0.404 | 0.1792 | 0.1928 |
| native-pro | 0.216 | 0.441 | — | — |
| xds (native) | 0.150 | 0.483 | 0.1919 | 0.2023 |
| pl_noa (native-sum) | 0.173 | 0.392 | 0.1795 | 0.1949 |

- cmb − native-sum: r150 **−0.0029 (~1σ)**, r130 **−0.0050 (~2.5σ)**.
- cmb − xds r130: **−0.0145** — clears “≤ this XDS” by a wide margin.
- Outer CC½ 0.440 matches Stage-4 `scale-cmb` and beats native-sum 0.404;
  still below XDS 0.483 (CC½ half retired as a hard gate in Stage 4).
- `native-pro` alone worsens Rmeas; combine is the useful path.

**Verdict: PASS.** Headline weak-shell / 1.30 Å comparisons for this
sequence should use **`scale-cmb`** on the reach25 `correct.mtz`. Next:
Priority 4 (detector edge / margin) only if completeness beyond 1.5 Å is
the remaining deficit worth a PROCESS lever.

### Priority 4 — edge coverage (diagnosis; no lever)

Product: `processing_20261206_133738`. Margin stays
`kProcessDetectorMarginPx = 24` (~2.24% detector area). Notes:
`$S/notes/pl_xdsrun_p4/`.

| | PL reach25 | XDS | ratio |
| --- | ---: | ---: | ---: |
| obs 1.5–1.3 Å | 312,904 | 330,991 | 0.945 |
| obs d<1.3 Å | 60,320 | 67,580 | 0.893 |
| obs d<1.5 Å total | 373,224 | 398,571 | 0.936 |
| unique compl outer@1.30 (Aimless) | **98.1%** | **98.5%** | — |
| obs within 24 px of detector edge | 736 (0.05%) | 27,084 (1.81%) | — |

classify vs XDS: miss 4.48%; `det_edge` **5,392** (8% of misses, almost
all d<1.5). Same shell: `other_unmatched` 22,781 + `not_ok` 5,164 — margin
is at most ~20% of the beyond-1.5 observation hole and ~0.36% of all XDS
obs. Unique completeness is already within 0.4 pp of XDS; four-set Rfree
at 1.30 with `scale-cmb` is **0.1878 vs XDS 0.2023**.

**Verdict: no PROCESS change.** Shrinking the 24 px REEK margin would buy
a few thousand edge observations of dubious measurement quality and risk
Rfree for a deficit that is not the limiting factor after Priorities 0–3.
### Optional follow-on — `GAPFIT ON 0.5` (measured 2026-12-06)

**Change:** `run` injects `GAPFIT ON 0.5` (profile-only for boxes with
≥50% valid peak pixels). Product:
`$S/xds/processing_20261206_155342/` (tag **pl_gapfit**). Notes:
`$S/notes/pl_xdsrun_gapfit/`.

| | omits (!ok) | obs→1.5 Å /XDS | miss vs XDS | Rfree r150 cmb | Rfree r130 cmb |
| --- | ---: | ---: | ---: | ---: | ---: |
| **gapfit** | **702k** | **1.003** (all shells ≥0.99) | **2.38%** | **0.1760** | **0.1871** |
| reach25 | 914k | 0.979 | 4.48% | 0.1763 | 0.1878 |

- Omits **−23%**; classify `not_ok` among XDS misses **26k → 592**.
- Every shell to 1.5 Å clears the ≥0.98 obs/XDS gate (first time in this
  sequence).
- Rfree noise-flat / slightly ahead of reach25 cmb; still ≪ XDS.
- NEWALD unchanged (~4142, still ~1.14× XDS). Aimless overall CC½ showed a
  soft low-res blip (inner shell 0.795) — watch, but Rfree is the gate.

**Verdict: PASS — keep.** Best stack is now PROCESS **gapfit** + merge
**`pl_gapfit_cmb`**.

### Optional follow-on — reach `2.0σ+osc` (measured 2026-12-06)

**Change:** `ReflectionPredictor.cpp` φ reach `2.5*sigma+osc` →
`2.0*sigma+osc` (still with SCALE + GAPFIT). Product:
`$S/xds/processing_20261206_174847/` (tag **pl_reach20**). Notes:
`$S/notes/pl_xdsrun_reach20/`.

| | NEWALD med | /XDS | early 1–25 | omits | obs/gapfit | Rfree r150 cmb | Rfree r130 cmb |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **reach20** | **3690** | **1.014** | **3816** | **624k** | **0.9999** | **0.1762** | **0.1872** |
| gapfit (2.5σ) | 4142 | 1.138 | 4362 | 702k | — | 0.1760 | 0.1871 |
| XDS | 3640 | 1 | 3824 | — | — | 0.1919 | 0.2023 |

**Verdict: PASS — keep.** NEWALD essentially matched to XDS (gate was
≤1.10×); obs and Rfree noise-flat vs gapfit. Best PROCESS is now
**reach20**; best merge **`pl_reach20_cmb`**.

### Low-res Rmeas probe (2026-12-06)

Best stack `pl_reach20_cmb` beats XDS on four-set Rfree and outer shells, but
low-angle Rmeas is higher by ~0.015–0.019. That is a **localized** consistency
gap, not evidence the dataset is worse overall.

#### Phase 0 — comparison hygiene

Like-for-like Aimless identity for the headline pair:

| | PL `pl_reach20_cmb` | XDS `xds` |
| --- | --- | --- |
| Pointless SG | P 41 21 2 (92) | P 41 21 2 (92) |
| Aimless mode | `scale-cmb` (`INTENSITIES COMBINE`) | `native` (`ONLYMERGE`) |
| RESOLUTION | LOW 19.7 HIGH 1.50 / 1.30 | same |
| BINS | 20 | 20 |
| Batches | 2400 | 2400 |

Do **not** compare PROCESS `IMAGE_RMEAS` (unscaled) to these Aimless/XDS
CORRECT figures.

Lowest shells (Aimless Rmeas):

| cutoff | shell (d_mid) | PL reach20 cmb | XDS | Δ |
| --- | ---: | ---: | ---: | ---: |
| r150 | 9.49 Å | **0.066** | 0.047 | +0.019 |
| r150 | 5.48 Å | 0.057 | 0.054 | +0.003 |
| r130 | 8.22 Å | **0.064** | 0.051 | +0.013 |
| mid ~2.3–2.5 Å | — | ≈ tied | — | — |
| outer | 1.52 / 1.32 Å | **0.708 / 1.553** | 0.995 / 2.469 | PL better |

Already-known discriminators (do not re-run):

1. **Merge-time IPR is not the fix.** `pl_reach25_pro` inner Rmeas **0.177**
   vs cmb **0.063** vs XDS **0.047** — profile-at-merge worsens the gap.
2. **GAPFIT is not the cause of the vs-XDS Rmeas gap.** `pl_reach25_cmb`
   (pre-GAPFIT) already has low-res **0.063** vs XDS **0.047**. GAPFIT did
   introduce a soft inner CC½ blip (~0.77 on reach20 cmb) — track separately.

#### Phase 1 — `INTENSITY PROFILE` as primary `I` (FAIL / REVERT)

Product: `$S/xds/processing_20261206_194650/` (tag **pl_profile**). Notes:
`$S/notes/pl_xdsrun_profile/`. Injection into `run` CONTROL reverted.

| | low-res Rmeas r150 / r130 | overall Rmeas r150 | Rfree r150 / r130 | obs 20–6 Å /XDS |
| --- | ---: | ---: | ---: | ---: |
| **profile cmb** | **0.087 / 0.090** | **0.169** | 0.1781 / 0.1866 | **0.857 FAIL** |
| reach20 cmb | 0.066 / 0.064 | 0.145 | 0.1762 / 0.1872 | ~1.00 |
| XDS | 0.047 / 0.051 | 0.131 | 0.1919 / 0.2023 | 1 |

OUTLIER rose to **1.26%** (reach20 ~0.3%). Stored PROFILE worsens the
low-res gap (same direction as merge-time `native-pro`). **Do not keep.**

**Reading (not “profile fitting is impossible”):** fitting a profile shape and
using that profile as primary `I` are separate. The Phase-1 path is harmful;
that does not prove every future profile estimate must be. Strongest warning
is the **20–6 Å obs ratio 0.857** (overall ~0.99 masks it) plus OUTLIER
0.3%→1.26% — so the Rmeas rise mixes **worse agreement** and a **changed
observation population**.

Matched diagnosis on reach20 `correct.mtz` (same rows: `I`=sum, `IPR`=profile;
notes `$S/notes/pl_xdsrun_profile/matched_*.txt`):

| check | result |
| --- | --- |
| Low-res mate proxy, identical FLAG0 d>6 | sum **0.058** vs IPR **0.169** (Δ +0.111) |
| FLAG0 d>6 count, PROFILE-as-I product / reach20 | **0.850** (4527 reach-only lost) |
| Strong IPR/I @ 20–6 Å | med **1.116**; 13.8% \|Δ\|>3σ_I; σ_P/σ_I med **0.725** |
| Strong IPR/I @ \<2 Å | med **0.82–0.92**; σ_P/σ_I **1.2–1.6** |

So current profile intensities disagree more among mates even without
selection change; under-confident/over-confident σ at low-res can also feed
OUTLIER. Keep summation `I`. Revisit profile only after a revised fit improves
matched-obs agreement **and** preserves low-res coverage.

#### Phase 2 — batch / XY clustering (NO CLUSTER)

On `processing_20261206_174847`. Notes: `$S/notes/pl_xdsrun_lowres_cluster/`.

- Scaled per-image Rmeas: med 17.4%; only 7 spikes > mean+3σ — not a bad
  sector.
- Low-res (d>6) batch proxy: 4/454 hot batches (n≈10 each); block means flat.
- Detector XY: mean |z| **identical** near beam vs far; no panel tile hotspot.
- `scale_residual.py` 20–6 Å: **crystal-frame** excess **3.4×** (absorption-like);
  detector only 1.5×.

**No mask/bg PROCESS lever.** Next: `SCALE ON DECAY`.

#### Phase 3 — `SCALE ON DECAY` (MARGINAL / not adopted)

Product: `$S/xds/processing_20261206_200431/` (tag **pl_decay**). Notes:
`$S/notes/pl_xdsrun_decay/`. Relative B = **0.154 Å²**. `run` inject reverted
to `SCALE ON`.

| | low-res Rmeas r150 / r130 | Rfree r150 / r130 | inner CC½ r150 | outer CC½@1.30 |
| --- | ---: | ---: | ---: | ---: |
| **decay cmb** | **0.062 / 0.062** | 0.1768 / 0.1884 | **0.999** | 0.421 |
| reach20 cmb | 0.066 / 0.064 | 0.1762 / 0.1872 | 0.770 | 0.448 |
| XDS | 0.047 / 0.051 | 0.1919 / 0.2023 | 1.000 | 0.483 |

DECAY trims ~0.004 of the ~0.019 low-res excess and clears the GAPFIT-era
inner CC½ blip; Rfree is noise-flat. It does **not** close the vs-XDS gap.
Phase 2’s crystal-frame absorption signal (3.4×) remains the stronger
residual hypothesis — out of scope for this probe (no stacking).

**Probe complete.** Best PROCESS stays `processing_20261206_174847`
(SCALE + GAPFIT + 2.0σ); best merge **`pl_reach20_cmb`**.

### Profile held-out path (next)

DECAY is **closed** (not re-run). Summation stays primary `I`; IPR is
diagnostic until a held-out comparison passes. Work sequence:

1. Instrument 2D fit (`profile_source`, nlearn, pr3/`p_valid`, GOF) →
   `profile_fit.csv`
2. `PROFILE HOLDOUT ON`: odd blocks train, even blocks fit from frozen prior
3. Baseline held-out I vs IPR (mate proxy, retention) — no model change
4. **`PROFILE SHOEBOX`**: stratified held-out peak boxes (+ ±φ margin) for
   residual maps `R = D − (B + kP)`; analyse with `profile_residual.py`
   — capture product `processing_20261206_211436` (2266 boxes; 1260 at
   20–6 Å). Overall core−rim residual ≈ 0 (slightly negative).
5. Held-out **baseline** (pr3 volume): `processing_20261206_205443`
   (2400 frames). Mate proxy eval: I=1.183 IPR=1.246 Δ=+0.063; low-res
   d>6 Δ=+0.049 (IPR worse). Success for this step = diagnostic only.
6. One lever: intensity volume = `p_valid` (not full-box `pr3`) — **not
   adopted**. Short holdout gate `processing_20261206_212122` vs baseline
   `…205010`: mate Δ(IPR−I) +0.057→+0.062 (worse); low-res Δ +0.036→+0.036
   (flat); FLAG0 retention OK (2931→2944). Reverted to `pr3`.
7. Audit `PROFILE 3D` masked/overload normalization separately (stays OFF)

### Frozen end-gate (do not re-PROCESS)

**`processing_20261206_205443`** is the immutable held-out reference:

| Metric | Value |
| --- | --- |
| eval `profile_ok` rows | 4,137,678 |
| mate proxy I / IPR / Δ | 1.1832 / 1.2465 / **+0.0633** |
| d>6 Å I / IPR / Δ (n=49855) | 1.1335 / 1.1821 / **+0.0486** |

Do **not** tune profile parameters against its eval rows. Judge a candidate
once at the end with streaming `profile_holdout.py` or a stratified extract
from `tools/headtohead/profile_fit_extract.py` (~80k rows). Shoebox diagnosis
uses `processing_20261206_211436` (exploratory φ stacks; not the end-gate).

### Shoebox-led one-lever attempt (`PROFILE FLUXWEIGHT`)

Deep residuals on 2266 boxes (`profile_residual.py --deep`): strongest
structured signal was **too-broad** profiles on I/σ 10–30 (core−rim
med=−1.515) and mid-partials — matching unweighted-learner bias docs.

| Step | Result |
| --- | --- |
| Short screen `…215453` (HOLDOUT OFF + SHOEBOX) | I/σ 10–30 core−rim −1.515→−0.430 (improved); 20–6 Å drifted toward too-narrow |
| Full 2400 `…220909` vs frozen `…205443` | mate Δ **+0.0633→+0.0756** overall, **+0.0486→+0.0657** d>6 — **worse** |
| FLAG0 retention | 1,479,888→1,479,803; low 17,455→17,435 (OK) |

**Not adopted.** Summation stays primary `I`; `PROFILE FLUXWEIGHT` remains
default OFF. High-res shoebox n=400 is underpowered; φ-stack residuals are
exploratory only. Do not re-try `p_valid` or FLUXWEIGHT without new evidence.

**Absorption is not the next PROCESS lever for Rmeas.** COMPARISON_PLAN
§2.6 item 9: crystal-frame residual structure does not predict merge
quality (DIALS has more of it and better Rmeas); strong low-res mates are
level. The remaining signature is profile *shape* (too broad / too narrow
by I/σ).

### `PROFILE LEARNMIN 5` (screen reject; no 2400)

CONTROL `PROFILE LEARNMIN` added (default still **3**). Short screen
`processing_20261206_223048` vs frozen shoebox residuals: I/σ 10–30
core−rim −1.515→−1.456 (no meaningful change). **Rejected at screen** —
no full holdout gate. Excluding weak learners alone does not fix the
too-broad band that FLUXWEIGHT also failed to convert into mate-proxy
gains.

Retired without new evidence: `p_valid` volume, `FLUXWEIGHT`, `LEARNMIN 5`.
Best PROCESS remains `processing_20261206_174847` / `pl_reach20_cmb`.
Profile-as-I stays off. Frozen holdout end-gate stays `…205443`.

### Fresh SHOEBOX replicate (801–1200) — pattern not reproduced

Paused weight tuning. Fresh non-holdout capture
`processing_20261206_223604` (SHOEBOX 3000, frames 801–1200) vs frozen
`…211436` I/σ 10–30 too-broad signature:

| check | result |
| --- | --- |
| I/σ 10–30 core−rim ≤ −0.5 | **FAIL** — stratum empty (n=0); capture is 2938× I/σ&lt;3 |
| ≥2 radius bins | FAIL (no I/σ 10–30 boxes) |
| Both frame halves | FAIL |

**Leave profile fitting unchanged.** No cause dive / estimator change /
holdout promote. Next work: non-profile measured gaps (low-res Rmeas on
`pl_reach20_cmb` vs XDS), not absorption as a PROCESS lever.

## 4. Non-goals

- Live Sweep / scan-varying **orientation** refine (DIALS-style).
- Switching default stored intensity to profile (except gated Phase-1 probe).
- Re-introducing inverted `exclude_cusp` (zero-layer cull).
- Stacking multiple levers in one 2400-frame run.
- Widening soft CTest gates to hide scale or recall regressions.
- Re-running `SCALE ON DECAY` or mixing it with profile levers.

## 5. Next measurement recipe

```bash
S=~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead
PL=$S/xds/processing_20261207_013945   # 2.0σ + GAPFIT + residual OUTLIER pair
T=processing-lab/tools/headtohead

$T/merge.sh $S pl_outlier_pair r150 "HKLIN $PL/correct.mtz" scale-cmb 1.50 19.7
$T/merge.sh $S pl_outlier_pair r130 "HKLIN $PL/correct.mtz" scale-cmb 1.30 19.7
$T/dimple_sweep.sh $S pl_outlier_pair r150
$T/dimple_sweep.sh $S pl_outlier_pair r130
```

**Sequence + follow-ons + low-res probe complete.** Best PROCESS (after
residual OUTLIER pair screen, 2026-12-07):
`processing_20261207_013945` (SCALE + `GAPFIT ON 0.5` + **2.0σ** reach +
residual pair screen); best merge: **`pl_outlier_pair`**. Prior best
`processing_20261206_174847` / `pl_reach20_cmb` is the pre-fix baseline
(soft inner CC½ 0.77). NEWALD ≈ XDS; obs/XDS ≥0.98; Rfree ≪ XDS. Profile
weight/learner path closed. Absorption is **not** the next PROCESS lever
(COMPARISON_PLAN §2.6 item 9).

### Low-res Rmeas localized (2026-12-06, post-profile pause)

Notes: `$S/notes/pl_xdsrun_lowres_gap/`. Product MTZ vs XDS
`merge/xds/pointless.mtz`; Aimless `pl_reach20_sum` = same MTZ under
`scale-sum`.

| check | result |
| --- | --- |
| Aimless inner d=9.49 cmb / sum / XDS | **0.066 / 0.053 / 0.047** |
| COMBINE share of +0.019 headline | **~0.013** (do not switch merge: Rfree cmb 0.1762 vs sum 0.1789) |
| Residual I-column gap | **~+0.006** |
| `rmeas_deciles` 20–6 Å vs XDS | weak d1 ratio **1.52**; strong d7–10 **1.05–0.92**; shell 1.083 |
| Soft inner CC½ 0.770 | identical on sum and cmb → not COMBINE; see OUTLIER fix below |
| `scale_residual` 20–6 / 6–2 | crystal 3.4× / 9.5× — unchanged; still not an absorption PROCESS lever |

### GAPFIT soft-CC½ localized (2026-12-06)

Notes: `$S/notes/pl_xdsrun_gapfit_cc/`. Marker: `|I−IPR|` bit-equal after LP
(GAPFIT copies profile into both columns). **32 211** fills (2.17%); **88**
at FLAG0 d≥9 Å. Odd/even batch CC d≥9: all **0.756** → drop fills **0.9997**
(`pl_fw` without GAPFIT matches 0.9997).

Post-hoc filter → merge `pl_reach20_nogap_sim` scale-cmb + DIMPLE:

| | inner Rmeas / CC½ | Rfree r150 / r130 | obs/reach20 to 1.5 Å |
| --- | ---: | ---: | ---: |
| reach20 cmb | 0.066 / 0.770 | **0.1762 / 0.1872** | 1 |
| nogap sim | 0.061 / **1.000** | 0.1763 / 0.1875 | **0.977 FAIL** |

**Keep `GAPFIT ON 0.5`.** Turning GAPFIT off restores CC½ but fails the
obs gate. σ inflation on fills cannot restore Aimless CC½.

### Soft CC½ = residual OUTLIER pair (fix adopted 2026-12-06)

Notes: `$S/notes/pl_xdsrun_gapfit_sigma/`. The collapse is **one ASU group**
`(3,1,1)` (d≈18 Å): two FLAG0 GAPFIT fills I=270 vs I=1267 (pair z≈10.6).
CORRECT LOO started with 25 mates, flagged 23, stopped at `n_alive < 3`;
the size==2 pair screen never ran on the residual doublet.

Post-hoc drop of those **2** obs → merge `pl_reach20_gapclean`:

| | inner Rmeas / CC½ | Rfree r150 / r130 | obs/reach20 |
| --- | ---: | ---: | ---: |
| reach20 cmb | 0.066 / 0.770 | 0.1762 / 0.1872 | 1 |
| gapclean (drop 2) | 0.062 / **1.000** | **0.1762 / 0.1873** | **1.000** |

**PROCESS fix:** after iterative LOO, screen any residual alive pair with
the same symmetric test (`OutlierRejection.cpp`). Unit test
`outlier_rejection` OK.

### Residual OUTLIER pair — full gate (2026-12-07) **PASS — keep**

Product: `$S/xds/processing_20261207_013945/` (tag **pl_outlier_pair**).
Notes: `$S/notes/pl_xdsrun_outlier_pair/`.

| check | outlier_pair | reach20 cmb | XDS |
| --- | ---: | ---: | ---: |
| OUTLIER FLAG4 | **5028** (+2) | 5026 | — |
| ASU (3,1,1) FLAG0 | **0** | 2 | — |
| inner Rmeas / CC½ r150 | **0.062 / 1.000** | 0.066 / 0.770 | 0.047 / 1.000 |
| Rfree r150 / r130 | **0.1762 / 0.1873** | 0.1762 / 0.1872 | 0.1919 / 0.2023 |
| obs/reach20 to 1.5 Å | **1.000** | — | — |

Log: multiplicity-2 residual pair screen flagged **1 pair** (the GAPFIT
doublet). Soft CC½ restored; Rfree/obs/NEWALD noise-flat vs reach20.

**Best PROCESS:** `processing_20261207_013945`. **Best merge:**
`pl_outlier_pair` (scale-cmb). GAPFIT ON 0.5 unchanged.

Plot mosaicity anytime with
`tools/headtohead/plot_mosaic_trace.py --pl-csv $PL/mosaic_trace.csv --xds-lp $S/xds/INTEGRATE.LP`.

## 6. Success criteria for the sequence

1. Headline Rmeas/Rfree comparisons use **scaled** PL (or Aimless), never
   this run’s unscaled CORRECT table against XDS CORRECT.
2. Obs ratio to 1.5 Å ≥ 0.98 without bringing back Lever A’s quality loss.
3. NEWALD within ~15% of XDS without Rfree regression.
4. 1.30 Å four-set Rfree no worse than Stage-4 best and competitive with
   this XDS merge.
