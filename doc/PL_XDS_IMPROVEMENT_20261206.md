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
| **1** | Reduce `!ok` without relaxing `n_masked` | 1.04 M omits, 99.8% reason 1; Lever A (`n_peak==0` only) already lost on R-meas/Rfree | PL/XDS obs ≥0.98 in every shell to 1.5 Å; no R-meas/Rfree regression vs `pl_noa` |
| **2** | Cut NEWALD ~30% over-prediction | PL med ~4750 vs XDS ~3640–4110 | Median NEWALD ≤1.15× XDS; first 25-frame block no jump vs baseline |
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

### Priority 1 — `!ok` without Lever A

**Diagnosis first (no science change):** classify `process_omits.csv`
reason-1 events by detector XY / DEFPIX / overload (−2) / empty peak,
against XDS-only observations (`classify_pl_misses.py`,
`obs_ratio.py`). Larger SpotExtent boxes on masked pixels are a known
failure mode on Pilatus (`cbf_process_compare`); on Eiger the same
`n_masked` guard is quality-positive (`pl_noa`).

**Then one lever:** e.g. skip only overloaded peak pixels while keeping
DEFPIX/gap rejection; or shrink regional half-box where DEFPIX density is
high — **not** a blanket `n_peak==0` relax.

### Priority 2 — NEWALD

PL predicts ~1.3× as many Ewald hits per image as XDS while mosaicity EMA
already matches XDS late. Candidates (one at a time): tighter prediction
reach, mosaic schedule used more tightly for φ-width, or Ewald/mosaic
scale — without returning Phase-2 ~9k over-prediction.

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
PL=$S/xds/processing_20261206_065224
T=processing-lab/tools/headtohead

# Like-for-like merge (Priority 0 baseline)
$T/merge.sh $S pl_xdsrun_20261206 r150 "HKLIN $PL/correct.mtz" native-sum 1.50 19.7
$T/merge.sh $S xds                 r150 "XDSIN $S/xds/XDS_ASCII.HKL" native 1.50 19.7
$T/merge.sh $S pl_xdsrun_20261206 r130 "HKLIN $PL/correct.mtz" native-sum 1.30 19.7
$T/merge.sh $S xds                 r130 "XDSIN $S/xds/XDS_ASCII.HKL" native 1.30 19.7

$T/dimple_sweep.sh $S pl_xdsrun_20261206 r150
$T/dimple_sweep.sh $S pl_xdsrun_20261206 r130
/Applications/ccp4-9/bin/ccp4-python $T/collect_rfree_noise.py $S \
  --names pl_xdsrun_20261206 xds pl_noa --tags r150 r130

# Observation ratio / omits
python3 $T/obs_ratio.py …   # against XDS_ASCII.HKL
# Classify reason-1 omits vs DEFPIX / bad pixels (Priority 1 prep)
```

Plot mosaicity anytime with
`tools/headtohead/plot_mosaic_trace.py --pl-csv $PL/mosaic_trace.csv --xds-lp $S/xds/INTEGRATE.LP`.

## 6. Success criteria for the sequence

1. Headline Rmeas/Rfree comparisons use **scaled** PL (or Aimless), never
   this run’s unscaled CORRECT table against XDS CORRECT.
2. Obs ratio to 1.5 Å ≥ 0.98 without bringing back Lever A’s quality loss.
3. NEWALD within ~15% of XDS without Rfree regression.
4. 1.30 Å four-set Rfree no worse than Stage-4 best and competitive with
   this XDS merge.
