# PL vs XDS, paired run: where the observations went (2026-12-06)

A second reading of the same paired run as
[`PL_XDS_IMPROVEMENT_20261206.md`](PL_XDS_IMPROVEMENT_20261206.md), which
should be read first for the metric table and the standing rules. That
document's **Priority 1** asks for the `process_omits.csv` reason-1
classification before any lever is chosen. This document performs that
classification, and it changes the answer: the omit class is not a quality
guard worth tuning, it is **Eiger module gaps**, and PL's profile fitter is
already able to measure almost all of them. Nothing here contradicts the
other plan's Priority 0 — an unscaled CORRECT table must not be compared
with a scaled one — it only reorders what comes after it.

Logs read: `xds/INTEGRATE.LP`, `xds/CORRECT.LP`, `xds/GXPARM.XDS`, and
`xds/processing_20261206_065224/{process.log, process.md, process.json,
mosaic_trace.csv, process_omits.csv, GXPARM.XDS}`.

## 1. Geometry is not the deficit, and an apparent 32-pixel disagreement is not real

`GXPARM.XDS` from the two programs appears to disagree on the beam centre by
32 px. It does not. XDS puts the beam tilt in the incident-beam vector and
reports `ORGX/ORGY` as the detector origin; PL holds the beam on *z* and
moves the beam centre. Propagating XDS's beam vector to the detector:

| | px |
| --- | --- |
| XDS detector origin (`ORGX/ORGY`) | 2193.72, 2281.35 |
| XDS beam strike point | 2215.91, 2306.81 |
| PL refined beam | 2214.94, 2305.70 |
| `XDS.INP` input beam | 2214.82, 2306.10 |

**The two agree to 1.47 px (0.110 mm).** Distance agrees to 0.065 mm and the
cell to 0.04% in *c*. Geometry is not where the 3.6% observation deficit
comes from, and any lever aimed at it is misdirected.

One genuine difference is worth a question rather than a change. The refined
rotation axes differ by **0.518°** — XDS 0.516° off `(1,0,0)`, PL 0.126°.
But `INTEGRATE.LP` prints `LAB COORDINATES OF ROTATION AXIS 1.000000
0.000000 0.000000` in **every one of its 72 blocks**: XDS holds the axis at
the nominal value for the whole of integration and only refines it in
CORRECT, where it no longer affects a prediction. PL refines the spindle
axis *during* integration (`AXIS 1.52/-1.58 mrad` in the last block).
Whether that is an advantage or an unconstrained direction absorbing
something else is untested, and §4 item 5 proposes the test.

## 2. The observation deficit is module gaps, quantified

XDS saved **1,504,824** reflections; PL integrated **1,452,881** — a deficit
of **51,943 (3.58%)**. PL's own ledger attributes essentially all omission
to one class:

```
  11516441 PREDICTIONS (all frames, concatenated)
   1047892 OMITTED
   1043697   !ok / failed box       <- 99.6% of omits, 9.06% of all slices
      2383   overlap (all slices)
      1812   sweep-edge partial
```

Binning the 1,043,697 reason-1 events by detector position resolves them
into bands, not a diffuse background:

- **3 bands in *x*** at 1024–1040, 2064–2080, 3104–3120 px (15.4% of omits)
- **7 bands in *y*** at ~508, 1056, 1608, 2160, 2708, 3256, 3808 px (77.9%)
- only **0.3%** lie within 30 px of a detector edge

At 1-pixel resolution each *y* band is a **flat-topped rectangle exactly 45
px wide with sharp edges** (e.g. 1058–1102: 27 omits at y = 1057, 1758 at
1058, ~3200 across the plateau, 1518 at 1102, 72 at 1103). These are the
Eiger 16M inter-module gaps. The width is arithmetic, not coincidence:

```
rejection zone = gap + 2 x peak_half = 37 + 2 x 4 = 45 px
```

which matches the measured band and PL's own
`peak ±(2σ̄ + 1) = 9x9` box. DEFPIX masks **7.05%** of the trusted area
(1,275,848 of 18,087,401 px), and `MEASUREMENT BOX` reports σ ≈ 0.70 px, so
a spot's signal occupies a few pixels inside a 81-pixel box: a box clipped
by a gap still holds most of the spot.

Because a reflection's detector position barely moves over its ~7.2 slices,
a reflection near a gap loses **all** its slices rather than some. The cost
is therefore multiplicity (21.7 against XDS's 22.4), not completeness
(~100% to 1.49 Å), and it falls where PL already trails: **62.2% of omitted
slices are beyond 2.0 Å and 85.4% beyond 2.74 Å.**

| radius (px) | d (Å) | omitted slices | share |
| ---: | --- | ---: | ---: |
| 0–500 | 5.29–∞ | 24,233 | 2.3% |
| 500–1000 | 2.74–5.29 | 127,528 | 12.2% |
| 1000–1500 | 1.93–2.74 | 276,642 | 26.4% |
| 1500–2000 | 1.55–1.93 | 395,714 | 37.8% |
| 2000–2500 | 1.33–1.55 | 196,622 | 18.8% |
| 2500–3250 | 1.15–1.33 | 25,341 | 2.4% |

(Radial bins count all 1,046,080 ledger rows; reason 1 is 99.8% of them.)

## 3. The profile fitter can already measure these boxes

The guard is [`MeasurementBox.cpp:1253`](../processing-lab/src/diffraction/MeasurementBox.cpp#L1253):

```cpp
if (n_peak == 0 || r.n_masked > 0) {
    r.ok = false;      // one masked peak pixel rejects the whole slice
```

and `!r.ok` omits the slice at
[`ProcessPipeline.cpp:568`](../processing-lab/src/diffraction/ProcessPipeline.cpp#L568)
before any profile fit runs. But the profile fit, at
[`StandardProfile.cpp:671`](../processing-lab/src/diffraction/StandardProfile.cpp#L671),
is **already written for exactly this case**:

```cpp
if (raw < 0) { continue; }           // skip invalid pixels
...
pr4_valid += Pk * Pk;
...
const double iprf = numer * pr3 / pr4_valid;   // pr3 = ΣP over the WHOLE box
```

Fitting over the valid pixels and rescaling by `pr3 / pr4_valid` is the
mask-correct estimator: it recovers the full intensity from a partial box
for any mask, with no reconstruction, which is the whole reason profile
fitting exists. The code comment says as much — it was written so saturated
spots could be recovered from their unsaturated wings.

**So PL rejects, unmeasured, a million slices that one of its two
integrators could measure correctly.** Summation cannot (it needs every
pixel), and that is why Stage 3 lever A lost: relaxing the guard to
`n_peak == 0` let *summation* integrate clipped boxes, and the recorded
result was merged R-meas 0.154 against 0.149 and Rfree worse by 0.0008
(2.3σ). The comment at `MeasurementBox.cpp:1243` records that correctly.
**The untested lever is different**: keep the slice, mark summation invalid,
and take the profile value only.

How much is recoverable follows from the same arithmetic. For a 9×9 box and
a 37-px gap, by the centre's distance from the gap edge:

| valid rows of 9 | px of the 45-px zone | slices | ≈ reflections | obs gain |
| --- | ---: | ---: | ---: | ---: |
| ≥ 1 (≥ 11%) | 16 | 371,092 | 51,469 | **+3.54%** |
| ≥ 3 (≥ 33%) | 12 | 278,319 | 38,602 | +2.66% |
| ≥ 5 (≥ 56%) | 8 | 185,546 | 25,735 | +1.77% |
| ≥ 7 (≥ 78%) | 4 | 92,773 | 12,867 | +0.89% |

The ≥ 1 row figure, **51,469 reflections, accounts for the 51,943-reflection
deficit to XDS to within 1%.** That agreement assumes recovered slices
assemble into reflections at the run's mean 7.21 slices each, so treat it as
the right order of magnitude rather than a prediction; but it says the whole
deficit has one cause and that cause is addressable.

A fit with 1 valid row of 9 is not trustworthy — it is background-dominated
and poorly conditioned. The useful range is the ≥ 33% to ≥ 56% rows,
**+1.8% to +2.7% observations**, which is why the lever needs a threshold
and a scan rather than a switch.

### 3.1 A prerequisite bug

`n_masked` counts two things —
`defpix_mask == 0` (DEFPIX-untrusted) and `raw < 0` (hardware gap or bad
pixel) — but the profile fit skips only `raw < 0`. It never consults
`defpix_mask`. Today that is harmless, because any box containing either
kind is rejected upstream. The moment the guard is relaxed it is a live bug:
DEFPIX-untrusted pixels with a non-negative value would enter the fit as
real data. **The fit's valid-pixel test must be widened to the same
predicate `n_masked` uses, before the guard is touched.** This is the one
change in this plan that is a defect fix rather than an experiment.

## 4. Ranked plan

Standing rules from the other document hold: **one lever per 2400-frame
run**, stored `I` stays summation, and no comparison of an unscaled CORRECT
table against a scaled one (its Priority 0 comes first). Judge every lever
by **paired four-set Rfree** via `dimple_sweep.sh` + `paired_rfree.py`,
merged with `RESOLUTION HIGH <dmin>` and **no low cut**. Do not judge by
outer CC½ or ΣIPR/ΣI: both are retired gates, having contradicted paired
refinement four stages running (`COMPARISON_PLAN.md` §2.6 items 8 and 17).

| # | Lever | Evidence | Gate |
| --- | --- | --- | --- |
| **1** | Widen the profile fit's valid-pixel test to DEFPIX (§3.1) | correctness prerequisite | bit-identical output today; unit test with a DEFPIX-masked, non-negative pixel |
| **2** | Measure gap-clipped slices with the profile column only, threshold on valid-pixel fraction | §2, §3: 1.04 M slices, +1.8–2.7% obs | paired Rfree ≤ `pl_wn` at both cutoffs; obs/XDS ≥ 0.98 to 1.5 Å |
| **3** | Unfreeze the late mosaicity | applied 0.0660 vs fit 0.0798, **17.3% low**, at frame 2400 | paired Rfree; no NEWALD rise beyond the other plan's 1.15× gate |
| **4** | Radius-dependent positional residual | 0.32 / 0.48 / 0.71 / **0.98** px by radius; XDS 0.45–0.51 overall | outer-bin rms ≤ 0.7 px with no inner regression |
| **5** | Hold the spindle axis fixed during integration, as XDS does | §1: XDS refines it only in CORRECT | paired Rfree; one run, axis frozen at `(1,0,0)` |
| **6** | Parallelise INTEGRATE | 2289 s against XDS's 223 s wall (887 s CPU, ~4.2 threads) | bit-identical output; wall time ≤ 700 s |

### Lever 2, concretely

Return a third state from the box rather than a boolean: *measurable by
profile only*. Give `MeasObservation` the valid-pixel count it already
computes, let the slice through when the valid fraction clears a threshold,
and have `ProcessPipeline` take `profile_intensity` and suppress the
summation column for those slices (the `FLAG` bit for "summation invalid"
is the natural carrier). The threshold is the lever: scan 0.33, 0.50, 0.67
on 300 frames, then run the winner over 2400.

The risk to watch is not the fit but the **background plane**, which is
estimated from the rim: a box clipped by a gap has a one-sided rim, so
`fit_background_plane` sees an asymmetric sample and its gradient term can
run away. Record `bg_rms` for recovered slices separately and compare with
the unclipped population; if it is inflated, constrain the plane to a
constant for clipped boxes before abandoning the lever.

### Lever 4, and what it is not

The radial trend is in PL's own last block:

```
r 0–700     n=2006  rms=0.32
r 700–1400  n=8599  rms=0.48
r 1400–1900 n=2419  rms=0.71
r 1900–9999 n=57    rms=0.98
```

PL is *better* than XDS at the centre (0.32 against ~0.45–0.51 overall) and
twice as bad at the edge. An early spot-range cycle shows the same thing
raw: `r 1900–9999 (-3.13,0.89) n=6 rms=9.19` — a systematic 3.13 px radial
offset, not scatter. That is the Stage 5 parallax premise, independently
confirmed on this run; it is a detector-model term (thickness, obliquity),
not a refinement weight, and widening the refinement will only smear it.

### Not in this plan

- **The post-sweep global cell refine is rejected, and that is correct
  behaviour, not a bug to chase here.** `POSITIONAL REFINE (post-sweep
  cell, frames 1-2400): n=37837/37837 rms0=8.096 px (not applied: residual
  4.920182 px exceeds the acceptance limit 1.500000 px)`. A single model
  over 2400 frames fits at 8.1 px where per-block models fit at 0.55 px, so
  the geometry genuinely drifts and the gate is doing its job. It belongs to
  the `fix/sweep-refinement-residual-gate` branch already open on it, and
  stacking it here would break the one-lever rule.
- Live scan-varying orientation refine; switching stored `I` to profile;
  re-opening the inverted cusp cull. Unchanged non-goals.

## 5. Reproducing the diagnosis

```bash
S=~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead
PL=$S/xds/processing_20261206_065224

# omit classification: bands in x and y, 1-px profile across one gap
python3 -I - "$PL/process_omits.csv" <<'PY'
import csv, collections, sys
ys = collections.Counter()
with open(sys.argv[1]) as f:
    for r in csv.DictReader(f):
        if r['reason'] == '1':
            ys[int(float(r['ydet']))] += 1
for y in range(1050, 1110):          # one module gap: flat 1058-1102
    print(y, ys[y])
PY

# the two geometries, reconciled (see section 1)
grep -a "LAB COORDINATES OF ROTATION AXIS" $S/xds/INTEGRATE.LP | sort -u
grep -a -c "PROCESSING OF IMAGES" $S/xds/INTEGRATE.LP     # 72 blocks

# the guard and the fit that could replace it
sed -n '1243,1258p' processing-lab/src/diffraction/MeasurementBox.cpp
sed -n '655,692p'  processing-lab/src/diffraction/StandardProfile.cpp
```

## 6. What would make this plan wrong

Stated so it can be falsified rather than argued:

1. If recovered slices arrive with inflated `bg_rms` and no Rfree gain, the
   clipped-rim background is the binding constraint, not the guard, and
   lever 2 should become "constrain the background plane for clipped boxes".
2. If lever 2 raises observations by ~2% and paired Rfree is flat, then the
   gap observations carry no information Aimless was not already recovering
   from multiplicity, and the 3.58% deficit is cosmetic. That is a real
   possible outcome: the deficit is a *count*, and no count has yet been
   shown to move Rfree.
3. If freezing the spindle axis (lever 5) changes nothing, PL's 0.126° tilt
   is harmless and the §1 difference closes as a convention note.

## 7. Results: levers 1 and 2 as built (2026-12-06)

Both levers are implemented and landed (they arrived in the tree as part of
`c97b58d`). `CONTROL GAPFIT ON [frac]`, default OFF.

**The two levers turned out to be coupled, and §4's ordering was wrong.**
Lever 1 is unobservable on its own: the profile fit bails on `!obs.ok` at
`StandardProfile.cpp:591`, and `ok` is set by the very `n_masked > 0` guard
lever 2 relaxes. The first version of the lever-1 unit test failed for
exactly that reason — the masked box never reached the fit. They had to
land together, and the test now sets `min_valid_peak_frac` so the fit is
reachable at all.

Gates: default output **byte-identical** on a 12-frame run
(`md5 f69d858c703e9ba11837a39f390887e3` with the lever present and absent),
**ctest 90/90**.

### 7.1 Threshold scan, 300 frames

| GAPFIT | integrated | `!ok` omits | obs vs off |
| --- | ---: | ---: | ---: |
| off | 181,612 | 129,712 | — |
| 0.33 | 186,257 | 87,980 | +2.56% |
| 0.50 | 185,402 | 96,196 | +2.09% |
| **0.67** | 184,436 | 100,867 | **+1.56%** |

### 7.2 The scan is a trade, not a win — and the profile column pays

R-meas against DIALS by intensity decile, **profile (`IPR`) column**:

| decile ⟨I⟩ | 0.5 | 1.0 | 1.7 | 2.6 | 4.0 | 6.4 | 10.8 | 20 | 67 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| off | 1.124 | 1.086 | 1.103 | 1.094 | 1.115 | 1.126 | 1.169 | 1.267 | 1.616 |
| 0.33 | 1.085 | 1.087 | 1.072 | 1.081 | 1.120 | 1.140 | 1.206 | 1.335 | 1.890 |
| 0.50 | 1.099 | 1.087 | 1.066 | 1.082 | 1.125 | 1.147 | 1.227 | 1.353 | 1.932 |
| **0.67** | **1.081** | **1.083** | **1.062** | **1.062** | **1.105** | **1.125** | 1.186 | 1.320 | 1.854 |

Deciles 2–7 improve; 8–10 degrade. **0.67 dominates both looser thresholds
at every decile**, so it is the only threshold worth a full sweep.

The first explanation offered for the strong-end loss — that writing the
profile value into `row.intensity` pollutes the summation column — was
**tested and refuted**. Same runs, **summation (`I`) column**:

| decile ⟨I⟩ | 1.0 | 1.7 | 2.6 | 3.9 | 6.2 | 10.2 | 18.6 | 57 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| off | 1.256 | 1.151 | 1.091 | 1.061 | 0.986 | 0.973 | 0.943 | 0.958 |
| 0.67 | **1.217** | **1.120** | **1.074** | **1.045** | **0.982** | **0.969** | **0.942** | 0.998 |

The summation column is *better* at deciles 3–6 and still ahead of DIALS on
the strong end (0.998 ≤ 1). The whole degradation is inside the profile
column.

**The mechanism is extrapolation.** `iprf = numer * pr3 / pr4_valid` fits
the amplitude on the valid pixels and multiplies by the whole profile's
volume, so any profile *shape* error is scaled by roughly the inverse of the
valid fraction. Strong reflections are where PL's shape error already
dominates — the profile column is 2.23× DIALS on the top decile of the full
sweep against 1.01× for its own summation (§4's note, and `COMPARISON_PLAN`
§2.6 item 18). Recovering a slice from two thirds of its box amplifies
exactly that error. It also explains why the *strictest* threshold won:
less extrapolation.

**§7.5 overturns this: the strong-end penalty is a low-multiplicity
artefact and does not survive the full sweep.** The reasoning above is
sound for 300 frames and wrong as a conclusion about the lever. Read §7.2
only as the 300-frame observation; §7.5 is the result.

### 7.3 Full sweep

GAPFIT 0.67 over 2400 frames does what the scan predicted:

| | predictions | integrated | `!ok` omits |
| --- | ---: | ---: | ---: |
| xds-mode baseline | 11,516,441 | 1,452,881 | 1,043,697 |
| GAPFIT 0.67 | 11,223,422 | **1,477,103** | **845,420** |

Omits −19.0%, observations **+1.67%** (the scan predicted +1.56%).

**The verdict is still open.** Paired four-set Rfree decides it, and that
needs a baseline from the *same* binary: `pl_wn` predates `1e577e6` and
`c97b58d`, so measuring GAPFIT against it would conflate the lever with
another stream's box-sizing and outlier-gating changes. Both sweeps are
therefore being run again from one binary.

### 7.4 Two operational traps, both paid for

- **Never run two PL processes against the same HDF5 master.** Doing so
  killed a sweep at frame 1945 with
  `Hdf5ImageReader: failed to open`. The master file does not tolerate
  concurrent openers, process-level as well as thread-level (the thread-level
  case was already known for `FINDSPOTS NPROC>1`). All sweeps run
  sequentially.
- **A full disk fails at the MTZ write, after a 38-minute integration.**
  `/System/Volumes/Data` hit 100% (3.7 GiB free of 460 GiB) and a completed
  sweep — 1,477,103 reflections integrated — died with
  `MtzAdapter::write_mosflm failed`, leaving a 4096-byte stub and nothing to
  analyse. Check free space before a sweep: each run writes ~214 MB
  (`correct.mtz` + `process.mtz`).
- The session scratchpad is genuinely volatile: it was cleared mid-task,
  taking both binaries, both sweeps and all scratch logs. Only committed
  code and the staged `session_20261204_headtohead` tree survived. Numbers
  worth keeping belong in this file, which is why §7 exists.

### 7.5 Verdict: GAPFIT is a small, consistent gain with no measured cost

Both sweeps from one binary, merged at matched limits, refined on four free
sets.

Two controls first, because they decide whether anything below can be
trusted:

- **`pl_gapoff` reproduces `pl_wn_cmb` exactly** — 0.1900 / 0.1862 / 0.1898
  / 0.1859, **+0.0000 in every set, 0.0σ** — and its integration counters
  are byte-identical to `pl_wn`'s and `pl_fw`'s (11,290,945 predictions,
  1,452,810 integrated). So neither `1e577e6` nor `c97b58d` perturbed this
  path, the same-binary baseline was prudent but did not bind, and the
  chain is sound.
- **The low-limit mismatch is immaterial.** `pl_gap` merged at its own
  75.16 Å and `pl_gapm` forced toward the baseline's range give **identical
  Rfree in all four sets at both cutoffs**. The 18 extra unique reflections
  change nothing.

| | baseline | GAPFIT 0.67 | Δ | σ |
| --- | ---: | ---: | ---: | ---: |
| 1.30 Å | 0.1880 | **0.1877** | −0.0003 | 1.3 |
| 1.50 Å | 0.1765 | **0.1763** | −0.0002 | 1.6 |
| native-sum 1.30 Å | 0.1931 | 0.1931 | −0.0000 | 0.1 |

Better in 3 of 4 sets at both cutoffs. The `native-sum` control is flat, so
GAPFIT acts only through the profile column, as the width and flux-weight
levers did.

Everything else moves the same way:

| | baseline | GAPFIT 0.67 |
| --- | ---: | ---: |
| observations | 1,388,096 | **1,411,831** (+1.71%) |
| multiplicity | 21.7 | **22.1** (DIALS 22.4) |
| outer CC½ | 0.418 | **0.439** |
| outer R-meas | 1.571 | **1.554** |
| R-meas, I/σ overall | 0.168, 12.5 | 0.168, 12.5 |
| IPR R-meas vs DIALS | — | **better or equal at all ten deciles** |

**The 300-frame strong-end penalty does not survive.** On the full sweep
every IPR decile improves, the top one included (2.226 → 2.215). At 300
frames multiplicity is ~5 and a recovered slice is a large share of its
group, so its extrapolation error shows; at 2400 frames multiplicity is ~22
and recovered slices are 1.7% of observations averaged against twenty
others. The penalty was real at low multiplicity and is not a property of
the lever. The I/σ-ceiling lever §7.2 proposed is therefore **not**
motivated — there is no strong-end cost left to remove.

**Where that leaves it.** Every independent measure agrees in sign and
nothing measured gets worse, but the Rfree evidence on its own is
**1.3–1.6σ**, under the ~2σ bar the width-invariant profile cleared when it
shipped. This is the opposite situation from flux weighting, which improved
every proxy and lost Rfree by 6.0σ and 19.0σ: here the proxies and the
refinement point the same way, the question is only size.

The cheap way to settle it is **a second dataset, not another thaumatin
lever** — insulin or 76c1b, GAPFIT off against 0.67, same protocol. A
replicate of the same sign at this effect size is worth more than any
further thaumatin variant, and the Eiger module-gap geometry that motivates
the lever is detector-specific, so a Pilatus set tests whether the lever
generalises at all. Until then `GAPFIT` stays a keyword, **default OFF**,
with §2–§3's diagnosis and this verdict as the record for turning it on.

## 10. Lever 4 is withdrawn: the premise was a scalar read as a profile

### 10.1 What the original claim rested on

Section "Lever 4, and what it is not" contrasted PL's radius-stratified
positional residual

```
r 0-700     rms=0.32      r 1400-1900  rms=0.71
r 700-1400  rms=0.48      r 1900-9999  rms=0.98
```

against "XDS 0.45-0.51 flat", and concluded PL has a radius-dependent
positional defect that XDS does not.

**XDS's 0.45-0.51 is not a radial profile.** It is
`STANDARD DEVIATION OF SPOT POSITION (PIXELS)`, a single scalar printed once
per INTEGRATE refinement block over all radii (CORRECT.LP reports 0.39 for
the whole sweep). The comparison set a four-bin breakdown against a global
average, which can only ever look like a ramp against a flat line.

### 10.2 XDS's actual radial profile, from INTEGRATE.HKL

Computed directly from XCAL/YCAL against XOBS/YOBS, radius from
ORGX=2214.82, ORGY=2306.10, excluding records with no centroid
(XOBS=YOBS=0). `<rad>` is the signed radial component of (obs - calc).

```
r(px)                 I/s>0            I/s>3            I/s>5           I/s>10
                  rms  <rad>       rms  <rad>       rms  <rad>      rms  <rad>
0-700           0.349  0.088     0.323  0.084     0.321  0.081    0.316  0.057
700-1400        0.610  0.225     0.483  0.207     0.461  0.201    0.427  0.177
1400-1900       1.024  0.280     0.650  0.175     0.806  0.170    0.783  0.083
1900+           1.628  0.331     1.629  0.307     2.856  1.225    2.958  0.773
```

**XDS ramps with radius at every I/sigma threshold**, in the same direction
and by a comparable or larger factor than PL. Against PL's strong-spot
breakdown from the final blocks of the shipped sweep:

```
            PL (refinement spots)   XDS (I/s>3)
r 0-700            0.33                0.323
r 700-1400         0.48                0.483
r 1400-1900        0.70                0.650
r 1900+            0.91                1.629
```

The two agree to within a few hundredths in the three bins that carry
statistics. Globally PL refines at xy 0.50-0.51 px per 25-frame block
against XDS's 0.45-0.51 per block - the same number. There is no PL-specific
radial defect to fix.

Caveat on the matching: PL's bins are the spots PL selects for positional
refinement, which is not identical to any single I/sigma cut on XDS's list.
The conclusion does not hinge on the matching, because XDS's ramp is present
at every threshold tried.

### 10.3 The 3.13 px systematic offset was an unconverged early cycle

The plan cited `r 1900-9999 (-3.13,0.89) n=6 rms=9.19` as "a systematic
3.13 px radial offset, not scatter". That line comes from a **spot-range
cycle**, before refinement converges. The shipped sweep shows the same
transient - cycle 1 reads `r 1900-9999 (-13.16,1.75) n=8 rms=16.15` - and by
the final 25-frame blocks the same bin reads `mean -0.08,-0.04` with
n=63-90. PL's per-radius means are |mean| <= 0.13 px at every radius, and the
per-block line reports `mean 0.00,-0.00 px` throughout.

### 10.4 The sign is the other way round

XDS ran with `SENSOR_THICKNESS=0.000000` (XYCORR.LP), i.e. no parallax
correction at all. Consistent with that, XDS carries a small positive
systematic radial offset that grows with radius (0.088 -> 0.225 -> 0.280 ->
0.331 px at I/s>0), while PL's radial means stay within 0.13 px. PL's
per-block refinement of DISTANCE/BEAM/TILT/TWIST appears to absorb the term
that XDS leaves on the table.

### 10.5 Consequence

**Lever 4 is withdrawn.** The Stage 5 parallax premise is not supported on
this data: both programs show the same growth of positional *scatter* with
radius - which is expected, since outer spots are weaker and broader - and
neither shows a systematic radial *offset* in PL's case, while XDS shows a
larger one.

This also removes the last standing argument for sequencing Lever 4 ahead of
anything else. `PL_3D_EWALD_PROFILE_PLAN.md` section 8.4 item 1 and section
9.5 both defer to Lever 4 as "a larger and independently measured defect";
that deferral no longer has a basis, though it does not by itself revive
Stage C, which lost on its own paired measurement.

## 11. What profile fitting is worth, measured on the shipped configuration

Four levers have now been tested against paired four-set Rfree and the score
is three rejections and one marginal pass. That invites the question none of
them asked: what does the profile column contribute in the first place?

The Stage C `off` arm *is* the shipped `pl_wn` configuration, so its
`pointless.mtz` serves both arms of a perfectly paired test. Only the
Aimless intensity mode differs -- `INTENSITIES SUMMATION` against
`INTENSITIES COMBINE` -- with identical scaling, identical resolution cuts
and the same four free sets.

| Rfree          | summation | combined | delta    | sigma | better |
|----------------|-----------|----------|----------|-------|--------|
| 1.30 A         | 0.19380   | 0.18788  | -0.00592 | 15.2  | 4/4    |
| 1.50 A         | 0.17955   | 0.17650  | -0.00305 |  6.5  | 4/4    |

Confirmed independently on the `pl_reach20` pair (same correct.mtz, same
scaling, LOW 19.7): -0.00545 at 20.0 sigma and -0.00272 at 10.6 sigma, 4/4
at both cutoffs.

**Profile fitting is worth about twenty times the best lever tested.**
GAPFIT, the only one that passed anything, bought 0.0003 at 1.3-1.6 sigma.

### 11.1 Where it pays, and where it costs

Aimless R-meas from the same two merges:

```
              all     inner    outer
summation    0.182    0.057    2.163
combined     0.169    0.065    1.562
```

Profile fitting is *worse* at the inner shells and 28% better at the outer.
That is the expected trade, and it is why `INTENSITIES COMBINE` is the right
mode: Aimless takes summation where counting statistics are already good and
profile where they are not. Used alone it would be a large regression --
`pl_pro` (profile-only, unscaled) refines to a mean Rfree of 0.2238 against
`pl_lownat`'s 0.1926, though those two come from different correct.mtz files
so read the sign and not the magnitude.

### 11.2 Reconciling this with "PL's profile column trails DIALS 2.23x"

Both are true and they are different claims. The 2.23x is PL's profile
R-meas *relative to DIALS's* on the strongest intensity decile -- headroom
against a competitor. It says nothing about whether profile fitting helps PL
against its own summation column, which this measures: decisively yes.

The consequence for sequencing is that the remaining gap in the profile
column is competitive, not absolute. Four levers aimed at a feature that is
already contributing -0.006 to Rfree returned nothing above 1.6 sigma, which
is the signature of a feature near its useful ceiling on this data rather
than a broken one.

## 12. PROCESS performance: two wins, one rejection

Measured on this machine (Apple Silicon, 6 performance + 4 efficiency
cores), NPROC 10, frames 1600-1699 unless stated.

### 12.1 PROCESS was already parallel

The "parallelise INTEGRATE" item assumed it was not. It is: the OpenMP
region covers the whole per-frame pipeline including image read. Measured
scaling, 100 frames, integration time only (100-frame wall minus 1-frame
wall to subtract startup):

```
NPROC        1     2     4     6     8    10
speedup   1.00  1.80  3.08  4.35  4.64  5.25
efficiency   -   90%   77%   72%   58%   53%
```

Efficiency collapses at 6, the performance-core count: the four E-core
threads contribute little and straggle at every chunk barrier. More threads
is not available as a lever. chunk_size is pinned to the POSTREFINE period
so AMAT/MOSAIC stay frozen inside the region, so 25 frames across 10
threads is three waves for 2.5 waves of work, 96 times over.

Also: the "2289 s integration against XDS's 223 s" figure in this plan does
not hold up. The shipped sweep's own file timestamps put PROCESS at 1243 s
and CORRECT at 36 s. Against XDS INTEGRATE's 223.4 s wall that is 5.6x, and
since PL already gets 5.25x from threads, PL spends roughly 7x the CPU XDS
does. The gap was always algorithmic, not a parallelism gap.

### 12.2 Accepted: the trusted-region mask cache (eb38cce)

A sampling profile put build_trusted_mask at the top of the compute path --
hypot, atan2 and sin per pixel over 18.1 M pixels, once per frame, ~54 M
transcendental calls a frame. The mask depends only on panel size, detector
geometry, resolution limits and the DEFPIX mask, none of which vary within a
PROCESS chunk. Cached on the exact bit patterns of every input.

### 12.3 Accepted: hoisting the reciprocal matrix (2b6b926)

A second profile put ReflectionPredictor::predict at ~43% inclusive.
ReciprocalLattice::d_spacing rebuilt the orthogonalization matrix on every
call -- four trig plus volume() -- and both prediction loops called it per
candidate, 93 x 93 x 235 = 2.03 M candidates a frame. Hoisted; also moved
the resolution test ahead of the systematic-absence test, since resolution
rejects the corners of the h/k/l box for one matvec where
is_systematically_absent walks the group operations.

Cumulative, warm, back to back:

```
                     original   +mask   +predictor
frames 1600-1699       27.1 s   19.9 s     17.0 s   (-37%)
frames    1- 400       74.5 s   53.6 s     47.9 s   (-36%)
```

process.mtz byte-identical at every step; preds/integrated unchanged at
391343/60497; ctest 91/91 after each.

### 12.4 Rejected: caching the open HDF5 master handle

The same profile put __psynch_mutexwait at 9% of samples, and the reader
held a global mutex (Homebrew libhdf5 is not thread-safe) while doing work
that cannot change within a sweep: H5Fopen, the NXdata and NXdetector group
traversals, H5Gopen2, and open_data_layout's per-block H5Dopen2, which
reaches into the external data_*.h5 files. Caching one open handle keyed on
path plus mtime looked like a clear win.

It is not. Interleaved A/B, six pairs, two prebuilt binaries so no rebuild
sits between arms:

```
baseline  mean 18.25 s  sd 0.44   [17.7 17.9 18.1 18.5 18.9 18.4]
handle    mean 17.55 s  sd 1.07   [17.1 18.5 18.0 18.9 16.4 16.4]
paired delta +0.70 s (+3.8%), sd 1.28, t = 1.34, faster in 4/6 pairs
```

**Below the 2-sigma bar this project applies to every other decision**, so
it is reverted. The reading is that the locked section is dominated by
read_raw_frame -- the actual bitshuffle-compressed frame I/O, which no cache
removes -- not by the open and traversal. read_metadata still ran per frame
under the lock and was not addressed, but if the whole open plus layout plus
traversal is worth under 4%, metadata will not be worth much more.

**Do not redo this.** The patch is correct and produced byte-identical
output throughout; it simply does not pay. If the remaining synchronisation
cost is ever worth attacking, the target is the chunk barriers of 12.1, not
the file open.

### 12.5 A measurement hazard on this machine

McAfee StatefulFirewall sits at ~200% CPU for long stretches, apparently
scanning files as benchmarks write them, driving load average to 58. During
one such burst the committed baseline measured 174.9 s where it had measured
17.0 s, and an intermediate reading of 1878.9 s led to this change being
reverted once on data that the control run then invalidated. Any timing here
needs a control run from the same minutes, and a load check beside it.

## 13. DIVBOX: sigma_D in the in-plane box sizing -- not accepted

### 13.1 What it does, and why it is a gradient and not a magnitude

The regional half-box map is measured from strong spots, which sit at low
resolution: 1797 of them over 25 frames on thaumatin. Its outer tiles are
therefore unsampled, and `SpotExtentEstimator::half_box_map` filled them by
copying the nearest measured tile **flat** -- no radial growth at all.

`DIVBOX ON` instead scales the nearest measured tile along the divergence
gradient. An angular spread sigma_D subtends sigma_D * |r| perpendicular to
the diffracted beam, and the panel is inclined to that beam by 2theta, so the
radial footprint is sigma_D * |r| / cos(2theta) = sigma_D * |r|^2 / D.

Only the **ratio** of that term between two tiles is used, so sigma_D
cancels. That is deliberate and necessary: PL does not measure beam
divergence independently. The run log reads

```
BEAM_DIVERGENCE_E.S.D.= 0.000  (DIVERGENCE not set)
AUTOSIGMA: SIGMAB=0.024 deg from spot sigma 0.70 px (DIVH=DIVV=0.048)
```

so sigma_D is back-derived from the same spot sigma the box map is built
from. Sizing the box from its magnitude would feed the box's own input
measurement back into itself. A 3-sigma_D box also comes out at 3.35-5.05 px
against the measured map's 5-9 px, i.e. smaller everywhere, with a
centre-to-edge gradient of 1.51x against the 3.3x that the sigma(eps1)
widths of PL_3D_EWALD_PROFILE_PLAN 8.5c actually show. Divergence geometry
accounts for under half the real broadening.

### 13.2 The paired verdict

Both 2400-frame sweeps from one binary; only the DIVBOX line differs.

```
REGIONAL BOX off:  5x5 half-box map [5..9 px]
REGIONAL BOX on:   5x5 half-box map [5..11 px] (scaled along |r|^2/D)
preds/integrated   off 8899156 / 1452871     on 8937147 / 1445873
```

| Rfree             | off      | on       | delta     | sigma | worse |
|-------------------|----------|----------|-----------|-------|-------|
| 1.30 A            | 0.18788  | 0.18892  | +0.00105  | 1.76  | 3/4   |
| 1.50 A            | 0.17650  | 0.17620  | -0.00030  | 3.67  | 0/4   |
| native-sum 1.30 A | 0.19290  | 0.19323  | +0.00033  | 0.51  | 2/4   |

**The two cutoffs disagree in sign**, and the disagreement is the finding.
DIVBOX only enlarges outer tiles, so it is most active at 1.30 A -- and 1.30 A
is the arm that got worse, by 1.76 sigma in 3 of 4 free sets. At 1.50 A the
outer shells are largely excluded, so the change should barely act there; a
3.67-sigma improvement at the cutoff where the lever is least active is more
readily explained by refinement drift than by the box. Integration feeds
positional refinement, which feeds prediction, and the counters confirm the
drift: predictions moved +0.43% and integrated **fell** 0.48% despite the
larger boxes, consistent with wider boxes marking more overlaps and
rejecting more slices.

So: not accepted, and `DIVBOX` ships default OFF. The keyword and the
gradient fill are kept, as `GAPFIT` and `PROFILE EPS3` were, so the
measurement can be repeated on another detector without rebuilding it.

A note on the control: unlike Stage C, the native-sum arm is **not** expected
to read 0.0000 here. The box feeds the summation column as much as the
profile column, so a small movement there is the lever acting, not a leak.
At 0.51 sigma it says the summation column barely noticed.

### 13.3 What would change the verdict

The gradient is right in direction and too shallow in magnitude. The honest
next step is not a bigger sigma_D coefficient but a **measured** outer-tile
box: the strong-spot population that builds the map stops at low resolution,
and no model of divergence recovers what it does not sample. A finer grid
than 5x5 would not help either -- it would subdivide the same 1797 spots.

## 14. Bounded batches: implemented, measured, reverted

A parallelism design review proposed bounding work in flight independently of
the post-refinement period, on the premise that the OpenMP loop "allocates an
outcome slot per frame in the whole scan and retains each frame's
`ProcessResult` until the parallel loop completes", and judged this "low risk
to the numerical path".

Both halves of that turned out to need qualification. The second is addressed
in 14.1, the first — the part that killed the change — in 14.3.

### 14.1 The numerical risk the review missed

`chunk_size` is `want_periodic_postref ? max(1, postrefine_period)
: (last - first + 1)`, so the whole-scan chunk arises precisely when
post-refinement is OFF. In that mode the pre-pass that seeds `profile_prior`
is skipped (it is gated `if (multi && want_periodic_postref)`), so
`pool_profiles` runs exactly once, after every frame is integrated, and
`profile_prior` is null for every frame.

Split the scan into batches naively and `pool_profiles` fires per batch,
seeding a prior that later batches fit against. **The intensities change.**
Bounded batching is therefore not a free refactor: it requires decoupling
memory batching from profile pooling.

The implementation did decouple them — `accumulate_profiles` per batch in
frame order, `commit_profiles` only at the true chunk end, prior added last,
preserving the floating-point add order of `ProfileAccumulator::add`. It
worked: output was byte-identical at both 300 and 1200 frames.

### 14.2 The measurement

`POSTREFINE OFF`, same input deck, peak RSS from `/usr/bin/time -l`:

| frames | baseline | bounded (`batch=40`) | delta | md5 |
|--------|----------|----------------------|-------|-----|
| 300    | 2.94 GB  | 3.15 GB              | +0.21 | identical (`ade1361e...`) |
| 1200   | 4.39 GB  | 4.51 GB              | +0.12 | identical (`72fc2cc7...`) |

Peak memory went **up** at both lengths. The growth slope is unchanged:
baseline +1.45 GB over 900 extra frames, bounded +1.36 GB — ~1.5 MB/frame
either way. `ctest` 91/91.

### 14.3 Why it cannot work, and where the memory actually is

`append_process_result` (ControlSession.cpp:2018) moves every frame's payload
into a single accumulator that outlives the parallel loop:

```cpp
acc.predictions.insert(acc.predictions.end(), move_iterator(one.predictions...));
acc.integrated.insert(...);
acc.meas_observations.insert(...);
acc.profile_observations.insert(...);
acc.mtz_reflections.insert(...);
acc.mosflm_reflections.insert(...);
```

The review's premise is accurate — the outcomes vector does span the scan —
but irrelevant. The serial consumer moves the payload *out* of each outcome
into `acc`, which is retained until PROCESS ends regardless of batch size.
Bounding work in flight frees the outcome shells earlier; the 2.26 MB/frame
has already migrated somewhere unbounded. The extra batch bookkeeping is
pure cost.

Per-frame retained payload (from a `sizeof` probe and sweep counters, 3708
predictions / 605 integrated per frame): `profile_observations` 869 KB,
`profile_learned` 556 KB, `meas_observations` 521 KB, `predictions` 261 KB,
rest 109 KB = **2.26 MB/frame**, i.e. 0.66 GB at 300 frames, 2.65 GB at 1200,
**5.30 GB at 2400**. That projection is real; it simply does not live in the
outcomes vector.

**Do not redo this.** Batching the parallel loop cannot bound PROCESS memory
while `append_process_result` concatenates into a scan-lifetime accumulator.
Reverted; patch preserved outside the tree.

### 14.4 What would actually bound it

Spilling `acc` to disk per batch and reloading on demand. This is a much
larger change than the loop refactor: CORRECT consumes the full
`meas_observations` and `profile_observations` lists for scaling and the
error model, so it needs a real spill-and-reload path. Worth doing only if
2400-frame runs with post-refinement disabled become a routine mode — the
shipped configuration chunks at 25 and peaks near 0.06 GB of outcomes, and
even the 1200-frame `POSTREFINE OFF` baseline measured here sat at 4.39 GB
of 16 GB physical, nowhere near failing.

### 14.5 Review items already settled elsewhere

- *Pipeline image reads / per-worker file handles* — the per-frame `H5Fopen`
  removal was built and A/B tested; +3.8% at t = 1.34, below the bar. See
  12.4. The locked section is dominated by `read_raw_frame`, not the open.
- *Stage timings and a scaling report* — measured in 12.1. PROCESS is already
  parallel (`NPROC` 1..10 → speedup 1.00..5.25), and efficiency collapses at
  6 threads, the performance-core count on this machine.
- *Keep frame order and refinement boundaries stable* — already the case; the
  bounded-batch implementation preserved it and still lost.

Unaddressed: cancellation on failure (review item 4). A frame error is
recorded and the rest of the chunk still runs before the serial consumer
throws.

## 15. STAGETIME: the HDF5 mutex is not the bottleneck

Review item 3 asked for per-stage timings and a scaling report, on the
premise (review's own section 2) that "the HDF5 reader protects its HDF5
calls with one process-wide mutex ... that makes HDF5 I/O a likely limit on
`NPROC` scaling".

Section 12.1 answered the scaling half with an `NPROC` sweep, and section
12.4 rejected the handle cache on an A/B. Neither said where the time
actually goes. A sampling profiler cannot settle it either: a thread blocked
on a mutex and a thread blocked at an OpenMP barrier both read as a wait.

`CONTROL STAGETIME ON` (bare keyword, default OFF) accounts PROCESS wall
time by stage, summed over threads. `Read` is inclusive; lock wait, locked
and decode are its parts.

### 15.1 The measurement

300 frames, shipped config, 10 threads:

```
  stage                      seconds       %
    read                       37.83    14.2%
      hdf5 lock wait          3.06     1.1%
      hdf5 locked             2.31     0.9%
      decode                 32.44    12.2%
    request                    49.01    18.4%
    integrate                 179.99    67.5%
  --
  parallel total              266.82
  collect (serial)              4.42
  wall                         38.87
  parallel speedup              6.86x over 10 thread(s)
```

**The mutex region is 2.0% of parallel CPU** -- 1.1% blocked acquiring it,
0.9% holding it. Removing the lock entirely, by a thread-safe HDF5 build or
per-worker handles, cannot buy more than the 1.1% spent waiting. That is an
independent confirmation of 12.4, where the handle cache measured +3.8% at
t = 1.34 and was rejected: both say the same thing by different routes.

What "reading" actually costs is **decode, 12.2%**, and decode already runs
outside the lock, in parallel.

### 15.2 The real serial constraint

`collect (serial)` is 4.42 s against 38.87 s wall -- **11.4% of wall time on
one thread**. By Amdahl that caps speedup near 8.8x however many threads are
added, which brackets the measured 6.86x with barrier idling making up the
rest. The serial consumer, not HDF5, is what bounds `NPROC` scaling.

This also reframes 12.1's observation that efficiency collapses at 6 threads
(the performance-core count on this machine): E-core stragglers and a fixed
serial tail compound.

### 15.3 What this says to do next

- **Do not pursue review item 2** (prefetch pipelining, thread-safe HDF5,
  per-worker handles). The entire addressable cost is 1.1%.
- `request` at 18.4% is larger than expected for prediction setup and has
  never been profiled at leaf level. It is the second-largest column and the
  obvious next target after `integrate`.
- `integrate` at 67.5% is where the time is, as it should be. The two
  accepted wins in section 12 came from there and from `request`.

### 15.4 Containment

Reporting only. Probes are per-frame, not per-pixel, and compile to one
relaxed atomic load when the keyword is off. Verified byte-identical with
STAGETIME on and off (`98c7ffda...`), bad arguments rejected, ctest 92/92.

## 16. Profiling `request`: a memory win, and a misread profile

Section 15.3 named `make_process_request` (18.4% of parallel CPU) as the
next target. Sampling its subtree pointed somewhere that turned out to be
wrong, and the useful result came from the surrounding reading rather than
from the profile itself.

### 16.1 What the profile said

A 30 s sample of a 900-frame run, attributed to the `make_process_request`
subtree (59 top-level nodes, 19532 inclusive samples):

| leaf | samples | % of request |
|------|---------|--------------|
| `__psynch_mutexwait` | 16265 | 83.3% |
| `_platform_memmove` | 1272 | 6.5% |
| `atan2` | 762 | 3.9% |
| `hypot` | 505 | 2.6% |
| `build_trusted_mask` | 196 | 1.0% |

The reading was that the 18.1 MB `measurement.trusted_mask = *trusted` copy
at the end of the cached-mask block was driving allocator lock contention.

### 16.2 What the A/B said

Sharing the mask by `shared_ptr` instead of copying it, four interleaved
pairs on frames 1600-1699 with two prebuilt binaries:

```
copy   19.79  19.01  19.11  19.09   mean 19.25
share  20.09  18.87  19.21  18.45   mean 19.16
paired delta 0.09 s (0.5%), faster in 3/4
```

**No speedup.** Whatever those mutex waits are, the mask copy was not their
cause -- so the 83% attribution should not be trusted. The likely fault is
the attribution itself: `sample`'s call graph marks depth with a `+ ! : |`
prefix whose width is not a reliable depth measure, so leaves can be
assigned to the wrong subtree. Treat subtree percentages from that parse as
indicative only; the per-stage totals in section 15 come from explicit
probes and do not share the weakness.

### 16.3 What it did buy

Peak RSS over the same 100-frame run:

| | peak RSS |
|---|---|
| copy | 2650 MB |
| share | **2276 MB** |

**-374 MB, -14%.** The settings member was held by value while every
consumer reads it through a `const std::vector<std::uint8_t>*`, so each
frame on each of 10 threads allocated, filled and freed an 18.1 MB buffer
that nothing mutates. `defpix_mask` in the same struct was already a
`shared_ptr<const ...>`; this makes `trusted_mask` match.

Worth recording: after section 14 showed bounded batches save nothing, this
is the only change so far that has actually reduced PROCESS peak memory.

Byte-identical (`9e8a1a26...` on 100 frames, `98c7ffda...` on the 12-frame
default), ctest 92/92.

### 16.4 Where atan2 and hypot come from: measured, and left alone

The subtree parse put `atan2` + `hypot` + `sin` at 6.5% of `request` while
crediting `build_trusted_mask` itself with only 1.0%, which read as though
the transcendentals were reached from somewhere the section 12.2 cache does
not cover. They are not: they are that function's own children, and the
parse simply credits a leaf to the subtree rather than to its immediate
parent.

`TrustedRegion.cpp` does, per pixel, exactly what the profile shows --
`hypot(dc, dr)` for the radius test, then `d_of_pixel` with a second
`hypot`, an `atan2` and a `sin`. On an 18.1 Mpixel Eiger that is ~72 M
transcendental calls per rebuild.

A dedicated probe (`Stage::TrustedMask`, inside the cache-miss branch, so it
counts rebuilds only) prices it, 300 frames:

```
    request                    46.18    16.3%
      trusted mask build        5.86     2.1%
    integrate                 205.86    72.9%
```

**2.1% of parallel CPU.** The section 12.2 cache already took this from
per-frame to per-POSTREFINE-block (96 rebuilds over a 2400-frame sweep
instead of 2400), and that was the win -- it moved `build_trusted_mask` from
the 4th-largest leaf, ~29% of leaf time, to this.

Removing the transcendentals outright is possible and exact: `d_of_pixel` is
strictly decreasing in radius, so `d < dmin` is `rad > rad(dmin)` and
`d > dmax` is `rad < rad(dmax)`, with `rad(d) = dist * tan(2 asin(lambda /
2d))` computed twice per rebuild instead of per pixel. Doing it without
risking a boundary pixel flipping on floating-point rounding needs a guard
band around each threshold where the exact form still runs.

**Not worth building.** The ceiling is 2.1%, the realistic gain is nearer
1.5% once the loop and the stores remain, and GAPFIT was judged below the
bar at 1.3-1.6 sigma for a change with far better odds of mattering. Noted
here so the next person does not re-derive the inversion.

### 16.5 The other 14.2%, attributed: it is lock blocking, not work

Section 16.5 previously recorded the unattributed 14.2% of `request` as the
open question. Two more probes close it.

`Stage::MaskBlock` brackets the whole cached-mask section -- cache hits
included, not just the rebuild branch that `Stage::TrustedMask` covers --
and `Stage::MaskKey` brackets the `ostringstream` that builds the cache key.
300 frames, shipped config, 10 threads:

```
    request                    46.80    16.1%
      mask block (all)         47.49    16.3%
        cache key               0.01     0.0%
        mask rebuild            6.16     2.1%
    integrate                 205.35    70.5%
  parallel total              291.27
  collect (serial)              4.51
  wall                         41.70
  parallel speedup              6.99x over 10 thread(s)
```

`request` is *almost entirely* the mask block: 47.49 s against request's own
46.80 s, the small excess being probe overhead and the nesting of the two
counters. Within it the cache key is free (0.01 s) and the rebuild is 6.16 s.
The remaining ~41 s is nine threads blocked on `trusted_cache_mu_` while one
thread rebuilds the mask at each geometry change.

So the sampling profiler's `__psynch_mutexwait` finding in 16.1 was real
after all. What 16.2 disproved was the *cause* I assigned to it: the 18 MB
mask copy. The waits are the cache mutex, not the allocator. Having the lock
right and the cause wrong is why removing the copy bought nothing.

### 16.6 This qualifies section 15's percentages

A column in the STAGETIME report can be large without being work. "Parallel
total" sums per-thread wall clock, so a thread blocked on a mutex bills the
same as a thread computing. Of `request`'s 16.1%, real work is ~2.1% and the
rest is blocking.

The wall cost is correspondingly small. One rebuild is ~64 ms and happens
once per POSTREFINE chunk, so over a 2400-frame sweep at chunk 25 the serial
mask section costs ~6 s of a ~1243 s PROCESS, about 2%. Nine threads idling
through it is visible in CPU accounting and nearly invisible in wall time.

The fix is cheap if it is ever wanted: geometry is frozen for the duration
of a chunk, which is exactly why `chunk_size` is pinned to the POSTREFINE
period (section 14.1). The mask could therefore be built once in the serial
section before the parallel region opens, and the threads would never
contend for it at all. Not done here: 2% of wall, against the 2-sigma bar
that GAPFIT failed at 1.3-1.6 sigma.

### 16.7 Integrate bisected in section 17

`integrate` is ~70% of parallel CPU. Section 17 bisects it.

## 17. Bisecting integrate: prediction costs 3x what integration costs

### 17.1 The five sub-stages

`ProcessPipeline::run` divides into the postrefinement probe, the main
predict, the peak-box sizing, the integration dispatch (profile fit / MEAS /
summation) and the per-observation row building. Five probes, one per phase.
300 frames, shipped config, 10 threads, two runs at different machine load:

```
                        run A              run B
    integrate         188.11  70.9%     117.68  64.9%
      postref probe     0.00   0.0%       0.00   0.0%
      predict         141.15  53.2%      83.34  45.9%
      box sizing        0.00   0.0%       0.00   0.0%
      fit / measure    46.26  17.4%      33.85  18.7%
      rows + metadata   0.70   0.3%       0.50   0.3%
```

The partition closes to the rounding: 83.34 + 33.85 + 0.50 = 117.69 against
integrate's 117.68. There is no unattributed remainder.

**Prediction costs 2.5-3.5x what integration costs.** Across three runs the
ratio was 3.54, 3.05 and 2.46. The stage that produces the intensities --
profile fitting, background, summation, the entire numerical core -- is
17-19% of parallel CPU. Deciding *which* reflections to integrate is 46-53%.

Two zero rows are correct, not broken probes:

- `postref probe` is 0.00 because `pipeline_postref` requires
  `postrefine_period <= 0` (ControlSession.cpp:3327). With the shipped
  periodic POSTREFINE the in-pipeline probe predict is skipped and
  refinement happens in the serial consumer, inside `collect`.
- `box sizing` is 0.00 because `half_box_map` is populated, so the
  image-sizing branch never runs. That confirms the regional box map is
  active on this path.

### 17.2 Inside predict: 757 candidates per reflection emitted

Clocking the prediction loop per candidate is not possible -- it runs
~2.8M times per call, and a `steady_clock` read costs more than the work it
would measure. So `Tally` counts instead: a register increment per
candidate, one atomic add per frame. Same 300 frames:

```
  predict calls                    375
  h/k/l triples             1046312250   100.0%
  past resolution            505721750    48.3%
  past absences              505721750    48.3%
  past cusp                  505721750    48.3%
  Ewald phi roots            955665950    91.3%
  emitted                      1381727     0.1%
```

375 calls for 300 frames: FINDSPOTS (`RANGE 1 50`) and the probe passes
predict too. Per call that is 2.79M candidates, 1.35M surviving resolution,
2.55M Ewald root evaluations and 3685 reflections emitted.

The two ratios that matter are independent of the call count:

- **757 h/k/l triples examined per reflection emitted.**
- **692 Ewald root evaluations per reflection emitted** -- each one a
  rotation matrix, a cross product, two norms, a `hypot` and two `norm_cdf`.

### 17.3 Two filters that reject nothing

`past absences` equals `past resolution` to the digit, and `past cusp`
equals `past absences` to the digit. Neither rejects a single candidate.

`exclude_cusp` defaults false, so that test never runs -- expected.

The absence test is more interesting: it *does* run. `SYMMETRY 75` is P4, a
pure 4-fold rotation with no centering and no screw axes, so **P4 has no
systematic absences at all**. `gops.is_systematically_absent` is called on
all 505.7M survivors and rejects none of them.

That is a provable no-op, not a judgement call. Systematic absences arise
only from centering or from operations carrying a translation, so a group
whose `cen_ops` is trivial and whose operations all have zero translation
cannot produce one.

**Hoisted in section 17.7.**

Note this does not make section 12.3's reordering wrong. Running resolution
before absences is still correct and still saves the walk on rejected
candidates; it is simply inert in a group that has no absences.

### 17.4 The structural finding: almost all of predict is frame-invariant

Within a POSTREFINE chunk the geometry is frozen -- that is precisely why
`chunk_size` is pinned to the postrefinement period (section 14.1). Walk
`predict_rocking` against that fact:

| quantity | depends on | varies per frame? |
| --- | --- | --- |
| `d_A` | cell, h/k/l | no |
| `q0 = UB * hkl` | orientation, h/k/l | no |
| `phic` (Ewald roots) | q0, lambda, axis | no |
| `zeta`, `sigma` | q0, axis, mosaicity | no |
| `s1`, `x_mm`, `y_mm` | q0, phic, detector | no |
| period unwrap of `phic` | `fmid` | choice of period only |
| reach window test | `f0`, `f1` | **yes** |
| `frac` | `f0`, `f1`, `sigma` | **yes** |

Everything but the last two is identical for every frame in the chunk. PL
recomputes all of it from scratch 375 times: 1.05 billion resolution tests
and 956 million Ewald root solutions for a table that changes 12 times over
a 300-frame run.

This is the algorithmic gap with XDS, and it is almost certainly the whole
of the ~7x CPU difference. XDS generates the reciprocal-lattice points once
and walks the frames past them.

### 17.5 What the fix would look like

Build the invariant table once per chunk -- `(h, k, l, phic, zeta, sigma,
x_mm, y_mm)` for every root that lands on the detector -- sort it by
`phic`, and per frame binary-search the window `[f0 - reach, f1 + reach]`
and compute only `frac`. The per-frame cost would fall from 2.8M candidate
evaluations to a range scan over a few thousand entries.

Projected: predict goes from ~46-53% of parallel CPU to near zero, which on
the shipped sweep is roughly a 2x PROCESS speedup -- far larger than the
37% the two caches in section 12 bought together.

It is also a genuine refactor, not a cache: the table has to be invalidated
on every geometry change, it must be built in the serial section (the same
place the trusted mask should move to, section 16.6), and `predict` is on
the correctness-critical path in a way the mask is not. A byte-identity
requirement makes it tractable -- any deviation in the emitted set is a bug
-- but it is days of work, not hours.

### 17.7 The absence test, hoisted: correct, and too small to measure here

`SpaceGroupInfo::has_no_systematic_absences(gops)` decides once per predict
call what the loop was deciding 1.35M times:

```cpp
for (const auto& c : gops.cen_ops) {        // centring
    if (c[0] != 0 || c[1] != 0 || c[2] != 0) return false;
}
for (const auto& op : gops.sym_ops) {       // screw axes, glides
    if (op.tran[0] != 0 || op.tran[1] != 0 || op.tran[2] != 0) return false;
}
return true;
```

This mirrors gemmi's own `is_systematically_absent`, which reports an
absence only when a centring vector or an operation's translation gives a
non-integral phase for an hkl that operation leaves fixed. With every
translation zero, `has_phase_shift` reduces to `0 % DEN != 0`, which is
false for every hkl. Both prediction paths now clear `filter_abs` when the
predicate holds.

The predicate is sufficient, not necessary: a false answer costs only the
per-reflection test, which is always correct. So the test
(`tests/unit/test_absence_hoist.cpp`) checks the **implication** rather than
a list of group names -- for every one of the 230 space groups where the
predicate returns true, gemmi must find no absence anywhere in
|h|,|k|,|l| <= 8. It also checks the reverse loosely: every group the
predicate rejects does contain a real absence, so it is not needlessly
conservative anywhere in the table.

#### Size: computed, not measured

An isolated micro-benchmark puts one P4 absence test at **6.97 ns**, and
finds zero absences in 10.8M reflections -- confirming the no-op
independently of the unit test. Against the measured 505,721,750 calls per
300 frames:

```
505,721,750 x 6.97 ns = 3.52 s of thread-summed CPU
                      = 2.1% of the ~170 s user CPU for the run
                      ~ 0.5 s of wall
```

**End-to-end A/B cannot resolve that on this machine.** Fourteen runs, two
prebuilt binaries, interleaved arms:

```
wall   base  36.27 37.05 33.48 36.26   hoist  33.92 33.71 40.07 37.49
user   base 173.74 182.38 152.98       hoist 161.49 197.27 158.16
```

Paired deltas scatter either way; the user-CPU t statistic is 0.33. Load
average swung from 7 to 26 during testing with McAfee StatefulFirewall
active (section 12.5), and user CPU proved as noisy as wall -- contention
inflates the work itself, not just the preemption. A 2% effect sits well
inside +/-9% run-to-run noise.

#### Why it is kept anyway

Unlike GAPFIT or DIVBOX, this is not a lever with a tradeoff to judge: it
changes no output at all. `process.mtz` was byte-identical in all fourteen
A/B runs (`a04cd3d9...`) and on the 12-frame default path
(`98c7ffda...`). The question is therefore not "is the gain significant"
but "is it strictly less work", and it is: 505.7M calls removed, 375
predicate evaluations added. ctest 93/93.

The honest summary is that this is a 1-2% change recorded with its true
size rather than a measured win. It was worth doing because it is provable
and free; it is not worth repeating the measurement on this hardware.

### 17.8 Built in section 18

Section 18 builds the table.

### 17.9 What this changes about the earlier conclusions

Section 15 read the HDF5 mutex at 2% and concluded the limit was not I/O.
That stands. Section 16 found `request` to be mostly lock blocking. That
stands too. But both were looking for the bottleneck in the wrong half of
the program: it is in `integrate`, and within `integrate` it is not the
integration.

Section 12.3 hoisted the reciprocal matrix out of the prediction loops for
a measured 11% -- the right region, reached by reading the code rather than
the profile. Section 17 says that region holds roughly another 2x.

## 18. The frame-invariant prediction table (PREDTABLE)

Section 17.4 found that within a refinement chunk every quantity the
prediction loop computes, except the reach window and the partiality,
depends only on frozen inputs. This builds the table that follows from
that, behind `CONTROL PREDTABLE ON` (default OFF).

### 18.1 Result

300 frames, shipped config, 10 threads, one binary, only the PREDTABLE line
differing:

| | off | on | |
| --- | ---: | ---: | --- |
| user CPU | 165.36 s | **69.77 s** | **-58%** |
| wall (`time -l` real) | 39.36 s | 29.60 s | -25% |
| predict, thread-summed | 127.22 s (53.2%) | 42.51 s (27.2%) | -67% |
| Ewald roots evaluated | 955,665,950 | 14,422,316 | **66x fewer** |
| peak RSS | 1945 MiB | 2087 MiB | +142 MiB |
| `process.mtz` | a04cd3d9... | a04cd3d9... | identical |
| preds / integrated | 1119615 / 181629 | identical | |

Byte-identical on 12 frames (98c7ffda...), on 300 frames (a04cd3d9...) and
across the +/-180 degree wrap at frames 1195-1210 (4b4c2566...).

Replicated, three further interleaved pairs on the same binary. These ran
under heavy load -- the off arm's wall time reached 247 s against 39 s in
the clean pair, and its user CPU inflated with it, the contention effect
section 17.7 found -- so read the ratios, not the absolutes:

```
         off user    on user    ratio
clean      165.36      69.77     0.422
pair 1     161.94      72.87     0.450
pair 2     240.61     110.39     0.459
pair 3     249.44      74.38     0.298
```

**On wins every pair, on both wall and user CPU, and every single on-run
beats every single off-run outright.** Mean ratio 0.407. `process.mtz` was
a04cd3d9... in all eight runs of both arms. Unlike the absence hoist in
17.7, this effect is far outside the +/-9% noise this machine imposes and
needed no computed estimate to see.

The window arithmetic checks out against the measurement. `reach_max` is
`2 * hypot(sigma_M/min_zeta, sigma_D)` = 2.56 degrees at the applied
mosaicity, so the padded window is `0.15 + 2 * (2.56 + 0.15)` = 5.57 degrees
of 360, or 1.55%. The probe reports 38,459 roots scanned per call out of a
2,548,442-entry table: **1.51%**.

### 18.2 Why byte-identity is structural rather than hoped for

Three decisions carry it, and the second two were not in the original plan.

**One inner body.** The per-root work was first extracted into `emit_root`
as a pure refactor, and that refactor alone was verified to reproduce
98c7ffda... before any table existed. Both the enumeration path and the
table path now call that one function, so they cannot drift. Byte-identity
between them is a property of the structure, not something to re-verify
after every edit.

**The table stores the solver's RAW phi, unmodified.** Everything
downstream of the period unwrap -- `s1`, `zeta`, `sigma`, the detector
position -- is recomputed per frame rather than cached. That looks wasteful
until one reads the unwrap:

```cpp
const double phic = phic_raw + 360.0 * std::round((fmid - phic_raw) / 360.0);
```

`s1` is built from `sin`/`cos` of an angle that **depends on the frame**. A
root near the sweep wrap is handed 359.99 on one frame and -0.01 on
another: mathematically the same rotation, different in the last ulp.
Caching `x_mm` would have been a 1-ulp discrepancy waiting for a
detector-edge boundary to flip.

**Only frame-independent filters run at build time.** Resolution,
systematic absences and the cusp test depend solely on (h, k, l) and frozen
geometry. The zeta cut and the on-detector test would have shrunk the table
considerably, but both read `s1`, so hoisting them carries the same ulp
hazard. They stay in the per-frame path.

### 18.3 Correctness does not rest on the chunk claim

The table is cached on the bit patterns of everything it depends on: the
nine UB elements, the cell, wavelength, spindle, dmin/dmax, mosaicity,
divergence, min_zeta, the cusp and ice settings and the space-group
pointer. A geometry change simply misses and rebuilds.

That matters more than it sounds. "Geometry is frozen per chunk" is a claim
about ControlSession's refinement schedule, and if it were ever false -- a
new keyword, a reordered refinement, a per-frame correction -- a design
that assumed it would silently emit wrong reflections. Here it would only
run slowly. Only speed depends on the claim.

### 18.4 What is still on the table: the build is under a lock

`predict` is 42.51 s, not the ~6 s the remaining arithmetic implies, and
parallel speedup fell from 6.42x to 5.35x. The table is built inside the
mutex, so nine threads block while one builds it, twelve times over 300
frames.

This is exactly the pattern section 16.5 measured on the trusted mask, and
16.6's fix applies verbatim: build it in the serial section before the
parallel region opens, which is sound precisely because geometry is frozen
for the chunk. Another ~2x in `predict` is sitting there, and it would take
the two remaining serial-section rebuilds (mask and table) in one change.

The +142 MiB is after a reserve hint taken from the previous build's size,
which removed 122 MiB of growth-doubling transient. The remainder is the
table itself (2.55M roots) plus the old table staying alive until the new
one is published.

### 18.5 Kept behind a keyword

Default OFF, like GAPFIT, DIVBOX and PROFILE EPS3. Byte-identity is proven
on one dataset in one space group, not in general, and the hazards in 18.2
are the kind that show up on a different geometry rather than a different
frame. `PREDTABLE ON` is the switch; `tests/unit/test_phi_window.cpp`
pins the wrap arithmetic, checking completeness exhaustively over 20,000
randomised windows because a window that is too wide costs time while one
that is too narrow drops reflections.

### 18.6 An environment note

Mid-session `ctest` aborted `ipmosflm_perf`, `spot_list` and `spot_finder`.
Not a code failure: the volume had reached 100% with 136 MiB free. The
cause was this project's own diagnostics -- 119 `profile_fit.csv` dumps at
about 1 GiB each, 17 GiB in total, from completed and documented runs.
Clearing them returned the disk to 97% and the suite passed 94/94 three
times running. Anyone doing sweep work here should expect to clear those.

## 19. PROFILE 3D: why it fails, and one fix that was built and reverted

A head-to-head of PROFILE 3D against the 2D path (100 frames, 1.50 A, four
shared free sets) put 3D at Rfree 0.4930 against 2D's 0.2093. This section
records where that comes from. Two findings stand; one attempted fix does
not.

### 19.1 The reported 3D-vs-2D gap was measured across three space groups

pointless chose a different symmetry for each arm:

    PL 2D                 P 41 21 2  (correct)   21904 uniq   53.7% compl
    3D default box        P 4 2 2                21685 uniq   53.0%
    3D PEAKHALF 9         C 2 2 2                30264 uniq   37.8%

So the first 3D-vs-2D Rfree numbers were refinements against differently
indexed data and are not comparable. Note the P422/P41212 difference does
NOT change the merge: they share point group 422, and merging depends on
the point group, so the merge statistics for the default arm are identical
either way. What it changes is the space group written into the MTZ, which
dimple refines the P41212 reference model against. C222 is point group 222
and is a genuine symmetry difference -- hence ~30k uniques instead of ~22k.

Every comparison below therefore forces CHOOSE SPACEGROUP P 41 21 2 in
pointless. Anyone comparing PROFILE 3D arms must do the same; without it a
change that only moves sigma can flip the symmetry assignment and the
Rfree difference is then symmetry, not data.

That sensitivity is itself a result: pointless weights its symmetry-element
correlations by sigma, and a change leaving <I> identical to 0.1 while
lowering sigma ~37% moved the default arm from P422 to C222.

### 19.2 PROFILE 3D never measures the spot, so its box is 3 px

run_process_profile_3d is dispatched at ControlSession.cpp:4097, BEFORE the
measurement pre-pass, which lives inside the else branch at :4436. The 3D
path structurally never reaches it, so spot_peak_half_px and half_box_map
both stay unset and :3192 falls through to

    measurement.peak_half_px = std::min(5, max_half);

with max_half = 0.5 * min(SEPARATION) / pixel = 0.5 * 0.57 / 0.075 = 3.8
-> 3. The 2D arm logs "REGIONAL BOX: 5x5 half-box map [5..9 px]"; the 3D
arm logs no such line at all. Neither Shoebox.cpp nor Profile3d.cpp ever
consults half_box_map.

The comment at :3183 already warns about this cap: "on CCP4 insulin it
kept 7x7 boxes round ~11 px spots (38% of the flux)."

Measured, 100 frames, <I> summation by shell:

    d (A)     2D   3D def   PEAKHALF 5   PEAKHALF 7   PEAKHALF 9
     5.14   45.3     29.4         31.0         31.3         31.6
     3.04   33.0     17.0         21.2         22.8         23.6
     2.37   12.8      4.4          7.2          9.6         11.2
     2.03    7.7      2.0          4.0          6.4          8.4
     1.79    3.3      0.7          1.6          2.7          3.8
     1.62    1.7      0.3          0.7          1.2          1.8
     1.48    1.0      0.2          0.5          0.7          1.0

Negative-intensity fraction at 2.03 A falls 0.371 -> 0.261 -> 0.179 ->
0.145 (2D: 0.066). Monotone in box size, as truncation predicts.

Paired Rfree at forced P41212 confirms it is the dominant effect:

    3D default box   0.4930
    3D PEAKHALF 9    0.3950     -0.0981

PEAKHALF 9 is NOT a usable workaround on its own -- Rfree is still 0.395
against 2D's 0.209 -- but it is by far the largest single move any 3D
change has produced, and it localises the primary defect.

A separate, smaller effect remains at low resolution: at PEAKHALF 9 the two
inner shells stay ~30% low in summation (31.6 vs 45.3) while the profile
column there recovers fully (<IPR> 30.5 -> 57.4, above 2D's 54.5).
Summation is sensitive to a background pedestal and profile fitting is not,
which points at the PLANAR background model failing over a wide box near
the beam centre where the scatter halo is steep.

### 19.3 Neighbour-overlap masking: implemented, measured, reverted

Hypothesis: the 3D path has no equivalent of the 2D path's
in_neighbour_peak (MeasurementBox.cpp:138), so with bg_rim forced to
max(bg_rim_px, 8) the rim spans peak_half -> peak_half+8 and is partly made
of neighbouring reflections; the plane rides up on their flux and
sum(od - b) comes out low. At PEAKHALF 9 the box is 35 px, 4.6x the
0.57 mm SEPARATION.

Built: neigh_cols/neigh_rows/overlapped on ShoeboxRequest and Shoebox,
in_neighbour_peak_3d applied in fit_background_3d's rim sampling, and
neighbour lists built in run_process_profile_3d. Two departures from the
2D design were necessary and are worth keeping in mind if this is ever
revisited:

  - O(n^2) is not viable. The 2D path compares ~1.4k predictions per frame;
    the 3D seed map holds every unique HKL of the run (67316 here), i.e.
    ~4.5e9 pairs. A spatial grid visiting the 3x3 cell block around each
    seed is needed, with FLOOR division for the bucket index -- a predicted
    centre just off the detector edge is negative, and truncation toward
    zero puts -1 and +1 in the same cell.
  - A purely spatial test is wrong in 3D. Over a long sweep it masks rim
    voxels against reflections never simultaneously present. The test must
    be gated on |peak_frame_i - peak_frame_j| < nphi.

A unit test on a synthetic box with a broad neighbour pedestal (a spike is
what the existing 3-sigma clip already removes; a pedestal is what it
cannot) showed the mechanism works where neighbours exist:

    truth=16227.3  unmasked=14215.7  masked=16223.7  bias=12.4%  recovered=99.8%

**But the premise is false on this crystal.** The run reports

    SEPARATION 7.60 x 7.60 px; 0 / 69036 reflections overlapped,
    66654 neighbour footprints masked from backgrounds

Zero overlaps, ~1 neighbour footprint per box. 0.57 mm is a PARAMETER
DEFAULT, not this crystal's spot spacing: the real nearest-neighbour
distance is ~36 px. <I> moved by <1% in every shell.

Paired Rfree at forced P41212, 2x2 on box size and masking:

                       unmasked   masked     delta
    default box (3)      0.4930   0.5035    +0.0105  worse 4/4, ~2.0 sigma
    PEAKHALF 9           0.3950   0.3949    -0.0001  nil

And internal consistency at the default box degrades sharply:

                       Rmeas all / inner
    default, unmasked      0.339 / 0.057
    default, masked        0.522 / 0.200     3.5x worse inner

Mechanism for the harm: with peak_half = 3 the rim is only 3 -> 11 px, and
excluding a neighbour's 7x7 footprint removes a large and ONE-SIDED chunk
of it, so the TILTED plane's gradient is extrapolated across the gap. In
the 2D path the rim is 4 px and neighbours are rare, so the same exclusion
costs little. Here it costs more than the contamination it removes, because
there is almost no contamination to remove.

**Do not redo this.** Reverted: neutral at the box size that works, 2.0
sigma worse at the shipped box, and the motivating hypothesis is dead at
this spot density. The implementation was correct and tested; it is the
premise that failed. It would only be worth revisiting on a genuinely dense
pattern, and only together with a background model that tolerates
asymmetric rim loss.

### 19.4 CORRECTION: the win is geometry refinement, not box sizing

Commit ec6e6f5 is titled "size the box from the spots" and 19.4 below
attributed -0.2442 Rfree to box sizing. **The number and the code change are
right; the mechanism is wrong.** Attribution series, all at forced P41212,
100 frames, 1.50 A, four shared free sets:

    arm                      postref  box    Rfree    Rmeas all/in/out
    PL 2D                      --     map    0.2093   0.138/0.066/0.866
    3D baseline                off     3     0.4930   0.339/0.057/-28.329
    3D + postref                on     3     0.2483   0.214/0.120/1.536
    3D + postref + map          on    2-4    0.2488   0.215/0.120/1.509
    3D + postref + PEAKHALF 9   on     9     0.2567   0.308/0.129/1.412

Pinning the box to 3 -- the BROKEN BASELINE'S OWN VALUE -- recovers 0.2483.
The regional map contributes -0.0005, i.e. nothing. The entire improvement
is the IDXREF-style geometry pre-refinement that moving the dispatch below
the pre-pass incidentally enabled -- the very thing an earlier guard
excluded on purpose to keep box sizing attributable.

Two corrections follow from this.

**The map's range was misread.** "REGIONAL BOX: 5x5 half-box map [5..9 px]"
prints 2h+1, not h. The map's actual contents here are

    3 3 3 3 3 3 3 3 3 3 3 3 2 3 3 3 3 3 3 4 3 3 3 3 4   (fallback 3, scalar 4)

so halves of 2..4, overwhelmingly 3 -- no larger than the old fallback, and
SMALLER than the measured scalar of 4 for most reflections. 19.2's header
("PROFILE 3D never measures the spot, so its box is 3 px") describes a real
gap that turns out not to matter: 3 px is the right box here.

**PEAKHALF 9 is retired as a fix.** Its earlier -0.0981 (0.4930 -> 0.3950)
was measured WITHOUT geometry refinement and was a workaround for misplaced
predictions, not a box fix: a 19x19 box catches the spot even when the
prediction is several pixels off. With geometry refined the small box is
correctly centred and the large one only adds background -- 0.2567 against
0.2483, Rmeas 0.214 -> 0.308, I/sigma 4.9 -> 4.2. The two effects do not
add; the box substitutes for geometry, and worse.

Also worth recording as a reading error rather than a measurement error: the
guarded hoist produced bit-identical output, which was reported as evidence
that the guard had starved the pre-pass (296 strong spots against 1796). It
was that -- and simultaneously evidence that box sizing changes nothing,
which went unconsidered. Both readings fit the same observation; only the
expected one was reported.

### 19.4a The pre-pass hoist, as originally written

Done. The dispatch moved below the measurement pre-pass, and the regional
half-box map is now looked up per seed in run_process_profile_3d (the 3D
arm's log went from neither sizing line to exactly the 2D arm's):

    MEASUREMENT BOX: 1796 strong spots on 25 frame(s), sigma 0.69 x 0.72 px
                     (region max 1.05 px) -> peak +-(2sigma + 1) = 9x9
    REGIONAL BOX: 5x5 half-box map [5..9 px]

Paired four-set Rfree, forced P41212, 1.50 A:

    PL 2D            0.2093    Rwork 0.1752
    3D before        0.4930    Rwork 0.4426
    3D hoisted       0.2488    Rwork 0.2080    -0.2442, better 4/4

Merging statistics move the same way:

                     uniq    Rmeas all/in/out      I/sigma all/in/out
    PL 2D           21904    0.138/0.066/0.866     4.6/12.3/1.0
    3D before       21685    0.339/0.057/-28.329   1.4/11.4/0.0
    3D hoisted      22624    0.215/0.120/1.509     4.9/21.6/0.7

The negative outer-shell R-meas is gone, and <I>/sd now EXCEEDS the 2D path
overall (4.9 vs 4.6) and strongly in the inner shell (21.6 vs 12.3) --
consistent with the 3D box summing the whole reflection where the 2D path
emits partials. Negative-intensity fraction at 2.03 A fell 0.371 -> 0.092.

PROFILE 3D is still 0.0395 worse than the 2D path on Rfree (17.6 sigma,
worse 4/4), so this does not make it the better path; it makes it a working
one that can now be improved against a meaningful baseline.

Two things worth recording about how this was done:

  - A guard excluding PROFILE 3D from the IDXREF-style postrefinement (added
    to keep box sizing attributable) DEFEATED the hoist: with the autoindex
    geometry the pre-pass found 296 strong spots instead of 1796, too few to
    form the regional statistics, so half_box_max stayed unset, the box fell
    back to the beam-centre mean of 3 px, and the output was bit-identical
    to before. The pre-pass is designed to run after that refinement. The
    guarded run stands as the "neither" point of the series.
  - The measured SCALAR is not enough. "peak +-(2sigma + 1) = 9x9" is a HALF
    of 4, and the 5..9 px spread lives only in half_box_map, which neither
    Shoebox.cpp nor Profile3d.cpp had ever consulted. Wiring the map is the
    substance of the fix, not an increment on top of it.

Known cap, and the next increment: Profile3d.cpp:429 and :504 skip any box
whose peak_half differs from one global value (taken from the last box of
the Pass-1 loop), so with a varying map many reflections fall back to
summation only. The map holds ~5 distinct values here, so learning one
profile per distinct peak_half is a bounded change and is the obvious next
step.

### 19.4b Per-peak_half profile grouping: correct, and a no-op here

Profile3dFitter took peak_half from whichever box came last in pass 1 and
then discarded every box of a different size at :429 and :504, so with a
varying map most reflections silently fell back to summation for their IPR
column. The learn-and-fit block is now a loop over the distinct peak_half
values present, so those guards select a group instead of dropping it. The
groups partition the boxes, so each is visited exactly once.

    PROFILE 3D: peak_half 2:1217 3:61301 4:4772;
                profile fitted 65456 / 67290 (min_learners 1000)

min_learners = 1000 does not starve the split, as feared.

Measured against the identical run without grouping (the only clean pair:
both use the varying map, and the uniform-box arms make grouping a no-op):

    ungrouped   0.2393 0.2475 0.2551 0.2532   Rfree 0.2488
    grouped     0.2393 0.2475 0.2551 0.2532   Rfree 0.2488

Identical to four decimals in every free set, Rmeas within 0.001, while the
MTZs themselves differ (12a59d54 vs 2e3e86af). So the grouping does change
~9% of reflections' profile intensities and the downstream refinement is
insensitive to it -- because the map is 91% one value here.

KEPT, unlike the overlap masking in 19.3, on a different basis: that one was
2.0 sigma HARMFUL at the shipped configuration with a dead premise, whereas
this is exactly neutral, costs nothing, and removes a latent defect -- on a
dataset whose box map genuinely varies, the ungrouped code drops most
reflections from profile fitting without saying so. It buys nothing on this
crystal and should not be cited as an improvement.

### 19.5 Review points checked against the code

A review of the 3D path proposed five changes. Two were checkable and are
recorded here; the rest are consistent with 19.2-19.4.

  1. "Verify which columns aimless read; if it used I/SIGI the run did not
     test the profile fit." Checked: aimless logs "Selection of intensity
     type (Isum or Ipr) will be optimised" and "Profile fitted value Ipr
     will be used for 1st scaling", so the profile channel WAS read. The
     reality is the reverse of the concern -- the 3D arm never produced the
     Imid combination table that the 2D arm did (2D compared Imid 1/2/3 and
     chose 2), so it leaned on Ipr, which the shell tables show is its
     WEAKER column. Pre-hoist 3D numbers were therefore weighted toward the
     worse channel.
  2. "Profile3d.cpp clips background-subtracted voxels at zero and
     normalizes each learner by its peak maximum." CONFIRMED in code:

         const double v = std::max(0.0, od - b);   // clips at zero
         local[k] / peak_max;                      // peak-normalised

     The 2D learner keeps signed values and normalises by volume. This is a
     real and unaddressed bias source, and it compounds with the peak_half
     grouping cap above. Not yet measured.

  3. Resolution-dependent 3D profiles and subpixel alignment: consistent
     with 19.2 (spot width grows with 2theta, which is why the regional map
     mattered more than the scalar). Not attempted.
  4. use_phi_bg is hardcoded false at ControlSession.cpp:2639 -- already
     established. The NADD ablation is still unrun.
  5. Negative outer-shell R-meas was diagnosed as net-negative sum(I) and is
     gone after the hoist. Paired four-set Rfree has been the ranking metric
     throughout.

### 19.5a The learner's zero-clip and peak normalisation: tested, reverted

19.5 item 2 flagged these as a real bias source. Both were changed to match
the 2D learner (StandardProfile.cpp:504): signed background-subtracted
values instead of std::max(0.0, od - b), and per-learner unit VOLUME instead
of the learner's noisy peak maximum. flux_weighted was deliberately NOT
adopted -- it is off by default in 2D and FLUXWEIGHT is an already-rejected
lever, so the 3D path mirrors the 2D default rather than the estimator the
comment there prefers.

One correction to the premise first: peak-maximum normalisation is NOT by
itself a bias source. Pass 2 computes iprf = numer * pr_1 / pr_p2, and under
P -> P/V both numer -> numer/V and pr_p2 -> pr_p2/V^2, so the pr_1 factor
makes the estimate exactly SCALE-INVARIANT. What the normalisation choice
changes is the relative weight of learners when pooling, not any intensity.
The first-order defect is the zero-clip alone.

Measured, 100 frames, forced P41212, four shared free sets:

    Rfree   before 0.2488   after 0.2488   (identical in all four sets)
    Rmeas   before 0.215/0.120/1.509       after 0.215/0.120/1.509
    I/sigma before 4.9/21.6/0.7            after 4.9/21.6/0.7

The MTZs genuinely differ (2e3e86af vs 80860a34), as do every intermediate
refinement artefact, so this is convergence to within 4-decimal rounding and
not a stale run. The summation column is untouched, as expected. The PROFILE
column moved, and moved DOWN:

    d (A)    IPR before   IPR after   2D IPR    fP<0 before -> after
     5.14       51.4        45.2       54.5       0.027 -> 0.027
     3.04       34.1        28.0       39.6       0.050 -> 0.053
     2.37       11.0         9.0       13.9       0.078 -> 0.087
     2.03        5.7         4.6        8.1       0.118 -> 0.130
     1.79        2.0         1.6        3.4       0.222 -> 0.241
     1.33        0.2         0.2        0.2       0.564 -> 0.592

I/sigma on the profile column fell in every shell (11.63 -> 11.27, 6.25 ->
5.84, 2.97 -> 2.74, ...) and the negative fraction rose in every shell but
the first.

The direction is genuinely ambiguous. A clipped learner carries a positive
pedestal, which the 2D comment says over-reads sharp spots, so a LOWER IPR
is what correcting it should produce -- and 3D's IPR was 22% above its own
Isum before and 7% above after, against 2D's 20%. But more NEGATIVE profile
intensities in every shell is hard to read as a better estimator, and there
is no compensating gain anywhere.

REVERTED: no measured benefit on the ranking metric, a measurably noisier
profile column, and the theoretical argument cuts both ways here. Worth
revisiting only alongside whatever else is holding the 3D profile column
back, since on this data aimless' Imid selection absorbs the whole change.

### 19.6 What PROFILE 3D still needs

In order of measured size:

  1. DONE: geometry pre-refinement reaches the 3D path, -0.2447 Rfree
     (19.4). Box sizing and the regional map contribute nothing.
  2. DONE, neutral: per-peak_half profile grouping (19.4b).
  3. DONE, -0.0066: the batch-header phi range, which had left every 3D
     merge unscaled (19.7).
  4. REJECTED: resolution-dependent profiles, and finer spot-shape
     conditioning of any kind -- Rfree is monotonic in min_learners, the
     coarser the better (19.8).
  5. Whatever still separates 0.2422 from the 2D path's 0.2093. Box size,
     the regional map, neighbour overlap, the learner's zero-clip and peak
     normalisation (19.5a), profile conditioning (19.8) and -- per 19.10 --
     the profile SHAPE itself are all excluded by measurement: at matched
     I/sigma the 3D fit residual equals the 2D path's. What remains is the
     background model and sigma estimation, below.
  6. A non-planar background near the beam centre (19.2, last paragraph).
     The phi-slope term is measured and neutral (19.9); the curvature is
     not, and is the strongest remaining candidate.
  7. Sigma estimation (19.10, 19.11). Still the candidate: gof has no
     sigma in it, and the 3D arm reports I/sigma 3.90 vs 2D's 4.60 and
     R-pim 0.101 vs 0.083 on MORE observations, with Aimless fitting it
     ISa 18.7 vs 16.6. 19.11 tried the pre-LP variance floor and found it
     inert -- kPostLpSigmaFloor (LpCorrection.hpp:41) is the binding one.
     19.12 tested that across both arms: it is load-bearing, +0.0020 (2D)
     and +0.0047 (3D) when removed, 4/4 worse in each. What remains is a
     per-reflection 3D error model rather than a clamp inherited from the
     slice-summing path.
  8. Geometry refinement for the 3D path is now inherited from the 2D
     branch's postrefinement. It has never been tuned for 3D.

PROFILE 3D is now usable. Any comparison of it with the 2D path must still
force the space group (19.1).

### 19.7 The 3D arm was never scaled: a missing batch-header phi range

A review proposed closing the 2D/3D gap with a hybrid -- learn the shape in
3D, but keep 2D's per-frame partial observations, on the premise that "3D
integrates a whole shoebox per HKL, while 2D integrates slices frame by
frame". The premise does not hold, and checking it found the actual cause
of the gap.

**Both arms already emit one row per reflection.** `rocking_model` defaults
true (ControlSession.hpp:170) and in that mode the 2D path runs
`sum_partial_slices` over its per-frame slices, collapsing them to one row
(ControlSession.cpp:4982-4991). The merge logs agree: both arms report
`Partials 0.00 0.00` in the SD-correction line, and aimless labels each
`Run 1 OnlyFulls`. There is no observation granularity in the 2D arm for a
hybrid to recover. Observation counts are comparable and in fact favour 3D
(49,298 obs / 22,734 refl vs 45,008 / 21,940).

**What the parity check found instead.** Step 1 of the review asked whether
aimless selected comparable intensity combinations in both arms. It did
not, and the reason is not the intensity columns:

        ERROR in ScaleModel: run 1 has insufficient information
                             for smooth scaling
        No scaling done, insufficient information in file

The 3D arm was merged **completely unscaled** -- all scales 1.0, SD
corrections left at their defaults (SdFac 1.00, SdAdd 0.0200, ISa 50.0),
and the Imid optimisation skipped because it runs after scaling. The 2D arm
scaled normally (SdFac 0.85, SdAdd 0.0706, ISa 16.6) with only a lesser
secondary-beam warning. Every 2D-vs-3D number in 19.1-19.6 therefore
compared scaled 2D data against unscaled 3D data.

**Root cause.** Dumping the batch headers:

        2D  batch 1:  Start & stop Phi  0.000  0.150   Range 0.150
        3D  batch 1:  Start & stop Phi  0.000  0.000   Range 0.000

Every 3D batch header carried a zero rotation range, so aimless could not
place a batch in rotation and refused to fit a smooth scaling model.
`MtzAdapter::write_mosflm` fills PHISTT/PHIEND/PHIRANGE from a `BatchScan`
list (MtzAdapter.cpp:111-119), and that list is populated in exactly one
place -- `append_process_result` (ControlSession.cpp:2086), which only the
2D path calls (4823, 4968). `run_process_profile_3d` builds its rows
directly and returns before that code, so `batch_scans` was always empty
and the `find_if` never matched.

**Fix.** One `push_back` per frame in the 3D runner, from the per-frame
`req.scan` the loop already has. Verified: headers now read 0.000-0.150,
0.150-0.300, ... matching 2D exactly; "No scaling done" is gone, leaving
only the same secondary-beam warning the 2D arm gets; SD corrections are
fitted (SdFac 1.13, SdB 0.37, SdAdd 0.0473, ISa 18.7); and the Imid
optimisation now runs. `batch_scans` reaches nothing but the batch-header
writer and `last_integrated_scans`, which is passed only to the same
writer, so no reflection value can change.

**Measured.** Same conditions as the 19.4 attribution series -- 100 frames,
1.50 A, forced P41212, four shared free sets -- and the 2D arm reproduces to
four decimals (0.2093, R-meas 0.138/0.866), so the 3D delta is attributable:

    arm                             Rfree    free/s101/s202/s303
    PL 2D                           0.2093   0.2065 0.2061 0.2127 0.2118
    3D unscaled (19.4b, was)        0.2488   0.2393 0.2475 0.2551 0.2532
    3D scaled (this fix)            0.2422   0.2361 0.2378 0.2501 0.2448

**-0.0066, better in 4/4 sets.** Real, and much smaller than the defect's
severity suggests: unscaled merging costs less here than one might expect
because the sweep is 100 frames of a well-behaved crystal with little decay
to correct. The gap to the 2D path narrows from 0.0395 to **0.0329** and
does not close. Scaling accounts for about a sixth of it; the rest is
genuine and still unexplained. The outer shell remains the weak point --
I/sigma 0.50 vs the 2D arm's 1.00, CC(1/2) 0.385 vs 0.535 -- which is where
the review's suggestion of resolution-dependent 3D profiles would bite.

**A second defect, in the comparison script.** `tools/h2h_profile3d.sh` ran
pointless with `SETTING SYMMETRY-BASED` and no forced space group, against
the discipline 19.1 states. The paired smoke run shows the cost: the 2D arm
merged in P 41 21 2 and the 3D arm in P 4 2 2. The script now forces
`CHOOSE SPACEGROUP P 41 21 2` by default, with `-g` to override and `-g ''`
to restore the old behaviour for other data.


### 19.8 Resolution-dependent 3D profiles: built, measured, rejected

19.6 item 4 named resolution-dependent profiles the strongest untried
candidate, on the shell evidence: the 3D arm's outer shell carries lower
I/sigma and CC(1/2) than the 2D arm's at comparable completeness and
multiplicity, which points at shape mismatch rather than missing
observations.

**What was built.** The 2D fitter's own scheme, not a new one: six 8-degree
rings of 2theta as slots after the NMASKS tiles, so a tile short of
learners falls back to its ring before the global profile
(StandardProfile.cpp:335, `kRings`). Each strong spot feeds its tile, its
ring and the global profile, so nothing is partitioned and the global
profile keeps every learner it had. The tier is resolved per reflection,
not per tile, because 2theta varies across a tile.

**A diagnostic first, and it corrects 19.4b.** Counting which tier supplied
each shape:

    PROFILE 3D: shape from tile 3120, ring 8844, global 53492 (rings 6)

19.4b read `profile fitted 65456 / 67290` as "min_learners = 1000 does not
starve the split". That reading was too generous: "fitted" only means a
reflection avoided summation fallback. Broken out, **82% were using the
global profile** -- so the per-tile conditioning the 3D path advertises has
been almost entirely inoperative since it was written. Without the ring
tier it is 95% (tile 3120, global 62336).

**Measured, 100 frames, 1.50 A, forced P41212, four shared free sets.** The
2D arm reproduced at 0.2093 in three consecutive runs and is the control;
it was dropped from the last arm to save four refinements.

    arm                        tile/ring/global   Rfree    I/sigma all.out  CC12 out
    PL 2D (control)                   --          0.2093   4.60 / 1.00      0.535
    3D, ml=1000, no rings             5/--/95     0.2422   3.90 / 0.50      0.385
    3D, ml=1000, rings              5/13/82       0.2423   3.90 / 0.50      0.373
    3D, ml=40,   rings             38/11/51       0.2427   4.20 / 0.70      0.370
    3D, ml=8,    rings             54/27/18       0.2442   4.10 / 0.60      0.394

**Two findings, both negative.**

  1. The ring tier is a no-op at the shipped threshold: +0.0001, per-set
     deltas 0.0000/+0.0001/+0.0005/-0.0001, mixed sign. It cannot be
     otherwise -- it reached 13.5% of reflections.
  2. Rfree is **monotonic in min_learners**: the coarser the conditioning,
     the better. There is no interior optimum, and the shipped 1000 is the
     best of the three. A 3D profile that is effectively global for 82% of
     reflections beats every finer alternative tested.

**The proxies disagree, for the fifth time.** At ml=8 the merging
statistics all improve -- I/sigma 3.90 -> 4.10, outer 0.50 -> 0.60, R-meas
0.167 -> 0.163, outer CC(1/2) 0.373 -> 0.394 -- while Rfree gets worse in
4/4 sets. This is the overfitting signature rather than a contradiction:
eight learners for a 245-cell profile (5 x 7 x 7 at peak_half 3) let the
shape track noise, which makes symmetry-related observations agree with
each other better while being a worse estimator of the true intensity.
Internal consistency up, external validity down. Note that I/sigma peaks at
ml=40, where Rfree ranks second worst of the three -- a reviewer ranking on
I/sigma would pick the wrong arm.

**REVERTED**, on a different basis from 19.4b's grouping. That one was
exactly neutral AND removed a latent defect (reflections silently dropped
from profile fitting). The ring tier is neutral but removes nothing: the
threshold series contradicts its premise, since finer conditioning is
harmful here, so a finer fallback is not a fix. The revert reproduces the
baseline MTZ byte for byte (49194e3a4ce5c1f94c34d761c8cb9f40), so the
0.2422 arm stands unremeasured.

**KEPT:** the tier counter, reduced to tile-vs-global. It changed what
19.4b's log line means and should be reproducible rather than a one-off
from a reverted branch. It adds no behaviour.

**What this rules out.** Spot-shape conditioning is not where the 3D gap
lives. The 2D path genuinely benefits from tile-and-ring conditioning; the
3D path does not, at any threshold tested. Together with 19.2-19.5a this
excludes box size, the regional map, neighbour overlap, the learner's
zero-clip and normalisation, profile grouping, and now resolution
dependence. A review proposed a smooth low-parameter shape adjustment in
2theta as a lower-variance alternative to six discrete rings; the
monotonicity above argues against it, since the data do not reward finer
shape conditioning in any form, but it has not been measured. Testing it
should begin with the held-out residual check that review asked for -- and
that needs instrumentation: profile_fit.csv carries the right columns
(`gof`, `source`, `nlearn`, `holdout_eval`) but the 3D run emits only its
header, because the 2D fitter alone populates it.


### 19.9 The phi-dependent background term: measured, neutral, left as shipped

19.5 item 4 and 19.6 item 6 both named the background. `use_phi_bg` adds a
fourth parameter to the shoebox background fit, a linear slope in phi
(`bg += d*dphi`, Profile3d.cpp:126, 3 parameters -> 4).
`Profile3dSettings` defaults it TRUE; the 3D path has overridden it to
FALSE since 250f56d ("Pre Isosurface State refactor"), a bulk commit with
no recorded rationale and no measurement.

**Predicted null before refining, from the integrated intensities:**

    phi_bg OFF   mean I 7.7988   mean IPR 8.1651
    phi_bg ON    mean I 7.7990   mean IPR 8.1641

A change of about 0.01% -- two orders of magnitude smaller than the
per-peak_half grouping (19.4b), which altered ~9% of profile intensities
and still came out identical to four decimals.

**Measured, same conditions as 19.7-19.8:**

    arm                   free    s101    s202    s303    Rfree
    phi_bg OFF (shipped)  0.2361  0.2378  0.2501  0.2448  0.2422
    phi_bg ON             0.2361  0.2377  0.2504  0.2447  0.2422

Identical to four decimals; per-set deltas 0.0000/-0.0001/+0.0003/-0.0001,
mixed sign. Outer CC(1/2) 0.385 -> 0.396, every other statistic unchanged.

The reason is physical rather than a bug: the shoebox spans five adjacent
0.15-degree frames, so a LINEAR background slope across 0.75 degrees of a
smooth background is very nearly zero. The fourth parameter has almost
nothing to fit.

**LEFT AS SHIPPED (false)**, on the 19.5a basis: exactly neutral, removes
no defect, and a null result does not justify changing behaviour. The
override is now commented with this measurement so it is not re-run blind,
and the asymmetry with the struct default is explained rather than silent.

**This does not close out "background" as a category.** 19.2's finding is a
NON-PLANAR background near the beam centre -- curvature that a plane cannot
follow whichever way this flag is set. Testing that needs a background
model that can curve, which is real work rather than a flag flip, and it
remains the strongest mechanism-backed candidate: unlike every shape lever
rejected in 19.3-19.8, it is a bias source rather than a variance one,
which fits a gap that has survived every variance-side change.


### 19.10 Per-reflection fit residuals: the 3D profile is not the problem

Built because 19.3-19.9 had rejected every shape lever without localising
what remained, and because a review asked for the held-out residual check
that `profile_fit.csv` has columns for but the 3D path never populated.

**What was added.** `Profile3dObservation::profile_gof`, the MOSFLM PKRATIO
over the 3D peak voxels -- `sqrt(PEAKVAR / VARTOT)` with the per-voxel model
`bg + I*P/sumP` and `VARTOT = |bg under the peak| + |I_sum|`. Deliberately
the 2D fitter's own definition (StandardProfile.cpp:920) so the two paths'
residuals compare directly. Written to `profile3d_fit.csv`, one row per
reflection, with 2theta, d, the rocking-curve phase within the frame, the
profile tier, and both intensity columns. Diagnostic only: the 100-frame 3D
MTZ is unchanged at 49194e3a4ce5c1f94c34d761c8cb9f40.

**A confound that nearly became a finding.** Binned by resolution the
residual looks damning -- 3D gof 3.76 beyond 6 A against the 2D path's 1.16,
converging to ~0.99 past 2 A. It is an artifact. For a fixed FRACTIONAL
model error, PEAKVAR scales as I^2 and VARTOT as I, so **gof scales as
sqrt(I)**, and the 2D rows are per-slice (median I/sigma 2.5) where the 3D
rows are per-reflection (12.6). The scaling is confirmed in the data itself:
3D gof 1.725 / 3.486 / 6.775 at I/sigma 8-16 / 16-32 / >32, i.e. doubling
I/sigma doubles gof, with a floor at 1 where Poisson noise dominates.

**At matched I/sigma the two paths are indistinguishable:**

    I/sigma      n 3D   gof 3D     n 2D   gof 2D   ratio
    0.5-1        8152    0.990    51166    0.950    1.04
    1-2         12885    0.989    56262    0.978    1.01
    2-4         10366    1.036    25102    1.039    1.00
    4-8          7467    1.147    14425    1.198    0.96
    8-16         4329    1.725     6157    1.852    0.93
    16-32        1818    3.486     1521    3.544    0.98
    >32           256    6.775       84    7.334    0.92

The 3D profile fits as well as the 2D one, and slightly BETTER on the
strongest spots. **Profile misfit is excluded as the cause of the 0.0329
gap**, which retrospectively explains 19.3-19.8: every one of those levers
refined a model that was not what was wrong.

**One real signal, small.** Restricted to I/sigma > 4, the residual is
elevated for reflections whose maximum falls in the first tenth of a frame:

    phase    0.0-0.1  0.1-0.2  0.2-0.3  0.3-0.4  ...  0.9-1.0
    gof        1.634    1.466    1.331    1.287        1.328

1.634 against ~1.30 elsewhere, a 25% elevation in 10% of reflections. Worth
noting rather than chasing: the effect is confined to one phase bin and the
levers that could address it (NADD, the phi window) are cheap to try.

**Where this leaves the search.** If the shape fits and the intensities are
still worse, the remaining candidates are not the profile:

  1. The background. DIALS defaults to a GLM with Poisson counts; PL fits a
     least-squares plane. 19.2's non-planar background near the beam centre
     is unaddressed and is a BIAS source, which is what survives every
     variance-side change. Strongest candidate.
  2. Sigma estimation. gof does not use sigma, so a well-fitted peak with a
     misestimated error looks perfect here and still reweights refinement
     wrongly. The 3D arm reports lower I/sigma (3.90 vs 4.60) and higher
     R-pim (0.101 vs 0.083) than the 2D arm on MORE observations, and
     Aimless fits it a different error model (ISa 18.7 vs 16.6). Untested.

**On Kabsch coordinates.** XDS and DIALS both map pixels into (eps1, eps2,
eps3) on the Ewald sphere before learning reference profiles; PL's 3D fitter
learns on a raw detector-pixel x frame grid. That difference is real but
already measured, in PL_3D_EWALD_PROFILE_PLAN.md: section 8.3 found
sigma(eps3) flat to 1.08x over the inner 20 degrees exactly as sigma_M/zeta
predicts but ramping 3x beyond 18 degrees, section 8.4 concluded a 3D
profile built in those coordinates "would learn PL's positional error as
though it were spot shape", and section 9 built the eps3-slabbed profile and
measured it +0.0004 Rfree at 5.0 sigma, worse in 4/4 sets at both cutoffs,
with the damage largest at the inner shells. The transform is not the next
step while PL's radial positional residual is 0.98 px against XDS's flat
0.45-0.51.


### 19.11 The sigma floor: a real asymmetry, inert, and a diagnosis got wrong

19.10 named sigma estimation as the candidate its own residual work could
not see, `gof` having no sigma in it. The circumstantial case was three
independent indications: the 3D arm reports I/sigma 3.90 against the 2D
arm's 4.60 and R-pim 0.101 against 0.083 on MORE observations, and Aimless
fits it a different error model (ISa 18.7 vs 16.6).

**What the code comparison found.** Expanded algebraically, the two paths'
profile variances are the same expression -- peak term
`(SP)^2 (SP^2 b + k_fit SP^3) / (SP^2)^2`, background term
`(SP)^2 (SP/SP^2)^2 |bg| / n_bg` -- with exactly two differences:

    term                       2D                    3D
    negative-amplitude clamp   max(k_fit, 0)         none
    variance floor             1e-6                  1.0

and the 2D path carries a note at StandardProfile.cpp:889 recording that it
DROPPED that same unit floor on purpose, because "a floor of 1 per slice
inflates sigma of weak reflections". `profile3d_fit.csv` showed the 3D floor
pinning SIGIPR for 20,996 of 65,456 reflections, 32.1%. The two differences
belong together -- 2D's clamp exists so a negative k cannot cancel the
background term and drive var to the floor -- so both were changed, making
the block term for term identical to the 2D path's.

**Measured: a no-op, and not by a small margin.**

    arm                    free    s101    s202    s303    Rfree
    3D baseline            0.2361  0.2378  0.2501  0.2448  0.2422
    3D, floor removed      0.2361  0.2378  0.2501  0.2448  0.2422

Identical in all four sets AND in every merging statistic. That uniformity
is not a result, it is a symptom: `process.mtz` is byte identical
(49194e3a4ce5c1f94c34d761c8cb9f40), with zero differing values in SIGIPR,
IPR or SIGI.

**Why, and the correction.** There is a SECOND floor, and it is the binding
one: `kPostLpSigmaFloor = 1.0` (LpCorrection.hpp:41), applied AFTER the LP
correction, in BOTH paths (Profile3d.cpp:744, ProcessPipeline.cpp:1720). LP
multiplies sigma by `corr <= 0.77`, so anything the pre-LP floor lifted to
1.0 falls below 1.0 again and is re-clamped to the same value. The written
column proves it: SIGIPR minimum is 1.000003, nothing below. Removing the
pre-LP floor could not change one output byte.

So the premise was wrong in one respect: the pre-LP asymmetry is real in
the source and INERT, both paths ending at the same shared clamp, and the
32.1% was measured on the CSV's pre-LP value, which is not the data Aimless
reads. That part stands, and byte-identical output proves it.

**CORRECTED (19.12).** This section originally continued "at the floor that
actually applies it is 767 / 65456 (1.2%) for 3D against 10 / 60559 (0.0%)
for 2D -- a real asymmetry, two orders of magnitude smaller than the one
claimed, and far too small to carry 0.0329." **Both the number and the
inference were wrong.** Counting values sitting near a floor in FLOORED
output does not measure how often it binds: batch scaling multiplies sigma
afterwards and displaces clamped values off the floor, so `SIGIPR < 1.001`
counted something else. The right measurement is to disable the floor and
count what moves:

    sigma raised by the post-LP floor    3D SIGIPR  34155 / 65456  52.2%
                                         3D SIGI    14021 / 65456  21.4%
                                         2D SIGIPR  14761 / 60577  24.4%
                                         2D SIGI     4180 / 60577   6.9%

The floor binds on HALF the 3D profile column against a quarter of the 2D
one, and at the extreme it raises sigma 150x (minimum unfloored 0.0066).
The asymmetry is large, not negligible. 19.12 measures it.

**REVERTED**, being provably inert.

**What went wrong in the reasoning**, recorded because the shape of the
mistake is reusable: the variance formulas were checked term for term and
the floor was then treated as the only difference, without tracing sigma
through LP to the written column. The 20-second check that would have
caught it -- `min(SIGIPR)` in the MTZ -- was run only after the result came
back suspiciously clean. Byte-identical output is a stronger signal than any
Rfree table, and it should be the FIRST thing checked on a null, not the
last.

**Sigma is not excluded, only untested.** The three indications above still
stand and nothing here probes them. The next test is `kPostLpSigmaFloor`
itself, which is SHARED: changing it moves the 2D arm too, so it needs both
arms re-measured rather than a 3D-only run, and the 2D arm stops being a
fixed control for the duration. Done in 19.12.


### 19.12 The shared post-LP sigma floor: load-bearing in both arms

19.11 left `kPostLpSigmaFloor = 1.0` (LpCorrection.hpp:41) as the binding
floor and the next thing to test. It is SHARED -- Profile3d.cpp:732 and
ProcessPipeline.cpp:1717 -- so both arms had to be re-measured and the 2D
arm was not a fixed control for this one.

**How often it binds, measured properly.** Disabling it and counting what
moves (19.11's correction explains why the previous count was invalid):

    sigma raised by the floor   3D SIGIPR  34155 / 65456  52.2%  min 0.0066
                                3D SIGI    14021 / 65456  21.4%  min 0.0067
                                2D SIGIPR  14761 / 60577  24.4%  min 0.00067
                                2D SIGI     4180 / 60577   6.9%  min 0.023

Half the 3D profile column, a quarter of the 2D one, with sigma inflated up
to 150x at the extreme.

**The mechanism, and why removing it looked principled.** LP is a
deterministic multiplicative correction: `I -> I*corr` and
`sigma -> sigma*corr` leave I/sigma INVARIANT, as they should. Flooring
sigma after that multiply breaks the invariance -- it raises sigma without
touching I -- so I/sigma is depressed exactly for the high-LP reflections
near the rotation axis, where corr is smallest (LP reaches 152 on this
data). The header's own comment says this is deliberate: "Applying the floor
only before multiplying by 1/(L*P) lets near-beam spots undo it."

**Measured: the floor earns its place, in both arms.**

    arm              free    s101    s202    s303    Rfree    vs on
    2D, floor on     0.2065  0.2061  0.2127  0.2118  0.2093     --
    2D, floor off    0.2078  0.2091  0.2154  0.2130  0.2113   +0.0020  4/4
    3D, floor on     0.2361  0.2378  0.2501  0.2448  0.2422     --
    3D, floor off    0.2416  0.2395  0.2574  0.2491  0.2469   +0.0047  4/4

Worse in every free set in both arms, and **2.4x worse in 3D than in 2D** --
closely tracking how much more often it binds there (52.2% vs 24.4%, a
factor of 2.1). The gap widens from 0.0329 to 0.0356.

So breaking LP invariance is the lesser evil. Without the floor, a near-axis
reflection gets sigma 0.0066 on an intensity of order 1, i.e. I/sigma of
~150 on what is substantially noise, and refinement weights it accordingly.
The raw-count floor is protecting against exactly that, and `test_c_api_lp`
encodes the reasoning -- with the constant at 1e-6 its final CHECK fails,
which is the test telling the truth about the experiment rather than a
defect. RESTORED to 1.0; ctest back to 95/95 and both byte-identity gates
hold.

**What this says about sigma as a candidate.** The floor is not a defect to
remove, but its asymmetric bite is now quantified: it is doing 2.4x more
work in the 3D arm, because 3D sigmas are genuinely smaller before LP --
one box per reflection rather than ~7 slices summed in quadrature. That is
a real structural difference in how the two paths arrive at an error
estimate, and it is NOT addressed by the floor; the floor only truncates its
consequences. A per-reflection error model for the 3D path, rather than a
clamp inherited from the slice-summing one, is the form the remaining sigma
work should take. Untested.
