# Thaumatin head-to-head and improvement plan

*Written 2026-12-05. ProcessingLab (PL), XDS, DIALS and Mosflm on the same
2400 frames, each taken through to DIMPLE and its REFMAC refinement.*

Evidence: `~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead/`
(called `$S` below). Every number in this document is taken from
`$S/summary_r150.txt`, `$S/summary_r130.txt`, `$S/merge/*/*/stats.json` and
the DIMPLE logs under `$S/dimple/`.

Part 1 records the comparison. Part 2 is the plan that follows from it.

---

## Part 1. The comparison

### 1.1 Result

**DIALS and Mosflm refine best, ProcessingLab is third, XDS is last, at both
resolution cutoffs.**

| Program | R / Rfree, 19.6–1.50 Å | Rfree − R | R / Rfree, 19.6–1.30 Å | Rfree − R |
| --- | --- | --- | --- | --- |
| DIALS | 0.1624 / 0.1851 | 0.0227 | 0.1744 / 0.1915 | 0.0171 |
| Mosflm + Aimless | 0.1612 / 0.1850 | 0.0238 | 0.1812 / 0.1990 | 0.0178 |
| ProcessingLab | 0.1662 / 0.1892 | 0.0230 | 0.1840 / 0.2030 | 0.0190 |
| XDS | 0.1708 / 0.1952 | 0.0244 | 0.1850 / 0.2042 | 0.0192 |

At 1.50 Å, Mosflm and DIALS tie on Rfree, PL is 0.004 behind and XDS 0.010
behind. At 1.30 Å, DIALS is clearly best (0.008 ahead of Mosflm) and PL and
XDS are 0.001 apart, which is not a difference.

The differences are small and come from one crystal. Section 1.6 lists what
limits how far they can be read.

### 1.2 How it was run

Data: `thaumatin_9_1`, Eiger 16M, 2400 frames of 0.15°, λ = 0.9795 Å,
200 mm. Each program did its own indexing and integrated all 2400 frames in
P4, the space group the project has used throughout.

| | ProcessingLab | XDS | DIALS | Mosflm |
| --- | --- | --- | --- | --- |
| Version | tree `d621460` plus the uncommitted changes in `$S/tree.patch` | Apr 16, 2026 (BUILT=20260616) | 3.21 (CCP4 9) | 7.4.0 (CCP4 9) |
| Run | reused from `session_20261204_ringmask/03-integrate-full` | fresh, the project's control `XDS.INP` unchanged | fresh, default `import`, `find_spots`, `index space_group=P4`, `refine`, `integrate`, `scale` | fresh, autoindex on 3 frames, pass 1 on frames 1–400 for the cell, pass 2 on all frames with the cell fixed |
| Cell *a*, *c* (Å) | 57.949, 150.313 | 57.93, 150.24 | 57.945, 150.287 | 57.951, 150.260 |
| Scaling | its own CORRECT (`SCALE ON`, `OUTLIER ON`) in P4 | its own CORRECT in P4 | `dials.scale` in P4 | none of its own; Aimless scaled it |
| Intensity merged | summation (`I`) | profile-fitted | profile and summation combined by `dials.scale` (Imid 165) | profile and summation combined by Aimless |
| Wall time (s) | 576 | 244 | 1,743 | 1,328 (pass 2 only; pass 1 was not timed) |

The steps after integration were identical for all four:

1. **Pointless**, `SETTING SYMMETRY-BASED`. It chose P4₁2₁2 for every
   program, with space-group confidence 0.92–0.94.
2. **Aimless**, merging only. For PL, XDS and DIALS the intensities and σ
   were taken as each program's own scaling left them (`ONLYMERGE`,
   `SDCORRECTION NOREFINE FULL 1 0 0`, `REJECT NONE`). Mosflm has no scaler,
   so Aimless ran its default scaling and rejection on the Mosflm output.
3. **Two common resolution ranges.** 19.7–1.50 Å, where all four are 100%
   complete and the outer shell has I/σ of 3–4. And 19.7–1.30 Å, where the
   outer shell has CC½ of 0.36–0.66.
4. **One free-R set** for every run: 5% of the 104,620 unique P4₁2₁2
   reflections to 1.10 Å (5,308 free), in `$S/merge/free.mtz`.
5. **DIMPLE 2.6.2 with default settings** against PDB entry 8HVE
   (thaumatin, 1.13 Å): rigid-body refinement, then 4 jelly-body and 8
   restrained REFMAC cycles. No run needed molecular replacement.

### 1.3 Upstream metrics

**19.6–1.50 Å**

| Program | Observations | Unique | Multiplicity | R-meas | R-pim | I/σ | CC½ | Lowest shell R-meas / CC½ | Outer shell R-meas / I/σ / CC½ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DIALS | 1,096,344 | 42,043 | 26.1 | 12.8% | 2.5% | 21.7 | 0.999 | 4.5% / 1.000 | 71% / 4.1 / 0.963 |
| Mosflm + Aimless | 1,064,265 | 42,049 | 25.3 | 13.9% | 2.7% | 17.0 | 0.999 | 5.3% / 1.000 | 78% / 3.8 / 0.948 |
| ProcessingLab | 1,031,163 | 42,066 | 24.5 | 15.4% | 3.1% | 18.9 | 0.998 | 8.2% / 0.970 | 102% / 3.1 / 0.936 |
| XDS | 1,097,348 | 42,018 | 26.1 | 13.1% | 2.5% | 19.2 | 0.999 | 4.7% / 1.000 | 100% / 3.4 / 0.951 |

**19.6–1.30 Å**

| Program | Observations | Unique | Multiplicity | R-meas | R-pim | I/σ | CC½ | Lowest shell R-meas / CC½ | Outer shell R-meas / I/σ / CC½ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| DIALS | 1,429,154 | 63,896 | 22.4 | 14.4% | 2.9% | 14.9 | 0.999 | 5.1% / 0.999 | 142% / 1.0 / 0.664 |
| Mosflm + Aimless | 1,333,072 | 63,645 | 20.9 | 15.3% | 3.1% | 11.8 | 0.999 | 5.7% / 0.999 | 185% / 0.6 / 0.443 |
| ProcessingLab | 1,339,135 | 63,908 | 21.0 | 18.0% | 3.8% | 12.9 | 0.998 | 7.9% / 0.972 | 278% / 0.6 / 0.364 |
| XDS | 1,430,191 | 63,859 | 22.4 | 15.0% | 3.0% | 13.1 | 0.999 | 5.1% / 0.999 | 247% / 0.7 / 0.483 |

**By shell, 19.6–1.30 Å merge.** The last column is PL's observation count
as a fraction of DIALS's.

| d (Å) | R-meas: DIALS | Mosflm | PL | XDS | CC½: DIALS | Mosflm | PL | XDS | PL / DIALS obs |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8.22 | 5.1% | 5.7% | 7.9% | 5.1% | 0.999 | 0.999 | 0.972 | 0.999 | 0.92 |
| 4.75 | 4.8% | 5.5% | 5.1% | 5.0% | 0.999 | 1.000 | 1.000 | 1.000 | 0.93 |
| 3.68 | 5.5% | 6.2% | 6.0% | 5.7% | 1.000 | 0.999 | 1.000 | 1.000 | 0.93 |
| 3.11 | 7.3% | 7.8% | 7.8% | 7.4% | 0.999 | 0.999 | 0.999 | 0.999 | 0.94 |
| 2.74 | 10.3% | 10.7% | 11.2% | 10.6% | 0.999 | 0.998 | 0.998 | 0.999 | 0.95 |
| 2.48 | 12.8% | 13.0% | 13.9% | 13.3% | 0.998 | 0.998 | 0.998 | 0.998 | 0.94 |
| 2.28 | 14.7% | 14.7% | 16.2% | 15.3% | 0.997 | 0.997 | 0.997 | 0.997 | 0.94 |
| 2.12 | 17.3% | 17.4% | 19.3% | 18.0% | 0.996 | 0.996 | 0.996 | 0.997 | 0.94 |
| 1.99 | 21.1% | 21.5% | 23.8% | 22.5% | 0.995 | 0.994 | 0.994 | 0.995 | 0.94 |
| 1.89 | 27.4% | 27.9% | 32.0% | 29.7% | 0.991 | 0.990 | 0.989 | 0.992 | 0.95 |
| 1.79 | 34.7% | 35.5% | 40.7% | 38.6% | 0.986 | 0.986 | 0.983 | 0.987 | 0.94 |
| 1.71 | 42.5% | 43.9% | 51.7% | 49.6% | 0.981 | 0.982 | 0.979 | 0.978 | 0.95 |
| 1.64 | 50.2% | 52.3% | 64.4% | 60.6% | 0.980 | 0.976 | 0.970 | 0.973 | 0.95 |
| 1.58 | 59.2% | 62.7% | 79.0% | 75.8% | 0.970 | 0.968 | 0.957 | 0.967 | 0.94 |
| 1.53 | 68.8% | 74.9% | 97.3% | 95.1% | 0.964 | 0.955 | 0.939 | 0.957 | 0.93 |
| 1.48 | 82.1% | 91.2% | 124.5% | 121.0% | 0.941 | 0.931 | 0.903 | 0.915 | 0.94 |
| 1.43 | 94.5% | 107.5% | 153.1% | 148.1% | 0.944 | 0.901 | 0.887 | 0.906 | 0.94 |
| 1.39 | 108.4% | 128.8% | 185.1% | 184.1% | 0.875 | 0.746 | 0.745 | 0.787 | 0.91 |
| 1.35 | 121.2% | 151.9% | 221.2% | 206.3% | 0.784 | 0.590 | 0.576 | 0.667 | 0.92 |
| 1.32 | 142.1% | 184.8% | 278.1% | 246.9% | 0.664 | 0.443 | 0.364 | 0.483 | 0.91 |

**REFMAC final cycle by shell, R / Rfree, 19.6–1.30 Å refinement.** REFMAC
prints these to two decimals.

| d (Å) | DIALS | Mosflm | PL | XDS |
| --- | --- | --- | --- | --- |
| 7.67 | 0.25 / 0.27 | 0.27 / 0.29 | 0.29 / 0.30 | 0.26 / 0.29 |
| 4.61 | 0.17 / 0.20 | 0.18 / 0.21 | 0.18 / 0.21 | 0.17 / 0.21 |
| 3.63 | 0.16 / 0.14 | 0.15 / 0.15 | 0.15 / 0.15 | 0.16 / 0.15 |
| 3.07 | 0.16 / 0.19 | 0.16 / 0.19 | 0.16 / 0.19 | 0.16 / 0.19 |
| 2.72 | 0.16 / 0.19 | 0.15 / 0.18 | 0.16 / 0.19 | 0.16 / 0.19 |
| 2.46 | 0.15 / 0.20 | 0.15 / 0.20 | 0.15 / 0.20 | 0.16 / 0.21 |
| 2.27 | 0.16 / 0.16 | 0.16 / 0.16 | 0.16 / 0.16 | 0.16 / 0.17 |
| 2.11 | 0.17 / 0.18 | 0.17 / 0.19 | 0.17 / 0.19 | 0.18 / 0.20 |
| 1.99 | 0.17 / 0.19 | 0.17 / 0.20 | 0.17 / 0.21 | 0.18 / 0.21 |
| 1.88 | 0.17 / 0.20 | 0.17 / 0.20 | 0.18 / 0.21 | 0.18 / 0.21 |
| 1.79 | 0.16 / 0.17 | 0.16 / 0.18 | 0.16 / 0.18 | 0.18 / 0.20 |
| 1.71 | 0.16 / 0.19 | 0.15 / 0.18 | 0.16 / 0.19 | 0.17 / 0.21 |
| 1.64 | 0.16 / 0.18 | 0.16 / 0.18 | 0.17 / 0.18 | 0.19 / 0.21 |
| 1.58 | 0.16 / 0.18 | 0.16 / 0.19 | 0.17 / 0.19 | 0.19 / 0.20 |
| 1.52 | 0.17 / 0.18 | 0.17 / 0.18 | 0.19 / 0.20 | 0.21 / 0.20 |
| 1.48 | 0.19 / 0.21 | 0.21 / 0.21 | 0.22 / 0.23 | 0.23 / 0.23 |
| 1.43 | 0.21 / 0.20 | 0.25 / 0.23 | 0.25 / 0.24 | 0.25 / 0.25 |
| 1.39 | 0.24 / 0.22 | 0.33 / 0.31 | 0.30 / 0.27 | 0.28 / 0.27 |
| 1.35 | 0.27 / 0.27 | 0.39 / 0.38 | 0.35 / 0.35 | 0.30 / 0.30 |
| 1.32 | 0.32 / 0.31 | 0.46 / 0.46 | 0.41 / 0.42 | 0.35 / 0.34 |

The same table for the 1.50 Å refinement is in `$S/summary_r150.txt`. Its
lowest shell (8.45 Å) reads DIALS 0.24 / 0.27, Mosflm 0.24 / 0.28,
PL 0.27 / 0.29, XDS 0.24 / 0.28.

**Intensity fall-off.** Sum of merged intensity relative to DIALS, over the
63,589 reflections all programs measured, normalised to 1 over 6–3 Å:

| Shell (Å) | PL | Mosflm | XDS | Reflections |
| --- | --- | --- | --- | --- |
| 19.70–6.00 | 0.94 | 0.98 | 1.01 | 770 |
| 6.00–4.00 | 0.99 | 0.99 | 1.01 | 1,690 |
| 4.00–3.00 | 1.01 | 1.01 | 0.99 | 3,139 |
| 3.00–2.50 | 1.03 | 1.05 | 0.97 | 3,888 |
| 2.50–2.20 | 1.07 | 1.09 | 0.94 | 4,253 |
| 2.20–2.00 | 1.09 | 1.11 | 0.92 | 4,375 |
| 2.00–1.85 | 1.11 | 1.14 | 0.89 | 4,640 |
| 1.85–1.70 | 1.12 | 1.15 | 0.84 | 6,369 |
| 1.70–1.60 | 1.11 | 1.14 | 0.80 | 5,640 |
| 1.60–1.50 | 1.08 | 1.11 | 0.75 | 7,260 |
| 1.50–1.45 | 1.03 | 1.06 | 0.70 | 4,370 |
| 1.45–1.40 | 0.98 | 1.01 | 0.67 | 5,061 |
| 1.40–1.35 | 0.94 | 0.92 | 0.64 | 5,728 |
| 1.35–1.30 | 0.86 | 0.79 | 0.65 | 6,406 |

Correlation of merged intensity with DIALS: XDS 0.9995, Mosflm 0.9990,
PL 0.9978.

### 1.4 Where ProcessingLab loses

Between about 5 Å and 1.6 Å PL refines as well as DIALS and Mosflm: the
REFMAC shell R values agree to 0.01. Its deficit is in three places.

1. **The lowest-resolution shell.** PL's R-meas there is 8.2% against
   4.5–5.3% for the other three (1.50 Å merge), CC½ is 0.970 against 1.000,
   REFMAC R in the 8.45 Å shell is 0.27 against 0.24, and its summed
   intensity is 0.94 of DIALS. No other program shows this.

   PL's own CORRECT table, computed in P4, reports 3.7% R-meas and CC½ of
   100.0% in its 9.99 Å shell (`$S/pl/correct.log`; the shell limits differ
   from Aimless's). The disagreement appears when the data are merged in
   P4₁2₁2, that is, between observations that are equivalent in P4₁2₁2 but
   not in P4.

2. **About 6% fewer observations**, in every shell (PL / DIALS 0.91–0.95;
   PL / XDS is the same). It is not a resolution effect.

3. **The weak outer shells.** PL's R-meas is within 8% of XDS's (as a
   ratio) in every shell from 4.75 Å to 1.39 Å, and both fall behind DIALS and
   Mosflm from about 2 Å outward (at 1.58 Å: DIALS 59%, Mosflm 63%, XDS 76%,
   PL 79%). Beyond 1.45 Å PL's REFMAC R also rises faster than DIALS's and
   XDS's (0.41 against 0.32 and 0.35 at 1.32 Å). Mosflm is worse than PL in
   those last shells (0.46) yet better overall, because it is better
   everywhere inside 1.5 Å.

### 1.5 What this says about XDS as the reference

Until now PL has been tuned towards XDS CORRECT's R-meas of 14.6%. This
comparison qualifies that target in two ways.

- **R-meas does not predict the refinement ranking.** XDS has the
  second-best R-meas at both cutoffs and the worst Rfree.
- **XDS is the outlier in intensity fall-off.** Against DIALS, XDS's merged
  intensities fall steadily to 0.75 at 1.6–1.5 Å and 0.65 at the edge. PL
  stays within 12% of DIALS down to 1.5 Å and Mosflm within 15%. Which
  scale is right has not been established; but three programs agree with
  each other and refine better than the fourth.

The standing gate "matched ΣI(PL)/ΣI(XDS) flat within 10%"
(`doc/CURRENT_STATUS.md` §2.1) was therefore measured against the one
program that disagrees with the other three. It is retired in Part 2.

Adding `SENSOR_THICKNESS=0.45` to the XDS input (`$S/xds_sensor/`) steepened
XDS's fall-off and made its refinement worse (R / Rfree 0.1738 / 0.1995 at
1.50 Å, 0.1928 / 0.2146 at 1.30 Å), so the missing keyword is not what
holds XDS back here.

### 1.6 Caveats

- **One crystal, one model, default refinement.** 12 REFMAC cycles, with
  2,140 free reflections at 1.50 Å and about 3,200 at 1.30 Å. The run-to-run
  noise in Rfree has not been measured (Stage 0 does that), so differences
  of 0.001–0.002 should not be read.
- **XDS may not be at its best.** It ran from the project's control
  `XDS.INP` without tuning. It reproduced the control result exactly
  (R-meas 14.6%, 1,499,426 observations).
- **PL was reused, not rerun.** The run is `03-integrate-full` from
  `session_20261204_ringmask`, made with the current tree a few minutes
  before the comparison started. It predates the FLAG fix in section 1.7,
  so its rejected observations were removed with `$S/pl/accepted_only.py`
  before merging.
- **Scaling differs by program**, as the table in section 1.2 shows. Mosflm
  was scaled by Aimless, and Mosflm and DIALS were merged on a combination
  of profile and summation intensities while PL was merged on summation
  alone. Part of their advantage may come from that, not from integration.
  Stage 1 tests it.
- **DIALS and Mosflm could not read the Diamond master file as written.**
  DIALS saw only the first 1,000 frames; Mosflm crashed. Each was given a
  small metadata-only master file that points at the same pixel data
  (`$S/dials/make_vds_master.py`, `$S/mosflm/make_dectris_master.py`).
  Frame 1 sums to the same 514,358 counts through both.
- **Mosflm needed help.** Its spot search finds few spots on these
  fine-sliced frames, so the minimum number of refinement spots was lowered
  to 8 (`REFINEMENT NREF 8`), and the cell came from a first pass over
  frames 1–400.
- **Timings were taken with other jobs running** and are indicative only.
- **The model's *c* axis (150.95 Å) is 0.7 Å longer than the data's**
  (150.24–150.31 Å). This is common to all four runs.

### 1.7 A ProcessingLab bug found on the way

Aimless did not skip the observations PL's CORRECT had rejected. CORRECT
marked its 9,591 symmetry outliers with FLAG bit 128, on the assumption
that Aimless skips any flagged observation. It does not: it acts on the
Mosflm bits 1, 2, 4, 8, 16 and 32 only. Merging `correct.mtz` directly at
19.7–1.50 Å put the outliers back (9,323 of them fall in that range) and
gave R-meas 17.5% overall and 18.7% in the lowest shell, against 15.4% and
8.2% with them excluded.

Fixed in the tree: `kIbadSymmetryOutlier` is now 4
(`processing-lab/include/mosflm/diffraction/OutlierRejection.hpp`), a bit
Aimless always rejects, and `test_outlier_rejection` asserts the bit is one
Aimless acts on. Checked by rewriting FLAG 128 as 4 in the existing
`correct.mtz`: Aimless then rejects the 9,323 itself and reproduces the
`accepted_only.py` merge exactly (R-meas 15.4%, 1,031,163 observations).
Not yet done: the full `ctest`, and a fresh 2400-frame run with the fixed
binary (Stage 0).

### 1.8 Reproducing it

Integration inputs are kept beside their outputs: `$S/pl/full.in`,
`$S/xds/XDS.INP`, `$S/dials/run_dials.sh`, and `$S/mosflm/01-index.in`,
`02-cell.in`, `03-integrate.in`.

Merging, refinement and the summary, for one program and one cutoff:

```bash
S=~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead
cd $S
merge/merge.sh pl r150 "HKLIN $S/pl/correct_accepted.mtz" native-sum 1.50 19.7
dimple/run_dimple.sh pl r150
/Applications/ccp4-9/bin/ccp4-python summarize.py r150
```

The other programs use the same two scripts with these inputs:

| Program | `merge.sh` input | Mode |
| --- | --- | --- |
| XDS | `"XDSIN $S/xds/XDS_ASCII.HKL"` | `native` |
| DIALS | `"HKLIN $S/dials/scaled_unmerged.mtz"` | `native` |
| Mosflm | `"HKLIN $S/mosflm/03-integrate.mtz"` | `scale` |

`native` merges without rescaling, `native-sum` does the same on the
summation column, and `scale` lets Aimless scale.

---

## Part 2. Improvement plan

### 2.1 Aim and rules

**Aim:** bring PL's refinement to DIALS and Mosflm's level on this data set.
The baseline to beat is PL at R / Rfree **0.1662 / 0.1892** (1.50 Å) and
**0.1840 / 0.2030** (1.30 Å). DIALS and Mosflm are at Rfree 0.185 at
1.50 Å, and DIALS at 0.1915 at 1.30 Å.

- **Judge by R / Rfree and CC½ from the harness in section 1.8**, with
  R-meas as a supporting number. Section 1.5 is why.
- **One lever per run.**
- **Every stage reports both cutoffs and the per-shell tables**, from the
  same free-R set and model.
- **Standing constraints stay:** the stored intensity `I` is summation; no
  live Sweep refinement during streaming; no geometric cusp cut in CORRECT;
  no aperture floor below 0.5; no forced error-model `b`.

### 2.2 Stage 0: harness and housekeeping

1. Move `merge.sh`, `run_dimple.sh`, `aimless_stats.py`, `show_stats.py`
   and `summarize.py` from the session into
   `processing-lab/tools/headtohead/`, taking the session directory as an
   argument, so later sessions use the same code.
2. Run the full `ctest` after the FLAG change (expected 88/89, with
   `insulin_isi` the known failure).
3. Rerun PL on all 2400 frames with the fixed binary. Confirm Aimless
   rejects the outliers without `accepted_only.py` and that the baseline
   numbers above are reproduced.
4. Measure the noise in Rfree: make three more free-R sets with
   `freerflag` (same 5% fraction, different seeds) and rerun DIMPLE on the
   PL and DIALS merges at both cutoffs. Report the spread in R and Rfree.
   That sets how small a difference later stages may claim.
5. Correct the remaining "FLAG bit 128" wording in `doc/PHASE2_SCALING.md`.

#### Stage 0 results (2026-12-05) — done

1. **Harness moved** to `processing-lab/tools/headtohead/`, each script now
   taking the session directory as its first argument, reading CCP4 from
   `$CCP4_BIN`, and *discovering* which merges exist rather than hardcoding
   the five program names — Stage 1 adds variants, which would otherwise mean
   editing the reporting scripts. Verified by re-deriving the published
   numbers: `summarize.py` on this session at `r150` reproduces §1.1 and
   §1.3 exactly (Rfree 0.1892 / 0.1952 / 0.1851 / 0.1850 for PL / XDS /
   DIALS / Mosflm; R-meas 15.4 / 13.1 / 12.8 / 13.9%), and `show_stats.py`
   reproduces the whole 20-shell PL R-meas column. See the directory's
   `README.md`.
2. **`ctest` 88/89**, `insulin_isi` the only failure, as expected.
3. **PL rerun on all 2400 frames** from the committed tree (702888a, no
   patch) — `pl_fixed/` in this session. It reproduces the recorded headline
   **exactly**: R-meas 18.8% before rejection, **17.5%** after, `nrej`
   **9,591 (0.68%)**, error model `a = 1.069, b = 0`, mean χ² 0.92. Merged
   through the harness it is **identical to the `pl` column in §1.3 to every
   digit** at both cutoffs — 1,031,163 observations / R-meas 0.154 at
   1.50 Å, 1,339,135 / 0.180 at 1.30 Å.

   Two things that confirms. The committed tree reproduces
   `d621460 + tree.patch` bit for bit, so the patch is now faithfully in
   git. And Aimless rejects CORRECT's outliers by itself — the log says
   "By default all flagged observations are rejected" and the observation
   count matches the `accepted_only.py` merge exactly. **`accepted_only.py`
   is no longer needed**; FLAG now carries bit 4 on exactly those 9,591
   observations.

   > The expectation in item 3 was right and a note I made against it was
   > wrong. I had said the rerun should *beat* §1.3 because the tree has
   > since gained the DEFPIX ring mask and the spindle axis. It should not:
   > the `pl` run came from `session_20261204_ringmask` and already
   > contained both. Reproducing §1.3 exactly is the correct outcome.

4. **Rfree noise floor, measured.** `freerflag` 2.2 **has no seed and is
   deterministic** — rebuilding the `unique` → `cad` → `freerflag` chain
   (104,620 reflections, matching the original) and running it repeatedly
   selects the identical 5,308 reflections every time, so item 4 could not
   be done as written. The sets were generated instead with an explicit
   seeded uniform draw (`tools/headtohead/make_free_sets.py`), which is
   faithful because `freerflag`'s own selection is **uniform, not
   resolution-stratified**: its free fraction wanders 4.67–5.35% across
   equal-count resolution deciles, within binomial noise for p = 0.05 at
   n ≈ 10,462. The three new sets overlap the original by 4.8–5.0%, i.e. at
   chance.

   Four free-R sets, PL and DIALS, both cutoffs, same model and merges:

   | | R mean | R sd | R range | Rfree mean | Rfree sd | Rfree range |
   | --- | --- | --- | --- | --- | --- | --- |
   | PL 1.50 Å | 0.1661 | 0.0002 | 0.0005 | 0.1865 | **0.0020** | 0.0042 |
   | DIALS 1.50 Å | 0.1623 | 0.0003 | 0.0007 | 0.1821 | **0.0031** | 0.0064 |
   | PL 1.30 Å | 0.1844 | 0.0004 | 0.0009 | 0.2021 | **0.0015** | 0.0030 |
   | DIALS 1.30 Å | 0.1742 | 0.0003 | 0.0007 | 0.1905 | **0.0025** | 0.0059 |

   **Rwork is an order of magnitude more stable than Rfree** (sd 0.0002–0.0004
   against 0.0015–0.0031), which is what 95% of the reflections against 5%
   buys.

   **This loosens §1.6's caveat.** It said differences of 0.001–0.002 should
   not be read. Two single-free-set Rfree values differ with sd
   √2 × 0.002–0.003 ≈ 0.003–0.004, so the threshold is **about 0.007, not
   0.002** — roughly three times stricter than assumed.

   Consequences for the ranking in §1.1, all on a single free set:

   - **Mosflm vs DIALS at 1.50 Å (0.1850 vs 0.1851) is noise**, as §1.6
     suspected. On means of four sets DIALS leads Mosflm.
   - **PL's deficit at 1.50 Å is real but marginal**: +0.0044 on means of
     four, standard error 0.0018 — **2.4σ**. It would not have been safe to
     claim from the single measurement in §1.1.
   - **PL's deficit at 1.30 Å is solid**: +0.0116, se 0.0015 — **8.0σ**.
   - **XDS vs PL at 1.30 Å (0.2042 vs 0.2030) is noise**, confirming §1.1's
     own reading that "PL and XDS are 0.001 apart, which is not a
     difference".

   **Later stages must therefore report the mean over all four free sets**,
   where the standard error is 0.0007–0.0016 (`collect_rfree_noise.py` prints
   it), rather than a single Rfree.
   Stage 4's gate (Rfree ≤ 0.195 at 1.30 Å) is sound on that basis: from
   PL's mean of 0.2021 it asks for a drop of 0.007, about 4σ.

### 2.3 Stage 1: merge-only experiments

No PL code changes. Four merges of the existing PL
output, each through DIMPLE:

| | Summation only | Aimless COMBINE of `I` and `IPR` |
| --- | --- | --- |
| **Scaled by PL CORRECT** (`correct.mtz`) | the baseline | A |
| **Scaled by Aimless** (`process.mtz`) | B | C |

This separates PL's integration from PL's CORRECT, and tests the profile
column without storing it as `I`.

- If B reaches Mosflm's 0.185 at 1.50 Å, the deficit is in CORRECT, and
  Stage 2 leads.
- If B does not, the deficit is in integration, and Stages 3–5 lead.
- If A or C beats its summation partner, the profile estimate is already
  useful at merge time, and Stage 4 moves up.

`IPR` is known to be poorly scaled and to carry some far-too-small σ
(`doc/CURRENT_STATUS.md` §2.1), so A and C may come out worse. That is
still a result: it sets the size of Stage 4.

### 2.4 Stage 2: the low-resolution defect

The largest defect that only PL has.

1. **Find the observations.** After the P4₁2₁2 merge, list the
   observations beyond 6 Å that deviate most from their group mean, with
   frame, detector position, FLAG, overload count and background. A CC½ of
   0.970 beside an R-meas of 8% suggests a few gross disagreements more
   than a uniform error.
2. **Test the candidate causes in this order**, one at a time:
   - outliers that CORRECT could not see because it rejected in P4, where
     each group has half the multiplicity it has in P4₁2₁2;
   - the beamstop shadow (one such reflection once carried 99.95% of a
     shell's χ², `doc/CURRENT_STATUS.md` §2.1);
   - saturated strong reflections;
   - the peak box clipping strong low-angle spots, which would also explain
     the 6% intensity deficit below 6 Å.
3. **Fix what is found.** If it is the first, CORRECT should settle the
   Laue group before SCALE and OUTLIER. Note that XDS and DIALS were also
   scaled in P4 here and show no defect, so this cause cannot be assumed.

**Gate:** lowest-shell R-meas at most 5.5% and CC½ at least 0.998 at the
1.50 Å cutoff, and REFMAC R in the 8.45 Å shell at most 0.25.

### 2.5 Stage 3: the missing observations

PL records 6% fewer observations than DIALS or XDS in every shell.

1. Extend `processing-lab/tools/compare_xds_obs.py` to classify each
   reference observation that PL lacks: on a module gap or edge, dropped for spatial overlap,
   below `MINFRAC`, too few background pixels, near the spindle, or in the
   first or last frames of the sweep.
2. Recover the largest class first, one class per run.

**Gate:** PL / DIALS observation ratio at least 0.98 in every shell to
1.5 Å, with no shell's R-meas worse than before.

### 2.6 Stage 4: a profile estimate good enough to combine

DIALS and Mosflm both merge a combination of profile and summation
intensities, and both hold the weak shells better than PL (CC½ 0.66 and
0.44 against 0.36 at 1.30 Å). PL's profile column is not yet usable: its
scale against `I` runs from 1.25 at low resolution to 0.20 at the edge, and
its χ² is 7 at 3.42 Å.

In order:

1. **Scale.** Make `IPR` / `I` flat with resolution for strong reflections.
2. **Profile model.** Build standard profiles from fully and partially
   recorded reflections accumulated over blocks of frames, as Mosflm does;
   and evaluate the existing `PROFILE 3D` path as the DIALS-style
   alternative. Choose one by the gate below.
3. **σ.** Bring the `IPR` χ² to 0.8–1.5 in every shell.

The combination happens at merge time. `I` stays summation.

**Gate:** outer-shell CC½ at least 0.55 at the 1.30 Å cutoff, and Rfree at
1.30 Å at most 0.195.

### 2.7 Stage 5: spot shape at high angle

DIALS models the 0.45 mm silicon sensor; PL does not. At 1.5 Å the beam
crosses the sensor at 38°, so a photon absorbed at the back lands 4.7
pixels further out than one absorbed at the front, and the mean shift is
about 1.6 pixels. This is a calculation from the geometry and the
absorption coefficient, not a measurement. A refined distance absorbs most
of the mean shift; the radial smear remains, and a peak box sized for
low-angle spots would clip it.

1. **Measure first.** From strong spots, tabulate radial against tangential
   width by scattering angle. If the radial excess is not there, stop.
2. If it is, add the parallax term to the predictor and let the peak box
   grow radially with angle.

**Gate:** predicted-minus-observed rms at most 0.8 pixel at 1.55 Å (now
1.42), with Rfree at 1.30 Å no worse.

The XDS experiment in section 1.5 is a warning here: switching on a sensor
correction made XDS worse, so this stage is judged by refinement, not by
the centroid residual alone.

### 2.8 Stage 6: detector parameters per block

Only if Stage 5 leaves the ±0.5 pixel quadrant pattern at 1.73 Å. Mosflm
lets tilt, twist and distance follow the frames with smoothing, and its
rms positional residual over the run is 0.059 mm (0.8 pixel). PL holds
tilt, twist and the spindle axis fixed within blocks. Try smoothed
per-block tilt and twist with the cell held fixed.

### 2.9 Retired and replaced

- **Retired:** "matched ΣI(PL)/ΣI(XDS) flat within 10%".
- **Replacement:** the same ratio against DIALS, within 10% from 6 Å to
  1.5 Å. PL is at 0.99–1.12 over that range today, and 0.94 below 6 Å.

### 2.10 What not to copy

- XDS's high-resolution intensity fall-off.
- Profile-fitted intensity as the stored `I`.
- A sensor-thickness correction bolted on without a parallax model in the
  predictor and the peak box.

### 2.11 Order

```mermaid
flowchart TD
    stage0[Stage0_Harness] --> stage1[Stage1_MergeOnly]
    stage1 -->|"Aimless scaling closes the gap"| stage2[Stage2_LowRes_and_CORRECT]
    stage1 -->|"gap remains"| stage3[Stage3_MissingObs]
    stage1 -->|"COMBINE wins"| stage4[Stage4_ProfileCombine]
    stage2 --> stage3
    stage3 --> stage4
    stage4 --> stage5[Stage5_SpotShape]
    stage5 --> stage6[Stage6_BlockDetector]
```

Stage 1 decides which stage leads.
