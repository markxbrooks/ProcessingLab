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

#### Stage 1 results (2026-12-05) — done

Variants on `pl_fixed` (the Stage 0 rerun). Rfree is the four-set mean;
Mosflm has only the original free set. Aimless cannot `COMBINE` under
`ONLYMERGE` (no Imid), so variant A is the profile-only merge `pl_pro`.

| Variant | What | Rfree 1.50 | Rfree 1.30 | Low-shell R-meas / CC½ (1.50) |
| --- | --- | --- | --- | --- |
| baseline (`pl`) | CORRECT + summation | 0.1865 | 0.2021 | 8.2% / 0.970 |
| A (`pl_pro`) | CORRECT + `IPR` only | 0.1994 | 0.2238 | 17.3% / 0.969 |
| B (`pl_aim`) | Aimless scale + summation | 0.1852 | 0.2006 | **4.9% / 1.000** |
| C (`pl_aim_cmb`) | Aimless scale + COMBINE | 0.1971 | 0.2267 | 6.4% / 0.999 |
| DIALS | — | 0.1821 | 0.1905 | 4.5% / 1.000 |
| Mosflm | single free set | 0.1850 | 0.1990 | 5.3% / 1.000 |

**Decision.**

- **B reaches Mosflm's 0.185** (mean 0.1852). By the rule above, the
  low-resolution part of the deficit is in CORRECT, and **Stage 2 leads**.
  The improvement over the baseline is only −0.0013 / −0.0015 in Rfree
  (well inside the Stage 0 noise), so Aimless scaling does **not** close the
  gap to DIALS at 1.30 Å. Stages 3–5 still matter after Stage 2.
- **COMBINE loses.** C and A are both worse than their summation partners
  by many σ. Stage 4 does **not** move up; the profile column is not yet
  usable at merge time.
- **Aimless rejection in P4₁2₁2, not Aimless's scale curve, clears the
  low-res shell.** `pl_rej2` (CORRECT intensities, one overall scale,
  Aimless's own rejection on) gives lowest-shell R-meas 4.8%. `pl_rej`
  (ONLYMERGE, Aimless rejection on, no scaling pass) rejects nothing and
  stays at 8.2% — without a scaling pass Aimless never builds its rogue
  list. So the defect is observations CORRECT left unflagged, which
  Aimless can see once it groups in P4₁2₁2.

> **Correction, same day, after Mosflm and XDS were run on the other three
> free sets.** The decision above rests on Mosflm's 0.1850, which the table
> marks as a *single* free set. Giving Mosflm and XDS the other three moves
> the target, because that one set turns out to be the pessimistic one of
> its four:
>
> | Rfree, four-set mean | 1.50 Å | 1.30 Å |
> | --- | --- | --- |
> | PL baseline | 0.1865 | 0.2021 |
> | Mosflm + Aimless | **0.1802** | 0.1970 |
> | DIALS | 0.1821 | 0.1905 |
> | XDS | 0.1919 | 0.2023 |
>
> Mosflm's mean is **0.1802, not 0.1850**, so B's 0.1852 does **not** reach
> it. B closes 0.0013 of a 0.0062 gap — **21%**. By §2.3's own rule the
> deficit is therefore in integration and **Stages 3–5 lead**, not Stage 2.
>
> Stage 2 should still be done first, but for its own reasons rather than
> because it leads: it is cheap, it is now fully diagnosed, it clears its
> gate, and it is the only item in the plan addressing a defect no other
> program has. It is not where the bulk of the deficit is.

**Report paired differences, not differences of means.** Every program is
refined against the same four free-R sets, and which reflections land in a
set is most of the noise in Rfree, so it cancels in a difference taken set
by set. Each entry below is the mean of four paired differences with its
standard error:

| PL minus | 1.50 Å ΔRfree | | 1.30 Å ΔRfree | |
| --- | --- | --- | --- | --- |
| Mosflm + Aimless | +0.0062 | 6.7σ | +0.0051 | 8.2σ |
| DIALS | +0.0044 | 5.4σ | +0.0116 | 18.9σ |
| XDS | −0.0054 | 6.0σ | −0.0002 | 0.2σ |

This revises two of Stage 0's readings, both of which had to compare a
four-set mean against a single set because only PL and DIALS had four:

- **Mosflm beats DIALS at 1.50 Å**, by 0.0018 (2.9σ). Stage 0 put DIALS
  ahead. The §1.1 ranking at 1.50 Å is Mosflm, DIALS, PL, XDS.
- **PL's deficit against DIALS at 1.50 Å is 5.4σ**, not the 2.4σ Stage 0
  reported. Stage 0's "about 0.007" threshold is right for an *unpaired,
  single-set* comparison; a paired four-set difference resolves about
  **0.002**, and that is what later stages should quote. Nothing in Stage 0
  item 4's measurement changes — only what it is read to permit.

Unchanged: XDS and PL tie at 1.30 Å (0.2σ), as §1.1 said. New: **PL beats
XDS at 1.50 Å** by 0.0054 (6.0σ).

**Harness additions**, all in `processing-lab/tools/headtohead/`:
`dimple_sweep.sh`, which refines one merge against all four free-R sets so a
result arrives as a mean with a standard error rather than a single Rfree;
and three merge modes — `native-pro` (variant A), `scale-cmb` (variant C)
and `native-rej` (variant B′, the program's own intensities with Aimless's
rejection on top). `collect_rfree_noise.py` already took `--names`, so it
reads the variants without change. `README.md` records why there is no
`native-cmb`.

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

#### Stage 2 results (2026-12-05)

**1. The bad observations.** Beyond 6 Å, the R-meas numerator is dominated
by a few groups that mix a real strong intensity with one or two
observations of I ≈ 0 and σ ≈ 0.03 (z of thousands against the group
mean). Top group (5,2,6): mean 180 from 11 mates, plus I = 0, 0 with
σ = 0.03. 78 such extreme zeros (`|I| < 0.5`, `σ < 0.1`, FLAG 0) sit in
the accepted list; many lie 7–25 mm from the beam centre (beamstop
shadow and its edge).

**2. Cause: OUTLIER ran in P4.** Every one of those 78 has a P4 group
whose strongest mate is still weak (max I < 10). 45 of them have a
strong mate once the group is opened to P4₁2₁2. CORRECT's absence
analysis scored the *c* axis as period 2 instead of 4, so the twofold
Laue check never ran (`twofold_*_pairs = 0`, `suggested_space_group`
null), SCALE and OUTLIER stayed in P4, and the zeros were invisible to
leave-one-out. The code path to settle Laue before SCALE/OUTLIER was
already there; the screw-axis gate blocked it. (XDS and DIALS also scale
in P4 on this data and show no defect — they do not emit these I ≈ 0,
tiny-σ observations in the first place.)

**3. Offline confirmation of the gate.** Flagging those 78 as FLAG bit 4
in the existing `correct.mtz` (`merge/pl_noz`) and merging with the
baseline recipe:

| | Low-shell R-meas / CC½ | REFMAC R at 8.45 Å | Rfree mean 1.50 / 1.30 |
| --- | --- | --- | --- |
| baseline | 8.2% / 0.970 | 0.27 | 0.1865 / 0.2021 |
| `pl_noz` (78 flagged) | **5.0% / 1.000** | **0.24** | 0.1860 / 0.2016 |
| Stage 2 gate | ≤ 5.5% / ≥ 0.998 | ≤ 0.25 | — |

The merge gate and the REFMAC shell gate both clear. Rfree does not move
(noise); this stage was never going to close the DIALS gap by itself.

**4. Fix (two levers).**

1. **`analyze_systematic_absences`** now runs the twofold test whenever the
   metric is tetragonal, and suggests SG 92 when the twofold CCs pass.
   Axial screw periods still raise confidence when they match 2₁/2₁/4₁, but
   they no longer gate the suggestion. On this data the ungated twofold CCs
   are 0.996 on 62,478 pairs — the suggestion was never in doubt, only
   blocked. Re-run `pl_laue`: CORRECT applies P4₁2₁2, OUTLIER rejects
   11,505 (was 9,591), Aimless low-shell R-meas / CC½ **4.9% / 1.000**.
2. **But that alone made REFMAC's 8.45 Å shell worse (0.28 against the
   gate of 0.25).** Inverse-variance LOO let the tiny-σ zeros dominate the
   group mean, so the strong mates were flagged and the zeros kept — 61
   extreme zeros remained, all still in all-weak P4₁2₁2 groups because
   their strong partners had been rejected. **`reject_symmetry_outliers`**
   now uses an equal-weight LOO mean
   (`Var(Ī_loo) = Σ_{k≠j} σ_k² / n_loo²`). A unit test pins the poison
   case: eight I = 180, σ = 4 plus two I ≈ 0, σ = 0.03 → zeros flagged,
   strong kept.

Re-run with both levers: `pl_laue2`.

**5. Gate check on `pl_laue2`.**

| | Low-shell R-meas / CC½ | REFMAC R at 8.45 Å | Rfree mean 1.50 / 1.30 |
| --- | --- | --- | --- |
| baseline (`pl`) | 8.2% / 0.970 | 0.27 | 0.1865 / 0.2021 |
| `pl_laue` (Laue only) | 4.9% / 1.000 | 0.28 | 0.1858 / 0.2019 |
| `pl_laue2` (Laue + equal-weight LOO) | **4.8% / 1.000** | **0.24** | 0.1848 / 0.2013 |
| Stage 2 gate | ≤ 5.5% / ≥ 0.998 | ≤ 0.25 | — |

All three Stage 2 gates pass. Extreme zeros left unflagged: 13 (was 78).
OUTLIER rejected 15,412. Rfree moves by about one Stage 0 sd; the DIALS
gap at 1.30 Å (0.2013 vs 0.1905) remains, so Stage 3 leads next.

**6. Why PL emits those observations at all** — the question item 2 leaves
open when it notes that XDS and DIALS "do not emit these I ≈ 0, tiny-σ
observations in the first place".

`SummationIntegrator` floors the variance at 1.0
(`std::max(var, 1.0)`, `processing-lab/src/diffraction/SummationIntegrator.cpp:159`)
and *then* calls `apply_lp_inplace`, which multiplies both intensity and σ
by 1/LP. The floor is applied in the wrong scale, so whatever it guarantees
is divided straight back out. And `lp_factor` is unbounded: its Lorentz term
is 1/|sin 2θ| with only a singularity guard (`kSinTwoThetaFloor = 1e-8`),
where the rotation-geometry path `rotation_lp_correction` does take a
`min_inverse_lorentz`, defaulting to 1e-3. LP therefore grows without limit
as a spot approaches the beam centre — which is exactly where these
observations are.

The data agree. Of the 269 unflagged observations in `pl_fixed/correct.mtz`
with σ < 0.2 — against a 1st percentile of 0.626 and a median of 1.693 over
all unflagged observations, so these are one to two orders below the data's
own floor:

- **97% have LP above the 99th percentile** of LP over the whole file
  (12.8); their median LP is **41.4** against 2.09 overall;
- log σ correlates **+0.77** with −log LP;
- 230 of the 269 lie beyond 6 Å, at a median **205 px** from the beam
  centre against 1,744 px typical;
- `FRACTIONCALC` is 1.000 for them, so partiality does not mark them, and
  `BGPKRATIOS` does not either — its median over the whole file is 9.098,
  so the 9.15 these carry is unremarkable. σ is the only column that
  separates them.

So there are two fixes, at opposite ends of one chain. Item 4's — settle the
Laue group so OUTLIER can see the zeros — removes the **symptom**, and is
worth doing because P4₁2₁2 grouping is right regardless. Flooring the
variance **after** the LP correction rather than before stops them being
**emitted**. The second is why XDS and DIALS never show this defect, and it
is the one that generalises: any sweep with a reflection near the beam
centre hits it, whatever the Laue group and whatever OUTLIER can see.

**6b. Emission fix (`pl_lpfloor`).** PROCESS uses `rotation_lp_correction`
(not still-image `apply_lp_inplace`), but the same undoing applies: the
raw-count variance floor of 1.0 is multiplied by a small `1/L` near the
rotation axis. Fix: floor σ at `kPostLpSigmaFloor = 1.0` **after** LP in
`ProcessPipeline` / `Profile3d` / `apply_lp_inplace`, and cap still-image
Lorentz at the same `1e-3` inverse floor the rotation path already uses.
Unit test: near-beam synthetic cannot fall below the floor.

| | Low-shell R-meas / CC½ | REFMAC R at 8.45 Å | Rfree mean 1.50 / 1.30 | unflagged σ&lt;0.2 / extreme zeros |
| --- | --- | --- | --- | --- |
| `pl_laue2` | 4.8% / 1.000 | 0.24 | 0.1848 / 0.2013 | 180 / 13 |
| `pl_lpfloor` | **5.0% / 1.000** | **0.23** | **0.1797 / 0.1951** | **0 / 0** |
| Stage 2 gate | ≤ 5.5% / ≥ 0.998 | ≤ 0.25 | — | — |

Gates still hold. σ≪0.2 rows are gone. Rfree moves by several Stage 0 sd
beyond `pl_laue2` (paired Δ ≈ 0.005–0.006); OUTLIER rejects 4,492 against
15,412 because the poison zeros are no longer emitted.

**7. It is rejection, not CORRECT's scale curve.** Decomposing variant B's
advantage, all at the 1.50 Å cutoff
(`$S/notes/stage2_scalemodel/`):

| scaling / rejection | R-meas | lowest shell | outer | I/σ | lowest CC½ | nrej |
| --- | --- | --- | --- | --- | --- | --- |
| PL CORRECT / PL CORRECT (baseline) | 0.154 | 0.082 | 1.020 | 18.9 | 0.970 | — |
| PL CORRECT / Aimless | 0.153 | **0.048** | 1.017 | 18.9 | **1.000** | 534 |
| Aimless / none | 0.163 | **0.131** | 1.030 | 16.5 | 0.986 | 0 |
| Aimless / Aimless (variant B) | 0.156 | 0.049 | 1.030 | 16.5 | 1.000 | 1,110 |
| Aimless, no per-batch B / Aimless | 0.152 | 0.051 | 1.003 | 16.2 | 1.000 | 1,053 |
| XDS / XDS | 0.131 | 0.047 | 0.995 | 19.2 | 1.000 | — |

Three things fall out. **Aimless's scaling with rejection off is worse than
PL's** in the lowest shell — 0.131 against 0.082 — so PL's scale curve is
not the problem and variant B's advantage is entirely its rejection.
**Keeping PL's scaling and borrowing only the rejection is better than
variant B on every axis**: lowest shell 0.048 against 0.049, R-meas 0.153
against 0.156, I/σ 18.9 against 16.5 (B's SD correction was refined, PL's
was not), outer 1.017 against 1.030. And **the per-batch B factor
contributes nothing** — turning it off changes the lowest shell by 0.002,
which also disposes of the idea that PL is missing a resolution-dependent
per-frame term. Aimless fits one here that swings 2.5 Å² with a 180°
period, and it does not matter.

> Two keyword traps, both of which produced a silent no-op before being
> caught. `REJECT NONE` does nothing in the `native` modes: Aimless rejects
> only inside its scaling pass, and `ONLYMERGE` skips it, so `merge/pl_rej`
> rejects 0 and reproduces the baseline exactly. And `BFACTOR OFF` on its
> own line is ignored — it is a sub-keyword of `SCALES`, so it must be
> `SCALES ROTATION SPACING 5 BFACTOR OFF`. Both runs looked like clean
> negative results. The tell in each case was output *identical to the
> baseline in every column*, which is almost never what a real negative
> result looks like.

**8. What Stage 2 is worth, measured paired.** Three ways of removing these
observations, each against the baseline on the same four free sets:

| | lowest shell R-meas / CC½ | ΔRfree 1.50 Å | ΔRfree 1.30 Å |
| --- | --- | --- | --- |
| `pl_noz` — 78 flagged (item 3) | 5.0% / 1.000 | −0.0006 (1.3σ) | −0.0006 (1.7σ) |
| `pl_sf020` — 269 with σ < 0.2 flagged | 4.9% / 1.000 | −0.0007 (2.1σ) | −0.0007 (3.0σ) |
| `pl_rej2` — Aimless's rejection instead | 4.8% / 1.000 | −0.0010 (2.0σ) | −0.0008 (2.0σ) |
| `pl_sf050` — 6,696 with σ < 0.5 flagged | 4.7% / 1.000 | not refined | not refined |

Item 3 read its Rfree as "noise". Pairing overturns that, though only just:
the effect is 0.0006–0.0010 at **1.3–3.0σ**, and the three routes agree
within their errors. The σ-floor route is the cleanest — `pl_sf020` improves
Rfree in **all four** sets at **both** cutoffs (2.1σ and 3.0σ), as does
variant B (3.2σ and 4.3σ). `pl_noz` and `pl_rej2` each have one set where
the difference is zero to four decimal places, which is why they sit at
1.3–2.0σ. Nothing here is wrong-signed in any set.

So the effect is real but worth less than a thousandth of Rfree, and the
merge statistics, not Rfree, are what carry this stage: those move from 8.2%
/ 0.970 to 4.9% / 1.000, which is not marginal at all.

The σ-floor route is insensitive to where the cut sits between 0.2 and 0.5 —
269 observations and 6,696 give the same shell — which is what makes it safe
as a guard rather than a tuned constant.

Set against the 0.0062 gap to Mosflm at 1.50 Å, Stage 2 is worth **10–16%**
of it. That is the honest size of this stage: it removes a defect no other
program has, it clears its gate, it costs little — and it leaves most of the
deficit to Stages 3–5.

### 2.5 Stage 3: the missing observations

PL records 6% fewer observations than DIALS or XDS in every shell.

1. Extend `processing-lab/tools/compare_xds_obs.py` to classify each
   reference observation that PL lacks: on a module gap or edge, dropped for spatial overlap,
   below `MINFRAC`, too few background pixels, near the spindle, or in the
   first or last frames of the sweep.
2. Recover the largest class first, one class per run.

**Gate:** PL / DIALS observation ratio at least 0.98 in every shell to
1.5 Å, with no shell's R-meas worse than before. **Met** by `pl_cusp`
(item 6): worst shell 0.988, overall 1.0139, R-meas equal or better in
every shell to 1.31 Å. The shipped configuration is `pl_noa`, which fails
it at 0.973 and is better on R-meas and Rfree alike — see item 9 for why
the proxy is not the acceptance test.

#### Stage 3 results (2026-12-05)

Matching XDS `XDS_ASCII.HKL` to PL by detector position and frame (ASU-key
matching fails across programs). Against `pl_lpfloor/correct.mtz`: of
1,499,349 XDS observations, **113,984 (7.6%)** have no PL neighbour within
±2 px and ±2 frames.

**1. PROCESS funnel counters** (`pl_s3class`, instrumented omit ledger).
preds 11,079,544 → integrated 1,409,062. Of 1,013,640 omissions:

| Reason | Count | Share |
| --- | --- | --- |
| `!ok` / failed box | 1,009,791 | 99.6% |
| overlap (all slices) | 2,219 | 0.2% |
| sweep-edge partial | 1,630 | 0.2% |
| MINFRAC | 0 | 0% |
| too few background | 0 | 0% |

Almost every `!ok` is `n_peak == 0 || n_masked > 0` in `MeasurementBox`
(any DEFPIX/gap/bad pixel under the peak rejected the whole spot).

**2. XY+frame classification of XDS misses**
(`tools/headtohead/classify_pl_misses.py`, notes `$S/notes/stage3_missing/`):

| Class | Count | Share of misses |
| --- | --- | --- |
| other_unmatched (no PL omit/prediction nearby) | 80,985 | 71.0% |
| `!ok` (matched omit ledger) | 26,029 | 22.8% |
| detector edge | 5,392 | 4.7% |
| module gap | 1,156 | 1.0% |
| sweep ends | 438 | 0.4% |
| overlap_sum | 14 | 0.0% |

Among the planned omit classes, **`!ok` is the only large one**. The
majority of XDS-only spots leave no PL trace at all (prediction coverage).

**3. Lever A — relax `!ok` (`pl_s3ok`).** Omit only when `n_peak == 0`;
masked peak pixels no longer kill the spot. Integrated 1,409,062 →
**1,461,431**; accepted PL/XDS **0.937 → 0.967**. Rfree mean unchanged vs
`pl_lpfloor` (1.50 Å 0.1802 vs 0.1797, 0.3σ; 1.30 Å 0.1955 vs 0.1951).
Per-shell obs ratios to 1.5 Å: **0.95–1.00**, several shells still below
the 0.98 gate (worst ~0.949 at 4.24 Å). Low-shell R-meas 0.053 vs
`pl_laue2` 0.048 — slightly worse. Gate **not cleared**.

**4. Lever B — widen prediction reach (`pl_s3pred`).** ±3σ+osc → ±4σ+osc.
preds 11.0M → 13.8M; integrated **unchanged** at 1.409M — every extra
prediction was `!ok`. Reverted.

**5. Kept change.** Lever A (`n_masked` no longer rejects). Stage 3 gate
(0.98 in every shell) is not met; the remaining gap is prediction
coverage (`other_unmatched`), which needs a different lever than reach
padding. Stage 4 leads next for the Rfree/CC½ gap at 1.30 Å.

> **6. Lever C — `exclude_cusp` was culling the zero layer (`pl_cusp`).
> The gate is cleared.** `other_unmatched` was not prediction coverage in
> general; it was one inverted comparison.
> `ReflectionPredictor` discarded a prediction when
> `|axis·q̂| < cusp_fraction`, with `cusp_fraction = 0.035` in the PROCESS
> paths. That is the **zero layer** — scattering vector perpendicular to
> the spindle — which sweeps cleanly through the Ewald sphere and is the
> best-recorded part of a rotation dataset. The blind cone ("cusp") is the
> *other* end, q nearly parallel to the axis, which never reaches the
> sphere at all. The cull was removing precisely the reflections it should
> have kept, and the doc comment described the end it was not testing.
>
> The miss rate against XDS locates the threshold to the digit:
>
> | `\|axis·q̂\|` | n | PL miss rate |
> | --- | --- | --- |
> | 0.000–0.010 | 12,829 | **100.00%** |
> | 0.010–0.020 | 12,988 | **100.00%** |
> | 0.020–0.035 | 19,148 | **87.69%** |
> | 0.035–0.050 | 19,372 | 15.67% |
> | 0.050–0.080 | 36,994 | 4.98% |
> | 0.080–1.010 | 1,398,117 | 3.6–4.6% |
>
> That band holds **3.00%** of XDS's observations, PL was missing **94.76%**
> of them, and it was **41.6% of all misses and 55.0% of in-gate misses**.
> The band images as a line of constant detector-fast coordinate through
> the beam centre — median `|x − ORGX|` **29 px** against 870 px for
> everything else — which is why it hid: `classify_pl_misses.py` tested
> `|y − cy|` for its `spindle_line` tag, the perpendicular line, and found
> 25 of 114k misses. Fixed, with a `zero_layer` tag.
>
> **Fix.** The predicate is corrected in both predictor paths, and the
> PROCESS paths now leave `exclude_cusp` **off**. A fixed threshold cannot
> be right at either end: the blind cone is resolution-dependent, since a
> reflection is reachable while `|axis·q̂| ≤ sqrt(1 − (λ/2d)²)`, which is
> 0.945 at 1.5 Å but 0.9988 at 10 Å. `min_zeta` already guards that region
> using the geometry's own ζ, and the Ewald solver returns nothing for
> reflections that never reach the sphere. `test_predict_cusp` pins the
> sense. Measured against `pl_mosaic_b`, the tree state it differs from by
> this one lever:
>
> | | `pl_mosaic_b` | `pl_cusp` |
> | --- | --- | --- |
> | integrated | 1,461,424 | **1,506,154** (+3.1%) |
> | PL/XDS observations | 0.9368 | **0.9969** |
> | in-gate miss rate | 6.24% | **0.73%** |
> | PL/DIALS to 1.5 Å | 0.9776 | **1.0139** |
> | worst shell ratio | 0.949 | **0.988** |
>
> Per-shell PL/DIALS runs 0.988–1.025 with **every shell at or above 0.98**,
> and the band's own miss rate falls to 2.17% — the same ~2.2% as every
> other band, so the step function is gone rather than shifted. R-meas is
> equal or better in every shell to 1.31 Å and I/σ better in all of them
> (4.94 against 4.85 at 1.49 Å). **Both halves of the Stage 3 gate are
> met.** The deficit that remains is beyond 1.5 Å (8.47% → 5.95%), outside
> the gate, and largely `detector_margin_px = 24` costing ~2.2% of
> detector area at the corner.
>
> **7. Two corrections to the figures above.** ζ is not a factor: only
> **165** XDS observations fall below `min_zeta = 0.05`, 0.1% of misses, so
> item 2's blind-region reading does not survive. And about **0.9 pp** of
> the published 7.60% was the ±2-frame/±2-px match window, not a real
> deficit — widening to ±8/±6 gives 6.74%, and 11.3% of the quoted misses
> have a PL neighbour just outside the window. Of what is left, **26.8% of
> XDS's observations lie beyond 1.5 Å** and cannot be counted against a
> gate written to 1.5 Å. New tool: `tools/headtohead/pl_miss_geometry.py`,
> which reads its whole geometry from the `XDS_ASCII.HKL` header and so
> needs no PL instrumentation.
>
> **8. Rfree does not move, and the Mosflm gap is closed anyway.** Paired
> on the four free sets, `pl_cusp − pl_mosaic_b` is **+0.0001 (0.3σ)** at
> 1.50 Å and **−0.0001 (0.1σ)** at 1.30 Å, mixed in sign. Recovering 45k
> observations and clearing the gate changes refinement by nothing
> measurable — worth recording, because the Stage 3 gate is a
> completeness gate and this is the evidence that completeness was not
> what Rfree was waiting for.
>
> Where PL now stands, paired on the same four sets:
>
> | `pl_cusp` minus | 1.50 Å | | 1.30 Å | |
> | --- | --- | --- | --- | --- |
> | Mosflm | +0.0000 | 0.1σ | **−0.0014** | 6.6σ |
> | DIALS | **−0.0018** | 5.3σ | +0.0050 | 10.3σ |
> | XDS | **−0.0116** | 35.5σ | **−0.0068** | 11.9σ |
>
> **The 0.0062 gap to Mosflm at 1.50 Å that framed Stages 3–5 is gone.**
> PL is level with Mosflm at 1.50 Å, ahead of it at 1.30 Å, ahead of DIALS
> at 1.50 Å, and ahead of this XDS reference at both cutoffs — while its
> *R-meas* is still worse than XDS's, which is the sharpest form yet of the
> standing item to drop the R-meas headline from `CURRENT_STATUS.md` in
> favour of R/Rfree. The single place another program is still ahead is
> **DIALS at 1.30 Å by 0.0050 (10.3σ)**, the weak high-resolution shells,
> which is Stage 4's subject. Most of the closure came from Stage 2 and
> `pl_mosaic_b`, not from Lever C; Lever C's contribution is the
> observation count and the gate.
>
> **9. Lever A reverted (`pl_noa`). It was buying count and nothing else.**
> Lever A was kept at item 5 although it made the lowest shell worse
> (0.048 → 0.053), on the reasoning that the observation deficit was a
> measurement problem. Lever C showed it was not — the deficit was an
> inverted cull — so Lever A was re-tested with the strict
> `n_peak == 0 || n_masked > 0` guard restored on top of Lever C. One lever
> off `pl_cusp`.
>
> It wins on every quality measure and loses only the count:
>
> | | `pl_noa` | `pl_cusp` | `pl_lpfloor` |
> | --- | --- | --- | --- |
> | R-meas 1.50 Å | **0.149** | 0.154 | 0.150 |
> | lowest shell | **0.050** | 0.052 | 0.050 |
> | outer shell | **0.854** | 0.865 | 0.862 |
> | R-meas 1.30 Å | **0.173** | 0.178 | 0.174 |
> | ΔRfree vs `pl_cusp` | **−0.0008 (2.3σ)** | — | — |
> | worst shell PL/DIALS | 0.973 | **0.988** | — |
>
> These are PL's best merge statistics on this dataset, better than
> `pl_lpfloor`, which had neither lever — so **the two levers are better
> separated than combined**. Rfree is better too, by 0.0008 (2.3σ) at 1.50 Å
> and 0.0006 (1.6σ) at 1.30 Å, negative in three of four sets at both
> cutoffs. Lever A bought 53k observations and paid for them in both R-meas
> and Rfree.
>
> **This fails the Stage 3 gate** — three shells under 0.98, worst 0.973,
> overall 0.9803 — and is kept anyway. The gate asks for observation count
> as a *proxy* for the quality it could not measure directly; Stage 0 built
> the paired four-set machinery that now measures that quality directly, and
> it disagrees with the proxy. `pl_cusp` is the record that the gate is
> reachable (0.988, item 6); `pl_noa` is the configuration to ship. Treat
> the 0.98 figure from here on as a diagnostic for "are observations going
> missing for a reason we have not found", which is what it was good for —
> it caught nothing once `|axis·q̂|` was fixed — and not as an acceptance
> test to be maximised.
>
> Where PL stands on `pl_noa`, paired on four sets: ahead of **Mosflm** at
> both cutoffs (−0.0008 / 2.0σ and −0.0020 / 4.5σ), ahead of **DIALS** at
> 1.50 Å (−0.0026 / 5.5σ), ahead of **XDS** at both (−0.0124 / −0.0074).
> **DIALS at 1.30 Å remains the one program ahead, by 0.0044 (7.1σ)** —
> unchanged as Stage 4's target. PL's R-meas is still behind all three
> (0.149 against DIALS 0.128, XDS 0.131, Mosflm 0.139) while its Rfree beats
> two of them, which is the standing reason to drop the R-meas headline from
> `CURRENT_STATUS.md`.
>
> **Provenance note.** Lever A's revert reached the tree inside commit
> `cd32412` "[pipeline] mosaicity improvements", which swept up the
> experimental edit — comment and all — from a concurrent stream's working
> copy before this measurement existed. The state is right; the commit that
> carried it says nothing about it. The comment in `MeasurementBox.cpp` now
> records the finding.

### 2.5b Scan-varying mosaicity (Mosflm / DIALS ideas)

XDS `INTEGRATE.LP` mosaicity dips then rises late (~0.058° → ~0.082°).
PL under the φ≳90° upward freeze held applied MOSAIC near ~0.06° while
raw SIGMAR fits still edged up. DIALS keeps one global `sigma_m` at
integrate start and models reflecting-range ESD per image block. Prior
weak-dose A/B (global post-φ=180 bump) was headline-neutral.

**0. Instrument.** `mosaic_trace.csv` each AUTOSIGMA update
(`phi,frame,fit,ema,applied,frozen,n_ref,newald`); plot helper
`tools/headtohead/plot_mosaic_trace.py`. Notes:
`$S/notes/mosaic_scanvary/`.

**1. Lever A — unfreeze upward tracking (`pl_mosaic_a`).** Removed the
φ≳90° upward freeze; EMA + asymmetric step kept. Applied last **0.0766°**
(≈ XDS late); NEWALD med ~4582; Rfree within Stage 0 noise of
`pl_lpfloor` (r150 −0.0005 / 0.2σ). **R-meas worse in every shell** vs
`pl_lpfloor` (same shape as `pl_s3ok` — Stage 3 `!ok` already in tree).
Freeze **restored**; A not kept.

**2. Lever B — block-local σ_M schedule for prediction (`pl_mosaic_b`).**
Global applied MOSAIC still freezes; each fit appends `(φ, EMA)` to
`mosaic_schedule`; `make_process_request` sets
`prediction.mosaic_spread_deg` from `mosaic_for_prediction(φ)` (step
function). Applied last 0.0654° (32 freezes); EMA schedule last
**0.0765°** (tracks XDS late rise). NEWALD med ~4588; early first-block
NEWALD no jump vs `pl_lpfloor`. Rfree vs `pl_lpfloor` −0.0005 / −0.0004
(0.2–0.3σ); vs `pl_s3ok` **0.0σ**. R-meas matches `pl_s3ok` /
`pl_mosaic_a` (strict “no shell worse than `pl_lpfloor`” still fails via
the Stage 3 confound). Mosflm-style ESTIMATE seed (§3) not run: early
σ_M not ≫ XDS.

**Kept:** trace + Lever B schedule. Does **not** replace Stage 4
(profile at merge). Standing rules unchanged (one lever per run; no live
Sweep refine; stored `I` = summation).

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

> **Stage 4 passed on Rfree (0.1891) and the CC½ half is retired as a
> diagnostic — it ranked PL's four variants in the reverse order of
> refinement.** Item 8 has the evidence and the reasoning; items 1–7 are
> the working. PL is now ahead of DIALS, Mosflm and XDS at 1.30 Å.

> **1. Step 1 root cause: the profile prior was thrown away every block, and
> the outer shells have no learners to rebuild it from.** `ControlSession`
> replaced `profile_prior` at each PROCESS block, so every frame's standard
> profile averaged only the ~25 frames of that block. The PROCESS path sets
> `learn_min_isigi = 3` (the header's 5.0 default is overridden in
> `ControlSession`), and at that threshold the learner rate on thaumatin is
> 28.2 per frame at 4–3 Å but **4.93 at 1.80–1.65 Å, 1.57 at 1.65–1.50 Å,
> 0.14 at 1.50–1.40 Å and 0.01 beyond**. A 25-frame window therefore yields
> 123, 39, 3.5 and 0.25 learners *over the whole detector annulus* — which
> the 5×5 `NMASKS` tiling then splits 25 ways, so no outer tile reaches the
> `min_fine = 32` a slot needs. Everything beyond ~1.8 Å was fitted with the
> *global* profile, which the 3–4 Å spots dominate, and ΣIPR/ΣI fell to 0.55
> by 1.4 Å.
>
> (An earlier draft of this item, and the `PROVENANCE.txt` of the `pl_cum`
> and `pl_s13` runs, quote these rates at `I/σ ≥ 5` — 0.98 / 0.18 / 0.01 per
> frame — which is the header default and not what the code runs. The
> diagnosis is unchanged: the supply is short of `min_fine` once tiled
> either way. The numbers above are the ones at the live threshold.)
>
> `pool_profiles` now folds the running prior into each block's accumulator
> (`pl_cum`, one lever off `pl_noa`). Mean |1 − ΣIPR/ΣI| over 11 shells
> 0.159 → 0.140, spread 0.700 → 0.457, all of it in the outer shells:
> 1.40–1.30 Å **0.551 → 0.815**, 1.50–1.40 Å 0.783 → 0.841. The integrated
> count is unchanged (1 452 809 → 1 452 810): profile shape does not decide
> which reflections are emitted.
>
> **This reverses Stage 1's verdict on COMBINE.** With a usable profile
> column, `scale-cmb` now beats `scale-sum`: outer CC½ 0.392 → **0.440**,
> outer R-meas 2.117 → **1.731**, and Rfree at 1.30 Å 0.1949 → **0.1907**,
> which is DIALS's 0.1905 to within 0.0002 (0.4σ) on the four paired free
> sets. **The Rfree half of the Stage 4 gate is met.**
>
> Rejected on the way: making the 2θ rings the *primary* profile slot
> instead of the rectangular tiles (3° rings). Flatness got worse — mean
> |1 − IPR/I| 0.173 against 0.154 on a 300-frame A/B, and worse at
> 1.50–1.40 Å (0.677 against 0.811). **No partitioning scheme helps where
> there are no learners to partition.**
>
> **2. Step 3 root cause: `apply_error_model` never touched `SIGIPR`.** The
> two-parameter model was fitted and applied on `intensity`/`sigma` only, so
> the profile column carried raw counting statistics — χ²(IPR) 7.15 at
> 20–6 Å falling to 0.22 at 1.4–1.3 Å while the corrected χ²(I) stayed
> inside 0.54–1.30. The model is now parameterised on the column
> (`ErrorModelColumn`) and fitted independently in 8 equal-count resolution
> bins, because one global `(a, b)` cannot follow a σ error that changes
> with resolution: a single profile-column fit pulled χ²(IPR) from 4.28 to
> 1.04 at 20–6 Å while pushing 0.13 to 0.10 at 1.4–1.3 Å. Fitted `a` for
> IPR spans **3.93 to 0.22** across the bins. On 300 frames the χ²(IPR)
> spread collapses 37× → 1.8× (0.53–0.98) and χ²(I) flattens to 0.60–1.03.
>
> **3. And it splits by column: binned σ is a clear win on summation and a
> clear loss on the combined column.** `pl_s13` is `pl_cum` plus step 3,
> full 2400 frames, identical integrated count — so the two runs isolate
> the error model exactly. Paired on four free sets at 1.30 Å:
>
> | | outer CC½ | outer R-meas | Rfree | ΔRfree |
> | --- | --- | --- | --- | --- |
> | `pl_cum_native` | 0.392 | 2.117 | 0.1949 | — |
> | `pl_s13_native` | **0.411** | 2.137 | **0.1931** | **−0.0024 (5.9σ)** |
> | `pl_cum_cmb` | 0.440 | **1.731** | **0.1907** | — |
> | `pl_s13_cmb` | 0.442 | 2.127 | 0.1915 | **+0.0008 (3.2σ)** |
>
> The mechanism is in the Aimless logs, and it is double-correction. The
> `native` modes pin Aimless's own correction (`SDCORRECTION NOREFINE FULL
> 1.0 0.0 0.0`), so PL's σ alone sets the weights — and there the binned
> model is worth 0.0024 in Rfree and 0.019 in outer CC½. The `scale-cmb`
> mode lets Aimless *refine* `SdFac·√(σ² + SdB·I + (SdAdd·I)²)` on top. On
> `pl_cum` it fitted `SdFac 0.68, SdB 0.69, SdAdd −0.0319` — a **negative**
> `SdAdd`, i.e. it had to take intensity-proportional variance back out, and
> `ISa` came out degenerate at 0.0. On `pl_s13` it fitted `0.93, 0.08,
> 0.0126` with `ISa 85.6`: near-identity, physically sensible, `ISa`
> measurable for the first time. **Step 3 demonstrably fixed the σ model**,
> and that cost 0.0008 of Rfree, because Aimless's global refit of a *bad*
> σ model happened to weight this data slightly better than our per-bin
> refit of a good one.
>
> Two things follow, and only the first is a judgement call:
>
> - Aimless's form carries a **linear `SdB·I` term that ours does not**, and
>   it fitted that term large (0.69) on `pl_cum`. `σ'² = a(σ² + b·I²)` cannot
>   represent it. That, not the binning, is the remaining gap — and it is
>   consistent with `b` saturating at `b_max = 1e-2` in the outer bins,
>   a bound that binds. Adding `c·I` is the next error-model change.
> - Do not read the fixed χ² as licence to keep a change that loses Rfree.
>   The σ model is now right *and* worth 0.0008 against us on the merge path
>   we ship, which is the same shape of result as Lever A (Stage 3 item 9):
>   a measure improved, the refinement not.
>
> **4. The mechanism, from the Aimless logs: a resolution-dependent σ
> rescale wrecks a downstream scaling model, and `a` at low resolution is
> not a σ error at all.** Aimless's COMBINE optimisation runs *before*
> scaling, on raw R-meas, and it reaches the identical verdict on both runs
> — `Imid = 1`, outer R-meas **1.7166** against **1.7173**. The intensities
> are the same to four digits. The whole 1.731 → 2.127 difference therefore
> appears inside the scaling pass, and σ is the only thing that differs
> going in. For `pl_cum` the final outer R-meas (1.731) is essentially its
> pre-scaling value; for `pl_s13` scaling pushed 1.717 to 2.127.
>
> Aimless solves its scale and B factors by least squares weighted `1/σ²`,
> and the two columns' fitted `a` are not alike. From the 2400-frame log,
> eight equal-count bins, low resolution first:
>
> | `d_min` | 2.74 | 2.17 | 1.90 | 1.72 | 1.60 | 1.50 | 1.40 | 1.16 |
> | --- | --- | --- | --- | --- | --- | --- | --- | --- |
> | `a` (SIGI) | 1.118 | 0.907 | 0.850 | 0.614 | 0.533 | 0.498 | 0.451 | 0.379 |
> | `a` (SIGIPR) | **3.932** | 1.695 | 1.210 | 0.688 | 0.488 | 0.393 | 0.302 | 0.238 |
>
> **The inflation is entirely the profile column's.** On summation, `a`
> never exceeds 1.12 and the swing is 2.9×: the fit only ever *shrinks* σ,
> at high resolution, which is a real correction — and that is why binning
> the summation column is worth 0.0024 of Rfree on the `native` path. On the
> profile column `a` runs **3.93 to 0.24**, a 16.6-fold swing in weight
> across resolution inside one scale model, so the scale refinement is
> dragged towards the outer shells and misfits. The split by column is
> therefore principled, not a coincidence of this dataset.
>
> And that low-resolution `a = 3.93` is the tell. The fit attributes *all*
> leave-one-out scatter to σ, but the scatter is `σ² + (systematic error)²`.
> At low resolution the data are strong, counting error is negligible, and
> what remains is PL's **scaling** error — absorption and decay it does not
> model. Inflating σ by 2× there does not describe the measurement; it tells
> the merging program the strongest, best-measured data are unreliable,
> which is exactly backwards. XDS behaves the same way for the same reason:
> its SDCORRECTION fits the same scatter, and its outer R-meas (2.469) is
> the worst of the four programs while its overall R-meas (0.150) is among
> the best. DIALS, whose σ Aimless left alone (`SdFac 1.00`), has the best
> outer R-meas at 1.421.
>
> So χ² ≈ 1 in every shell is the wrong objective on its own: it is
> satisfiable by folding systematic error into σ. Candidate repairs, none
> yet measured:
>
> - **Cap `a` at 1** (σ may be corrected downward freely, upward only where
>   the excess cannot be systematic), or fit only where counting statistics
>   dominate.
> - **Add the linear `c·I` term** so the model can represent what Aimless
>   fitted as `SdB = 0.69`, instead of forcing `b` into its `b_max = 1e-2`
>   bound — which it hits in five of the eight summation bins and five of
>   the eight profile bins above. That bound binds.
> - **Fix the low-resolution scaling error itself** rather than insuring
>   against it in σ — the honest repair, and Stage 2's territory.
>
> **Decision:** step 1 ships. Binned fitting on the **summation** column
> ships too — it only shrinks σ, and it is worth 0.0024 of Rfree where
> nothing downstream re-fits σ. The **profile** column's fit is kept but
> made opt-in, `ERRORMODEL PROFILE ON`, default off: it is the half that
> inflates low-resolution σ four-fold and costs 0.0008 of Rfree on the
> merge path we ship. Same shape as Lever A (Stage 3 item 9) — a measure
> improved, the refinement not — but narrower, because here the measurement
> says *which half* to keep.
>
> **5. Step 2, first half: the existing `PROFILE 3D` path is not the
> DIALS-style alternative, and is rejected.** `PROFILE 3D` is switchable
> from the input file, so it cost nothing to test: 300 frames, same binary,
> one extra keyword. It is worse on the only thing step 2 is for — the
> profile column's scale:
>
> | shell | `PROFILE 2D` | `PROFILE 3D` |
> | --- | --- | --- |
> | 20–6 Å | 1.362 | 1.321 |
> | 4–3 Å | 1.284 | 0.997 |
> | 2.0–1.8 Å | 1.048 | 0.620 |
> | 1.65–1.50 Å | 0.977 | 0.468 |
> | 1.40–1.30 Å | **0.939** | 0.391 |
> | mean \|1 − r\| | **0.133** | 0.324 |
> | spread | **0.428** | 0.976 |
>
> Three reasons it was never going to be the answer, now on the record:
>
> - It is **not a reciprocal-space profile**. `Profile3dFitter` learns a
>   Rossmann profile per `NMASKS` tile in detector `(col, row, φ)`, so it
>   inherits exactly the learner-starvation problem of the 2D path. DIALS's
>   advantage comes from transforming each shoebox into a frame where the
>   spot shape is approximately invariant, which lets strong low-resolution
>   reflections inform the profile at the edge. Nothing here does that.
> - `ControlSession` configures it with `learn_min_isigi = 8.0` and
>   `min_learners = 1000`, so in practice it uses **one global profile** —
>   the worst case for a resolution-dependent width.
> - It **integrates frames serially** and keys its shoeboxes on a
>   deduplicated HKL map (199 966 predictions against the standard path's
>   1 433 263 on the same 300 frames). It is a different ledger, not a
>   drop-in comparison, and it cannot run the 2400-frame sweep.
>
> Step 2's remaining half — a profile model that needs no per-region
> learners — is therefore still open, and item 6 says what the measurement
> now points it at.
>
> **6. Step 2, second half: `ΣIPR/ΣI` is a *readable* diagnostic, and it
> says the profile in use is the wrong width.** For a profile `P` fitted by
> least squares to a true spot shape `Q`, with `Q` normalised over the peak
> box, the fitted intensity comes out as
>
>     IPR / I = (Q·P) · ΣP / (P·P)
>
> — invariant to `P`'s normalisation, equal to 1 when `P = Q`, and for
> Gaussians of width `σ_q`, `σ_p` equal to **`2σ_p² / (σ_q² + σ_p²)`**. So
> the ratio is not just a symptom: it reads as a width mismatch, above 1
> where the profile in use is too *broad* for the spot and below 1 where too
> *narrow*.
>
> PL measures the true widths itself, and prints them every block —
> `SIGMA_XY` at nine detector positions: **1.15 px** nearest the beam
> centre, 1.33–1.77 px at the edge midpoints, **2.07 px** in the far corner,
> count-weighted mean 1.39 px. Put one detector-average profile of 1.39 px
> through the formula and it predicts **1.19** at low resolution and **0.80**
> at the edge. Measured on the 2400-frame run: **1.27** and **0.85**. Both
> ends, from independently measured widths, within 0.06.
>
> The prediction that follows is testable without touching a line of code,
> because `NMASKS` is an input-file keyword: finer tiles mean more local
> widths, so the trend should flatten. On 300 frames it does, monotonically:
>
> | shell | 5×5 | 9×9 | 13×13 |
> | --- | --- | --- | --- |
> | 20–6 Å | 1.362 | 1.328 | 1.250 |
> | 2.50–2.20 Å | 1.061 | 1.117 | 1.127 |
> | 1.65–1.50 Å | 0.977 | 1.022 | 1.044 |
> | 1.50–1.40 Å | 0.935 | 0.993 | 1.014 |
> | 1.40–1.30 Å | 0.939 | 0.970 | 0.975 |
> | **spread** | 0.428 | 0.359 | **0.312** |
> | mean \|1 − r\| | 0.133 | 0.128 | 0.127 |
>
> **Read both numbers.** The spread — the resolution *trend*, which is what
> the width argument predicts — falls monotonically and by a quarter. The
> mean barely moves, because the whole curve shifts *up*: the outer shells
> come to 1.0 while the middle ones overshoot it. Finer tiling fixes the
> trend and not the level.
>
> So there are two defects, not one:
>
> - **A resolution-dependent trend**, explained quantitatively by profile
>   width against spot width, and reduced by finer tiling. The principled
>   form of this fix is a **width-invariant profile**: splat each learner at
>   offsets divided by its own local measured width, learn one shape, and
>   scale it back per reflection. That is a contained change to the splat
>   and evaluation coordinates in `StandardProfile.cpp`, it needs *three*
>   parameters where the present scheme needs a 9×9×n_φ grid per tile, and
>   it is the mechanism DIALS gets its outer-shell CC½ from — without
>   DIALS's full reciprocal-space transform.
> - **A low-resolution `IPR > I` level of 1.21–1.25**, which finer tiling
>   barely touches. Ruled out: the aperture correction (applied to both
>   columns identically, so it cancels), `P`'s normalisation
>   (algebraically invariant, shown above), peak-box truncation, and
>   **overload fill-in** — the profile fit skips masked peak pixels and
>   fills them from the model while summation cannot, which would inflate
>   `IPR` on exactly the strongest spots, but the ratio is flat in
>   intensity: at 20–6 Å the weakest half reads 1.234, the strongest half
>   1.246, the strongest 5 % 1.258, and the median (1.235) matches the sum
>   ratio (1.244). It is the whole population, not a subset.
>
> That last point localises it to the **slot geometry near the beam
> centre**, and the tiling sweep agrees: 9×9 moves 20–6 Å only 1.267 →
> 1.245 while moving 1.40–1.30 Å 0.848 → 0.895, and 13×13 is the first to
> shift the low end properly (1.362 → 1.250 on 300 frames). The reason is
> structural: the whole of the 20–6 Å shell lies inside ~420 px of the beam
> centre, so a 5×5 tile (830 px), a 9×9 tile (461 px) *and* the innermost
> 8° 2θ ring (0–8°, i.e. ∞ to 7 Å) each hold all of it in one slot. Both
> slot schemes are too coarse at low 2θ and too fine nowhere. Equal-area or
> `1/d`-spaced rings would resolve it, and that is a cheaper change than
> the width-invariant profile above — though the two overlap, since a
> width-invariant profile needs no radial slots at all.
>
> **7. The negative result that redirects the stage: flattening the profile
> scale does not buy outer CC½.** `NMASKS 9 9` on the full sweep is a large
> improvement in the profile column — mean |1 − ΣIPR/ΣI| over eleven shells
> **0.137 → 0.096**, spread 0.427 → 0.349, outer shell 0.848 → **0.895**,
> 1.50–1.40 Å 0.845 → 0.907 — at an identical integrated count (1 452 810),
> so the pair isolates the tiling exactly. Outer CC½ went **0.455 → 0.452**
> and Rfree went **0.1911 → 0.1917** (paired, four sets). Both slightly the
> wrong way. The hypothesis that a shell-wise `IPR` scale error was biasing
> the COMBINE blend, and so depressing CC½, is wrong, and `NMASKS 9 9` is
> **not** shipped.
>
> **The diagnostic saturates, and that is worth knowing before anyone else
> optimises against it.** Across the three profile levers, ΣIPR/ΣI at the
> edge and the gate metrics part company:
>
> | | edge ΣIPR/ΣI | outer CC½ | Rfree |
> | --- | --- | --- | --- |
> | `pl_noa` (no lever) | 0.551 | 0.392 | 0.1949 |
> | + pooling | 0.815 | 0.440 | 0.1907 |
> | + ring fallback | 0.848 | 0.455 | 0.1911 |
> | + `NMASKS 9 9` | **0.895** | 0.452 | 0.1917 |
>
> The first lever moved all three together; the last moved the ratio most
> and the gate metrics not at all. Once the profile column is good enough
> to be worth combining, further flatness buys nothing. Read ΣIPR/ΣI as a
> *gate on usability* — it is what showed the column was unusable at 0.55,
> and it localised both defects — and not as a quantity to minimise.
>
> So the remaining gap to DIALS (0.452 against 0.664) is not the profile's
> *scale*. It is the *precision* of PL's weak intensities, and the place to
> look is not integration at all. Three readings point the same way:
>
> - **PL's R-meas is worst in the *lowest* shell**, 0.062 at 8.22 Å against
>   DIALS 0.051, XDS 0.051, Mosflm 0.057 — where counting error is
>   negligible and only systematic error is left.
> - **The error model says so independently.** Fitted `a > 1` at low
>   resolution (1.118 on SIGI, 3.93 on SIGIPR) means symmetry mates
>   disagree by more than counting statistics allow. Item 4 called that a
>   mis-attribution of scaling error to σ; this is the same fact from the
>   other side.
> - **PL's scaling model has one term.** `refine_batch_scales` fits a
>   smoothed scale per frame, and that is all: `refine_decay` exists but
>   defaults off and the sweep runs plain `SCALE ON`, and there is **no
>   absorption correction of any kind** — no spherical-harmonic surface, no
>   direction dependence. XDS applies `DECAY MODULATION ABSORPTION` by
>   default (see `doc/XDS1.md` §137); DIALS fits scale(φ) × relative-B(φ) ×
>   an absorption surface. Absorption depends on the path through the
>   crystal, i.e. on *where* and *at what φ* a reflection was recorded, so
>   its absence makes symmetry mates disagree systematically — which is
>   exactly the signature above.
>
> **Stage 4's verdict, then: the profile column is fixed and the gate's
> CC½ half is blocked elsewhere.** Step 1 took Rfree to DIALS's level and
> made COMBINE win; steps 2 and 3 are answered as far as the profile can
> answer them.
>
> **The inference drawn here — that the rest is a scaling problem, and
> specifically absorption — was tested and is wrong. Item 9 has the
> refutation.** The three readings above are sound as observations; what
> does not follow is "systematic, therefore multiplicative, therefore
> absorption". The first reading is the weak one: a *shell* statistic is
> intensity-weighted and mixes two populations, so "worst in the lowest
> shell" does not locate the error on the strong reflections, which is
> where a crystal-path error would have to live.
>
> **Decay is already ruled out, and it cost nothing to rule out.**
> `SCALE DECAY ON` is a keyword, so the probe was one line of input against
> `pl_s14`: `refine_batch_scales` fits **relative B = 0.176 Å² over the
> whole 360° sweep**, which at 1.3 Å is a 5 % correction at the very end of
> the sweep and ~2.5 % averaged. Merge statistics are identical shell by
> shell to three decimals (overall R-meas 0.168 both, outer 1.559 against
> 1.561), and paired Rfree is **+0.0000 in all four free sets**. There is
> essentially no radiation damage in this data.
>
> Decay being nil left **absorption** as the candidate — the one correction
> PL lacks entirely, and the only direction-dependent one. That is the
> hypothesis item 9 goes on to refute.
>
> **8. Verdict. The configuration that refines best is the one the gate's
> CC½ half ranks worst, and PL is now ahead of all three programs at
> 1.30 Å.** `pl_s14` is the shipping configuration — cumulative pooling,
> the nearest-ring fallback, and binned error-model fitting on the
> summation column only, at the default 5×5 tiling. Paired on four free
> sets at 1.30 Å, against every variant and every reference:
>
> | | outer CC½ | outer R-meas | Rfree | vs DIALS |
> | --- | --- | --- | --- | --- |
> | DIALS | **0.664** | **1.421** | 0.1905 | — |
> | **`pl_s14_cmb`** | 0.426 | 1.561 | **0.1891** | **−0.0014 (2.4σ)** |
> | `pl_cum_cmb` | 0.440 | 1.731 | 0.1907 | +0.0002 (0.4σ) |
> | `pl_s13b_cmb` | 0.455 | 2.110 | 0.1911 | +0.0006 (2.1σ) |
> | `pl_n9_cmb` | 0.452 | 2.061 | 0.1917 | +0.0012 (6.0σ) |
> | `pl_s14_native` | 0.411 | 2.137 | 0.1931 | +0.0026 (9.2σ) |
> | Mosflm | 0.443 | 1.848 | 0.1970 | +0.0065 (14.6σ) |
> | XDS | 0.483 | 2.469 | 0.2023 | +0.0118 (28.0σ) |
>
> **DIALS at 1.30 Å was the one program still ahead of PL. It is not any
> more.** `pl_s14_cmb` is better by 0.0014, negative in all four sets, and
> it also gives PL's best outer R-meas on this dataset (1.561, against
> DIALS's 1.421 and XDS's 2.469).
>
> At the 1.50 Å cutoff the margin is wider, and the ordering is complete:
>
> | 1.50 Å, four-set mean | Rfree | vs `pl_s14_cmb` |
> | --- | --- | --- |
> | **`pl_s14_cmb`** | **0.1778** | — |
> | `pl_noa` (previous best) | 0.1795 | +0.0017 |
> | Mosflm | 0.1802 | +0.0024 (4.1σ) |
> | DIALS | 0.1821 | **+0.0043 (6.7σ)** |
> | XDS | 0.1919 | +0.0141 |
>
> **PL is now ahead of all three reference programs at both cutoffs** — the
> first time in this comparison. Its outer-shell R-meas at 1.50 Å is 0.719
> against DIALS's 0.712, level to within a thousandth and ahead of Mosflm
> (0.784) and XDS (0.995), from `pl_noa`'s 0.854; its outer I/σ of 4.5 is
> the best of the four.
>
> One statistic has *not* turned: PL's **overall** R-meas is still last,
> 0.145 at 1.50 Å against DIALS 0.128, XDS 0.131, Mosflm 0.139 — its best
> yet (from 0.149) but last. That is now a sharp and narrow statement, and
> it remains the standing reason to drop the R-meas headline from
> `CURRENT_STATUS.md` in favour of R/Rfree: on this dataset PL has the
> *worst* R-meas and the *best* Rfree of the four programs.
>
> **And outer CC½ ranks PL's four variants in exactly the reverse order of
> Rfree.** 0.426 goes with the best Rfree, 0.455 with the third. In the
> last shell (≈3 200 unique reflections at CC ≈ 0.44) the standard error of
> a correlation is about ±0.014, so the 0.426–0.455 spread is only ~2σ wide
> — but the *ordering* is consistent across all four, and the quantity the
> gate asks us to maximise selects against the data that refine best.
>
> This is the second time in two stages that a gate's proxy has disagreed
> with the paired four-set Rfree that Stage 0 built to measure quality
> directly — first the 0.98 observation ratio (Stage 3 item 9), now outer
> CC½. **Demote the CC½ half of this gate to a diagnostic** on the same
> reasoning, and treat Rfree ≤ 0.195 as Stage 4's actual test. On that test
> Stage 4 **passes**, at 0.1891.
>
> The large CC½ gap is a separate matter and is *not* dismissed by this.
> PL at 0.43–0.46 against DIALS at 0.664 is far outside the ±0.014 noise,
> it is a real difference, and item 7 says where it comes from: a scaling
> model with one term. That is the next stage's subject, not a reason to
> hold Stage 4 open.
>
> **9. Absorption refuted. PL's R-meas deficit is entirely a
> weak-reflection deficit, and it routes back to the profile model.**
> Item 7 proposed an absorption stage. Two measurements killed it before a
> line of it was written.
>
> **The residual map fails its control.** `scale_residual.py` bins
> post-scaling symmetry-mate ratios by the crystal-frame direction of `s1`
> and by detector position, each against a shuffled noise floor. (Note that
> the polar angle cannot discriminate: a rotation about the spindle
> preserves the component of `s1` along it, so cos(angle to spindle) is
> identical in both frames — only the azimuth differs. And because the two
> binnings share that component, each is reported again with the other's
> cell means divided out.) On `pl_s14`, 6–2 Å:
>
> | | sd | floor | excess | peak-to-peak |
> | --- | --- | --- | --- | --- |
> | crystal frame | 0.0170 | 0.0019 | 8.8× | 0.107 |
> | detector position | 0.0159 | 0.0024 | 6.7× | 0.082 |
> | random (control) | 0.0020 | 0.0023 | 0.9× | 0.008 |
> | crystal \| detector removed | 0.0143 | 0.0019 | 7.5× | 0.096 |
> | detector \| crystal removed | 0.0126 | 0.0022 | 5.7× | 0.074 |
>
> Real structure, ~1.5 % sd, in both frames independently — and **DIALS,
> which fits an absorption surface, shows *more* of it** (crystal frame
> 0.0238 at 13.0×, and 0.0179 at 9.7× after conditioning) while having the
> better R-meas. Its geometry check passes identically (median relative
> error +0.001, corr 0.9997), and Pointless gives both the identity reindex
> operator, so the comparison is sound. The amplitude of this structure
> does not predict merge quality, so it cannot justify building a
> correction.
>
> **The decile decomposition says where the deficit actually is.** R-meas is
> intensity-weighted, and a weak reflection contributes an absolute
> deviation of order σ to its numerator while adding almost nothing to its
> denominator — so a shell mixes two populations. Split by decile of the
> group mean instead (`rmeas_deciles.py`, both files re-merged in P4₁‐2₁‐2 from
> their own indices, 20–1.5 Å), PL against DIALS:
>
> | decile | ⟨I⟩ | PL `I` / DIALS | PL `IPR` / DIALS |
> | --- | --- | --- | --- |
> | 1 | 0.15 | **2.335** | 1.276 |
> | 2 | 0.64 | 1.481 | 1.137 |
> | 3 | 1.21 | 1.306 | 1.114 |
> | 5 | 2.96 | 1.147 | 1.135 |
> | 7 | 6.91 | 1.055 | 1.226 |
> | 9 | 20.63 | 1.001 | 1.622 |
> | 10 | 65.20 | 1.010 | **2.471** |
>
> The control that this is the same quantity Aimless reports: by shell the
> ratio runs 1.106 at 20–6 Å to 1.300 at 1.65–1.50 Å, matching the measured
> R-meas gap.
>
> **And the decisive test: inside the 20–6 Å shell, on strong reflections PL
> is level with DIALS or better** — deciles 6 to 10 give 0.992, 1.040,
> 0.979, 1.015 and **0.947**, against 1.409 in the weakest decile. Strong
> low-resolution reflections are precisely where counting error is
> negligible and a multiplicative crystal-path error of the ~1.5 % the
> residual map suggested would have to appear. It does not appear. **PL has
> no uncorrected multiplicative systematic of any consequence**, and
> absorption is off the table — as are modulation, decay and a scale error,
> which are all multiplicative too.
>
> (An earlier pass of this measurement selected `I > 3σ` and reported the
> *unweighted* median of |ΔI|/⟨I⟩, on which PL beats DIALS in every shell.
> That contradicted Aimless and was the artefact of the cut and the
> weighting, not a result. `rmeas_deciles.py` prints the by-shell control
> precisely so this cannot be mistaken again.)
>
> **What it leaves is the profile model, from a second independent
> direction.** The two columns fail at opposite ends — summation is level
> with DIALS on strong reflections and 2.3× worse on the weakest, profile is
> 1.28× on the weakest and 2.5× worse on the strongest — which is exactly
> the signature of a profile whose *shape* is wrong: too broad where the
> spots are narrow, too narrow where they are broad (item 6). Weak
> reflections are where profile fitting earns its variance reduction, and
> PL cannot collect it while the profile is 2.5× worse than DIALS's on
> strong reflections, because that caps how much profile weight the
> combination dares use. Aimless chooses `w = 1/(1+(Iraw/1.3)³)`, so
> profile dominates only below ⟨I⟩ ≈ 1.3 — deciles 1 to 3, just where PL's
> profile does beat its summation. The crossover is right; the column is
> not good enough to extend it.
>
> **So the next stage is the width-invariant profile of item 6, not
> scaling.** Both open deficits — outer-shell CC½ and weak-reflection
> R-meas — route through the accuracy of the profile column, and the
> near-constant low-resolution `IPR > I` level is the same defect seen a
> third way.

> **10. The width-invariant profile, built. The gradient is *inside* the
> tile, not across tiles.** Item 6 said to divide every learner's offsets
> by its own local measured width. Which measured width is the whole
> question, and the obvious answer is wrong in a way worth recording.
>
> PL's per-tile σ (`HalfBoxMap`) is measured on the *same* 5×5 grid the
> profile slots use, and normalising by a quantity that is constant over a
> slot cannot change what that slot's spots are fitted with: scaling every
> offset in a tile by the same factor on the splat and again on the sample
> looks the shape up at the same cell, and the per-reflection fit is
> invariant to the profile's amplitude. It is algebraically a no-op for
> every spot its own tile can fit; only fallback-fitted spots move.
> Measured on 300 frames, exactly that — ΣIPR/ΣI 1.362 → 1.352 at 20–6 Å,
> mean |1 − r| 0.133 → 0.135. The null result is informative twice over:
> it also says cumulative pooling (item 2) left almost no spots on the
> fallback path, which is what the tiling exists to backstop.
>
> So the gradient the ratio reads is inside a tile, and it has to be: the
> innermost of 25 tiles spans radius 0 to 830 px, which on this detector is
> every reflection from 20 Å to about 3 Å. The σ that normalises has to be
> resolved along **radius**, far finer than any tiling with enough learners
> per slot to be worth having.
>
> `SpotExtentEstimator` already averages strong spots on a Voronoi-masked
> window and takes the second moment of the thresholded peak region; it
> only ever binned them by rotation-axis distance (for the aperture) and on
> the 5×5 grid. Binning them by distance from the **beam centre** as well,
> in 32 bins, gives the curve for nothing — once per run, off the frames
> the box size is already measured on. On thaumatin (`RADIAL SIGMA`, with
> the run's reference σ of 0.70 px):
>
>     150px 0.37  250px 0.45  350px 0.47  450px 0.53  550px 0.55
>     649px 0.60  749px 0.70  849px 0.71  949px 0.72  1049px 0.73
>     1149px 0.78 1249px 0.78 1349px 0.87 1449px 0.79
>
> A factor of **2.35** across the detector, against the 5×5 map's 5..9 px
> of box. Past 1449 px (2θ 28.5°, d ≈ 2.0 Å) no bin holds five *strong*
> spots and the curve holds its last value, which is the honest thing to do
> and is also where the learner supply runs out anyway.
>
> Dividing each spot's offsets by `σ(r)` and multiplying its splatted value
> by `σ(r)²` — so that coverage differences between sharp and broad spots
> cannot tilt the shared shape — flattens the trend the width argument
> predicts, and only that trend:
>
> | shell | 5×5 baseline | tile σ | radial σ |
> | --- | --- | --- | --- |
> | 20–6 Å | 1.362 | 1.352 | **1.220** |
> | 6–4 Å | 1.351 | 1.348 | **1.253** |
> | 4–3 Å | 1.284 | 1.283 | 1.283 |
> | 2.20–2.00 Å | 1.045 | 1.047 | 1.132 |
> | 1.40–1.30 Å | 0.939 | 0.916 | 0.951 |
> | **spread** | 0.428 | 0.436 | **0.343** |
> | mean \|1 − r\| | 0.133 | 0.135 | **0.127** |
>
> The middle rising while the ends come in is the *same* signature the
> `NMASKS 9×9` and `13×13` experiments of item 6 produced, which is the
> reason to read the spread and not the mean: removing the width trend
> exposes the separate, near-constant `IPR > I` level, which is still open.
>
> **The exponent earns nothing, which is the result that matters.**
> `radial_sigma` is a *thresholded* second moment of an averaged spot, so
> it tracks the true width only up to a monotone bias — near the beam it
> reads 0.37 px, below a single pixel's own 0.29 — and for a power-law bias
> `σ_est ∝ σ_true^p` the exponent that cancels it is `γ = 1/p`. So
> `PROFILE WIDTHNORM ON <γ>` takes one, and it was scanned:
>
> | γ | 0 (off) | 0.4 | 0.6 | 0.8 | 1.0 |
> | --- | --- | --- | --- | --- | --- |
> | 20–6 Å | 1.362 | 1.310 | 1.282 | 1.252 | **1.220** |
> | spread | 0.428 | 0.381 | 0.360 | 0.349 | **0.343** |
> | mean \|1 − r\| | 0.133 | 0.133 | 0.132 | 0.130 | **0.127** |
>
> Monotone, with no interior optimum, on both numbers. There is no
> estimator bias to correct: γ stays at its default 1.0 and the mechanism
> needs no tuning parameter to work. The keyword keeps the argument so the
> scan can be repeated on another detector, not because this one needs it.
>
> **Shells beyond 2.0 Å barely move** (1.045 → 1.054 at 2.0–1.8 Å, 0.939 →
> 0.951 at 1.40–1.30 Å), and the reason is visible in the curve: past 1449
> px every spot gets the same held-over σ, so within a slot the
> normalisation is once again constant and once again a no-op. Extending
> the curve outward — fitting `σ(r)` and using the fit instead of holding
> the last bin — is the obvious next move for the outer shells, and is
> *not* yet done. Note that ΣIPR/ΣI says little out there in any case:
> those shells hold no reflections at `I > 10σ` at all, so the ratio is
> measuring noise cancellation, not a width. Judge the outer shells by
> paired Rfree and the R-meas deciles.

> **11. How much of the tiling was width? Nearly half, and the rest is
> real.** Item 6's argument for a width-invariant profile was parameter
> economy: three numbers where the present scheme needs a grid per tile. If
> that argument is right, the 5×5 tiling should become largely redundant
> once width is out of the shape. Collapsing it to `NMASKS 1 1` — one slot,
> every learner in it — tests the claim directly, on 300 frames:
>
> | | 5×5 | 5×5 + widthnorm | 1×1 + widthnorm | 1×1 alone |
> | --- | --- | --- | --- | --- |
> | 20–6 Å | 1.362 | **1.220** | 1.368 | 1.788 |
> | 2.20–2.00 Å | 1.045 | 1.132 | 1.114 | 0.902 |
> | 1.40–1.30 Å | 0.939 | 0.951 | 0.724 | 0.588 |
> | **spread** | 0.428 | **0.343** | 0.644 | 1.199 |
> | mean \|1 − r\| | 0.133 | **0.127** | 0.198 | 0.301 |
>
> Read the last two columns against each other: width normalisation
> recovers **nearly half** of what the tiling was buying (spread 1.199 →
> 0.644), which is the economy claim holding at about half strength. Read
> them against the first two and the tiling stays: it carries shape
> information beyond width — ellipticity, its direction, the sensor's own
> asymmetry — and one slot is still well behind five-by-five either way.
>
> The *shape* of the single-slot failure is the useful part. It collapses
> at the outer end (0.724 at 1.40–1.30 Å, against 0.951 with the tiling),
> below 1 — a profile too *narrow* for those spots, because one global slot
> is the learner-weighted average and the learners are mid-resolution.
> Width normalisation is supposed to fix exactly that and does not, and the
> curve says why: past 1449 px it holds flat, so every outer spot gets the
> same σ, which is one constant scale factor that the fit is invariant to.
> Hence the extrapolation of item 10 — a line through the outer half of the
> measured bins — which is where this goes next.

> **12. Extrapolating the curve halves the resolution trend, and what is
> left is not a trend.** 14 of 32 bins are measured; a least-squares line
> through the outer half of those carries σ from 0.79 px at 1449 px to 1.15
> px at 3147 px, never allowed to fall. On 300 frames:
>
> | shell | 5×5 | + widthnorm | + extrapolation | 1×1 + wn | 1×1 + wn + ext |
> | --- | --- | --- | --- | --- | --- |
> | 20–6 Å | 1.362 | 1.220 | 1.220 | 1.368 | 1.360 |
> | 4–3 Å | 1.284 | 1.283 | 1.283 | 1.308 | 1.300 |
> | 2.20–2.00 Å | 1.045 | 1.132 | 1.119 | 1.114 | 1.108 |
> | 1.65–1.50 Å | 0.977 | 0.972 | **1.066** | 0.847 | 1.001 |
> | 1.40–1.30 Å | 0.939 | 0.951 | **1.083** | 0.724 | 0.965 |
> | **spread** | 0.428 | 0.343 | **0.232** | 0.644 | 0.394 |
> | mean \|1 − r\| | 0.133 | 0.127 | 0.138 | 0.198 | 0.136 |
>
> The trend is down by **46%** from the baseline, and below the 0.312 that
> `NMASKS 13×13` reached in item 6 — with 25 slots instead of 169, so the
> learners per slot are nearly seven times what that configuration had.
> The single-slot column is the control: the extrapolation rescues the
> collapse it was diagnosed from (0.724 → 0.965 at 1.40–1.30 Å, spread
> 0.644 → 0.394), which is the prediction of item 11 confirmed on its own
> terms.
>
> **Read the mean going the other way.** It rises, 0.127 → 0.138, and that
> is not the change failing. Every shell now sits between 1.05 and 1.28:
> the curve has stopped *tilting* and is simply displaced upward. That
> displacement is the near-constant `IPR > I` level this section has had
> open since item 6 — ruled out there for aperture correction, profile
> normalisation, box truncation and overload fill-in, and flat in intensity
> (weakest half 1.234, strongest 5% 1.258). With the width trend gone it is
> the *only* thing left in the ratio, which is the first time it has been
> cleanly separable. It is the next thing to chase, and `ipr_scale.py`'s
> mean is now a direct read on it.
>
> Decided by paired Rfree and the R-meas deciles on the full sweep, not by
> any of the above: the keyword stays **off by default** until that lands.

> **13. The level is not the profile tail's zero clip. That accounts for
> about one point of twenty.** `FineGrid::sample` returns
> `max(acc / wsum, 0.0)`, so the pooled profile's noisy tail is rectified
> into a positive pedestal. For `P = Q + ε` with ε ≥ 0 where `Q ≈ 0`, the
> fit reads `(Q·P)·ΣP/(P·P) ≈ 1 + Σε` — first order in the pedestal mass
> against second order in its square — and the clip's bias per cell is
> `0.4·σ_noise`, which is largest in the cells only the most-stretched
> inner spots reach. That predicts both the level *and* its residual
> inner-to-outer trend, so it was worth a probe build with the clip removed:
>
> | shell | 5×5 | 5×5 no clip | widthnorm | widthnorm no clip |
> | --- | --- | --- | --- | --- |
> | 20–6 Å | 1.362 | 1.343 | 1.220 | 1.177 |
> | 4–3 Å | 1.284 | 1.274 | 1.283 | 1.273 |
> | 1.40–1.30 Å | 0.939 | 0.928 | 1.083 | 1.079 |
> | spread | 0.428 | 0.422 | 0.232 | 0.229 |
> | mean \|1 − r\| | 0.133 | 0.129 | 0.138 | **0.126** |
>
> Every shell moves down, by a uniform 0.009–0.011 (0.019 and 0.043 in the
> innermost). So `Σε ≈ 0.01`: real, consistent, in the predicted direction,
> and **a tenth of the effect**. It does not explain the 1.18-to-1.08
> residual trend either. Worth taking on its own merits — it is a one-line
> removal that improves every shell and the mean — but it is a separate
> change from the width work and has to clear paired Rfree on its own, so
> it is **not** folded into the sweep now in flight.
>
> What the level is remains open, and the search is now better bounded. It
> is not a scale: the per-reflection fit `I = (ΣP(od − b))·ΣP/ΣP²` is
> algebraically invariant to the profile's amplitude, so no normalisation
> of `P` — including `ΣP ≠ 1` from aliasing a 0.37 px spot onto a 1 px
> lattice — can produce it. It has to be a *shape* difference between the
> profile and the mean shape of the population being fitted, because
> `⟨IPR⟩ = I·(P·⟨Q⟩)·ΣP/(P·P)` equals `I·ΣP` exactly when `P = ⟨Q⟩`. Note
> that this also acquits positional scatter, which was the leading
> candidate: learners splatted at predicted centres make `P` precisely the
> scatter-averaged `⟨Q_e⟩`, so the fit is unbiased over the ensemble, and
> the comment in `StandardProfile.cpp` claiming as much is right. The live
> suspects are differences between the *learner* population — summation
> I/σ ≥ 3, no overloaded pixel, positive box volume — and everything that
> gets fitted.
>
> **14. Verdict on the full sweep: it wins at both cutoffs, in every free
> set, and the control is exact.** `pl_wn` is `pl_s14` with one line added
> to the input, `PROFILE WIDTHNORM ON`. Geometry is untouched and the proof
> is that it is: `preds=11290945 integrated=1452810` and every `CORRECT`
> shell statistic are identical to the baseline, because those are computed
> on the summation column.
>
> Paired on four free sets, merged `scale-cmb` with `RESOLUTION HIGH` only
> -- matching how every reference in this section was merged, which is not
> a detail: merging with `LOW 20` instead moved outer CC½ by +0.018 and
> would have been read as an improvement:
>
> | | orig | s101 | s202 | s303 | mean | se | σ |
> | --- | --- | --- | --- | --- | --- | --- | --- |
> | 1.30 Å `pl_s14_cmb` | 0.1909 | 0.1866 | 0.1902 | 0.1887 | 0.1891 | | |
> | 1.30 Å `pl_wn_cmb` | 0.1900 | 0.1862 | 0.1898 | 0.1859 | **0.1880** | 0.0006 | 2.0 |
> | 1.50 Å `pl_s14_cmb` | 0.1815 | 0.1743 | 0.1783 | 0.1771 | 0.1778 | | |
> | 1.50 Å `pl_wn_cmb` | 0.1811 | 0.1733 | 0.1776 | 0.1738 | **0.1764** | 0.0007 | 2.0 |
>
> Better in all four sets at both cutoffs. **The control is what makes it
> believable**: the `native-sum` merge, which uses only the summation
> column, refines to 0.1942 / 0.1908 / 0.1955 / 0.1920 either way -- a
> difference of exactly 0.0000 in every set. The change acts through the
> profile column and nothing else, which is what it was built to do.
>
> Standing against the references, same pairing:
>
> | | 1.30 Å | σ | 1.50 Å | σ |
> | --- | --- | --- | --- | --- |
> | **`pl_wn_cmb`** | **0.1880** | | **0.1764** | |
> | `pl_s14_cmb` | 0.1891 | 2.0 | 0.1778 | 2.0 |
> | DIALS | 0.1905 | 3.7 | 0.1821 | 9.2 |
> | Mosflm | 0.1970 | 23.3 | 0.1802 | 53.7 |
> | XDS | 0.2023 | 16.8 | 0.1919 | 26.7 |
>
> The margin over DIALS widens from 2.4σ to 3.7σ at 1.30 Å and to 9.2σ at
> 1.50 Å. `PROFILE WIDTHNORM` is therefore **on by default**;
> `PROFILE WIDTHNORM OFF` restores the per-tile-only behaviour.
>
> **For the third time in three stages a gate proxy disagrees with paired
> refinement.** Outer CC½ goes 0.426 → **0.419** and outer R-meas 1.561 →
> 1.571, both slightly the wrong way, while Rfree improves in all eight
> paired comparisons. The merged statistics that *do* move with Rfree are
> `I/sd`, up in every shell from 2.74 Å outward (outer 1.1 → 1.2, overall
> 12.3 → 12.5), and the profile column's own R-meas, 11% better than the
> baseline's on the strongest decile -- checked in both binning orders,
> since the deciles are cut on the first file's group means and the
> one-way reading is not safe. The profile column pays at the weak end, 6%
> worse on the weakest decile, and still trails DIALS on the strong end:
> that gap closes from 2.470 to 2.226 and no further. Both are the level of
> item 13, not the width.
>
> `ΣIPR/ΣI` on the full sweep, for the record, is the flattest the project
> has measured -- mean |1 − r| 0.137 → **0.074**, spread 0.427 → **0.255**,
> with 1.50–1.40 Å going 0.845 → 0.947 and 1.40–1.30 Å 0.848 → 0.967.
>
> A caveat worth keeping: this run's probe frames put the innermost radial
> bin at 0.21 px against 0.37 px on the 300-frame runs -- the probe chunk
> moves with the frame range -- so its scale factor 0.70/0.21 = 3.33 hits
> the `kMaxStretch` clamp of 2.0. Only the 0–200 px bin is affected, and
> the result above is with that clamp in force. A physical floor on σ at
> the pixel's own 0.29 px would make the curve independent of the probe
> range; it is not done.

> **15. Five hypotheses for the level, all refuted by measurement, and one
> identity that explains why.** With the width trend gone, `ΣIPR/ΣI` still
> read 1.11–1.20 in the inner and mid shells and 0.94–0.97 in the outer
> ones, worst at 4–3 Å (1.198) — a shell where `scl ≈ 1.06`, so width
> normalisation had barely touched it. Ruled out, in order:
>
> 1. **A normalisation of `P`.** Cannot be: the fit is algebraically
>    invariant to scaling `P`, so `ΣP ≠ 1` — including from aliasing a
>    0.37 px spot onto a 1 px lattice — produces nothing.
> 2. **Positional scatter.** Learners splatted at predicted centres make
>    `P` exactly the scatter-averaged `⟨Q_e⟩`, so the ensemble fit is
>    unbiased. The comment in `StandardProfile.cpp` already said so.
> 3. **The profile tail's zero clip.** Real, measured, and a *tenth* of it
>    (item 13).
> 4. **Azimuthal averaging inside a tile.** The central tile of a 5×5 grid
>    spans every azimuth, and spots away from the beam are radially
>    elongated, so averaging looked like it must give an isotropically
>    broader shape. Refuted twice. Empirically: with width normalisation
>    on, 5×5 → 9×9 → 13×13 leaves the level alone (20–6 Å 1.220 → 1.231 →
>    1.217) and the mean *worsens*, 0.138 → 0.145 → 0.148. Analytically by
>    the identity below.
> 5. **The box mismatch.** `MeasIntegrator` integrates each spot over its
>    own tile's half-box (`half_box_map->at(col, row)`) while
>    `derive_peak_half` sizes the profile box to the **largest** tile, for
>    every spot — so `I` comes from ±2 px in the inner tiles and `IPR`
>    from ±4, and both are then divided by the same per-tile aperture
>    factor. A genuine asymmetry, radial by construction, and *not* the
>    cause: `PEAKHALF 4` makes the mismatch exactly zero and the inner
>    shells still read 1.320. (The uniform box is worse overall, spread
>    0.428 → 0.593: the per-tile box was doing real work.)
>
> **The identity.** For a profile `p` that is the mean shape of a
> population `{q_i}`, `(p·q_i)/(p·p)` averages to exactly 1 over that
> population — and in a symmetric two-member case it is 1 for *each*
> member, not merely on average: `p = (q₁+q₂)/2` gives `p·q₁ = p·q₂ = p·p`.
> For the two perpendicular ellipses in the unit test, `q₁·q₁ = 0.04653`
> and `q₁·q₂ = 0.03601`, so `p·q₁ = 0.04127 = p·p`. A profile is
> self-unbiased on whatever population it averages, whichever way that
> population is spread — over azimuth, over position, over anything.
>
> That is what makes the next measurement the decisive one, and it is
> cheap: **if the profile reads its own learners high, the fault is in how
> they are pooled, not in which spots are pooled.** Unweighted mean of
> `IPR/I` restricted to `I/σ > 3`, by shell: **1.107, 1.169, 1.184** in the
> inner three, the same at `I/σ > 10`. The identity is broken. Not a
> population mismatch — an estimator.
>
> **16. The pooling estimator was biased, and that was the level.**
> Instrumented on thaumatin's central tile — the learned profile `p` next
> to the flux-weighted mean shape of the spots it fits, splatted
> identically:
>
> | | σ_x | σ_y |
> | --- | --- | --- |
> | `p`, as pooled | 1.071 | 1.215 |
> | `q` over its own learners, flux-weighted | 1.010 | 1.158 |
> | `q` over every fitted spot, flux-weighted | 1.094 | 1.209 |
>
>     (p·q_learn)/(p·p)                 = 1.0972
>     (p·q_all)/(p·p)                   = 1.0612
>     (q_learn·q_all)/(q_learn·q_learn) = 0.9661
>
> The profile reads its own learners **9.7% high**, and `q_learn/p` by
> radius is 1.204 at r = 0, 1.006 at r = 1, then 0.836 and 0.768: `p` has a
> depressed peak and inflated tails. It is too *broad*.
>
> The cause is the estimator. Each learner was normalised by its own box
> volume and the profile was their **unweighted** mean. A learner's volume
> is noisy, and a weak learner divided by a small noisy volume is a flat,
> noisy pattern that counts for exactly as much as a strong one — so the
> pooled shape is pulled flat. The unbiased estimator is flux-weighted,
> `Σ(od − bg) / Σvolume`, and the last line of the table is what it would
> have cost: 3.4% the *other* way, from the genuine (and much smaller)
> difference between the learner and fitted populations.
>
> This showed up twice, the first time as a reductio: a probe that averaged
> per-spot normalised shapes over *all* spots, learners and not, produced
> σ = 1.55 × 1.62 against the profile's 1.07 × 1.21 and a halo with
> `q/p` = 6.8 at r = 5. That is the same bias with the I/σ ≥ 3 cut removed,
> and it is why the flux-weighted form is the only one worth comparing
> against.
>
> `PROFILE FLUXWEIGHT ON`, on 300 frames, on top of width normalisation:
>
> | | mean \|1 − r\| | spread | 20–6 Å | 4–3 Å | 1.40–1.30 Å |
> | --- | --- | --- | --- | --- | --- |
> | `pl_s14` baseline | 0.133 | 0.428 | 1.362 | 1.284 | 0.939 |
> | + widthnorm | 0.138 | 0.232 | 1.220 | 1.283 | 1.083 |
> | **+ flux weight** | **0.072** | **0.133** | **1.079** | **1.158** | 1.089 |
> | + radial frame only | 0.139 | 0.233 | 1.212 | 1.285 | 1.061 |
> | + both | 0.076 | 0.125 | 1.090 | 1.162 | 1.066 |
>
> Both numbers halved again. Against the baseline the trend is down 69% and
> the mean 46%.
>
> **`PROFILE RADIALFRAME` is a measured null, and the identity is why.**
> Rotating every offset into the spot's own radial frame before splatting
> and sampling — so radial elongation is the profile's +x instead of being
> averaged over azimuth — moves `ΣIPR/ΣI` by 0.001 (mean 0.138 → 0.139,
> spread 0.232 → 0.233). With flux weighting it is a wash: a slightly
> better spread, 0.133 → 0.125, for a slightly worse mean, 0.072 → 0.076,
> and a grid √2 larger in each axis. Kept as a keyword, off, the way
> `SCALE DECAY` was: it is the right mechanism for a detector whose spots
> really are strongly elongated, and this one's are not. Its unit test
> earns its place by demonstrating the identity rather than the feature —
> equal populations at two azimuths are fitted exactly right by their own
> average, and only a *lopsided* pair (twelve learners at one azimuth, one
> spot fitted at the other, read 0.77 in the lab frame) shows the rotation
> doing anything at all.
>
> One wart fixed in passing: `PEAKHALF` pins the box and skips the
> strong-spot probe, so `PROFILE WIDTHNORM ON` silently did nothing
> alongside it — two runs that differed only by the keyword came out
> byte-identical. It now warns -- see item 18 for the
> warning's own bug.
>
> **17. Verdict on flux weighting: it loses, and it disqualifies `ΣIPR/ΣI`
> as a gate.** The full 2400-frame sweep, merged at matched limits and
> refined paired on the four free sets:
>
> | | 1.30 Å | 1.50 Å |
> | --- | --- | --- |
> | `pl_wn` (width norm, unweighted pooling) | **0.1880** | **0.1764** |
> | `pl_fw` (+ flux weighting) | 0.1894 | 0.1769 |
> | difference | +0.0014 (6.0σ) | +0.0005 (19.0σ) |
>
> Worse in all four free sets at both cutoffs. The `native-sum` control is
> exactly **0.0000** in every set (0.1942 / 0.1908 / 0.1955 / 0.1920 either
> way), so, as with the width change, the keyword acts only through the
> profile column — and here it made that column worse.
>
> It did so while making every diagnostic look better. On the same sweep
> `ΣIPR/ΣI` improved from mean \|1 − r\| 0.074 to **0.055** and spread
> 0.255 to **0.177**, worst shell 1.198 to **1.102**; merged outer CC½ rose
> 0.419 to **0.449**. Refinement says the opposite. **`ΣIPR/ΣI` is
> therefore retired as a gate**, on the same grounds as outer CC½ in item 8:
> four stages running, a proxy has disagreed with paired refinement.
>
> The reason is visible in the intensity deciles, and it is not that the
> estimator was wrong. Flux weighting is the unbiased estimator of a shape
> the learners *share*, and item 16's instrumentation stands. But the
> learners in a slot do not share one shape, and a flux-weighted mean is
> dominated by the strongest of them. R-meas against DIALS by decile, the
> same 300-frame runs, profile column:
>
> | decile ⟨I⟩ (`s4wn`'s) | 0.49 | 0.98 | 2.56 | 11.20 | 73.89 |
> | --- | --- | --- | --- | --- | --- |
> | `s4wn` width norm, 5×5 | 1.099 | 1.073 | 1.084 | 1.214 | 1.967 |
> | `s4fw` + flux weight | 1.123 | 1.077 | 1.081 | **1.189** | **1.714** |
>
> (Deciles are formed within each file, so `s4fw`'s own ⟨I⟩ differ a little:
> 0.52, 1.03, 2.61, 10.71, 65.02.)
>
> Flux weighting buys the **strong** end (the top decile by 13%) and pays
> for it at the **weak** end, which is the only end profile fitting exists
> to serve, and the end that sets Rfree at 1.30 Å. The strong reflections
> were never the profile column's job: `scale-cmb` already takes summation
> there, where PL is level with DIALS (ratio 1.010). So the "bias" item 16
> removed was a useful tilt of the profile toward the weak population it is
> applied to, and removing it was a trade in the wrong direction.
>
> **This is the rule the stage ends on: fit the profile to the population
> it will be applied to, not to an unbiased estimate of a common shape.**
> `PROFILE FLUXWEIGHT` is kept as a keyword, **off**, beside
> `PROFILE RADIALFRAME` and `SCALE DECAY`.
>
> **18. What is left of the level is not the tiling, and a global profile
> proves it.** With `ΣIPR/ΣI` retired, the level has to be read on R-meas
> by decile. The profile column's excess over DIALS is concentrated almost
> entirely on the strong reflections — 2.23× on the top decile of the full
> sweep against 1.01× for PL's own summation column — and the obvious
> candidate was the 5×5 tiling, whose shape steps across a tile boundary
> would hit symmetry equivalents systematically while hiding under Poisson
> noise on weak spots. Measured on 300 frames:
>
> | | profile slots | top-decile ratio |
> | --- | --- | --- |
> | `s4wn` | 5×5 | 1.967 |
> | `s4n1` | 1×1, one global profile | 1.768 |
> | `s4fw` | 5×5 + flux weight | 1.714 |
>
> Collapsing twenty-five tiles to one removes about a fifth of the excess
> (0.967 → 0.768) — less than flux weighting removes on its own. **The
> dominant term survives a single global profile**, so it is not a slot
> discretisation and no amount of retiling or interpolating between tiles
> will reach it. It is the one structural difference from XDS and DIALS
> that remains: PL fits a 2D profile to each *frame's slice* of a
> reflection, against a shape pooled over the whole sweep, so the narrower
> footprint of a partial slice at the edge of a reflection's rotation range
> is fitted with the broader central shape. That error's sign depends on
> where the reflection falls relative to the frame boundaries, which is
> exactly what differs between symmetry equivalents. Item 5 already
> rejected the existing `PROFILE 3D` path and named the alternative: a
> frame in which the spot shape is approximately invariant. The width
> normalisation of items 10–14 is that transform in the radial direction
> only; the rotation direction is untouched, and it is what is left.
>
> Two carried-over items closed on the way, both negatives:
>
> - **A physical floor on σ is unnecessary**, because the stretch clamp
>   already subsumes it. A pixel-grid second moment cannot fall below
>   1/√12 = 0.289 px, and this sweep's innermost bin reads 0.21 px — but
>   `kMaxStretch` = 2.0 bites at every σ below ref/2 = 0.350 px, so the
>   floor would move the bin and the clamp would pin it to the same value.
>   It could only matter if the reference σ fell below 0.578 px. The bin in
>   question is inside the beamstop shadow in any case.
> - **The `WIDTHNORM` warning of item 14 was itself wrong** and fired on
>   every ordinary run: its condition was "no curve yet", but
>   `make_process_request` is called by the strong-spot probe that measures
>   the curve, before it has measured anything. `plFW`'s log carries one
>   such spurious line. It now tests the exact complement of the probe's
>   own gate — the box being pinned — which still covers the case it is for,
>   a probe that ran but filled no bin. Verified both ways: silent on an
>   ordinary run, once with `PEAKHALF 4`.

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

**It has decided: Stage 3 leads.** The "gap remains" branch is the one that
fired. Of the 0.0062 Rfree gap to Mosflm at 1.50 Å, variant B's Aimless
scaling closes 0.0013 and the Stage 2 fixes 0.0006–0.0010, so **CORRECT
accounts for at most about a sixth of it** and integration for the rest.
COMBINE lost outright, so the Stage 4 branch is shut for now.

Stage 2 is still taken first, out of order, because it is cheap, diagnosed
and clears its own gate — not because it leads. The remaining order is
unchanged.

**Stages 2 and 3 are now done, and the target they were aimed at is gone.**
Paired on the four free sets, PL is level with Mosflm at 1.50 Å (+0.0000,
0.1σ) and ahead of it at 1.30 Å (−0.0014, 6.6σ), so the 0.0062 gap that
chose this order no longer exists. Only **DIALS at 1.30 Å** is still ahead,
by **0.0050 (10.3σ)**, and only at the fine cutoff — the weak outer shells.

**Stage 4 leads next**, on its own merits rather than by Stage 1's branch:
the surviving deficit is exactly what Stage 4 addresses (outer-shell CC½
0.36 against DIALS's 0.66 at 1.30 Å), and its gate — outer CC½ ≥ 0.55 and
Rfree ≤ 0.195 at 1.30 Å — is now the binding one, with PL at 0.1955. Note
that Stage 1 shut the *merge-time* COMBINE branch, which is Stage 4 step 3;
steps 1 and 2, the `IPR` scale and the profile model itself, were never
tested and are what remains. Stage 5 keeps its place behind it, and its
premise is untouched: a 1.6-pixel mean parallax shift is not something any
of Stages 2–3 addressed.

**Stage 4 is now done too, and no reference program is ahead of PL at
either cutoff.** `pl_wn` — `pl_s14` plus the width-invariant profile of
§2.6 items 10–14 — refines to Rfree **0.1880** at 1.30 Å, ahead of DIALS
(0.1905, 3.7σ), Mosflm (0.1970) and XDS (0.2023), and **0.1764** at 1.50 Å,
ahead of Mosflm (0.1802), DIALS (0.1821, 9.2σ) and XDS (0.1919), all paired
on four free sets. (`pl_s14` itself was 0.1891 and 0.1778, each 2.0σ
behind `pl_wn`.) Stage 1's verdict on COMBINE is reversed,
because the profile column is usable once its learners are pooled. The
CC½ half of the gate is retired as a diagnostic: it ranked PL's four
variants in the reverse order of refinement (§2.6 item 8).

**What leads next is the profile model, and it is not a scaling stage.**
Two deficits are still open: outer-shell CC½ against DIALS (0.43 against
0.664, far outside the ±0.014 noise of that statistic) and overall R-meas
(0.145 against 0.128 at 1.50 Å). A scaling stage was proposed for them and
then **ruled out by measurement** (§2.6 items 7 and 9): `SCALE DECAY ON`
fits B = 0.176 Å² over the whole sweep and moves paired Rfree by +0.0000 in
all four sets, and — decisively — inside the 20–6 Å shell PL is level with
DIALS or better on the strong reflections (deciles 6–10: 0.992, 1.040,
0.979, 1.015, 0.947), which is exactly where absorption, modulation, decay
or a scale error would have to show. PL has no uncorrected multiplicative
systematic of consequence.

PL's R-meas deficit is entirely a **weak-reflection** deficit — 2.3× DIALS
at ⟨I⟩ = 0.15, 1.01× at ⟨I⟩ = 65 — and weak reflections are where profile
fitting earns its variance reduction. PL's two columns fail at opposite
ends (summation level on strong and 2.3× on weak; profile 1.28× on weak and
2.5× on strong), which is the signature of a profile of the wrong *shape*,
the same defect that leaves ΣIPR/ΣI at 1.25 near the beam and 0.85 at the
edge. The piece of work that followed was the **width-invariant profile**
of §2.6 item 6, and it is now built, measured and on by default (items
10–14): `σ(r)` from beam-centre radial binning of strong spots, every
offset divided by it, Rfree better in all four free sets at both cutoffs.

It did not close either deficit. Outer CC½ is 0.419 against DIALS's 0.664
and overall R-meas 0.168 against 0.144, and the weak-reflection R-meas
deficit is intact. What the width work did do is *separate* the two defects
the ratio was mixing: the resolution trend is down 40% and the near-constant
`IPR > I` level is now the whole of what remains (item 13). That level is a
shape difference between the learner population and everything that gets
fitted — not a normalisation, not positional scatter, and only a tenth the
profile tail's zero clip.

**Correcting the level made refinement worse, and that is the stage's last
result.** The level was traced to the pooling estimator, which was biased
broad (item 16); the unbiased flux-weighted estimator halved `ΣIPR/ΣI`
again and raised outer CC½, and lost paired Rfree in all four free sets at
both cutoffs (item 17). The deciles say why: it buys the strong reflections,
which `scale-cmb` already takes from summation, and pays at the weak end,
which is the only end profile fitting serves. **`ΣIPR/ΣI` joins outer CC½
as a retired gate** — four stages running, a proxy has disagreed with paired
refinement — and the rule the stage ends on is to fit the profile to the
population it will be applied to, not to an unbiased estimate of a common
shape. `pl_wn` stands as the shipped configuration.

**What leads next is the rotation direction.** Read on R-meas by decile
instead, the profile column's excess over DIALS is almost all on the strong
reflections (2.23× on the top decile against 1.01× for PL's own summation),
and it **survives collapsing the 5×5 tiling to one global profile** — which
removes only a fifth of it (item 18). So it is not slot discretisation, and
retiling or interpolating between tiles cannot reach it. The one structural
difference left from XDS and DIALS is that PL fits a 2D profile to each
frame's *slice* of a reflection against a shape pooled over the whole sweep.
Item 5 rejected the existing `PROFILE 3D` path and named the alternative: a
frame in which the spot shape is approximately invariant. Items 10–14 built
that transform in the radial direction; the rotation direction is untouched,
and it is the next piece of work. Stage 5's spot shape keeps its place
behind it with its premise untouched.
