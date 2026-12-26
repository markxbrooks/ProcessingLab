# ProcessingLab vs XDS: comparative assessment on thaumatin\_9\_1

Dec 24, 2026

## Summary

ProcessingLab produces data that refines to a lower R-free than XDS on this dataset: 0.1877 against 0.2023 at 1.30 Å, better in all four free sets, with no widening of the R-free − R-work gap. DIALS and Mosflm fall between them.

The merging statistics say the opposite. XDS has the better overall R-meas (0.149 against 0.168) and the better outer-shell CC½ (0.483 against 0.441).

The disagreement is not noise and not a scaling artefact. PL’s overall R-meas is worse because of the strong low-resolution shells; from about 2.3 Å outward PL’s R-meas is lower than XDS’s in every shell, reaching 1.571 against 2.469 in the outermost.

Any assessment that ranks on R-meas or CC½ will place PL behind XDS. Any assessment that ranks on R-free will place it ahead. The second is the one that reflects how the data refine against a model.

## What was compared, and how

Four integration programs ran on one set of images, then went through an identical downstream pipeline. Nothing downstream differs between the arms.

| Item | Value |
| --- | --- |
| Dataset | thaumatin\_9\_1, 2400 frames × 0.15° |
| Detector | Eiger 16M, 4148 × 4362 px, 0.075 mm |
| Wavelength | 0.9795 Å |
| Crystal-to-detector | 200 mm |
| Programs | ProcessingLab, XDS, DIALS, Mosflm |
| Symmetry assignment | `pointless`, `SETTING SYMMETRY-BASED`, per arm |
| Scaling and merging | `aimless`, `INTENSITIES COMBINE` |
| Resolution cuts | 1.30 Å and 1.50 Å, low cut matched to 19.6 Å |
| Refinement | `dimple` / refmac5 against PDB 8HVE |
| Test sets | four independent free sets, shared across all four programs |

Four free sets rather than one matters here. Single-free-set differences of 0.001–0.002 in R-free are within the noise of test-set choice; running four and requiring the same sign in all of them is what makes a difference of that size readable.

The low-resolution cut was matched deliberately. An earlier version of this comparison had PL merging from 19.63 Å and the reference programs from 19.62 Å, which is immaterial — re-merging with the cut matched moved PL by 0.2σ — but it is matched in the numbers reported here.

## Refinement: R-work and R-free

PL gives the lowest R-free at both cutoffs; XDS gives the highest of the four.

**1.30 Å**

| Program | R-work | R-free | R-free − R-work | Per-set R-free |
| --- | --- | --- | --- | --- |
| ProcessingLab | 0.1714 | **0.1877** | 0.0163 | 0.1896 / 0.1865 / 0.1890 / 0.1858 |
| DIALS | 0.1742 | 0.1905 | 0.0163 | 0.1915 / 0.1874 / 0.1933 / 0.1898 |
| Mosflm | 0.1812 | 0.1970 | 0.0158 | 0.1990 / 0.1941 / 0.1995 / 0.1952 |
| XDS | 0.1850 | 0.2023 | 0.0174 | 0.2042 / 0.1982 / 0.2056 / 0.2013 |

**1.50 Å**

| Program | R-work | R-free | R-free − R-work | Per-set R-free |
| --- | --- | --- | --- | --- |
| ProcessingLab | 0.1565 | **0.1762** | 0.0198 | 0.1807 / 0.1734 / 0.1771 / 0.1737 |
| Mosflm | 0.1612 | 0.1802 | 0.0191 | 0.1850 / 0.1769 / 0.1815 / 0.1776 |
| DIALS | 0.1623 | 0.1821 | 0.0198 | 0.1851 / 0.1787 / 0.1843 / 0.1802 |
| XDS | 0.1709 | 0.1919 | 0.0210 | 0.1952 / 0.1882 / 0.1942 / 0.1900 |

The margin over XDS is 0.0146 at 1.30 Å and 0.0157 at 1.50 Å. Every one of PL’s four free sets beats every one of XDS’s at both cutoffs, so the ordering does not depend on which test set is chosen.

Overfitting does not explain it. R-free − R-work is 0.0163 for PL against 0.0174 for XDS at 1.30 Å, and 0.0198 against 0.0210 at 1.50 Å — PL’s gap is the narrower of the two in both cases, so PL is not buying R-free with a model that tracks its own working set more closely.

Mosflm and DIALS swap places between the two cutoffs, which is a useful scale check: that pair is separated by 0.002–0.006 and is not stably ordered, while the PL–XDS separation is an order of magnitude larger and is stable.

## Merging statistics: XDS leads

On the conventional data-quality figures, XDS is ahead of PL. Both columns come from `aimless` at 1.30 Å with identical settings, so this is not a difference in scaling protocol.

| Statistic | PL overall | PL outer | XDS overall | XDS outer |
| --- | --- | --- | --- | --- |
| R-merge (within I+/I−) | 0.161 | 1.396 | **0.143** | 1.870 |
| R-meas (within I+/I−) | 0.168 | 1.578 | **0.149** | 2.115 |
| R-pim (within I+/I−) | 0.047 | 0.704 | **0.041** | 0.964 |
| CC½ | 0.999 | 0.441 | 0.999 | **0.483** |
| Completeness (%) | 99.8 | 98.1 | **99.9** | 98.5 |
| Multiplicity | 21.7 | 7.9 | **22.4** | 8.6 |
| Observations | 1,387,834 | 35,651 | **1,430,191** | 39,210 |
| Unique reflections | **63,897** | 4,533 | 63,859 | 4,563 |

XDS wins the overall R-factors, completeness and multiplicity, and the outer-shell CC½. PL has marginally more unique reflections.

Two things are worth noting before these are read as a verdict.

The outer-shell R-factors run the other way. PL’s outer R-meas is 1.578 against XDS’s 2.115 — PL is better by a wide margin in exactly the shell where CC½ says it is worse. Those two statistics are both half-dataset measures of the same shell, and they disagree.

XDS merges 42,357 more observations, 3.1% more. Multiplicity feeds R-pim and CC½ directly, so part of XDS’s advantage on those is a count difference rather than a precision difference.

## Shell by shell: where the lead changes hands

The overall R-meas hides a crossover. PL is worse than XDS in the strong low-resolution shells and better in every shell from about 2.5 Å outward.

*Chart: PL is the more precise from 2.5 Å outward (aimless 1.30 Å merge of each program's unmerged data · 20 shells)*

+ PL R-meas divided by XDS R-meas, per shell. Below the line, PL is better.
+ equal to XDS
+ 8.22 A shell: PL 0.062 vs XDS 0.051, ratio 1.22
+ 8.22 · 2.74 · 1.99 · 1.64 · 1.43 · 1.32
+ 4.75 A shell: PL 0.050 vs XDS 0.050, ratio 1.00
+ 3.68 A shell: PL 0.058 vs XDS 0.057, ratio 1.02
+ 3.11 A shell: PL 0.076 vs XDS 0.074, ratio 1.03
+ 2.74 A shell: PL 0.108 vs XDS 0.106, ratio 1.02
+ 2.48 A shell: PL 0.132 vs XDS 0.133, ratio 0.99
+ 2.28 A shell: PL 0.151 vs XDS 0.153, ratio 0.99
+ 2.12 A shell: PL 0.175 vs XDS 0.180, ratio 0.97
+ 1.99 A shell: PL 0.215 vs XDS 0.225, ratio 0.96
+ 1.89 A shell: PL 0.274 vs XDS 0.297, ratio 0.92
+ 1.79 A shell: PL 0.338 vs XDS 0.386, ratio 0.88
+ 1.71 A shell: PL 0.412 vs XDS 0.496, ratio 0.83
+ 1.64 A shell: PL 0.486 vs XDS 0.606, ratio 0.80
+ 1.58 A shell: PL 0.581 vs XDS 0.758, ratio 0.77
+ 1.53 A shell: PL 0.682 vs XDS 0.951, ratio 0.72
+ 1.48 A shell: PL 0.812 vs XDS 1.210, ratio 0.67
+ 1.43 A shell: PL 0.961 vs XDS 1.481, ratio 0.65
+ 1.39 A shell: PL 1.118 vs XDS 1.841, ratio 0.61
+ 1.35 A shell: PL 1.284 vs XDS 2.063, ratio 0.62
+ 1.32 A shell: PL 1.571 vs XDS 2.469, ratio 0.64
+ Resolution shell midpoint (Å)

The innermost shell is PL’s worst, at 1.22× XDS. Because overall R-meas is weighted by intensity, those few very strong shells set the overall figure — which is why PL’s headline R-meas is worse while most of its shells are better.

R-split, the other half-dataset measure `aimless` reports, agrees with R-meas rather than with CC½: in the outermost shell PL is 0.888 against XDS’s 0.954. So of the three half-dataset statistics for that shell, two favour PL and one favours XDS.

## Which metric to rank on

Rank on R-free. The merging statistics and the refinement result disagree here, and the disagreement is systematic rather than incidental.

R-meas, R-pim and CC½ measure how well symmetry-related observations agree with each other. R-free measures how well the merged intensities predict reflections withheld from a structural model. The first is internal consistency; the second is accuracy against an independent standard. They usually track each other, and on this dataset they do not.

Two mechanisms account for most of it.

**Intensity weighting.** Overall R-meas is a ratio of sums, so its denominator is dominated by the strongest reflections. PL’s single worst shell is its innermost, and that shell carries enough intensity to set the overall figure. Most of PL’s shells are better than XDS’s and the summary statistic still favours XDS.

**Multiplicity.** XDS merges 3.1% more observations. R-pim and CC½ both improve with multiplicity by construction, so part of XDS’s margin on those is a count difference, not a precision difference.

A third point is harder to attribute but worth stating: in the outermost shell, CC½ favours XDS (0.483 against 0.441) while R-meas and R-split both favour PL (1.578 against 2.115, 0.888 against 0.954). Three half-dataset statistics on the same reflections, and they do not agree on which dataset is better. That alone should discourage treating any one of them as decisive.

This is not a retrospective rationalisation of a favourable R-free. Over several rounds of development on this dataset, changes that improved R-meas or outer CC½ repeatedly failed to improve paired R-free, and several improved R-free while leaving the proxies flat or worse. Both proxies were dropped as development gates for that reason, before this comparison was assembled.

## Geometry, mosaicity and cost

The two programs converge on the same crystal. Geometry is not where the difference between them lies.

| Parameter | ProcessingLab | XDS |
| --- | --- | --- |
| Space group after `pointless` | P 4₁ 2₁ 2 | P 4₁ 2₁ 2 |
| Unit cell a, b (Å) | 57.95 | 57.93 |
| Unit cell c (Å) | 150.29 | 150.24 |
| Mosaicity applied (°) | 0.064 | 0.053 |
| Beam divergence e.s.d. (°) | 0.024 | 0.018 |
| Predictions | 11,290,945 | — |
| Integrated observations | 1,452,810 | 1,499,426 |
| Integration wall time | 1243 s | 223 s |

The cells agree to 0.02 Å in a and 0.05 Å in c, about 0.03%. Both arms were integrated in a P4 setting and reassigned to P 4₁ 2₁ 2 by `pointless` independently, reaching the same answer.

Two differences are worth flagging for anyone reading the integration logs.

PL’s applied mosaicity is held at 0.064° by an upward freeze while its own per-block fit reads 0.075–0.080°, so the value in use is roughly 17% below what the data indicate. This is a known open item, not a converged result.

PL does not measure beam divergence independently. Its `SIGMAB` of 0.024° is derived from the observed spot width (0.70 px), where XDS fits `BEAM_DIVERGENCE_E.S.D.` directly. The two agree to 0.006°, but they are not independent measurements of the same quantity and should not be compared as if they were.

On cost, XDS is 5.6× faster in wall time. PL already runs its integration across 10 threads at about 5.2× scaling, so the gap is in work done per reflection rather than in parallelism.

## Where the files are

All paths are under `~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead/`.

| Contents | Path |
| --- | --- |
| PL run (shipped config) | `pl_wn/` — `correct.mtz`, `process.mtz`, `full.in`, `run.log`, `PROVENANCE.txt` |
| XDS run | `xds/` — `CORRECT.LP`, `INTEGRATE.LP`, `XDS_ASCII.HKL`, `XDS.INP`, `GXPARM.XDS` |
| Merges, all four programs | `merge/pl_low/`, `merge/xds/`, `merge/dials/`, `merge/mosflm/` — `pointless.log`, `r130/`, `r150/` |
| Refinements | `dimple/<program>_r130[_sNNN].out` and `_r150` |
| Shared free sets | `merge/free.mtz`, `free_s101.mtz`, `free_s202.mtz`, `free_s303.mtz` |

The PL arm reported here is `pl_wn`, which is the shipping configuration: 5×5 profile tiling, cumulative profile pooling, binned error model on the summation column, `SCALE ON`, `OUTLIER ON`, `INTENSITY SUMMATION`, `PROFILE WIDTHNORM ON`. Its `PROVENANCE.txt` records the exact commit it was built from.

`merge/pl_low/` is that same run re-merged with the low-resolution cut matched to the reference programs. It is the arm quoted throughout this document.

## Limitations

**One crystal.** Every number here comes from a single 2400-frame thaumatin sweep on one Eiger 16M. The Rfree separation is consistent across four independent free sets and two resolution cutoffs, which rules out test-set luck, but it cannot rule out something specific to this crystal, this detector or this space group. A replicate on a second dataset — ideally a different detector geometry and a lower-symmetry group — is the single most valuable thing that could be added.

**The resolution cutoffs are 1.30 and 1.50 Å, not the nominal edge.** Outer-shell I/σ at 1.16 Å is around 0.18 on this data, so refining there would be fitting noise in both arms. The two cutoffs were chosen before the refinements ran and applied identically to all four programs.

**PL’s mosaicity is frozen low.** The sweep applies 0.064° while PL’s own per-block fit reaches 0.075–0.080° by the end of the scan — roughly 17% low. This is a known open item, not a tuned choice, and it means PL’s integration domain is slightly too tight in the rotation direction. Whether widening it helps has not been tested against paired Rfree.

**PL’s beam divergence is derived, not measured.** `SIGMAB = 0.024°` is back-derived from the observed spot σ of 0.70 px rather than fitted independently, so it is not comparable to XDS’s `BEAM_DIVERGENCE_E.S.D. = 0.01764°` as an independent estimate of the same physical quantity.

**The XDS arm was run with default-ish parameters.** It was not tuned by an XDS expert. A specialist could likely improve it, and the honest reading of the refinement result is “PL is at least competitive with a competently-run XDS”, not “PL beats the best XDS can do”.

**Speed is not comparable like-for-like.** PL’s 1243 s is PROCESS over 2400 frames at 10 threads; XDS’s 223 s is INTEGRATE wall time with its own parallelism. Normalising for threads, PL spends roughly 7× the CPU. That gap is algorithmic rather than a parallelisation deficiency — PL’s HDF5 mutex accounts for 2% of parallel CPU, measured directly.
