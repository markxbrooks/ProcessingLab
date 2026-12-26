# Head-to-head harness

The merge, refinement and reporting steps of the four-program comparison in
[`doc/COMPARISON_PLAN.md`](../../../doc/COMPARISON_PLAN.md). Integration is
each program's own business; everything after it runs through these scripts
so the comparison stays identical across programs and across sessions.

These were written inside
`~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead` and
moved here by Stage 0 so later sessions use the same code. Each now takes
the session directory as its first argument instead of assuming it lives
inside one. `aimless_stats.py` is unchanged: it only parses a log.

## Session layout

The scripts expect, and create, this much:

```
<session>/
  <program>/            integration output (correct.mtz, XDS_ASCII.HKL, ...)
  merge/
    free.mtz            the one free-R set, shared by every program
    free_s<seed>.mtz    the extra sets, for the four-set Rfree mean
    <name>/pointless.mtz    written once per name, reused across tags
    <name>/<tag>/aimless.{in,log,mtz}, stats.json
  dimple/
    8HVE.pdb            the one model, shared by every program
    <name>_<tag>/       DIMPLE output
    <name>_<tag>.out    DIMPLE console log
    <name>_<tag>_s<seed>/   the same merge on another free-R set
```

`<name>` is a program or a variant (`pl`, `xds`, `dials`, `mosflm`, or
something like `pl_aimless` for a Stage 1 experiment). `<tag>` names a
resolution cutoff (`r150`, `r130`); the limits themselves are arguments to
`merge.sh`, so the tag is only a directory name.

## Use

```bash
S=~/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead
T=processing-lab/tools/headtohead

# merge: <session> <name> <tag> <pointless input> <mode> [dmin [dmax]]
$T/merge.sh $S pl r150 "HKLIN $S/pl/correct.mtz" native-sum 1.50 19.7
$T/merge.sh $S xds    r150 "XDSIN $S/xds/XDS_ASCII.HKL"        native 1.50 19.7
$T/merge.sh $S dials  r150 "HKLIN $S/dials/scaled_unmerged.mtz" native 1.50 19.7
$T/merge.sh $S mosflm r150 "HKLIN $S/mosflm/03-integrate.mtz"   scale  1.50 19.7

# refine: <session> <name> <tag> [model.pdb] [free.mtz]
$T/run_dimple.sh $S pl r150

# refine against every free-R set, for a mean and a standard error
$T/dimple_sweep.sh $S pl r150

# report
python3 $T/show_stats.py $S r150                  # Aimless only, all merges
/Applications/ccp4-9/bin/ccp4-python $T/summarize.py $S r150
```

```bash
python3 $T/collect_rfree_noise.py $S --names pl pl_aim --tags r150 r130
```

`summarize.py` needs `gemmi` and `numpy`; run it with CCP4's Python if that
is where they are. `show_stats.py` and `collect_rfree_noise.py` need
neither.

Report Rfree as the four-set mean from `dimple_sweep.sh` and
`collect_rfree_noise.py`, not as a single number: Stage 0 measured the
single-set noise at sd 0.0015-0.0031, so one Rfree cannot resolve a
difference below about 0.007.

And compare programs **paired on the same free sets**, not as a difference
of two means: which reflections land in a free set is the dominant noise
and cancels in a per-set difference. Unpaired, PL - DIALS at 1.50 A reads
2.4 sigma; paired it is 5.4 sigma. The ~0.007 floor above applies to
unpaired single-set comparisons only -- paired four-set differences resolve
about 0.002.

`paired_rfree.py` does exactly that, and it is the tool to judge a change
by. The first name is the baseline; a positive difference means the
baseline is worse:

```bash
python3 $T/paired_rfree.py $S r130 dials pl_s14_cmb pl_cum_cmb xds mosflm
```

Use `collect_rfree_noise.py` to measure the *noise floor* and
`paired_rfree.py` to *compare merges* -- the former's standard error is
unpaired, which is right for the first job and far too blunt for the
second. Stage 4's decisions turned on differences of 0.0008, which only
the paired form resolves.

```bash
# which reference observations PL lacks, and why
ccp4-python $T/classify_pl_misses.py --pl-mtz $S/pl/correct.mtz \
    --xds-ascii $S/xds/XDS_ASCII.HKL --omits $S/pl_s3class/process_omits.csv
ccp4-python $T/pl_miss_geometry.py $S/pl/correct.mtz $S/xds/XDS_ASCII.HKL
```

`obs_ratio.py` counts observations per shell straight from each file, with
no cross-program matching, and judges the Stage 3 ratio gate against the
first reference given:

```bash
ccp4-python $T/obs_ratio.py $S/pl/correct.mtz $S/dials/scaled_unmerged.mtz \
    $S/xds/XDS_ASCII.HKL --names pl dials xds
```

Read that ratio as a diagnostic, not a target. Stage 3 item 9 kept the
configuration that fails it at 0.973 over the one that passes at 0.988,
because the failing one is better on R-meas and Rfree alike -- the ratio is
a proxy for quality that the paired four-set Rfree now measures directly.

`ipr_scale.py` prints the profile-against-summation scale per shell for one
or more `correct.mtz`, side by side:

```bash
ccp4-python $T/ipr_scale.py $S/pl_cum/correct.mtz $S/pl_s13b/correct.mtz
```

`IPR` and `I` measure the same reflection, so a flat 1.0 is the target and
any resolution trend is a profile-model error. The ratio is also
*interpretable*: for a profile `P` fitted to a true spot shape `Q` it comes
out as `(Q.P)/(P.P)`, which for Gaussians is `2*sp^2 / (sq^2 + sp^2)` -- so
it reads directly as a width mismatch, above 1 when the profile in use is
too broad for the spot and below 1 when too narrow. Compare it against the
`SIGMA_XY` table the run log prints at each block, which is the measured
spot width at nine detector positions.

Finer `NMASKS` tiling reduces the *trend* and not the *level*: on 300
frames the spread over eleven shells falls 0.428 (5x5) to 0.359 (9x9) to
0.312 (13x13) while mean |1 - r| barely moves (0.133, 0.128, 0.127),
because the whole curve shifts up. Read both numbers, not just the mean.

**This ratio saturates as a quality measure -- do not optimise against
it.** Across the three Stage 4 profile levers on the full 2400-frame
sweep, the edge ratio and the gate metrics part company:

| lever | edge IPR/I | outer CC1/2 | Rfree |
| --- | --- | --- | --- |
| none | 0.551 | 0.392 | 0.1949 |
| + cumulative pooling | 0.815 | 0.440 | 0.1907 |
| + nearest-ring fallback | 0.848 | 0.455 | 0.1911 |
| + `NMASKS 9 9` | 0.895 | 0.452 | 0.1917 |

The first lever moved all three together; the last moved the ratio most
and the gate metrics slightly the wrong way, so 9x9 was not shipped. Use
this tool to decide whether the profile column is *usable* -- it is what
showed it was not at 0.55, and it localised both of its defects -- then
judge changes by paired Rfree and CC1/2, not by flatness.

`rmeas_deciles.py` decomposes R-meas by intensity instead of by resolution,
for two programs re-merged in the same space group from their own unmerged
indices:

```bash
ccp4-python $T/rmeas_deciles.py $S/pl_s14/correct.mtz \
    $S/dials/scaled_unmerged.mtz --shells
```

A shell mixes two populations, because R-meas is intensity-weighted and a
weak reflection contributes an absolute deviation of order sigma to the
numerator while adding almost nothing to the denominator. Deciles of the
group mean separate them, and that is what localised PL's deficit: 2.3x
DIALS at <I> = 0.15 falling monotonically to 1.01x at <I> = 65, i.e.
entirely a weak-reflection deficit. `--shells` prints the by-shell control
showing the statistic reproduces Aimless's R-meas ratios.

Run it with `--dmax 20 --dmin 6` to test for a multiplicative systematic.
Absorption, modulation, decay and a scale error all act multiplicatively,
so they must show on the *strong* reflections of a low-resolution shell,
where counting error is negligible. PL comes out at 0.992, 1.040, 0.979,
1.015 and 0.947 in deciles 6-10 there -- level with DIALS or better -- which
is how the absorption stage was ruled out before any of it was written.

`scale_residual.py` is the diagnostic that proposed that stage, and it is
kept as the example of one that **fails its control**: it finds real
crystal-frame structure in PL's post-scaling residuals (8.8x a shuffled
noise floor), and DIALS -- which fits an absorption surface -- shows more
(13.0x) while having the better R-meas. Read its output as "there is
structure here", never as "therefore build the correction".

```bash
ccp4-python $T/scale_residual.py $S/pl_s14/correct.mtz
ccp4-python $T/scale_residual.py $S/dials/scaled_unmerged.mtz \
    --in $S/pl_s14/full.in
```
It is worth watching for observations going missing for a reason nobody has
found yet, which is what caught the `exclude_cusp` bug.

`classify_pl_misses.py` asks which omit reason PL recorded, so it needs an
instrumented PROCESS pass (`process_omits.csv`). `pl_miss_geometry.py` asks
where the misses sit in diffraction geometry -- zeta, `|axis.qhat|`,
resolution, and the sensitivity of the miss rate to the match window -- and
needs only the two files, reading its geometry from the `XDS_ASCII.HKL`
header. Reach for the second when the first lands most of the misses in
`other_unmatched`: a cull with the wrong sense shows up there as a cliff in
the miss rate at the threshold, which is how Stage 3's `exclude_cusp` bug
was found. Mind two traps it exists to avoid -- a miss rate that keeps
falling as the match window widens is a matching artifact, and on thaumatin
26.8% of XDS's observations lie beyond 1.5 A and cannot be counted against
a gate written to 1.5 A.

Both discover the merges present rather than taking a fixed list, so a new
variant appears without editing them. The four original programs keep their
column order; anything else is appended alphabetically
(`headtohead_util.PREFERRED_ORDER`).

CCP4 is taken from `$CCP4_BIN`, defaulting to `/Applications/ccp4-9/bin`.

## Merge modes

| Mode | Aimless does | Use for |
| --- | --- | --- |
| `native` | merges only — `ONLYMERGE`, `SDCORRECTION NOREFINE FULL 1 0 0`, `REJECT NONE` | a program that scaled its own data |
| `native-sum` | as `native`, on the summation column `I` | ProcessingLab, whose stored `I` is summation |
| `scale` | its own scaling, SD refinement and rejection | a program with no scaler (Mosflm) |
| `native-pro` | as `native`, on the profile column `IPR` | Stage 1 variant A |
| `scale-sum` | as `scale`, on the summation column | Stage 1 variant B |
| `scale-cmb` | as `scale`, combining `IPR` and `I` | Stage 1 variant C |

`native` and `native-sum` are what make the comparison a test of
integration plus each program's own scaling. Letting Aimless scale as well
would hide the difference being measured.

There is no `native-cmb`. Aimless accepts `INTENSITIES COMBINE` beside
`ONLYMERGE` and logs that the choice "will be optimised", but the
combination needs the scaling pass to find `Imid`, so with no scaling it
merges `Isum` and the run is identical to `native-sum` line for line. That
is why variant A is a profile-only merge: it is the only way to read `IPR`
without letting Aimless scale. The evidence is kept in the session under
`notes/pl_cmb_combine_degenerate/`. `scale-cmb` does combine, because there
Aimless scales.

## Reproducing the recorded baseline

`summarize.py` on `session_20261204_headtohead` at tag `r150` reproduces
`doc/COMPARISON_PLAN.md` §1.1 and §1.3 exactly — Rfree 0.1892 / 0.1952 /
0.1851 / 0.1850 for PL / XDS / DIALS / Mosflm, and R-meas 15.4% / 13.1% /
12.8% / 13.9%. That check is how the port was verified.
