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
    <name>/pointless.mtz    written once per name, reused across tags
    <name>/<tag>/aimless.{in,log,mtz}, stats.json
  dimple/
    8HVE.pdb            the one model, shared by every program
    <name>_<tag>/       DIMPLE output
    <name>_<tag>.out    DIMPLE console log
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

# report
python3 $T/show_stats.py $S r150                  # Aimless only, all merges
/Applications/ccp4-9/bin/ccp4-python $T/summarize.py $S r150
```

`summarize.py` needs `gemmi` and `numpy`; run it with CCP4's Python if that
is where they are. `show_stats.py` needs neither.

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
| `scale-sum` | as `scale`, on the summation column | Stage 1 variant B |

`native` and `native-sum` are what make the comparison a test of
integration plus each program's own scaling. Letting Aimless scale as well
would hide the difference being measured.

## Reproducing the recorded baseline

`summarize.py` on `session_20261204_headtohead` at tag `r150` reproduces
`doc/COMPARISON_PLAN.md` §1.1 and §1.3 exactly — Rfree 0.1892 / 0.1952 /
0.1851 / 0.1850 for PL / XDS / DIALS / Mosflm, and R-meas 15.4% / 13.1% /
12.8% / 13.9%. That check is how the port was verified.
