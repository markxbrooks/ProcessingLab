#!/bin/zsh
# DIMPLE on one merge against every free-R set, so the result can be
# reported as a mean with a standard error rather than a single Rfree.
#
#   dimple_sweep.sh <session> <name> <tag> [seed ...]
#
# Runs run_dimple.sh once on <session>/merge/free.mtz, writing
# <name>_<tag>, and once per seed on <session>/merge/free_s<seed>.mtz,
# writing <name>_<tag>_s<seed>. Default seeds 101 202 303, the three sets
# make_free_sets.py produced for the Stage 0 noise measurement.
#
# Stage 0 measured the Rfree noise floor at sd 0.0015-0.0031 on a single
# free set, against an Rwork sd of 0.0002-0.0004. A single Rfree therefore
# cannot resolve a difference below about 0.007; four sets bring the
# standard error of the mean to 0.0007-0.0016. Read the result with
# collect_rfree_noise.py, whose --names/--tags take the same names.
#
# Already-present output directories are rebuilt, which is what DIMPLE
# expects. Each run is about a minute on this data set.
set -e
if [[ $# -lt 3 ]]; then
  sed -n '2,19p' "$0" >&2
  exit 2
fi
here=${0:A:h}
session=$1; name=$2; tag=$3
shift 3
seeds=($@)
[[ ${#seeds} -gt 0 ]] || seeds=(101 202 303)
"$here/run_dimple.sh" "$session" "$name" "$tag"
for s in $seeds; do
  free=$session/merge/free_s$s.mtz
  if [[ ! -f $free ]]; then
    echo "dimple_sweep.sh: no $free; make it with make_free_sets.py" >&2
    exit 2
  fi
  "$here/run_dimple.sh" "$session" "$name" "$tag" \
    "$session/dimple/8HVE.pdb" "$free" "${name}_${tag}_s$s"
done
