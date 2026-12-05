#!/bin/zsh
# DIMPLE (default settings) on one merged data set, with the shared free-R
# set and the same model for every program.
#
#   run_dimple.sh <session> <name> <tag> [model.pdb] [free.mtz] [outname]
#
# Defaults: <session>/dimple/8HVE.pdb and <session>/merge/free.mtz.
# Output goes to <session>/dimple/<outname>/ with the console log beside it
# as <outname>.out; <outname> defaults to <name>_<tag>. Pass it to run the
# same merge against a different free-R set without overwriting the first
# result, as the Rfree noise measurement does. An existing output directory
# is removed first, which is what DIMPLE expects.
#
# CCP4 is taken from $CCP4_BIN, else /Applications/ccp4-9/bin.
set -e
if [[ $# -lt 3 ]]; then
  sed -n '2,16p' "$0" >&2
  exit 2
fi
session=$1; name=$2; tag=$3
model=${4:-$session/dimple/8HVE.pdb}
free=${5:-$session/merge/free.mtz}
outname=${6:-${name}_$tag}
export PATH=${CCP4_BIN:-/Applications/ccp4-9/bin}:$PATH
if ! whence dimple > /dev/null; then
  echo "run_dimple.sh: dimple not on PATH; set CCP4_BIN" >&2
  exit 2
fi
hkl=$session/merge/$name/$tag/aimless.mtz
for f in $hkl $model $free; do
  [[ -f $f ]] || { echo "run_dimple.sh: missing $f" >&2; exit 2; }
done
mkdir -p $session/dimple
out=$session/dimple/$outname
rm -rf $out
set +e
dimple $hkl $model $out -R $free > $out.out 2>&1
rc=$?
echo "$outname: dimple exit $rc"
exit $rc
