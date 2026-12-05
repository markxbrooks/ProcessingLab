#!/bin/zsh
# DIMPLE (default settings) on one merged data set, with the shared free-R
# set and the same model for every program.
#
#   run_dimple.sh <session> <name> <tag> [model.pdb] [free.mtz]
#
# Defaults: <session>/dimple/8HVE.pdb and <session>/merge/free.mtz.
# Output goes to <session>/dimple/<name>_<tag>/ with the console log beside
# it as <name>_<tag>.out. An existing output directory is removed first,
# which is what DIMPLE expects.
#
# CCP4 is taken from $CCP4_BIN, else /Applications/ccp4-9/bin.
set -e
if [[ $# -lt 3 ]]; then
  sed -n '2,14p' "$0" >&2
  exit 2
fi
session=$1; name=$2; tag=$3
model=${4:-$session/dimple/8HVE.pdb}
free=${5:-$session/merge/free.mtz}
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
out=$session/dimple/${name}_$tag
rm -rf $out
set +e
dimple $hkl $model $out -R $free > $out.out 2>&1
rc=$?
echo "$name $tag: dimple exit $rc"
exit $rc
