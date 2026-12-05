#!/bin/zsh
# Pointless + Aimless, the common merge step of the head-to-head.
#
#   merge.sh <session> <name> <tag> <pointless input> <mode> [dmin [dmax]]
#
# <session>  directory holding merge/, dimple/, and one subdirectory per
#            program; outputs go to <session>/merge/<name>/<tag>/.
# <name>     program or variant, e.g. pl, xds, dials, mosflm, pl_aimless.
# <tag>      resolution tag, e.g. r150, r130. Names the output directory
#            only; the limits come from dmin/dmax.
# <input>    Pointless input, quoted: "HKLIN file.mtz" or "XDSIN file.HKL".
# <mode>     native     : intensities and sigmas as the program's own scaling
#                         left them; Aimless only merges (ONLYMERGE, no SD
#                         refinement, no outlier rejection).
#            native-sum : as native, on the summation column I
#                         (ProcessingLab's stored intensity).
#            native-pro : as native, on the profile column IPR. Aimless
#                         cannot COMBINE under ONLYMERGE -- with no scaling
#                         pass there is no Imid to combine on, and it
#                         silently merges Isum -- so a profile-only merge is
#                         the only way to test IPR without scaling.
#            native-rej : the program's own intensities and sigmas, as in
#                         native-sum, but with Aimless's outlier rejection
#                         applied on top. Aimless rejects only inside its
#                         scaling pass, which ONLYMERGE skips, so this runs
#                         a deliberately degenerate scaling model instead --
#                         one scale over the whole 360 deg sweep and no B
#                         factor, which on already-scaled data is close to
#                         the identity. REJECT NONE is NOT given.
#            scale      : Aimless scales and merges, for a program with no
#                         scaling of its own (Mosflm).
#            scale-sum  : as scale, on the summation column.
#            scale-cmb  : as scale, combining profile and summation.
#
# Pointless runs once per <name> and is reused across tags; delete
# <session>/merge/<name>/pointless.mtz to force it again.
#
# CCP4 is taken from $CCP4_BIN, else /Applications/ccp4-9/bin.
set -e
if [[ $# -lt 5 ]]; then
  sed -n '2,25p' "$0" >&2
  exit 2
fi
session=$1; name=$2; tag=$3; pin=$4; mode=$5; dmin=$6; dmax=$7
export PATH=${CCP4_BIN:-/Applications/ccp4-9/bin}:$PATH
if ! whence pointless > /dev/null; then
  echo "merge.sh: pointless not on PATH; set CCP4_BIN" >&2
  exit 2
fi
[[ -d $session ]] || { echo "merge.sh: no such session: $session" >&2; exit 2; }
base=$session/merge/$name
out=$base/$tag
mkdir -p $out
if [[ ! -f $base/pointless.mtz ]]; then
  pointless ${=pin} HKLOUT $base/pointless.mtz > $base/pointless.log 2>&1 <<EOP
SETTING SYMMETRY-BASED
EOP
fi
{
  case $mode in
    native)     echo "ONLYMERGE"; echo "SDCORRECTION NOREFINE FULL 1.0 0.0 0.0"; echo "REJECT NONE" ;;
    native-sum) echo "ONLYMERGE"; echo "INTENSITIES SUMMATION"; echo "SDCORRECTION NOREFINE FULL 1.0 0.0 0.0"; echo "REJECT NONE" ;;
    native-pro) echo "ONLYMERGE"; echo "INTENSITIES PROFILE"; echo "SDCORRECTION NOREFINE FULL 1.0 0.0 0.0"; echo "REJECT NONE" ;;
    native-rej) echo "INTENSITIES SUMMATION"; echo "SCALES ROTATION SPACING 360 BFACTOR OFF"; echo "SDCORRECTION NOREFINE FULL 1.0 0.0 0.0" ;;
    scale)      : ;;
    scale-sum)  echo "INTENSITIES SUMMATION" ;;
    scale-cmb)  echo "INTENSITIES COMBINE" ;;
    *) echo "merge.sh: unknown mode '$mode'" >&2; exit 2 ;;
  esac
  if [[ -n $dmax ]]; then
    echo "RESOLUTION LOW $dmax HIGH $dmin"
  elif [[ -n $dmin ]]; then
    echo "RESOLUTION HIGH $dmin"
  fi
  echo "BINS 20"
  echo "OUTPUT MERGED"
} > $out/aimless.in
set +e
( cd $out && aimless HKLIN ../pointless.mtz HKLOUT aimless.mtz < aimless.in > aimless.log 2>&1 )
rc=$?
echo "$name/$tag: aimless exit $rc"
exit $rc
