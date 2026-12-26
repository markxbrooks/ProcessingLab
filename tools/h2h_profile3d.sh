#!/bin/zsh
# -----------------------------------------------------------------------
# Head-to-head: XDS vs PL (2D profile fitting) vs PL (3D profile fitting)
#
# Judged on paired four-set R-free, the only metric this project trusts.
# Sections 8-9 of doc/PL_3D_EWALD_PROFILE_PLAN.md record four stages in
# which a cheap proxy -- outer CC-half, sum(IPR)/sum(I), R-meas -- pointed
# the opposite way from paired refinement. R-meas in particular ranks XDS
# ABOVE PL on this data while R-free ranks it last of four, so the merging
# statistics are printed for completeness and explicitly not used to rank.
#
# Every arm goes through the identical path: pointless SETTING
# SYMMETRY-BASED, aimless INTENSITIES COMBINE at a fixed cutoff, then
# dimple against one reference model with FOUR SHARED free sets. Only the
# integration program differs.
#
# Usage:  tools/h2h_profile3d.sh [-o outdir] [-n last_frame] [-a arms]
#                                [-r cutoffs] [-s] [-h]
#   -o  output directory            (default: $SCRATCH/h2h_profile3d)
#   -n  last frame to process       (default: 2400, the full sweep)
#   -a  comma-separated arms        (default: xds,pl2d,pl3d)
#   -r  comma-separated resolutions (default: 1.30,1.50)
#   -g  space group to force in pointless (default: 'P 41 21 2';
#       -g '' lets pointless choose, which section 19.1 forbids here)
#   -s  skip integration: merge and refine whatever MTZs are already there
#   -h  this help
#
# Expects CCP4 on PATH (pointless, aimless, dimple) and a built
# processing-lab/build/ProcessingLab. The XDS arm does not re-run XDS: it
# reuses an existing XDS_ASCII.HKL, because XDS is not scripted here.
# -----------------------------------------------------------------------
set -u
setopt ERR_EXIT PIPE_FAIL NULL_GLOB

# ---- defaults ---------------------------------------------------------
REPO=${0:A:h:h}
PL=$REPO/processing-lab/build/ProcessingLab
DATA=$HOME/Downloads/thaumatin_9_1-processinglab/session_20261204_headtohead
IMAGE=$HOME/Downloads/thaumatin_9_1_master.h5
REF=$DATA/dimple/8HVE.pdb
XDS_HKL=$DATA/xds/XDS_ASCII.HKL
TEMPLATE=$DATA/pl_wn/full.in
SCRATCH=${CLAUDE_SCRATCH:-/tmp}
OUT=$SCRATCH/h2h_profile3d
LAST=2400
ARMS=xds,pl2d,pl3d
CUTS=1.30,1.50
SKIP_INTEGRATE=0
# Section 19.1: a change that moves only sigma can flip the symmetry
# assignment, because pointless weights symmetry-element correlations by
# sigma -- so a 2D/3D pair can end up merged in different space groups and
# the comparison measures the assignment, not the data. Forced by default;
# -g '' lets pointless choose, for data that is not this thaumatin sweep.
SG='P 41 21 2'

while getopts "o:n:a:r:g:sh" opt; do
  case $opt in
    o) OUT=$OPTARG ;;
    n) LAST=$OPTARG ;;
    a) ARMS=$OPTARG ;;
    r) CUTS=$OPTARG ;;
    g) SG=$OPTARG ;;
    s) SKIP_INTEGRATE=1 ;;
    h) sed -n '2,30p' $0; exit 0 ;;
    *) echo "see -h" >&2; exit 2 ;;
  esac
done

arms=(${(s:,:)ARMS})
cuts=(${(s:,:)CUTS})
FREE=(free free_s101 free_s202 free_s303)

log() { print -r -- "[$(date +%H:%M:%S)] $*" }
die() { print -r -- "ERROR: $*" >&2; exit 1 }

# ---- preflight: fail now, not in three hours --------------------------
log "preflight"
for tool in pointless aimless dimple; do
  whence -p $tool > /dev/null || die "$tool not on PATH (source CCP4 setup)"
done
(( SKIP_INTEGRATE )) || [[ -x $PL ]] || die "no ProcessingLab binary at $PL"
[[ -f $REF ]] || die "no reference model at $REF"
for f in $FREE; do
  [[ -f $DATA/merge/$f.mtz ]] || die "missing shared free set $DATA/merge/$f.mtz"
done
for a in $arms; do
  case $a in
    xds)  [[ -f $XDS_HKL ]] || die "no XDS_ASCII.HKL at $XDS_HKL" ;;
    pl2d|pl3d)
      (( SKIP_INTEGRATE )) || [[ -f $TEMPLATE ]] || die "no PL deck at $TEMPLATE"
      (( SKIP_INTEGRATE )) || [[ -f $IMAGE ]]    || die "no images at $IMAGE" ;;
    *) die "unknown arm '$a' (want xds, pl2d or pl3d)" ;;
  esac
done
# A full sweep writes a ~1 GiB profile_fit.csv per PL arm on top of the
# MTZs; section 18.6 of the paired plan records a run that filled the disk
# and aborted three tests.
avail=$(df -g $OUT:h 2>/dev/null | awk 'NR==2{print $4}')
[[ -z $avail ]] || (( avail >= 10 )) || \
  log "WARNING: only ${avail} GiB free on $(dirname $OUT); a full sweep needs ~10"

mkdir -p $OUT
log "output -> $OUT   arms=(${arms}) frames=1-$LAST cutoffs=(${cuts})"

# ---- 1. integrate -----------------------------------------------------
# The two PL arms differ in ONE line of the deck. Everything else -- cell,
# matrix, REFINE list, WIDTHNORM, SCALE, OUTLIER, FINDSPOTS -- is the
# shipped configuration, copied from the template rather than retyped.
pl_deck() {  # $1 = arm, $2 = deck path
  local extra=""
  [[ $1 == pl3d ]] && extra="PROFILE 3D"
  sed -e "s|^PROCESS 1 TO 2400|PROCESS 1 TO $LAST|" \
      -e "s|^PROFILE WIDTHNORM ON|PROFILE WIDTHNORM ON${extra:+\\
$extra}|" \
      $TEMPLATE > $2
}

integrate_pl() {  # $1 = arm
  local arm=$1
  local d=$OUT/$arm
  if [[ -f $d/DONE ]]; then log "$arm: already integrated, skipping"; return 0; fi
  rm -rf $d; mkdir -p $d
  pl_deck $arm $d/full.in
  log "$arm: integrating 1-$LAST ($(grep -c . $d/full.in) deck lines)"
  ( cd $d && /usr/bin/time -l $PL < full.in > full.log 2> time.txt ) || \
    { log "$arm: PL exited nonzero -- see $d/full.log"; return 1; }
  # PL writes correct.mtz from the CORRECT step; fall back to process.mtz.
  if   [[ -f $d/correct.mtz ]]; then ln -sf correct.mtz $d/merge_in.mtz
  elif [[ -f $d/process.mtz ]]; then ln -sf process.mtz $d/merge_in.mtz
  else log "$arm: no MTZ produced"; return 1; fi
  grep -aoE "preds=[0-9]+ integrated=[0-9]+" $d/full.log | tail -1 > $d/counts.txt
  print -r -- "$(grep -oE '^ *[0-9.]+ real' $d/time.txt)" >> $d/counts.txt
  # Regenerable and about 1 GiB; keep the disk usable for the merges.
  rm -f $d/profile_fit.csv
  touch $d/DONE
  log "$arm: done -- $(cat $d/counts.txt | tr '\n' ' ')"
}

stage_xds() {
  local d=$OUT/xds
  mkdir -p $d
  [[ -f $d/merge_in.mtz ]] && { log "xds: already staged"; return 0; }
  log "xds: converting XDS_ASCII.HKL via pointless"
  ( cd $d && pointless -c XDSIN $XDS_HKL HKLOUT xds_raw.mtz \
      > pointless_convert.log 2>&1 ) || \
    { log "xds: pointless XDSIN failed -- see $d/pointless_convert.log"; return 1; }
  ln -sf xds_raw.mtz $d/merge_in.mtz
}

if (( ! SKIP_INTEGRATE )); then
  for a in $arms; do
    case $a in
      xds)  stage_xds || die "xds staging failed" ;;
      pl2d|pl3d) integrate_pl $a || die "$a integration failed" ;;
    esac
  done
else
  log "skipping integration (-s)"
fi

# ---- 2. merge ---------------------------------------------------------
# Identical for every arm: symmetry decided by pointless, scaling and
# merging by aimless in COMBINE mode, which takes summation where counting
# statistics are good and profile where they are not.
merge_arm() {  # $1 = arm, $2 = dmin
  local arm=$1
  local dmin=$2
  local src=$OUT/$arm/merge_in.mtz
  local m=$OUT/merge/$arm
  local r=$m/r${dmin//./}
  [[ -f $src ]] || { log "$arm: no $src, skipping merge"; return 1; }
  mkdir -p $r
  if [[ ! -f $m/pointless.mtz ]]; then
    mkdir -p $m
    log "$arm: pointless"
    local psel="SETTING SYMMETRY-BASED"
    [[ -n $SG ]] && psel="CHOOSE SPACEGROUP $SG"$'\n'"$psel"
    ( cd $m && pointless HKLIN $src HKLOUT pointless.mtz > pointless.log 2>&1 \
        <<< $psel ) || \
      { log "$arm: pointless failed -- see $m/pointless.log"; return 1; }
  fi
  if [[ -f $r/scaled.mtz ]]; then log "$arm/$dmin: already merged"; return 0; fi
  log "$arm: aimless at $dmin A"
  cat > $r/aimless.in <<EOF
RESOLUTION HIGH $dmin
INTENSITIES COMBINE
ANOMALOUS OFF
EOF
  ( cd $r && aimless HKLIN $m/pointless.mtz HKLOUT scaled.mtz \
      < aimless.in > aimless.log 2>&1 ) || \
    { log "$arm/$dmin: aimless failed -- see $r/aimless.log"; return 1; }
}

for a in $arms; do
  for c in $cuts; do
    merge_arm $a $c || log "merge failed for $a at $c (continuing)"
  done
done

# ---- 3. refine --------------------------------------------------------
# Four free sets, shared across arms, so a difference cannot be one lucky
# partition. One reference model, one protocol.
refine_arm() {  # $1 = arm, $2 = dmin
  local arm=$1
  local dmin=$2
  local r=$OUT/merge/$arm/r${dmin//./}
  [[ -f $r/scaled.mtz ]] || return 1
  for f in $FREE; do
    local o=$OUT/dimple/${arm}_r${dmin//./}_$f
    [[ -f $o/final.pdb ]] && continue
    mkdir -p $o
    log "$arm/$dmin: dimple $f"
    dimple $r/scaled.mtz $REF $o -R $DATA/merge/$f.mtz \
      > $o/dimple.log 2>&1 || log "  dimple failed for $arm $dmin $f"
  done
}

for a in $arms; do
  for c in $cuts; do
    refine_arm $a $c || log "refine skipped for $a at $c"
  done
done

# ---- 4. report --------------------------------------------------------
log "collecting"
REPORT=$OUT/REPORT.md
python3 -I $REPO/tools/h2h_profile3d_report.py \
  --out "$OUT" --arms "$ARMS" --cuts "$CUTS" --last "$LAST" \
  --free "${(j:,:)FREE}" > $REPORT || die "report generation failed"
cat $REPORT
log "report written to $REPORT"
