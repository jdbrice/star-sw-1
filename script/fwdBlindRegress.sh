#!/bin/zsh
# fwdBlindRegress.sh -- produce one arm of the forward-tracking regression test.
#
#   script/fwdBlindRegress.sh <tag> [nEvents] [MuDst]
#
#   script/fwdBlindRegress.sh mychange            # 60 events, a quick look
#   script/fwdBlindRegress.sh mychange 1000       # the whole file -- use this for a claim
#
# Then compare against the recorded baseline:
#
#   root4star -l -b -q 'script/fwdBlindRegress.C("blind_mychange.diag.root",
#     "/gpfs01/star/pwg_tasks/FwdCalib/akio/data/blind_base417.diag.root")'
#
# The baselines live on gpfs, not in the tree (generated data; see CLAUDE.md):
#   blind_base417.diag.root   mode 0, the WHOLE default MuDst  <- compare against this
#   blind_m0/m1/m2.diag.root  the 60-event time-cut arms, kept for the record
#
# THE DEFAULT MuDst HOLDS 417 EVENTS. Asking for 1000 gets 417 and the chain stops
# at EOF without saying so, so both are the same run. Check what you really got:
#   tr -d '\000' < blind_<tag>.log | grep -c "StFttClusterPointMaker made"
#
# WHY A SCRIPT. The configuration below is the regression test's definition, and
# it only means anything if it is byte-identical on both sides of a change. The
# one argument that must not vary is fttNoAdd=true: the FTT hits are found but
# never added, which is what makes the measured peak unbuyable with background.
# See script/fwdBlindRegress.C for the metric and the reasoning.
#
# Run from the TOP of the checkout.

set -e

TAG=${1:?usage: fwdBlindRegress.sh <tag> [nEvents] [MuDst]}
NEV=${2:-60}
MUDST=${3:-/star/data20/reco/production_pp500_2022/ReversedFullField/DEV_fwd_test2/2022/081/23081001/st_fwd_23081001_raw_0000002.MuDst.root}

if [[ ! -f fwd_lambda_gun.fzd && ! -d StRoot ]]; then
  echo "fwdBlindRegress.sh: run this from the top of the checkout" >&2
  exit 1
fi

OUT=blind_${TAG}.diag.root
LOG=blind_${TAG}.log

echo "fwdBlindRegress: tag=$TAG  nEvents=$NEV"
echo "                 MuDst=$MUDST"
echo "                 -> $OUT, $LOG"

# The fixed configuration. Deviating from this invalidates the comparison.
#   arg 12 fttTimeCutMode = 0   per-VMM DB windows: the physics window, and the
#                               configuration production uses
#   arg 18 fttNoAdd       = true   hits FOUND, never ADDED -- the whole point
#   arg 20 useDbGeometry  = true
root4star -l -b -q \
  "StRoot/StFwdTrackMaker/macro/mudst/fwd_afterburner_db_debug.C(\"$MUDST\",$NEV,0,0,\"\",false,false,false,false,1,false,0,true,450.,-40,100,-1,true,false,true,false)" \
  > $LOG 2>&1

# fwd_blind_diag.root is REWRITTEN by every chain run, so take the copy now.
# It is not fcstrk.root, which holds the FCS-track histograms and none of these.
if [[ ! -f fwd_blind_diag.root ]]; then
  echo "fwdBlindRegress: fwd_blind_diag.root was not produced -- see $LOG" >&2
  exit 1
fi
cp -p fwd_blind_diag.root $OUT
echo "fwdBlindRegress: saved $OUT"

# Confirm the arm really ran with the cut it claims, rather than trusting the
# argument list: a silent fallback to the default window would void the test.
tr -d '\000' < $LOG | grep -E "fttTimeCutMode:|per-VMM time anchors" | head -2 || true

# And say how many events there really were. The chain stops at EOF silently, so
# asking for more than the file holds looks exactly like a successful run.
NGOT=$(tr -d '\000' < $LOG | grep -c "StFttClusterPointMaker made" || true)
echo "fwdBlindRegress: events processed = $NGOT  (asked for $NEV)"
if [[ "$NGOT" -lt "$NEV" ]]; then
  echo "fwdBlindRegress: NOTE -- the MuDst ran out at $NGOT events, so that is the"
  echo "                 statistics you have. Compare only against a baseline with"
  echo "                 the same count."
fi

root4star -l -b -q "script/fwdBlindRegress.C(\"$OUT\")"
