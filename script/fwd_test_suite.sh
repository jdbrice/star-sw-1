#!/bin/bash
#
# fwd_test_suite.sh -- run the forward chain over the configurations we actually
# care about, and print one table.
#
# WHY A SUITE.  We have run these tests many times by hand -- MC electron gun,
# pythia DY, real-data ZF and fwd stream, slow sim and fast sim, planar and
# space points -- and each time the knobs were set by editing a macro, which is
# how a run ends up measuring something other than what you think.  This names
# every configuration once, runs it the same way every time, and reports the
# same numbers, so a change in a number means a change in the code.
#
# It is NOT a physics comparison. It answers "does this configuration still run,
# and are its counts the same as last time". For the tracking verdict use
# script/fwdBlindRegress.{sh,C}, whose metric cannot be bought with background
# (see the baseline: 27.4 sigma, 8/8, dx +0.047, dy +0.000 on 417 events).
#
# Usage:
#   bash script/fwd_test_suite.sh                 # every wired case, 20 events
#   bash script/fwd_test_suite.sh -n 200          # more events
#   bash script/fwd_test_suite.sh -c ele-slow-sp  # one case
#   bash script/fwd_test_suite.sh -l              # list the cases and exit
#
# Run it from a directory that has .$STAR_HOST_SYS and StRoot symlinked from the
# build you want to test -- the integration bench, normally. -o puts the output
# somewhere other than ./fwdsuite_<date>.
#
set -u

NEV=20
OUTROOT=""
ONECASE=""
LISTONLY=0
SIMC=""

while [ $# -gt 0 ]; do
    case "$1" in
        -n) NEV="$2"; shift 2 ;;
        -o) OUTROOT="$2"; shift 2 ;;
        -c) ONECASE="$2"; shift 2 ;;
        -l) LISTONLY=1; shift ;;
        -m) SIMC="$2"; shift 2 ;;
        -h|--help) sed -n '2,32p' "$0"; exit 0 ;;
        *) echo "fwd_test_suite.sh: unknown argument '$1'" >&2; exit 2 ;;
    esac
done

# ---------------------------------------------------------------- the inputs
GPFS=/gpfs01/star/pwg_tasks/FwdCalib/akio
ELE=$GPFS/data/ele45.dev2022sm.vz0.run1.fzd
DY=$GPFS/pythia/pythia.dybg.vz40/fzd/pythia.dybg.vz40.run10699.fzd
# Run-22 post-strip-frame-fix ALIGNED lane, and the cache built from it.
SDT_R22=sdt20211112.000004
CACHE_R22=$GPFS/fGeom/fGeom.dev2022sm.misalign1.sdt20211112.000004.root
# The DY sample's own generation log names dev2022 and sdt20211016, the UNALIGNED
# lane -- and that lane CANNOT BE RECONSTRUCTED AT ALL once the FST slow sim is
# in the chain. MEASURED 2026-12-07:
#     StDbSql::QueryDb(table,time) fstPedNoise has No data for query
#     No relevant entry found in 'Calibrations/fst/fstPedNoise' table.
#         StFstDb object will not be created
#     *** StFstDbMaker::Make() == StFATAL(4) ***
# and the event loop stops on event 0 with rc=0, so it looks like success.
# Calibrations/fst/fstPedNoise simply does not reach back to 2021-10-16.
#
# This is also why sim.C's OLD default lane was harmless until now: the old
# default path was GEANT-direct and never loaded fstDb at all. The moment the
# slow sim becomes the default, sdt20211016 stops being merely "unaligned" and
# becomes unusable.
#
# So DY reconstructs on the Run-22 aligned lane, with the cache built for it.
# That IS a lane/sample mismatch and it is recorded here rather than hidden:
# acceptable for a code-health run, not for a physics number. Fixing it properly
# means regenerating DY on a lane the FST tables cover.
SDT_DY=$SDT_R22
CACHE_DY=$CACHE_R22
AGML="dev2022sm agml usexgeom"

# ---------------------------------------------------------------- the cases
# name|input|SimLevel|UseSpacePoints|UseCachedGeom|sdt|cache|agml
CASES="
ele-slow-sp|$ELE|0|1|1|$SDT_R22|$CACHE_R22|
ele-slow-planar|$ELE|0|0|1|$SDT_R22|$CACHE_R22|
ele-fast-sp|$ELE|1|1|1|$SDT_R22|$CACHE_R22|
ele-fast-planar|$ELE|1|0|1|$SDT_R22|$CACHE_R22|
ele-geant-sp|$ELE|2|1|1|$SDT_R22|$CACHE_R22|
ele-slow-agml|$ELE|0|1|0|$SDT_R22||$AGML
dy-slow-sp|$DY|0|1|1|$SDT_DY|$CACHE_DY|
dy-slow-planar|$DY|0|0|1|$SDT_DY|$CACHE_DY|
"
# NOT WIRED YET -- the real-data half, which goes through
# macro/mudst/fwd_afterburner_db.C rather than sim.C:
#   fwd-sp / fwd-planar   st_fwd_23081001_raw_0000002.MuDst.root, the file the
#                         blind regression baseline was measured on, under
#                         /star/data2[0-3]/reco/production_pp500_2022/
#                         ReversedFullField/DEV_fwd_test2/2022/081/<run>/
#   zf-sp  / zf-planar    the zero-field low-luminosity alignment sample, driven
#                         by zeroFieldAlignment_2022_DEV_mudst.txt (see
#                         script/submit_fttcal.pl's zf2022 shortcut).  A ZF file
#                         is 5-6 GB, so read it IN PLACE, never copy it.
# Both need the afterburner's tier-1 entry point, which is the next deliverable.

if [ "$LISTONLY" = 1 ]; then
    printf '%-18s %-6s %-6s %-6s %s\n' CASE SIMLVL MEAS GEOM INPUT
    echo "$CASES" | grep -v '^$' | while IFS='|' read -r nm in sl sp uc sdt cache agml; do
        lvl=slow; [ "$sl" = 1 ] && lvl=fast; [ "$sl" = 2 ] && lvl=geant
        meas=space; [ "$sp" = 0 ] && meas=planar
        geo=cache; [ "$uc" = 0 ] && geo=AGML
        printf '%-18s %-6s %-6s %-6s %s\n' "$nm" "$lvl" "$meas" "$geo" "$(basename $in)"
    done
    exit 0
fi

# ---------------------------------------------------------------- preflight
if [ ! -e ".$STAR_HOST_SYS" ]; then
    echo "fwd_test_suite.sh: no .$STAR_HOST_SYS here -- symlink the build you" >&2
    echo "  want to test into this directory first, with StRoot beside it." >&2
    exit 2
fi
if [ -z "$SIMC" ]; then
    for c in ./StRoot/StFwdTrackMaker/macro/sim/sim.C \
             /star/u/akio/fcstrk11/star-sw-fwd/StRoot/StFwdTrackMaker/macro/sim/sim.C; do
        [ -f "$c" ] && { SIMC=$(readlink -f "$c"); break; }
    done
fi
if [ -z "$SIMC" ] || [ ! -f "$SIMC" ]; then
    echo "fwd_test_suite.sh: cannot find sim.C -- pass it with -m" >&2; exit 2
fi
# A sim.C without the SimLevel knob is a DIFFERENT macro, and runcase.C would
# set globals that do not exist in it: CINT invents them, sim() ignores them,
# and every case silently runs that macro's own defaults while this table claims
# otherwise.  That happened on 2026-12-07 -- ./StRoot resolves through the
# bench's symlink to the macro as it is on the merged branches, not to the copy
# being developed -- and all 8 cases reported LOAD FAILURE for a configuration
# none of them had actually been given.  Refuse instead.
if ! grep -q 'int SimLevel' "$SIMC"; then
    echo "fwd_test_suite.sh: $SIMC has no SimLevel knob." >&2
    echo "  That macro predates this suite, so the cases below could not be set" >&2
    echo "  and the table would describe a run that did not happen.  Point -m at" >&2
    echo "  the sim.C you mean to test." >&2
    exit 2
fi
# the MuDst metrics reader, beside this script
METRICS=""
for m in "$(dirname "$0")/fwdSuiteMetrics.C" \
         /star/u/akio/fcstrk11/star-sw-fwd/script/fwdSuiteMetrics.C; do
    [ -f "$m" ] && { METRICS=$(readlink -f "$m"); break; }
done
[ -n "$METRICS" ] || echo "fwd_test_suite.sh: no fwdSuiteMetrics.C found; chi2 columns will be blank" >&2

[ -n "$OUTROOT" ] || OUTROOT="$PWD/fwdsuite_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$OUTROOT" || exit 2

echo "== suite  $OUTROOT"
echo "== sim.C  $SIMC"
echo "== events $NEV per case"
echo

# The provenance goes IN the summary, not just on the terminal: a table whose
# macro and build are not recorded beside it cannot be compared with a later one.
SUMMARY="$OUTROOT/summary.txt"
{
  echo "# fwd_test_suite.sh  $(date '+%Y-%m-%d %H:%M:%S %Z')"
  echo "# host     $(hostname)"
  echo "# rundir   $PWD"
  echo "# build    $(readlink -f .$STAR_HOST_SYS)"
  echo "# sim.C    $SIMC"
  echo "# events   $NEV per case"
  if [ -f "$(dirname "$(readlink -f .$STAR_HOST_SYS)")/INTEGRATION.txt" ]; then
    echo "# bench    $(grep -m1 '^base' "$(dirname "$(readlink -f .$STAR_HOST_SYS)")/INTEGRATION.txt")"
    echo "#          $(grep -m1 '^result' "$(dirname "$(readlink -f .$STAR_HOST_SYS)")/INTEGRATION.txt")"
  fi
  echo "#"
} > "$SUMMARY"
printf '%-18s %5s %6s %6s %6s %6s %5s %8s %6s %s\n' \
       CASE EXIT EVTS FSTRAW FTTRAW TRKS NCHI2 MEANCHI2 SECS VERDICT | tee -a "$SUMMARY"

echo "$CASES" | grep -v '^$' | while IFS='|' read -r nm in sl sp uc sdt cache agml; do
    [ -n "$ONECASE" ] && [ "$nm" != "$ONECASE" ] && continue
    d="$OUTROOT/$nm"; mkdir -p "$d"
    # the build has to be reachable from the case directory too
    ln -sfn "$PWD/.$STAR_HOST_SYS" "$d/.$STAR_HOST_SYS"
    [ -e StRoot ] && ln -sfn "$(readlink -f StRoot)" "$d/StRoot"

    if [ ! -f "$in" ]; then
        printf '%-18s %6s %7s %7s %7s %7s %8s %s\n' "$nm" - - - - - - "INPUT MISSING: $in" | tee -a "$SUMMARY"
        continue
    fi

    # The LoadMacro-then-set route, which is the only way to reach the toggles
    # that are not arguments of sim().
    cat > "$d/runcase.C" <<MACRO_EOF
void runcase() {
    gROOT->LoadMacro("$SIMC");
    SimLevel        = $sl;
    UseSpacePoints  = $sp;
    UseCachedGeom   = $uc;
    RunPicoDstMaker = false;   // SIGSEGVs on run=1/year=1999, see sim.C
    _sdt            = "$sdt";
    _geomCache      = "$cache";
    _geom           = "$agml";
    sim("$in", $NEV);
}
MACRO_EOF

    t0=$(date +%s)
    ( cd "$d" && root4star -l -b -q "runcase.C" > run.raw 2>&1 )
    rc=$?
    t1=$(date +%s)
    # root4star logs carry NUL bytes, so clean the FILE -- never pipe root4star
    # into tr, or $? is tr's and a SIGSEGV reads as success.
    tr -d '\000' < "$d/run.raw" > "$d/run.log"

    ev=$(grep -c 'END EVENT' "$d/run.log")
    fst=$(awk '/g2t hits ->/{for(i=1;i<=NF;i++) if($i=="->"){s+=$(i+1)}} END{print s+0}' "$d/run.log")
    ftt=$(awk '/StFttSlowSimMaker made/{for(i=1;i<=NF;i++) if($i=="made"){s+=$(i+1)}} END{print s+0}' "$d/run.log")
    trk=$(awk '/Adding [0-9]+ StMuFwdTracks/{for(i=1;i<=NF;i++) if($i=="Adding"){s+=$(i+1)}} END{print s+0}' "$d/run.log")

    verdict=ok
    [ "$rc" != 0 ] && verdict="FAILED rc=$rc"
    [ "$rc" = 139 ] && verdict="SEGV"
    [ "$rc" = 0 ] && [ "$ev" = 0 ] && verdict="RAN BUT PROCESSED NOTHING"
    grep -qE 'BFC:FATAL|Load Error|undefined symbol' "$d/run.log" && verdict="LOAD FAILURE"
    grep -q 'sim.C: FATAL' "$d/run.log" && verdict="REFUSED BY sim.C (see run.log)"

    # The counts above cannot tell planar mode from space points -- the
    # measurement type changes the FIT, not the hit finding, so FSTRAW/FTTRAW/
    # TRKS come out identical either way.  chi2 from the MuDst is what moves:
    # MEASURED 12-07 on ele-slow, 20 events, same 24 tracks and the same type
    # split both ways, but nchi2 20 -> 8 and mean chi2 3.885 -> 0.406.  Without
    # these two columns a planar row and a space-point row are indistinguishable
    # and the table would imply they agree.
    nchi2=-; meanchi2=-
    mudst=$(ls "$d"/*.MuDst.root 2>/dev/null | head -1)
    if [ -n "$mudst" ] && [ -n "$METRICS" ] && [ "$rc" = 0 ]; then
        ( cd "$d" && root4star -l -b -q "$METRICS(\"$mudst\")" > metrics.raw 2>&1 )
        tr -d '\000' < "$d/metrics.raw" > "$d/metrics.log"
        line=$(grep -m1 '^FWDMETRICS' "$d/metrics.log")
        if [ -n "$line" ]; then
            # Parse key=value FIELDS, not with a greedy regex: "meanchi2="
            # CONTAINS "nchi2=", so sed -n 's/.*nchi2=\([0-9]*\).*/\1/p'
            # silently returns the integer part of the MEAN.  That is how the
            # 12-07 table came out with nchi2=3 beside meanchi2=3.8851 and
            # nchi2=0 beside 0.4064 -- both the mean, twice, and plausible
            # enough to read past.
            nchi2=$(echo "$line" | awk '{for(i=1;i<=NF;i++){n=split($i,a,"="); if(n==2&&a[1]=="nchi2") print a[2]}}')
            meanchi2=$(echo "$line" | awk '{for(i=1;i<=NF;i++){n=split($i,a,"="); if(n==2&&a[1]=="meanchi2") print a[2]}}')
            [ -n "$nchi2" ] || nchi2=ERR
            [ -n "$meanchi2" ] || meanchi2=ERR
        else
            nchi2=ERR; meanchi2=ERR
        fi
    fi

    printf '%-18s %5s %6s %6s %6s %6s %5s %8s %6s %s\n' \
           "$nm" "$rc" "$ev" "$fst" "$ftt" "$trk" "$nchi2" "$meanchi2" "$((t1-t0))" "$verdict" | tee -a "$SUMMARY"
done

echo
echo "== table: $SUMMARY"
echo "== each case kept its own run.log and runcase.C, so any number here can be"
echo "   traced back to the exact configuration that produced it."
