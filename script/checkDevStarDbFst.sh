#!/bin/zsh
# checkDevStarDbFst.sh -- has $STAR DEV lost StarDb/Geometry/fst yet?
#
# #30 removed StarDb/Geometry/fst from star-sw main (merged 2026-12-03), so the
# four survey tables now live only in StRoot/StFstDbMaker/macro/fst and the
# database. But $STAR/StarDb is NOT populated from the repo's StarDb directory:
# StarDb/Geometry/stgc was deleted from main on 2026-11-06 and is STILL in DEV a
# month later, with a FRESH mtime, while mgr/reviewer_reminders.py (deleted
# 2026-11-11) is gone. Ordinary deletions propagate; StarDb's do not.
#
# Until the file goes, a Run 22 request still reads it: 2021-11-10 00:00:01 is
# LATER than the DB's 2021-10-15 00:00:01, and St_db_Maker takes the latest
# beginTime at or before the request from ANY source. Values are unaffected
# today (the file and the DB lane compose to the same placement), but the
# 2021-10-16 alignment lane is unreachable while the file wins.

D=$STAR/StarDb/Geometry/fst
echo "\$STAR = $STAR"
echo "release built: $(cat $STAR/RELEASE.date 2>/dev/null)"
echo

if [[ -d $D ]]; then
  n=$(ls $D 2>/dev/null | wc -l)
  echo "STILL PRESENT: $D  ($n files)"
  ls -la --time-style=long-iso $D
  echo
  echo "VERDICT: not yet removed -- Run 22 timestamps still read the FILE,"
  echo "         and the 2021-10-16 alignment lane stays unreachable."
  rc=1
else
  echo "GONE: $D does not exist"
  echo
  echo "VERDICT: removed. The database is now the only source for Geometry/fst."
  rc=0
fi

echo
echo "--- control: an ordinary deletion from 2026-11-11 (should be GONE) ---"
if [[ -e $STAR/mgr/reviewer_reminders.py ]]; then
  echo "  STILL THERE -- the release is stale in general, not just StarDb"
else
  echo "  gone, as expected (so repo deletions do propagate; StarDb is special)"
fi

echo
echo "--- the sibling case: StarDb/Geometry/stgc, deleted from main 2026-11-06 ---"
if [[ -d $STAR/StarDb/Geometry/stgc ]]; then
  echo "  STILL THERE ($(ls $STAR/StarDb/Geometry/stgc | wc -l) files) -- harmless:"
  echo "  StFttDb asks for Geometry/ftt, not Geometry/stgc, so these are never read."
else
  echo "  gone too"
fi

echo
echo "--- WHICH main HEAD IS THE RELEASE TREE FROM? ---"
# Do not use RELEASE.date: that is the BUILD time, which can be hours after the
# checkout. Use the mtimes instead, because every file under $STAR/StarDb
# carries, to the SECOND, the commit timestamp of the main HEAD it was taken
# from -- measured 2026-12-03: Geometry/fst and Geometry/gmt both at
# 2026-12-02 12:54:20 = b563a62424 (#47's merge), Geometry/stgc at
# 2026-12-01 14:06:06 = ba2ffb30db (#79's merge). gmt has not changed in years
# yet carries the newer stamp, so these are HEAD stamps applied across the
# tree, not per-file history and not the copy time.
#
# Two things follow. The newest stamp identifies the HEAD the release tree is
# from, so comparing it against a merge time says whether a deletion has even
# had a chance to propagate. And a directory whose stamp sits BEHIND its
# siblings is one the population step has stopped rewriting -- exactly how
# Geometry/stgc looks, and the signature to expect for Geometry/fst.
#
# #30 merged 2026-12-03 08:43:47 EST = 1796305427. If the newest stamp is
# EARLIER than that, the release tree predates the deletion and NOTHING can be
# concluded yet -- do not send the removal request on this evidence, the
# checkout date is an obvious rebuttal.
M30=1796305427   # = git log -1 --format=%ct 4fd007b963
newest=0
for d in $STAR/StarDb/Geometry/*(/); do
  t=$(stat -c %Y $d)
  [[ $t -gt $newest ]] && newest=$t
done
echo "  newest Geometry/* stamp: $(date -d @$newest '+%Y-%m-%d %H:%M:%S') = the main HEAD this tree is from"
for d in fst stgc; do
  if [[ -d $STAR/StarDb/Geometry/$d ]]; then
    t=$(stat -c %Y $STAR/StarDb/Geometry/$d)
    if [[ $t -lt $newest ]]; then
      echo "  Geometry/$d: BEHIND, at $(date -d @$t '+%Y-%m-%d %H:%M:%S') -- no longer rewritten, i.e. gone from the repo"
    else
      echo "  Geometry/$d: current -- still rewritten, so still in main at that HEAD"
    fi
  fi
done
if [[ $newest -lt $M30 ]]; then
  echo
  echo "  => TOO EARLY. The release tree predates #30's merge. Wait for the next one."
else
  echo
  echo "  => the release tree postdates #30's merge, so the verdict above is real evidence."
fi

echo
echo "--- what the DATABASE ALONE gives (MySQL only, no file sources) ---"
echo "  root4star -l -b -q 'StRoot/StFstDbMaker/macro/fstGeometryCheck.C(20220322,221026)'"
echo "  expect: all four tables at begin 2021-10-15 00:00:01,"
echo "          fstOnTpc t=(+0.14876,-0.31702,0), hssOnFst t=(-0.07750,+0.01600,0)"
exit $rc
