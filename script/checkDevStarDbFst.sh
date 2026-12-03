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
echo "--- what the DATABASE ALONE gives (MySQL only, no file sources) ---"
echo "  root4star -l -b -q 'StRoot/StFstDbMaker/macro/fstGeometryCheck.C(20220322,221026)'"
echo "  expect: all four tables at begin 2021-10-15 00:00:01,"
echo "          fstOnTpc t=(+0.14876,-0.31702,0), hssOnFst t=(-0.07750,+0.01600,0)"
exit $rc
