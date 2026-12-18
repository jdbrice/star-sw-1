// fttStripRoundTrip.C -- the invariant the sTGC strip-geometry refactor has to
// preserve: reconstruction (strip -> position) and the slow simulation
// (position -> strip) must be exact inverses, or simulated hits land somewhere
// their own truth is not.
//
// Both makers now go through StFttDb, so this exercises the pair they call:
//   reco:  StFttDb::stripCenter( row, strip, orientation, centre )
//   sim :  StFttDb::stripFromLocal( row, orientation, coord, strip, offset )
// over every strip of every row, at three sub-strip probes each, and also
// reports the constant offset the old analytic (strip-0.5)*stripPitch form was
// missing. No database and no input file: the strip tables are compiled in, so
// this runs anywhere the libraries build.
//
//   root4star -l -b -q StRoot/StFttDbMaker/macro/fttStripRoundTrip.C
//
// CINT: fixed-size arrays, unique loop-variable names, no local std::map.
void loadLibsRT()
{
    gROOT->LoadMacro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    loadSharedLibraries();
    gSystem->Load("StFttDbMaker");
}

void fttStripRoundTrip()
{
    loadLibsRT();

    StFttDb *db = new StFttDb("fttDb");
    db->initStripGeometry();

    // orientation codes, rows they live on, and how many strips each row has.
    // kFttHorizontal=0 kFttVertical=1 kFttDiagonalH=2 kFttDiagonalV=3 are not
    // visible to CINT from the header, so they are spelled out here.
    const int nCase = 4;
    int   caseOri[4] = { 0, 1, 2, 3 };
    const char *caseName[4] = { "Horizontal", "Vertical", "DiagonalH", "DiagonalV" };
    // H/V strips are mapped on rows 0-2, the diagonals on row 3.
    int   caseRowLo[4] = { 0, 0, 3, 3 };
    int   caseRowHi[4] = { 2, 2, 3, 3 };
    int   caseMax[4]   = { 167, 167, 152, 152 };

    // three probes inside each strip: just inside each edge, and the centre
    const int nProbe = 3;
    double probeFrac[3] = { -0.45, 0.0, 0.45 };

    int    nTested = 0, nFail = 0;
    double worst = 0.0;
    double offXY = -1e9, offDiag = -1e9;

    int nStrips = 0;
    for ( int ic = 0; ic < nCase; ic++ ) {
      for ( int ir = caseRowLo[ic]; ir <= caseRowHi[ic]; ir++ ) {
        for ( int is = 0; is < caseMax[ic]; is++ ) {
            double centre = 0;
            if ( !db->stripCenter( ir, is, caseOri[ic], centre ) ) continue;
            nStrips++;

            // the constant the analytic form was missing, from the first strip
            // of each family
            if ( 0 == is ) {
                double analytic = ( is - 0.5 ) * StFttDb::stripPitch;
                if ( ic < 2 ) offXY   = centre - analytic;
                else          offDiag = centre - analytic;
            }

            for ( int ip = 0; ip < nProbe; ip++ ) {
                double probe = centre + probeFrac[ip] * StFttDb::stripPitch;
                int    back  = -1;
                double off   = 0;
                nTested++;
                if ( !db->stripFromLocal( ir, caseOri[ic], probe, back, off ) ) {
                    printf("  FAIL %-10s row %d strip %3d probe %+.3f: no strip returned\n",
                           caseName[ic], ir, is, probeFrac[ip]);
                    nFail++;
                    continue;
                }
                if ( back != is ) {
                    printf("  FAIL %-10s row %d strip %3d probe %+.3f -> strip %3d\n",
                           caseName[ic], ir, is, probeFrac[ip], back);
                    nFail++;
                    continue;
                }
                // and the centre itself must come back to the digit
                double centreBack = 0;
                db->stripCenter( ir, back, caseOri[ic], centreBack );
                double dev = fabs( centreBack - centre );
                if ( dev > worst ) worst = dev;
            }
        }
      }
    }

    printf("\n=== fttStripRoundTrip ===\n");
    printf("  strips mapped     : %d\n", nStrips);
    printf("  probes            : %d\n", nTested);
    printf("  mismatches        : %d\n", nFail);
    printf("  worst |dCentre|   : %.3e mm\n", worst);
    printf("  strip-map offset  : XY %.4f mm, diagonal %.4f mm (over the analytic form)\n",
           offXY, offDiag);
    printf("  %s\n", (0 == nFail) ? "PASS" : "FAILED");
}
