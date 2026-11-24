// fttStripEdgesAB.C -- exhaustive A/B of StFttDb::stripEdges() against the
// pre-delegation body of hardwareMap().
//
// WHY. The delegation commit removes 57 lines from hardwareMap() and calls
// stripEdges() instead. The two bodies are character-identical, and a
// production-data A/B (script/fttStripMapDump.C, 1.79 M raw hits) already shows
// the two builds agree bit for bit -- but data only exercises the strips that
// fired. This closes the rest of the input domain by calling BOTH paths in one
// process over every (row, strip, orientation) triple, including the ones no
// channel maps to, where the -1 defaults and the LOG_ERRORs are the behaviour
// under test.
//
// It needs a temporary StFttDb::stripEdgesLegacy() holding the deleted block
// verbatim. That method is NOT committed -- this macro only runs against a
// build that has it, and says so rather than guessing if it does not.
//
// Note: a bare `new StFttDb()` has EMPTY strip maps. The constructor calls
// resetGeometryToHardcoded(), which does not touch them -- StFttDbMaker::Init()
// is what loads the five Row*.txt files, so the macro must do the same. (An
// earlier probe of mine failed exactly here and read as "stripEdges is broken".)
//
//   root4star -l -b -q script/fttStripEdgesAB.C
void loadLibsAB();

void fttStripEdgesAB()
{
    loadLibsAB();

    StFttDb *abDb = new StFttDb("fttDb");
    abDb->loadStripCenterFromFile( "StRoot/StFttDbMaker/Row1.txt" );
    abDb->loadStripEdgeFromFile(   "StRoot/StFttDbMaker/Row4_edge.txt" );
    abDb->loadStripCenterFromFile( "StRoot/StFttDbMaker/Row4.txt" );
    abDb->loadStripLengthFromFile( "StRoot/StFttDbMaker/Row1_StripLength.txt" );
    abDb->loadStripLengthFromFile( "StRoot/StFttDbMaker/Row2_StripLength.txt" );
    abDb->loadStripLengthFromFile( "StRoot/StFttDbMaker/Row3_StripLength.txt" );
    abDb->loadStripLengthFromFile( "StRoot/StFttDbMaker/Row4_StripLength.txt" );
    abDb->loadStripLengthFromFile( "StRoot/StFttDbMaker/Row5_StripLength.txt" );

    long nTry = 0, nDiff = 0, nMapped = 0, nUnmapped = 0;
    float firstBadRow = -1, firstBadStrip = -1, firstBadOri = -1;

    // the whole domain and then some: rows beyond 0..4 and strips beyond the
    // map are included on purpose, since that is where the two paths could
    // differ without any data ever showing it
    for (int abRow = -1; abRow <= 6; abRow++) {
        for (int abOri = 0; abOri <= 5; abOri++) {
            for (int abStrip = -1; abStrip <= 220; abStrip++) {
                float cN = -99, lN = -99, rN = -99, gN = -99;
                float cO = -99, lO = -99, rO = -99, gO = -99;
                abDb->stripEdges(      abRow, abStrip, (UChar_t)abOri, cN, lN, rN, gN );
                abDb->stripEdgesLegacy( abRow, abStrip, (UChar_t)abOri, cO, lO, rO, gO );
                nTry++;
                if (cN > 0) nMapped++; else nUnmapped++;
                // exact equality: these are copies of the same map values, so
                // anything but bit equality is a real difference
                if (cN != cO || lN != lO || rN != rO || gN != gO) {
                    nDiff++;
                    if (nDiff == 1) {
                        firstBadRow = abRow; firstBadStrip = abStrip; firstBadOri = abOri;
                        printf("DIFF row %d strip %d ori %d : new %.6f %.6f %.6f %.6f"
                               " / old %.6f %.6f %.6f %.6f\n",
                               abRow, abStrip, abOri, cN, lN, rN, gN, cO, lO, rO, gO);
                    }
                }
            }
        }
    }

    printf("\nfttStripEdgesAB: %ld (row,strip,orientation) triples tried\n", nTry);
    printf("  with a strip centre in the map : %ld\n", nMapped);
    printf("  outside the map (-1 defaults)  : %ld\n", nUnmapped);
    printf("  disagreements                  : %ld\n", nDiff);
    if (nDiff == 0)
        printf("\n  stripEdges() and the deleted hardwareMap() body agree on every\n"
               "  input in the domain. The delegation is a measured no-op.\n");
    else
        printf("\n  FIRST DISAGREEMENT at row %.0f strip %.0f orientation %.0f\n",
               firstBadRow, firstBadStrip, firstBadOri);
}

void loadLibsAB() {
    gSystem->Load("libStarClassLibrary.so");
    gSystem->Load("libStarRoot.so");
    gSystem->Load("St_base.so");      gSystem->Load("StUtilities.so");
    gSystem->Load("StChain.so");      gSystem->Load("libPhysics.so");
    gSystem->Load("StarClassLibrary");
    gSystem->Load("StEvent");         gSystem->Load("StFttDbMaker");
    gSystem->Load("StStarLogger.so");
}
