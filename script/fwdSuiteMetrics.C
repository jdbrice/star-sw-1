// fwdSuiteMetrics.C -- the numbers script/fwd_test_suite.sh compares between
// configurations, read from the MuDst rather than scraped out of a log.
//
// WHY THIS EXISTS.  The suite's first table gave planar mode and space points
// byte-identical counts (54 FST raw hits, 605 FTT raw hits, 24 tracks on 20
// events), which is what you expect -- the measurement type changes the FIT,
// not the hit finding -- but it is ALSO what you would see if the planar flag
// never took effect at all.  TrackFitter's own "measurement mode" LOG_INFO does
// not reach the log (the string is in the library and setup() demonstrably runs,
// since ROOT's TGeoManager::Import from the next line does appear), so the log
// cannot settle it.  chi2 can: if the two modes give the same chi2 to the digit,
// the flag did nothing.
//
// Usage:  root4star -l -b -q 'fwdSuiteMetrics.C("x.MuDst.root")'
void fwdSuiteMetrics( const char *mudst = "" )
{
    if ( !mudst || !mudst[0] ){ cout << "fwdSuiteMetrics: give me a MuDst" << endl; return; }

    // The load order is the whole battle, and hand-rolling it is a losing game:
    // StMuDSTMaker pulls in StKinkBase (StStrangeMuDstMaker) and StEmcGeom
    // (StEmcUtil) and more, and each missing one fails as
    //     dlopen error: ... undefined symbol: ...
    // after which every number below is zero while the macro still "succeeds".
    // STAR ships the correct list; use it, exactly as fwd_afterburner_db.C does.
    gSystem->Load("libStarClassLibrary.so");
    gSystem->Load("libStarRoot.so");
    gROOT->LoadMacro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    loadSharedLibraries();

    StMuDstMaker *mk = new StMuDstMaker( 0, 0, "", mudst, "", 1 );
    mk->SetStatus("*",0);
    mk->SetStatus("MuEvent",1);
    mk->SetStatus("FwdTrack*",1);
    mk->Init();

    int   nev = 0, ntrk = 0;
    int   nByType[8];
    for ( int it = 0; it < 8; it++ ) nByType[it] = 0;
    double sumChi2 = 0.0, sumChi2Sq = 0.0;
    int    nChi2 = 0;
    double maxChi2 = 0.0;

    while ( mk->Make() == kStOK ){
        StMuDst *mu = mk->muDst();
        if ( !mu ) break;
        StMuFwdTrackCollection *coll = mu->muFwdTrackCollection();
        if ( !coll ) { nev++; continue; }
        nev++;
        for ( size_t itrack = 0; itrack < coll->numberOfFwdTracks(); itrack++ ){
            StMuFwdTrack *tr = coll->getFwdTrack( itrack );
            if ( !tr ) continue;
            ntrk++;
            int tt = tr->trackType();
            if ( tt >= 0 && tt < 8 ) nByType[tt]++;
            double c2 = tr->chi2();
            // a non-converged fit is stored as a negative or absurd chi2; count
            // it, but keep it out of the mean, or one failure sets the mean
            if ( c2 > 0 && c2 < 1e6 ){
                sumChi2   += c2;
                sumChi2Sq += c2 * c2;
                nChi2++;
                if ( c2 > maxChi2 ) maxChi2 = c2;
            }
        }
    }

    double meanChi2 = ( nChi2 > 0 ) ? sumChi2 / nChi2 : 0.0;
    double rmsChi2  = 0.0;
    if ( nChi2 > 1 ){
        double var = sumChi2Sq / nChi2 - meanChi2 * meanChi2;
        rmsChi2 = ( var > 0 ) ? sqrt( var ) : 0.0;
    }

    // one machine-readable line, so the suite can put it in the table
    cout << "FWDMETRICS"
         << " events="   << nev
         << " tracks="   << ntrk
         << " nchi2="    << nChi2
         << " meanchi2=" << Form("%.4f", meanChi2)
         << " rmschi2="  << Form("%.4f", rmsChi2)
         << " maxchi2="  << Form("%.2f", maxChi2);
    for ( int it2 = 0; it2 < 8; it2++ )
        if ( nByType[it2] > 0 ) cout << " type" << it2 << "=" << nByType[it2];
    cout << endl;
}
