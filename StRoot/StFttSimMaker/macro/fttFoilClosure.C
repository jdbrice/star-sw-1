// fttFoilClosure.C -- per-quadrant FTT gas-foil z closure.
//
// Point z minus the nearest g2t hit z, broken out by (quadrant, orientation).
// The two foils are 1.1682 cm apart and the planes 18 cm apart, so "nearest in
// z" resolves the foil unambiguously. A point on the WRONG foil shows up as a
// mean near +-1.1682, not as a widening.
void fttFoilClosure( const char* inFile, int nevents = 100 )
{
    TH1::AddDirectory( kFALSE );
    gRandom->SetSeed( 20261217 );

    TString _chain = "fzin sdt20211016 MakeEvent StEvent McEvent bigbig";
    gSystem->Load( "libStarRoot.so" );
    gROOT->LoadMacro( "bfc.C" );
    bfc( -1, _chain, inFile );
    gSystem->Load( "libStFttDbMaker.so" );
    gSystem->Load( "libStFttSimMaker.so" );
    gSystem->Load( "libStFttClusterMaker.so" );
    gSystem->Load( "libStFttClusterPointMaker.so" );
    chain->AddMaker( new StFttDbMaker() );
    chain->AddMaker( new StFttSlowSimMaker() );
    StFttClusterMaker* clu = new StFttClusterMaker();
    clu->SetTimeCut( 1 /*AcceptAll*/, -9999, 9999 );
    chain->AddMaker( clu );
    chain->AddMaker( new StFttClusterPointMaker() );
    if ( chain->Init() ) { printf("\nFATAL: chain Init failed\n"); return; }

    double zsum[4][4], zsq[4][4]; long zcnt[4][4], zclose[4][4];
    for ( int qa = 0; qa < 4; qa++ )
        for ( int oa = 0; oa < 4; oa++ ) { zsum[qa][oa]=0; zsq[qa][oa]=0; zcnt[qa][oa]=0; zclose[qa][oa]=0; }

    int nev = 0;
    while ( nev < nevents ) {
        if ( chain->Make() ) break;
        nev++;
        StEvent* ev = (StEvent*)chain->GetInputDS( "StEvent" );
        St_g2t_fts_hit* tg = (St_g2t_fts_hit*)chain->GetDataSet( "geant/g2t_stg_hit" );
        if ( !ev || !ev->fttCollection() || !tg ) { chain->Clear(); continue; }
        StFttCollection* fc = ev->fttCollection();

        for ( size_t ip = 0; ip < fc->points().size(); ip++ ) {
            StFttPoint* pp = fc->points()[ip];
            if ( !pp ) continue;
            int qd = (int)pp->quadrant();
            if ( qd < 0 || qd > 3 ) continue;
            int oo = -1;
            for ( int io = 0; io < 4; io++ ) if ( pp->cluster( io ) ) { oo = io; break; }
            if ( oo < 0 ) continue;
            double pz = pp->xyz().z();
            double bz = 1e9;
            for ( int ig = 0; ig < tg->GetNRows(); ig++ ) {
                g2t_fts_hit_st* gg = (g2t_fts_hit_st*)tg->At( ig );
                if ( !gg ) continue;
                double dd = pz - gg->x[2];
                if ( fabs(dd) < fabs(bz) ) bz = dd;
            }
            if ( fabs(bz) > 1e8 ) continue;
            zsum[qd][oo] += bz; zsq[qd][oo] += bz*bz; zcnt[qd][oo]++;
            if ( fabs(bz) < 0.05 ) zclose[qd][oo]++;
        }
        chain->Clear();
    }

    const char* qn[4] = { "A", "B", "C", "D" };
    const char* on[4] = { "Horizontal", "Vertical  ", "DiagonalH ", "DiagonalV " };
    printf( "\n==== FTT foil z closure: point z - nearest g2t z, %d events ====\n", nev );
    printf( "  quad  orientation    N      mean(cm)    rms(cm)   within 0.5mm\n" );
    long tot = 0, totClose = 0; double totSum = 0, totSq = 0;
    for ( int qb = 0; qb < 4; qb++ ) {
        for ( int ob = 0; ob < 4; ob++ ) {
            if ( zcnt[qb][ob] < 1 ) continue;
            double mn = zsum[qb][ob] / zcnt[qb][ob];
            double vr = zsq[qb][ob] / zcnt[qb][ob] - mn*mn;
            if ( vr < 0 ) vr = 0;
            printf( "   %s    %s  %6ld   %+9.4f  %8.4f   %6.2f %%\n",
                    qn[qb], on[ob], zcnt[qb][ob], mn, sqrt(vr),
                    100.0 * zclose[qb][ob] / zcnt[qb][ob] );
            tot += zcnt[qb][ob]; totClose += zclose[qb][ob];
            totSum += zsum[qb][ob]; totSq += zsq[qb][ob];
        }
    }
    if ( tot > 0 ) {
        double mnA = totSum / tot;
        double vrA = totSq / tot - mnA*mnA; if ( vrA < 0 ) vrA = 0;
        printf( "  ------------------------------------------------------------\n" );
        printf( "   ALL             %6ld   %+9.4f  %8.4f   %6.2f %%\n",
                tot, mnA, sqrt(vrA), 100.0 * totClose / tot );
        printf( "  reference (6679c318b7, before the foil term): +0.0005 +- 0.5569, 0.00%%\n" );
        printf( "  reference (6679c318b7, after):                -0.0015 +- 0.0099, 99.89%%\n" );
    }
    printf( "\n" );
}
