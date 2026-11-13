// fstBlindResid.C -- global-track vs FST-hit residuals from the BLIND record.
//
// Input: the fstBlind tree written by FwdTracker when TrackFitter:fstNoAdd is on,
// i.e. FST hits were FOUND near the projected state but NEVER fitted. Meaningful
// only when FST is not the seed source (TrackFinder:source=ftt or seq), because
// addFstHits() is skipped entirely under the default "fst" seeding.
//
//   root4star -l -b -q 'script/fstBlindResid.C("blind_fttseed10.diag.root", 0)'
//
// trackType: 0 Global (the default, and what "global vs FST hit" means),
// -1 for every type. CINT: fixed C arrays only, no local STL, unique loop names.

void fstBlindResid( const char *fname = "fwd_blind_diag.root", int wantType = 0 ){

    TFile *f = TFile::Open( fname );
    if ( !f || f->IsZombie() ){ printf( "cannot open %s\n", fname ); return; }
    TTree *t = (TTree*)f->Get( "fstBlind" );
    if ( !t ){ printf( "no fstBlind tree in %s -- was fstNoAdd on?\n", fname ); return; }

    Int_t   disk = 0, planeIdx = 0, trackType = 0, nSeed = 0;
    Float_t locR = 0, locPhi = 0, hitX = 0, hitY = 0, hitZ = 0;
    Float_t projX = 0, projY = 0, projZ = 0, pt = 0;
    t->SetBranchAddress( "disk",      &disk );
    t->SetBranchAddress( "planeIdx",  &planeIdx );
    t->SetBranchAddress( "trackType", &trackType );
    t->SetBranchAddress( "nSeed",     &nSeed );
    t->SetBranchAddress( "locR",      &locR );
    t->SetBranchAddress( "locPhi",    &locPhi );
    t->SetBranchAddress( "hitX",      &hitX );
    t->SetBranchAddress( "hitY",      &hitY );
    t->SetBranchAddress( "hitZ",      &hitZ );
    t->SetBranchAddress( "projX",     &projX );
    t->SetBranchAddress( "projY",     &projY );
    t->SetBranchAddress( "projZ",     &projZ );
    t->SetBranchAddress( "pt",        &pt );

    // dr and r*dphi per disk, plus dx,dy for the record
    TH1F *hDr[3]; TH1F *hRdp[3]; TH1F *hDx[3]; TH1F *hDy[3];
    for ( int id = 0; id < 3; id++ ){
        hDr [id] = new TH1F( Form("hDr%d", id),  Form("disk %d;r_{hit} - r_{proj} [cm];candidates", id), 160, -8, 8 );
        hRdp[id] = new TH1F( Form("hRdp%d", id), Form("disk %d;r#times#Delta#phi [cm];candidates", id), 160, -20, 20 );
        hDx [id] = new TH1F( Form("hDx%d", id),  Form("disk %d;dx [cm];candidates", id), 160, -20, 20 );
        hDy [id] = new TH1F( Form("hDy%d", id),  Form("disk %d;dy [cm];candidates", id), 160, -20, 20 );
    }
    TH1F *hNSeed = new TH1F( "hNSeed", "seed size of the blind track;hits on seed;entries", 20, 0, 20 );
    TH1F *hPt    = new TH1F( "hPt",    "blind track p_{T};p_{T} [GeV/c];entries", 50, 0, 5 );

    Long64_t n = t->GetEntries();
    Long64_t kept = 0;
    for ( Long64_t ie = 0; ie < n; ie++ ){
        t->GetEntry( ie );
        if ( wantType >= 0 && trackType != wantType ) continue;
        if ( disk < 0 || disk > 2 ) continue;
        double rh = sqrt( hitX*hitX + hitY*hitY );
        double rp = sqrt( projX*projX + projY*projY );
        double ph = atan2( hitY, hitX );
        double pp = atan2( projY, projX );
        double dph = ph - pp;
        while ( dph >  TMath::Pi() ) dph -= TMath::TwoPi();
        while ( dph < -TMath::Pi() ) dph += TMath::TwoPi();
        hDr [disk]->Fill( rh - rp );
        hRdp[disk]->Fill( rh * dph );
        hDx [disk]->Fill( hitX - projX );
        hDy [disk]->Fill( hitY - projY );
        hNSeed->Fill( nSeed );
        hPt->Fill( pt );
        kept++;
    }

    printf( "\n=== fstBlindResid: %s, trackType=%d\n", fname, wantType );
    printf( "    %lld of %lld records kept\n", kept, n );
    printf( "    seed size mean %.2f   pt mean %.3f GeV/c\n", hNSeed->GetMean(), hPt->GetMean() );
    printf( "\n    %-6s %8s   %18s   %18s\n", "disk", "entries", "dr  mean +- rms", "r*dphi mean +- rms" );
    for ( int jd = 0; jd < 3; jd++ ){
        printf( "    %-6d %8.0f   %8.3f %8.3f   %8.3f %8.3f\n", jd,
                hDr[jd]->GetEntries(),
                hDr[jd]->GetMean(),  hDr[jd]->GetRMS(),
                hRdp[jd]->GetMean(), hRdp[jd]->GetRMS() );
    }
    // A core number is what matters: the window is 0.7 rad / 8 cm on purpose, so
    // the full RMS is combinatorial. A gaus fit over a restricted range is NOT
    // usable here -- tried first, and it ran away on two of the three disks
    // (mu = +11 cm and -44 cm out of a +-2 cm fit range), because the
    // distribution under the core is close to flat. Truncated statistics
    // instead: mean and RMS of the entries inside a window, which cannot
    // diverge, with the count so the reader sees how much was kept.
    printf( "\n    truncated statistics (|dr| < 2 cm, |r*dphi| < 4 cm):\n" );
    for ( int kd = 0; kd < 3; kd++ ){
        if ( hDr[kd]->GetEntries() < 20 ) { printf( "    disk %d: too few\n", kd ); continue; }
        hDr [kd]->GetXaxis()->SetRangeUser( -2, 2 );
        hRdp[kd]->GetXaxis()->SetRangeUser( -4, 4 );
        printf( "    disk %d: dr  mean=%+7.4f rms=%6.4f cm (n=%.0f of %.0f)   r*dphi mean=%+7.4f rms=%6.4f cm (n=%.0f)\n",
                kd, hDr[kd]->GetMean(), hDr[kd]->GetRMS(),
                hDr[kd]->Integral(), hDr[kd]->GetEntries(),
                hRdp[kd]->GetMean(), hRdp[kd]->GetRMS(), hRdp[kd]->Integral() );
        hDr [kd]->GetXaxis()->UnZoom();
        hRdp[kd]->GetXaxis()->UnZoom();
    }

    // How the records split across track types, which says how much of the
    // sample is the Global (genuinely blind) one.
    printf( "\n    records by track type (0 Global 1 BLC 2 Primary 3 FwdVtx 4 BLCVtx 5 FCS):\n      " );
    int perType[6]; for ( int it = 0; it < 6; it++ ) perType[it] = 0;
    for ( Long64_t je = 0; je < n; je++ ){
        t->GetEntry( je );
        if ( trackType >= 0 && trackType < 6 ) perType[trackType]++;
    }
    for ( int ip = 0; ip < 6; ip++ ) printf( "%d:%d  ", ip, perType[ip] );
    printf( "\n" );

    TCanvas *c = new TCanvas( "c", "FST blind residuals", 1200, 700 );
    c->Divide( 3, 2 );
    for ( int md = 0; md < 3; md++ ){
        c->cd( md + 1 );     gPad->SetLogy(); hDr [md]->Draw();
        c->cd( md + 1 + 3 ); gPad->SetLogy(); hRdp[md]->Draw();
    }
    c->SaveAs( "fstBlindResid.png" );
    printf( "\n    wrote fstBlindResid.png\n" );
}
