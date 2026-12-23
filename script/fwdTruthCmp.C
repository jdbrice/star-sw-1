// Fitted pT and charge vs the gun's truth, per event, per track type.
// One forward MC track per event (pid 5, mu+, pT uniform 0-1), so matching is
// by EVENT -- idTruth is broken on this sample and is deliberately not used.
// Pattern follows StRoot/StFwdTrackMaker/macro/qa/mudst.C.
// Track-type numbering is StFwdTrack::StFwdTrackType (StFwdTrack.h:188):
//   0 kGlobal   1 kBeamlineConstrained (BLC)   2 kPrimaryVertexConstrained (Primary)
//   3 kForwardVertexConstrained (FwdVtx)       4 kBLCVertexConstrained (BLCVtx)
//   5 kFCSConstrained (FCSTRK)
// The real-data charge-asymmetry page is written in those NAMES, so print them
// here too -- comparing a bare index against that page is how a mislabel happens.
static const char* fwdTypeName(int t){
   if (0 == t) return "Global";
   if (1 == t) return "BLC";
   if (2 == t) return "Primary";
   if (3 == t) return "FwdVtx";
   if (4 == t) return "BLCVtx";
   if (5 == t) return "FCSTRK";
   return "?";
}

void fwdTruthCmp( TString df = "sim.MuDst.root", TString tag = "arm" ){

    gSystem->Load( "libStarRoot.so" );
    gSystem->Load( "libStarClassLibrary.so" );
    gROOT->LoadMacro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    loadSharedLibraries();
    // StMuFwdTrack/StMuMcTrack both live in libStMuDSTMaker, already loaded by
    // loadSharedLibraries(). Deliberately NOT loading libStFwdTrackMaker: on its
    // own it dlopens with undefined StFttDb::X_shift_QuadC, because the chain
    // normally loads libStFttDbMaker first. Nothing here needs it.

    // TChain so a whole pT point (4 x 500-event jobs) is measured at once; df
    // may be one file or a wildcard.
    TChain *tr = new TChain("MuDst");
    int nAdded = tr->Add(df);
    if ( nAdded == 0 || tr->GetEntries() == 0 ) {
        cout << "NO MuDst entries matched " << df << endl; return; }
    cout << "chained " << nAdded << " file(s), " << tr->GetEntries() << " entries" << endl;

    TClonesArray *fwdTracks = new TClonesArray("StMuFwdTrack");
    tr->GetBranch("FwdTrack")->SetAutoDelete(kFALSE);
    tr->SetBranchAddress("FwdTrack",&fwdTracks);

    TClonesArray *mcTracks = new TClonesArray("StMuMcTrack");
    tr->GetBranch("StMuMcTrack")->SetAutoDelete(kFALSE);
    tr->SetBranchAddress("StMuMcTrack",&mcTracks);

    // per track type 0..5: n, charge-correct, sum|dpt|, sum pt_reco, sum pts
    int    nTrk[6], nQok[6], nPts[6], nGood[6];
    double sRes[6], sRecPt[6];
    // TH1 rather than a local std::vector: CINT cannot be trusted with the latter,
    // and the residual has heavy tails, so the MEDIAN is the statistic that means
    // anything -- the mean is set by a handful of catastrophic tracks.
    TH1F *hRes[6];
    for ( int it = 0; it < 6; it++ ){
        nTrk[it]=0; nQok[it]=0; nPts[it]=0; nGood[it]=0; sRes[it]=0; sRecPt[it]=0;
        hRes[it] = new TH1F( Form("hRes%d",it), "", 4000, -2.0, 50.0 );
    }

    int nEvt = 0, nTruth = 0, nQplus = 0, nQminus = 0;
    double sTruthPt = 0.0;

    for ( int ie = 0; ie < tr->GetEntries(); ie++ ){
        tr->GetEntry(ie);
        nEvt++;

        // the one forward MC track
        double truthPt = -1.0;
        int    truthQ  = 0;
        int    truthPid= -1;
        for ( int im = 0; im < mcTracks->GetEntries(); im++ ){
            StMuMcTrack *mct = (StMuMcTrack*)mcTracks->At(im);
            if ( mct == 0 ) continue;
            // The primary forward particle, whatever species: the gun fires one
            // per event. pT/eta are only filled for it; decay products carry -999.
            if ( mct->Eta() < 2.0 || mct->Eta() > 4.5 ) continue;
            if ( mct->pT() <= 0 ) continue;
            truthPt  = mct->pT();
            truthQ   = (int)mct->Charge();
            truthPid = mct->GePid();
        }
        if ( truthPt < 0 ) continue;
        nTruth++;
        sTruthPt += truthPt;
        if ( truthQ > 0 ) nQplus++; else if ( truthQ < 0 ) nQminus++;

        for ( int jf = 0; jf < fwdTracks->GetEntries(); jf++ ){
            StMuFwdTrack *ftk = (StMuFwdTrack*)fwdTracks->At(jf);
            if ( ftk == 0 ) continue;
            int ty = (int)ftk->trackType();
            if ( ty < 0 || ty > 5 ) continue;
            double rpt = ftk->momentum().Perp();
            nTrk[ty]++;
            sRecPt[ty] += rpt;
            double rr = ( rpt - truthPt ) / truthPt;
            sRes[ty]   += rr;
            hRes[ty]->Fill( rr );
            if ( TMath::Abs(rr) < 0.5 ) nGood[ty]++;
            nPts[ty]   += ftk->numberOfFitPoints();
            if ( (int)ftk->charge() == truthQ ) nQok[ty]++;     // against THIS track's truth charge
        }
    }

    cout << "==== " << tag << " : " << df << endl;
    cout << "events " << nEvt << ", with a forward truth track " << nTruth
         << "  (mean truth pT " << (nTruth? sTruthPt/nTruth : 0)
         << ", truth charge +" << nQplus << " / -" << nQminus << ")" << endl;
    cout << " type       n   q_corr+-err   MEDIAN_res   |res|<0.5   mean_res   nFitPts" << endl;
    for ( int ik = 0; ik < 6; ik++ ){
        if ( nTrk[ik] == 0 ) continue;
        double qf  = 100.0*nQok[ik]/nTrk[ik];
        double qe  = 100.0*TMath::Sqrt( 0.25/nTrk[ik] );
        double med = 0.0, half = 0.5;
        hRes[ik]->GetQuantiles( 1, &med, &half );
        printf(" %-8s %4d   %5.1f+-%4.1f%%   %+8.3f     %5.1f%%   %+9.3f    %5.2f\n",
               fwdTypeName(ik), nTrk[ik], qf, qe, med, 100.0*nGood[ik]/nTrk[ik],
               sRes[ik]/nTrk[ik], (double)nPts[ik]/nTrk[ik]);
    }
}
