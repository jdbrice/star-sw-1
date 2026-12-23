// Position-dependent charge asymmetry in MC.
//   A = (N+ - N-)/(N+ + N-) per quadrant, matching
//   FstFttFlipTest/chargeasym/index.html.  Headline = north-south swing.
// NOTE: the data page takes the quadrant from PlaneUsageQuadCharge (the DETECTOR
// quadrant of the plane the track used).  Here we bin by the azimuth of the reco
// momentum, which for a forward track from vz=0 tracks the hit position closely.
// It is a PROXY; it must be cross-checked against the detector quadrant before
// any number here is compared one-to-one with the data page.
void fwdChargeAsym(TString fname = "sim.MuDst.root", TString tag = ""){

    gSystem->Load( "libStarRoot.so" );
    gSystem->Load( "libStarClassLibrary.so" );
    gROOT->LoadMacro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    loadSharedLibraries();
    // Direct TTree access, same as fwdTruthCmp.C: the muMcTrack/muFwdTrack
    // enums are NOT visible in CINT, and StMuDstMaker is not needed.

    TFile *fIn = new TFile(fname);
    TTree *tr  = (TTree*)fIn->Get("MuDst");
    if ( tr == 0 ) { cout << "NO MuDst TREE in " << fname << endl; return; }

    TClonesArray *fwdTracks = new TClonesArray("StMuFwdTrack");
    tr->GetBranch("FwdTrack")->SetAutoDelete(kFALSE);
    tr->SetBranchAddress("FwdTrack",&fwdTracks);

    TClonesArray *mcTracks = new TClonesArray("StMuMcTrack");
    tr->GetBranch("StMuMcTrack")->SetAutoDelete(kFALSE);
    tr->SetBranchAddress("StMuMcTrack",&mcTracks);

    int nEntries = (int) tr->GetEntries();

    // [type][quadrant] ; quadrant 0=Ntop 1=Nbot 2=Stop 3=Sbot
    int nPlus[8][4];
    int nMinus[8][4];
    for ( int it = 0; it < 8; it++ )
        for ( int iq = 0; iq < 4; iq++ ){ nPlus[it][iq] = 0; nMinus[it][iq] = 0; }

    int nEvtUsed = 0;
    int nTruthNeg = 0, nTruthPos = 0;

    for ( int ie = 0; ie < nEntries; ie++ ){
        tr->GetEntry(ie);

        // --- truth charge of the primary forward particle (one per event) ---
        int truthQ = 0;
        for ( int im = 0; im < mcTracks->GetEntriesFast(); im++ ){
            StMuMcTrack *mct = (StMuMcTrack*) mcTracks->At(im);
            if ( mct == 0 ) continue;
            if ( mct->Eta() < 2.0 || mct->Eta() > 4.5 ) continue;
            if ( mct->pT() <= 0 ) continue;
            truthQ = (int) mct->Charge();
            break;
        }
        if ( truthQ == 0 ) continue;
        nEvtUsed++;
        if ( truthQ > 0 ) nTruthPos++; else nTruthNeg++;

        // --- reco forward tracks ---
        for ( int jt = 0; jt < fwdTracks->GetEntriesFast(); jt++ ){
            StMuFwdTrack *ftk = (StMuFwdTrack*) fwdTracks->At(jt);
            if ( ftk == 0 ) continue;
            int ty = ftk->trackType();
            if ( ty < 0 || ty > 7 ) continue;

            TVector3 pmom = ftk->momentum();
            double px = pmom.X(), py = pmom.Y();
            if ( px == 0 && py == 0 ) continue;
            int iq = 3;
            if      ( px >= 0 && py >= 0 ) iq = 0;   // Ntop
            else if ( px >= 0 && py <  0 ) iq = 1;   // Nbot
            else if ( px <  0 && py >= 0 ) iq = 2;   // Stop

            if ( (int)ftk->charge() > 0 ) nPlus[ty][iq]++;
            else                          nMinus[ty][iq]++;
        }
    }

    cout << endl;
    cout << "==== CHARGE ASYMMETRY " << tag << " : " << fname << endl;
    cout << "events used " << nEvtUsed
         << "   truth charge +" << nTruthPos << " / -" << nTruthNeg << endl;
    cout << "A = (N+ - N-)/(N+ + N-) per quadrant; truth is a single species, so a" << endl;
    cout << "random charge gives A ~ 0 everywhere and a nonzero SWING is the signal." << endl;
    cout << endl;
    printf(" type %10s %10s %10s %10s   %12s\n","A_Ntop","A_Nbot","A_Stop","A_Sbot","N-S swing");
    for ( int kt = 0; kt < 8; kt++ ){
        int tot = 0;
        for ( int kq = 0; kq < 4; kq++ ) tot += nPlus[kt][kq] + nMinus[kt][kq];
        if ( tot == 0 ) continue;
        double A[4]; double eA[4];
        for ( int lq = 0; lq < 4; lq++ ){
            int np = nPlus[kt][lq], nm = nMinus[kt][lq];
            int ns = np + nm;
            if ( ns > 0 ){
                A[lq]  = (double)(np - nm) / (double)ns;
                double f = (double)np / (double)ns;
                eA[lq] = 2.0 * sqrt( f*(1.0-f) / (double)ns );   // binomial on A = 2f-1
            } else { A[lq] = 0; eA[lq] = 0; }
        }
        // north = quadrants 0,1 ; south = 2,3
        double aN = 0.5*(A[0] + A[1]);
        double aS = 0.5*(A[2] + A[3]);
        double swing = aS - aN;
        double eSwing = 0.5*sqrt(eA[0]*eA[0]+eA[1]*eA[1]+eA[2]*eA[2]+eA[3]*eA[3]);
        printf("  %2d  %+.3f+-%.3f %+.3f+-%.3f %+.3f+-%.3f %+.3f+-%.3f   %+.4f+-%.4f\n",
               kt, A[0],eA[0], A[1],eA[1], A[2],eA[2], A[3],eA[3], swing, eSwing);
    }
    cout << endl;
    cout << " raw counts (q+ / q-) per quadrant:" << endl;
    for ( int mt = 0; mt < 8; mt++ ){
        int tot2 = 0;
        for ( int mq = 0; mq < 4; mq++ ) tot2 += nPlus[mt][mq] + nMinus[mt][mq];
        if ( tot2 == 0 ) continue;
        printf("  %2d   Ntop %d/%d   Nbot %d/%d   Stop %d/%d   Sbot %d/%d\n", mt,
               nPlus[mt][0],nMinus[mt][0], nPlus[mt][1],nMinus[mt][1],
               nPlus[mt][2],nMinus[mt][2], nPlus[mt][3],nMinus[mt][3]);
    }
}
