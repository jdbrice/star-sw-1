// fwdEffR.C -- efficiency split by FST hit radius, i.e. inner (r<16.5 cm) vs
// outer (r>16.5) silicon.  Same de-duplication by track type as fwdEff.C.
void fwdEffR( const char* fname = "ele43.MuDst.root" ){
    gROOT->Macro("StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    StMuDstMaker* maker = new StMuDstMaker(0,0,"",fname,"",1,"MuDst");
    maker->Init();
    // 6 radial bins 5-29 cm, 4 cm wide; fixed C arrays only (CINT)
    const int kNB = 6;
    int nAll[kNB], nOk[kNB];
    for(int i=0;i<kNB;i++){ nAll[i]=0; nOk[i]=0; }
    int nInnAll=0,nInnOk=0,nOutAll=0,nOutOk=0,nMixAll=0,nMixOk=0;
    TH1F* hrOk  = new TH1F("hrOk", "mean FST r, FOUND;r (cm)",24,5,29);
    TH1F* hrAll = new TH1F("hrAll","mean FST r, ALL;r (cm)",  24,5,29);
    while ( maker->Make() == 0 ){
        StMuDst* mu = maker->muDst(); if(!mu) break;
        TClonesArray* fsth = StMuDst::fstArray(1);
        TClonesArray* trks = StMuDst::fwdTrackArray(0);
        int nf = fsth ? fsth->GetEntriesFast() : 0;
        int nt = trks ? trks->GetEntriesFast() : 0;
        if (nf < 3) continue;
        int nType0 = 0;
        for (int i=0;i<nt;i++){
            StMuFwdTrack* tr = (StMuFwdTrack*)trks->At(i);
            if (tr && tr->trackType()==0) nType0++;
        }
        double rsum=0; int nin=0, nout=0;
        for (int j=0;j<nf;j++){
            StMuFstHit* h = (StMuFstHit*)fsth->At(j);
            if(!h) continue;
            double r = h->xyz().Perp();
            rsum += r;
            if (r < 16.5) nin++; else nout++;
        }
        double rm = rsum/nf;
        int ib = (int)((rm-5.0)/4.0); if(ib<0) ib=0; if(ib>=kNB) ib=kNB-1;
        nAll[ib]++; if(nType0>0) nOk[ib]++;
        hrAll->Fill(rm); if(nType0>0) hrOk->Fill(rm);
        if (nout==0)      { nInnAll++; if(nType0>0) nInnOk++; }
        else if (nin==0)  { nOutAll++; if(nType0>0) nOutOk++; }
        else              { nMixAll++; if(nType0>0) nMixOk++; }
    }
    printf("\n=== efficiency vs FST radius (ele43, y2022c, slow sim) ===\n");
    printf("  mean r bin      found / total   eff\n");
    for(int i=0;i<kNB;i++){
        if(nAll[i]==0) continue;
        printf("  %4.1f - %4.1f cm   %3d / %3d      %5.1f%%\n",
               5.0+4.0*i, 9.0+4.0*i, nOk[i], nAll[i], 100.0*nOk[i]/nAll[i]);
    }
    printf("\n  by sensor type (inner r<16.5, outer r>16.5):\n");
    if(nInnAll) printf("  inner only      %3d / %3d      %5.1f%%\n", nInnOk, nInnAll, 100.0*nInnOk/nInnAll);
    if(nOutAll) printf("  outer only      %3d / %3d      %5.1f%%\n", nOutOk, nOutAll, 100.0*nOutOk/nOutAll);
    if(nMixAll) printf("  crosses both    %3d / %3d      %5.1f%%\n", nMixOk, nMixAll, 100.0*nMixOk/nMixAll);
    TFile* out = new TFile("effR.root","recreate");
    hrAll->Write(); hrOk->Write(); out->Close();
}
