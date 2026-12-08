// fwdEff.C -- per-event tracking efficiency on a single-electron sample.
// Tracks are DE-DUPLICATED by track type: StMuFwdTrackCollection stores the same
// physical track once per type (0 Global, 1 BLC, 2 Primary, 3 FwdVtx, 4 BLCVtx,
// 5 FCSTRK), so raw entry counts run ~4x the number of tracks.  Only type 0 is
// counted here.  Fixed-size C arrays only -- local std::map/vector are
// unreliable in CINT.
void fwdEff( const char* fname = "ele43.MuDst.root" ){
    gROOT->Macro("StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");

    StMuDstMaker* maker = new StMuDstMaker(0,0,"",fname,"",1,"MuDst");
    maker->Init();

    int nEv=0, nWithTrk=0, nWith3Fst=0, nBoth=0, nMiss=0, nSeedOnly=0;
    TH1F* hFst  = new TH1F("hFst","FST hits per event",21,-0.5,20.5);
    TH1F* hTrk  = new TH1F("hTrk","type-0 tracks per event",11,-0.5,10.5);
    TH1F* hFstR = new TH1F("hFstR","FST hit radius;r (cm)",60,0,30);
    TH1F* hFttP = new TH1F("hFttP","FTT points per event",61,-0.5,60.5);

    while ( maker->Make() == 0 ){
        StMuDst* mu = maker->muDst(); if(!mu) break;
        nEv++;
        TClonesArray* fsth = StMuDst::fstArray(1)   /* muFstHit  */;
        TClonesArray* fttp = StMuDst::fttArray(2)  /* muFttPoint */;
        TClonesArray* trks = StMuDst::fwdTrackArray(0) /* muFwdTrack */;
        int nf = fsth ? fsth->GetEntriesFast() : 0;
        int np = fttp ? fttp->GetEntriesFast() : 0;
        int nt = trks ? trks->GetEntriesFast() : 0;
        int nType0 = 0, nFitted = 0;
        for (int i=0;i<nt;i++){
            StMuFwdTrack* tr = (StMuFwdTrack*)trks->At(i);
            if(!tr) continue;
            if ( tr->trackType()==0 ){ nType0++;
                if ( tr->numberOfFitPoints() > 0 ) nFitted++; }
        }
        for (int j=0;j<nf;j++){
            StMuFstHit* h = (StMuFstHit*)fsth->At(j);
            if(h) hFstR->Fill( h->xyz().Perp() );
        }
        hFst->Fill(nf); hTrk->Fill(nType0); hFttP->Fill(np);
        if (nType0>0) nWithTrk++;
        if (nf>=3)    nWith3Fst++;
        if (nf>=3 && nType0>0) nBoth++;
        if (nType0>0 && nFitted==0) nSeedOnly++;
        if (nf>=3 && nType0==0){ nMiss++;
            printf("  MISS  ev %3d : %2d FST hits, %2d FTT points, 0 tracks\n", nEv-1, nf, np); }
    }
    printf("\n=== ele43 / y2022c / slow sim: efficiency ===\n");
    printf("events                        : %d\n", nEv);
    if(nEv==0) return;
    printf("events with >=3 FST hits      : %d  (%.1f%%)\n", nWith3Fst, 100.0*nWith3Fst/nEv);
    printf("events with >=1 track         : %d  (%.1f%%)\n", nWithTrk,  100.0*nWithTrk/nEv);
    printf("both                          : %d\n", nBoth);
    printf(">=3 FST hits but NO track     : %d\n", nMiss);
    printf("tracks that are seed-only     : %d events\n", nSeedOnly);
    if (nWith3Fst>0)
        printf("EFFICIENCY given >=3 FST hits  : %.1f%%\n", 100.0*nBoth/nWith3Fst);
    printf("mean FST hits/event = %.2f   mean FTT points/event = %.2f\n",
           hFst->GetMean(), hFttP->GetMean());
    TFile* out = new TFile("eff.root","recreate");
    hFst->Write(); hTrk->Write(); hFstR->Write(); hFttP->Write(); out->Close();
}
