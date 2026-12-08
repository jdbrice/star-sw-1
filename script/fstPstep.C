// fstPstep.C -- THE test.  Efficiency as a function of how many DISTINCT r values
// the three FST hits occupy.  r is quantized at 2.875 cm (4 r-strips per sensor),
// and a real forward track must grow in r by ~19% from disk 1 to disk 3, so an
// r step is physics, not noise.  If efficiency collapses with the number of
// distinct r values, the tracker is requiring hits to share an r-strip.
void fstPstep( const char* fname = "ele43.MuDst.root" ){
    gROOT->Macro("StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    StMuDstMaker* maker = new StMuDstMaker(0,0,"",fname,"",1,"MuDst");
    maker->Init();
    const int kN = 4;                 // 1, 2, 3, >=4 distinct r values
    int nAll[kN], nOk[kN];
    for(int i=0;i<kN;i++){ nAll[i]=0; nOk[i]=0; }
    while ( maker->Make() == 0 ){
        StMuDst* mu = maker->muDst(); if(!mu) break;
        TClonesArray* fsth = StMuDst::fstArray(1);
        TClonesArray* trks = StMuDst::fwdTrackArray(0);
        int nf = fsth ? fsth->GetEntriesFast() : 0;
        int nt = trks ? trks->GetEntriesFast() : 0;
        if (nf < 3) continue;
        int nType0=0;
        for (int i=0;i<nt;i++){ StMuFwdTrack* tr=(StMuFwdTrack*)trks->At(i);
                                if(tr&&tr->trackType()==0) nType0++; }
        // count distinct r values, rounded to 0.01 cm (they are strip centres)
        double rv[64]; int nrv=0;
        for (int j=0;j<nf && nrv<64;j++){
            StMuFstHit* h=(StMuFstHit*)fsth->At(j); if(!h) continue;
            double r = TMath::Nint((h->xyz().Phi()*180.0/TMath::Pi())*1000.0)/100.0;
            int seen=0;
            for (int k=0;k<nrv;k++) if (fabs(rv[k]-r)<0.0005) seen=1;
            if(!seen) rv[nrv++]=r;
        }
        int ib = nrv-1; if(ib<0) ib=0; if(ib>=kN) ib=kN-1;
        nAll[ib]++; if(nType0>0) nOk[ib]++;
    }
    printf("\n=== efficiency vs number of DISTINCT FST r-strips in the event ===\n");
    printf("  distinct r   found / total    eff\n");
    for(int i=0;i<kN;i++){
        if(nAll[i]==0) continue;
        if (i==kN-1) printf("  >=%d          %3d / %3d       %5.1f%%\n", i+1, nOk[i], nAll[i], 100.0*nOk[i]/nAll[i]);
        else         printf("   %d           %3d / %3d       %5.1f%%\n", i+1, nOk[i], nAll[i], 100.0*nOk[i]/nAll[i]);
    }
    printf("\n  (r pitch is 2.875 cm = 11.5 cm of silicon / 4 r-strips; a forward\n");
    printf("   track MUST grow ~19%% in r from disk 1 to disk 3, so >1 distinct r\n");
    printf("   value is the PHYSICAL case, not the pathological one.)\n");
}
