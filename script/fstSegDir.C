// fstSegDir.C -- what magnitude does a DeltaPhi-like quantity take on these
// tracks?  Two candidates, computed between the disk-1 and disk-2 hits:
//   dPhiHit = phi(a) - phi(b)                   the difference of hit azimuths
//   segDir  = atan2( ya-yb, xa-xb )             the azimuth of the DISPLACEMENT
// The production cut is max = 2.0.  Split by whether the event was found.
void fstSegDir( const char* fname ){
    gROOT->Macro("StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    StMuDstMaker* maker = new StMuDstMaker(0,0,"",fname,"",1,"MuDst");
    maker->Init();
    TH1F* hdOk = new TH1F("hdOk","|dPhiHit|, FOUND;deg",100,0,180);
    TH1F* hdNo = new TH1F("hdNo","|dPhiHit|, LOST;deg", 100,0,180);
    TH1F* hsOk = new TH1F("hsOk","|segDir|, FOUND;deg", 100,0,180);
    TH1F* hsNo = new TH1F("hsNo","|segDir|, LOST;deg",  100,0,180);
    int nCoincOk=0, nCoincNo=0, nOk=0, nNo=0, shown=0;
    while ( maker->Make() == 0 ){
        StMuDst* mu = maker->muDst(); if(!mu) break;
        TClonesArray* fsth = StMuDst::fstArray(1);
        TClonesArray* trks = StMuDst::fwdTrackArray(0);
        int nf = fsth ? fsth->GetEntriesFast() : 0;
        int nt = trks ? trks->GetEntriesFast() : 0;
        if (nf < 3) continue;
        int found=0;
        for (int i=0;i<nt;i++){ StMuFwdTrack* tr=(StMuFwdTrack*)trks->At(i);
                                if(tr&&tr->trackType()==0) found=1; }
        // take the first hit on each of the three z groups
        double X[3],Y[3],Z[3]; int n3=0;
        for (int j=0;j<nf && n3<3;j++){
            StMuFstHit* h=(StMuFstHit*)fsth->At(j); if(!h) continue;
            double z=h->xyz().z(); int dup=0;
            for(int k=0;k<n3;k++) if (fabs(Z[k]-z)<3.0) dup=1;
            if(dup) continue;
            X[n3]=h->xyz().x(); Y[n3]=h->xyz().y(); Z[n3]=z; n3++;
        }
        if (n3<3) continue;
        double worstD=0, worstS=0; int allCoinc=1;
        for (int k=0;k+1<3;k++){
            double pa=atan2(Y[k],X[k])*180/TMath::Pi();
            double pb=atan2(Y[k+1],X[k+1])*180/TMath::Pi();
            double d=fabs(pa-pb); if(d>180) d=360-d;
            double dx=X[k]-X[k+1], dy=Y[k]-Y[k+1];
            double sd=(fabs(dx)<1e-9&&fabs(dy)<1e-9) ? 0.0 : fabs(atan2(dy,dx)*180/TMath::Pi());
            if (sqrt(dx*dx+dy*dy) > 1e-6) allCoinc=0;
            if(d>worstD) worstD=d;
            if(sd>worstS) worstS=sd;
        }
        if(found){ nOk++; hdOk->Fill(worstD); hsOk->Fill(worstS); if(allCoinc) nCoincOk++; }
        else     { nNo++; hdNo->Fill(worstD); hsNo->Fill(worstS); if(allCoinc) nCoincNo++;
                   if(shown<3){ printf("  LOST: dPhiHit=%.3f  segDir=%.2f  xy=(%.2f,%.2f)(%.2f,%.2f)(%.2f,%.2f)\n",
                                       worstD, worstS, X[0],Y[0],X[1],Y[1],X[2],Y[2]); shown++; } }
    }
    printf("\n=== what the 2.0 deg cut sees (production window) ===\n");
    printf("FOUND %3d events : mean |dPhiHit| = %6.3f deg   mean |segDir| = %7.2f deg\n",
           nOk, hdOk->GetMean(), hsOk->GetMean());
    printf("LOST  %3d events : mean |dPhiHit| = %6.3f deg   mean |segDir| = %7.2f deg\n",
           nNo, hdNo->GetMean(), hsNo->GetMean());
    printf("all three hits COINCIDENT in xy : FOUND %d/%d, LOST %d/%d\n",
           nCoincOk, nOk, nCoincNo, nNo);
}
