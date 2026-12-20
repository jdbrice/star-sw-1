// fwdMom.C -- reconstructed forward momentum spectrum, per track type, from a
// MuDst.  Written for the 2026-12-20 re-reco of the MC20261216 muon gun, whose
// generated pT is MONOCHROMATIC at 1 GeV/c: that is the whole point, because a
// hole or a displaced peak in the reconstructed spectrum is then unambiguous
// and needs no unfolding.
//
// Reads the MuDst, not a picoDst.  StPicoDstMaker is off for these samples --
// it takes the year from the run number, a genfzd .fzd carries run = 1, and
// 1999 decodes to an MTD table that does not exist, so it segfaults on the
// first event.  picoMatch.C therefore cannot be used here.
//
// TRACKS ARE STORED ONCE PER TYPE.  StMuFwdTrackCollection holds the same
// physical track once for each of 0 Global, 1 BLC, 2 Primary, 3 FwdVtx,
// 4 BLCVtx, 5 FCSTRK, so a raw entry count runs several times the number of
// tracks.  Everything below is bucketed BY TYPE and never summed across them.
//
// CINT rules this macro obeys, each of which has cost a silent wrong answer
// here before: loop variable names are unique macro-wide (a reused one does not
// reset and the second loop can run zero times with no error); no local
// std::map or std::vector (they fail with "not defined in current scope" though
// the same code compiles in StRoot); 0 not nullptr; and the file name matches
// the function name, because ROOT calls the function matching the FILE.

void fwdMom( const char* fname = "sim.run20261216.y2022c.ideal.MuDst.root",
             double ptGen = 1.0 ){

    gROOT->Macro("StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");

    const int kNType = 6;
    // Deliberately a plain C array of pointers, not a std::vector.
    const char* tname[6];
    tname[0]="Global"; tname[1]="BLC";    tname[2]="Primary";
    tname[3]="FwdVtx"; tname[4]="BLCVtx"; tname[5]="FCSTRK";

    TH1F* hPt[6];
    TH1F* hP[6];
    TH1F* hEta[6];
    TH1F* hQPt[6];
    TH1F* hNfit[6];
    // momentumAt(0) is read alongside momentum() deliberately.  A memory note
    // from 2026-12-10 says momentum() is "unset for type 0" and to prefer
    // momentumAt(0); the code in this tree says otherwise -- StFwdTrackMaker
    // calls setPrimaryMomentum twice for EVERY track, once with the seed
    // momentum and again with the fitted one once the fit converges.  Rather
    // than trust either, both are filled and printed, so the two can be
    // compared on the same tracks.  momentumAt(0) reads mProjections[0], which
    // is only filled when the fit converged FULLY, so it returns (0,0,0) for a
    // partially converged track -- counted separately below.
    TH1F* hPtAt[6];
    int nAtZero[6];
    for (int it=0; it<kNType; it++){
        hPt[it]   = new TH1F(Form("pt_%s",  tname[it]),
                             Form("%s;p_{T} (GeV/c);tracks", tname[it]), 100, 0.0, 5.0);
        hP[it]    = new TH1F(Form("p_%s",   tname[it]),
                             Form("%s;p (GeV/c);tracks",     tname[it]), 100, 0.0, 50.0);
        hEta[it]  = new TH1F(Form("eta_%s", tname[it]),
                             Form("%s;#eta;tracks",          tname[it]),  60, 1.5, 4.5);
        hQPt[it]  = new TH1F(Form("qpt_%s", tname[it]),
                             Form("%s;q/p_{T} (c/GeV);tracks",tname[it]), 100, -5.0, 5.0);
        hNfit[it] = new TH1F(Form("nfit_%s",tname[it]),
                             Form("%s;fit points;tracks",    tname[it]),  21, -0.5, 20.5);
        hPtAt[it] = new TH1F(Form("ptat_%s",tname[it]),
                             Form("%s momentumAt(0);p_{T} (GeV/c);tracks", tname[it]),
                             100, 0.0, 5.0);
    }

    // Counters, fixed-size arrays indexed by type.
    int nTrk[6];  int nFitted[6];  int nSeedOnly[6];  int nInWindow[6];
    int nQpos[6]; int nQneg[6];    int nQzero[6];
    for (int iz=0; iz<kNType; iz++){
        nTrk[iz]=0; nFitted[iz]=0; nSeedOnly[iz]=0; nInWindow[iz]=0;
        nQpos[iz]=0; nQneg[iz]=0; nQzero[iz]=0;
        nAtZero[iz]=0;
    }

    // "In window" is +-25% of the generated pT.  Wide enough that a correct
    // reconstruction lands inside it even with FST-only resolution, narrow
    // enough that a spectrum piled up at the bottom or the top falls outside.
    double ptLo = 0.75*ptGen, ptHi = 1.25*ptGen;

    StMuDstMaker* maker = new StMuDstMaker(0,0,"",fname,"",1,"MuDst");
    maker->Init();

    int nEv = 0;
    while ( maker->Make() == 0 ){
        StMuDst* mu = maker->muDst();
        if (!mu) break;
        nEv++;
        TClonesArray* trks = StMuDst::fwdTrackArray(0) /* muFwdTrack */;
        int nt = trks ? trks->GetEntriesFast() : 0;
        for (int ia=0; ia<nt; ia++){
            StMuFwdTrack* tr = (StMuFwdTrack*)trks->At(ia);
            if (!tr) continue;
            int tt = (int)tr->trackType();
            if (tt < 0 || tt >= kNType) continue;
            TVector3 mom = tr->momentum();
            double pt = mom.Perp();
            double pp = mom.Mag();
            int    qq = (int)tr->charge();
            int    nfp = (int)tr->numberOfFitPoints();

            nTrk[tt]++;
            if (nfp > 0) nFitted[tt]++; else nSeedOnly[tt]++;
            if (pt >= ptLo && pt <= ptHi) nInWindow[tt]++;
            if      (qq > 0) nQpos[tt]++;
            else if (qq < 0) nQneg[tt]++;
            else             nQzero[tt]++;

            hPt[tt]->Fill(pt);
            hP[tt]->Fill(pp);
            if (pp > 0) hEta[tt]->Fill(mom.Eta());
            if (pt > 0) hQPt[tt]->Fill( qq / pt );
            hNfit[tt]->Fill(nfp);

            TVector3 momAt = tr->momentumAt(0);
            if ( momAt.Mag() <= 0 ) nAtZero[tt]++;
            else                    hPtAt[tt]->Fill( momAt.Perp() );
        }
    }

    printf("\n=== fwdMom: %s ===\n", fname);
    printf("events read            : %d\n", nEv);
    printf("generated pT           : %.3f GeV/c   window [%.3f, %.3f]\n",
           ptGen, ptLo, ptHi);
    if (nEv == 0){ printf("NO EVENTS -- nothing to say.\n"); return; }

    printf("\n%-8s %7s %7s %8s %9s %9s %7s %7s\n",
           "type", "tracks", "fitted", "seedonly", "inWindow", "mean pT", "rms", "q+/q-");
    for (int ib=0; ib<kNType; ib++){
        if (nTrk[ib] == 0){
            printf("%-8s %7d %7s %8s %9s %9s %7s %7s\n",
                   tname[ib], 0, "-", "-", "-", "-", "-", "-");
            continue;
        }
        printf("%-8s %7d %7d %8d %4d(%4.1f%%) %9.3f %7.3f %4d/%-4d\n",
               tname[ib], nTrk[ib], nFitted[ib], nSeedOnly[ib],
               nInWindow[ib], 100.0*nInWindow[ib]/nTrk[ib],
               hPt[ib]->GetMean(), hPt[ib]->GetRMS(),
               nQpos[ib], nQneg[ib]);
    }

    printf("\n--- momentum() vs momentumAt(0), same tracks ---\n");
    printf("%-8s %9s %11s %9s %11s %10s\n",
           "type", "mean pT", "(momentum)", "mean pT", "(momAt 0)", "momAt==0");
    for (int ih=0; ih<kNType; ih++){
        if (nTrk[ih] == 0) continue;
        printf("%-8s %9.3f %11s %9.3f %11s %5d/%-5d\n",
               tname[ih], hPt[ih]->GetMean(), "",
               hPtAt[ih]->GetMean(), "", nAtZero[ih], nTrk[ih]);
    }

    // A printed spectrum, so the answer is readable straight out of a batch log
    // with no plotting step and no file to copy back.
    printf("\n--- pT spectrum, 0.25 GeV/c bins (counts per type) ---\n");
    printf("%-12s", "pT bin");
    for (int ic=0; ic<kNType; ic++) printf("%8s", tname[ic]);
    printf("\n");
    for (int ibin=0; ibin<20; ibin++){
        double lo = ibin*0.25, hi = lo+0.25;
        printf("%4.2f-%4.2f   ", lo, hi);
        for (int id=0; id<kNType; id++){
            int c = (int)hPt[id]->Integral( hPt[id]->FindBin(lo+0.001),
                                            hPt[id]->FindBin(hi-0.001) );
            printf("%8d", c);
        }
        printf("\n");
    }

    printf("\n--- overflow above 5 GeV/c ---\n");
    for (int ie=0; ie<kNType; ie++)
        if (nTrk[ie] > 0)
            printf("%-8s : %d of %d (%.1f%%)\n", tname[ie],
                   (int)hPt[ie]->GetBinContent(hPt[ie]->GetNbinsX()+1), nTrk[ie],
                   100.0*hPt[ie]->GetBinContent(hPt[ie]->GetNbinsX()+1)/nTrk[ie]);

    TString outn(fname);
    outn.ReplaceAll(".MuDst.root", ".fwdMom.root");
    if (outn == fname) outn = "fwdMom.root";
    TFile* fo = new TFile(outn.Data(), "RECREATE");
    for (int ig=0; ig<kNType; ig++){
        hPt[ig]->Write(); hP[ig]->Write(); hEta[ig]->Write();
        hQPt[ig]->Write(); hNfit[ig]->Write(); hPtAt[ig]->Write();
    }
    fo->Close();
    printf("\nhistograms written to %s\n", outn.Data());
}
