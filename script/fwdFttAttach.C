#include "TFile.h"
#include "TChain.h"
#include "TClonesArray.h"
#include "StMuDSTMaker/COMMON/StMuFwdTrack.h"
#include <cstdio>
void fwdFttAttach(const char* fname, const char* tag){
    TChain *tr = new TChain("MuDst");
    tr->Add(fname);
    TClonesArray *ftks = 0;
    tr->SetBranchAddress("FwdTrack", &ftks);
    int nTrk[8], nWithFtt[8], sumFtt[8], sumFst[8], sumFit[8];
    double sumChi2[8], sumPt[8]; int nChi2[8];
    // chi2 per track WITH at least one FTT point -- that is the subset the
    // covariance correlation can act on at all.
    double sumChi2F[8]; int nChi2F[8];
    for (int i=0;i<8;i++){ nTrk[i]=0; nWithFtt[i]=0; sumFtt[i]=0; sumFst[i]=0; sumFit[i]=0;
                           sumChi2[i]=0; sumPt[i]=0; nChi2[i]=0; sumChi2F[i]=0; nChi2F[i]=0; }
    Long64_t nev = tr->GetEntries();
    for (Long64_t ie=0; ie<nev; ie++){
        tr->GetEntry(ie);
        if (!ftks) continue;
        for (int it=0; it<ftks->GetEntriesFast(); it++){
            StMuFwdTrack *f = (StMuFwdTrack*) ftks->At(it);
            if (!f) continue;
            int ty = (int)f->trackType();
            if (ty<0 || ty>7) continue;
            nTrk[ty]++;
            int nf = (int)f->mFTTPoints.size();
            sumFtt[ty] += nf;
            sumFst[ty] += (int)f->mFSTPoints.size();
            sumFit[ty] += (int)f->numberOfFitPoints();
            if (nf>0) nWithFtt[ty]++;
            double c2 = f->chi2();
            if (c2 > 0 && c2 < 1e8){
                sumChi2[ty] += c2; nChi2[ty]++;
                if (nf>0){ sumChi2F[ty] += c2; nChi2F[ty]++; }
            }
            sumPt[ty] += f->momentum().Pt();
        }
    }
    printf("ATTACH %s  events=%lld\n", tag, nev);
    const char* nm[8]={"Global","BLC","Primary","FwdVtx","BLCVtx","FCSTRK","t6","t7"};
    for (int k=0;k<8;k++){
        if (!nTrk[k]) continue;
        printf("ATTACH %-8s %-8s nTrk=%5d  withFTT=%5d (%5.1f%%)  <nFTT>=%.3f  <nFit>=%.2f  <chi2>=%8.2f (n=%d)  <chi2|FTT>=%8.2f (n=%d)  <pt>=%.4f\n",
               tag, nm[k], nTrk[k], nWithFtt[k], 100.0*nWithFtt[k]/nTrk[k],
               (double)sumFtt[k]/nTrk[k], (double)sumFit[k]/nTrk[k],
               nChi2[k]? sumChi2[k]/nChi2[k] : 0.0, nChi2[k],
               nChi2F[k]? sumChi2F[k]/nChi2F[k] : 0.0, nChi2F[k],
               nTrk[k]? sumPt[k]/nTrk[k] : 0.0);
    }
}
