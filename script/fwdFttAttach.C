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
    for (int i=0;i<8;i++){ nTrk[i]=0; nWithFtt[i]=0; sumFtt[i]=0; sumFst[i]=0; sumFit[i]=0; }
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
        }
    }
    printf("ATTACH %s  events=%lld\n", tag, nev);
    const char* nm[8]={"Global","BLC","Primary","FwdVtx","BLCVtx","FCSTRK","t6","t7"};
    for (int k=0;k<8;k++){
        if (!nTrk[k]) continue;
        printf("ATTACH %-8s %-8s nTrk=%5d  withFTT=%5d (%5.1f%%)  <nFTT>=%.3f  <nFST>=%.3f  <nFit>=%.2f\n",
               tag, nm[k], nTrk[k], nWithFtt[k], 100.0*nWithFtt[k]/nTrk[k],
               (double)sumFtt[k]/nTrk[k], (double)sumFst[k]/nTrk[k], (double)sumFit[k]/nTrk[k]);
    }
}
