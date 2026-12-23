#include <iostream>
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TBranch.h"
#include "TClonesArray.h"
#include "TVector3.h"
#include "TMath.h"
#include "TString.h"
#include "TSystem.h"
#include "TROOT.h"
#include "StMuDSTMaker/COMMON/StMuFwdTrack.h"
#include "StMuDSTMaker/COMMON/StMuMcTrack.h"
using namespace std;

// Position-dependent charge asymmetry in MC.
//   A = (N+ - N-)/(N+ + N-) per quadrant, matching
//   FstFttFlipTest/chargeasym/index.html.  Headline = north-south swing.
// Quadrant convention taken VERBATIM from StFwdResidualMaker.cxx:353-361, which
// is what fills PlaneUsageQuadCharge for the real-data page:
//     mean (x,y) over every FST+FTT SEED POINT the track used, then
//     North = x < 0, South = x >= 0 ;  top = y > 0, bottom = y <= 0
//     quad 0=Ntop 1=Nbot 2=Stop 3=Sbot
// NOT the momentum azimuth: an earlier version of this macro binned on momentum
// and, worse, labelled x>=0 as North, which SWAPS N and S and therefore flips
// the sign of the swing.  StMuFwdTrack carries mFSTPoints/mFTTPoints, so the
// real definition is available here and no proxy is needed.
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

void fwdChargeAsym(TString fname = "sim.MuDst.root", TString tag = ""){

    // Libraries are loaded by the driver (script/runFwdChargeAsym.C) before this
    // macro is compiled, so nothing is loaded here.
    // Direct TTree access, same as fwdTruthCmp.C: the muMcTrack/muFwdTrack
    // enums are NOT visible in CINT, and StMuDstMaker is not needed.

    // TChain so a whole pT point can be measured at once: fname may be a single
    // file or a wildcard such as ".../pt0.3/mudst/*.MuDst.root".  The campaign
    // splits each pT across four 500-event jobs, and the asymmetry has to be
    // computed on the SUM -- per-job tables are each too thin to read.
    TChain *tr = new TChain("MuDst");
    int nAdded = tr->Add(fname);
    if ( nAdded == 0 || tr->GetEntries() == 0 ) {
        cout << "NO MuDst entries matched " << fname << endl; return;
    }
    cout << "chained " << nAdded << " file(s), " << tr->GetEntries() << " entries" << endl;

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

    // FST wedge-by-wedge: 12 wedges of 30 deg, indexed off the mean FST seed
    // point's azimuth. Separate from the quadrant split because the wedge and
    // top/bottom asymmetries have been seen to behave differently by track type.
    int wPlus[8][12];
    int wMinus[8][12];
    for ( int iw0 = 0; iw0 < 8; iw0++ )
        for ( int iw1 = 0; iw1 < 12; iw1++ ){ wPlus[iw0][iw1] = 0; wMinus[iw0][iw1] = 0; }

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

            // Mean of the track's own seed points, exactly as the data page does.
            double sx = 0.0, sy = 0.0; int nsp = 0;
            double fx = 0.0, fy = 0.0; int nfst = 0;
            for ( unsigned int ia = 0; ia < ftk->mFSTPoints.size(); ia++ ){
                sx += ftk->mFSTPoints[ia].mXYZ.X();
                sy += ftk->mFSTPoints[ia].mXYZ.Y();
                fx += ftk->mFSTPoints[ia].mXYZ.X();
                fy += ftk->mFSTPoints[ia].mXYZ.Y();
                nsp++; nfst++;
            }
            for ( unsigned int ib = 0; ib < ftk->mFTTPoints.size(); ib++ ){
                sx += ftk->mFTTPoints[ib].mXYZ.X();
                sy += ftk->mFTTPoints[ib].mXYZ.Y();
                nsp++;
            }
            if ( nsp == 0 ) continue;
            double mx = sx / nsp, my = sy / nsp;
            int iq = 3;
            if      ( mx <  0 && my >  0 ) iq = 0;   // Ntop
            else if ( mx <  0 && my <= 0 ) iq = 1;   // Nbot
            else if ( mx >= 0 && my >  0 ) iq = 2;   // Stop

            if ( (int)ftk->charge() > 0 ) nPlus[ty][iq]++;
            else                          nMinus[ty][iq]++;

            if ( nfst > 0 ){
                double wphi = TMath::ATan2( fy/nfst, fx/nfst ) * TMath::RadToDeg();
                if ( wphi < 0 ) wphi += 360.0;
                int iw = (int)( wphi / 30.0 );
                if ( iw < 0 )  iw = 0;
                if ( iw > 11 ) iw = 11;
                if ( (int)ftk->charge() > 0 ) wPlus[ty][iw]++;
                else                          wMinus[ty][iw]++;
            }
        }
    }

    cout << endl;
    cout << "==== CHARGE ASYMMETRY " << tag << " : " << fname << endl;
    cout << "events used " << nEvtUsed
         << "   truth charge +" << nTruthPos << " / -" << nTruthNeg << endl;
    cout << "A = (N+ - N-)/(N+ + N-) per quadrant; truth is a single species, so a" << endl;
    cout << "random charge gives A ~ 0 everywhere and a nonzero SWING is the signal." << endl;
    cout << endl;
    printf(" %-8s %10s %10s %10s %10s   %12s  %14s\n","type","A_Ntop","A_Nbot","A_Stop","A_Sbot","N-S swing","top-bot swing");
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
        // quadrants: 0=Ntop 1=Nbot 2=Stop 3=Sbot
        double aN = 0.5*(A[0] + A[1]);     // north = 0,1
        double aS = 0.5*(A[2] + A[3]);     // south = 2,3
        double swing = aS - aN;
        double eSwing = 0.5*sqrt(eA[0]*eA[0]+eA[1]*eA[1]+eA[2]*eA[2]+eA[3]*eA[3]);
        double aTop = 0.5*(A[0] + A[2]);   // top    = 0,2
        double aBot = 0.5*(A[1] + A[3]);   // bottom = 1,3
        double tbSwing  = aTop - aBot;
        double eTbSwing = eSwing;          // same four terms, same weights
        printf(" %-8s %+.3f+-%.3f %+.3f+-%.3f %+.3f+-%.3f %+.3f+-%.3f   %+.4f+-%.4f  %+.4f+-%.4f\n",
               fwdTypeName(kt), A[0],eA[0], A[1],eA[1], A[2],eA[2], A[3],eA[3],
               swing, eSwing, tbSwing, eTbSwing);
    }
    // ---- FST wedge-by-wedge -------------------------------------------------
    cout << endl;
    cout << " FST wedge-by-wedge A (12 x 30 deg, from the mean FST seed point):" << endl;
    printf(" %-8s", "type");
    for ( int hw = 0; hw < 12; hw++ ) printf(" w%-5d", hw);
    printf("   %8s\n", "max|A|/sig");
    for ( int pt2 = 0; pt2 < 8; pt2++ ){
        int tw = 0;
        for ( int qw = 0; qw < 12; qw++ ) tw += wPlus[pt2][qw] + wMinus[pt2][qw];
        if ( tw == 0 ) continue;
        printf(" %-8s", fwdTypeName(pt2));
        double worst = 0.0;
        for ( int rw = 0; rw < 12; rw++ ){
            int np2 = wPlus[pt2][rw], nm2 = wMinus[pt2][rw];
            int ns2 = np2 + nm2;
            if ( ns2 > 0 ){
                double a2 = (double)(np2 - nm2)/(double)ns2;
                double f2 = (double)np2/(double)ns2;
                double e2 = 2.0*sqrt( f2*(1.0-f2)/(double)ns2 );
                printf(" %+5.2f ", a2);
                if ( e2 > 0 && fabs(a2)/e2 > worst ) worst = fabs(a2)/e2;
            } else printf("   .   ");
        }
        printf("   %6.1f\n", worst);
    }

    cout << endl;
    cout << " raw counts (q+ / q-) per quadrant:" << endl;
    for ( int mt = 0; mt < 8; mt++ ){
        int tot2 = 0;
        for ( int mq = 0; mq < 4; mq++ ) tot2 += nPlus[mt][mq] + nMinus[mt][mq];
        if ( tot2 == 0 ) continue;
        printf(" %-8s Ntop %d/%d   Nbot %d/%d   Stop %d/%d   Sbot %d/%d\n", fwdTypeName(mt),
               nPlus[mt][0],nMinus[mt][0], nPlus[mt][1],nMinus[mt][1],
               nPlus[mt][2],nMinus[mt][2], nPlus[mt][3],nMinus[mt][3]);
    }
}
