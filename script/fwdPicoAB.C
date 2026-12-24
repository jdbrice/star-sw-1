// FTT-covariance A/B on real data, read from the picoDst.
//
// Uses TTree::Draw rather than SetBranchAddress: FwdTracks is a split
// TClonesArray and binding its branches by address segfaults without the
// StPicoEvent dictionary. Draw resolves the leaves itself, so the usual
// "no dictionary for class StPicoFwdTrack" warnings are harmless here.
//
// Track type is the low 3 bits of mVtxIndex (fcstrk11's 5+3 packing; produce and
// read with the SAME tree -- do not point this at a pico written by main).
//
// Reports MEDIAN as well as mean chi2, because forward chi2 is tail-dominated and
// a mean over a few hundred tracks swings by a factor on a handful of outliers.
// CAREFUL: StPicoDstMaker.cxx:2570 writes mNumberOfFitPoints as
// numberOfFitPoints() * charge(), so the field is SIGN-ENCODED and its sign is
// the charge (StPicoFwdTrack::charge() just reads that sign). Cutting on ">1"
// therefore selects positive tracks only and miscounts every negative track as a
// failed fit -- use abs(). The fit-FAILURE sentinel is abs(nFit) <= 1; failures
// are counted separately and excluded from the quality means.
#include <TChain.h>
#include <fstream>
#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
using namespace std;

static double abMean( TTree* t, const char* expr, const char* cut ){
    const Long64_t n = t->Draw( expr, cut, "goff" );
    if ( n <= 0 ) return 0.0;
    double s = 0;
    const Double_t* v = t->GetV1();
    for ( Long64_t i = 0; i < n; i++ ) s += v[i];
    return s / (double)n;
}

void fwdPicoAB( const char* fname, const char* label ){
    // A glob collects a whole condor arm; a plain path reads one file.
    TTree* t = 0;
    TFile* f = 0;
    if ( TString(fname).EndsWith(".txt") || TString(fname).Contains("*") ){
        TChain* ch = new TChain( "PicoDst" );
        Int_t nadd = 0;
        if ( TString(fname).EndsWith(".txt") ){
            // TChain::Add globs only the FILE name, never a directory component,
            // so "jobs/*/x.root" silently matches nothing. Feed it a list instead:
            //   find <arm>/jobs -name '*.picoDst.root' > arm.txt
            ifstream fin( fname );
            string line;
            while ( getline( fin, line ) ){
                if ( line.empty() ) continue;
                if ( ch->Add( line.c_str() ) > 0 ) nadd++;
            }
        } else {
            nadd = ch->Add( fname );
        }
        if ( nadd <= 0 || ch->GetEntries() <= 0 ){
            cout << "AB " << label << " glob matched " << nadd << " files, "
                 << (nadd > 0 ? ch->GetEntries() : 0) << " entries -- NOTHING TO DO: "
                 << fname << endl;
            return;
        }
        cout << "AB " << label << "  chained " << nadd << " files" << endl;
        t = ch;
    } else {
        f = TFile::Open( fname );
        if ( !f || f->IsZombie() ) { cout << "AB " << label << " CANNOT OPEN " << fname << endl; return; }
        t = (TTree*) f->Get( "PicoDst" );
        if ( !t ) { cout << "AB " << label << " no PicoDst tree" << endl; return; }
    }
    t->SetEstimate( 50000000 );

    const int kNType = 6;
    const char* tname[kNType] = { "Global", "BLC", "Primary", "FwdVtx", "BLCVtx", "FCSTRK" };

    cout << "AB " << label << "  events=" << t->GetEntries() << endl;
    for ( int ty = 0; ty < kNType; ty++ ){
        const TString cutAll  = TString::Format( "(FwdTracks.mVtxIndex & 7)==%d", ty );
        const TString cutGood = cutAll + " && abs(FwdTracks.mNumberOfFitPoints)>1";
        const TString cutBad  = cutAll + " && abs(FwdTracks.mNumberOfFitPoints)<=1";

        const Long64_t nAll  = t->Draw( "FwdTracks.mChi2", cutAll,  "goff" );
        if ( nAll <= 0 ) continue;
        const Long64_t nBad  = t->Draw( "FwdTracks.mChi2", cutBad,  "goff" );
        const Long64_t nGood = t->Draw( "FwdTracks.mChi2", cutGood, "goff" );

        double med = 0, meanChi = 0;
        if ( nGood > 0 ){
            vector<double> cv( t->GetV1(), t->GetV1() + nGood );
            for ( Long64_t i = 0; i < nGood; i++ ) meanChi += cv[i];
            meanChi /= (double)nGood;
            sort( cv.begin(), cv.end() );
            med = ( nGood % 2 ) ? cv[nGood/2] : 0.5 * ( cv[nGood/2 - 1] + cv[nGood/2] );
        }
        const double mSeed = abMean( t, "FwdTracks.mNumberOfSeedPoints", cutGood );
        const double mFit  = abMean( t, "abs(FwdTracks.mNumberOfFitPoints)", cutGood );
        // charge split, free here and the thing we keep being bitten by
        const Long64_t nPos = t->Draw( "FwdTracks.mChi2", cutGood + " && FwdTracks.mNumberOfFitPoints>0", "goff" );
        const double mPt   = abMean( t, "sqrt(FwdTracks.mMomentumX**2+FwdTracks.mMomentumY**2)", cutGood );

        printf( "AB %-4s %-8s nTrk=%6lld  failed=%5lld (%5.1f%%)  <nSeed>=%5.2f  <nFit>=%5.2f  <chi2>=%9.2f  med=%8.2f  <pt>=%6.4f  q+=%4.1f%%\n",
                label, tname[ty], (long long)nAll, (long long)nBad,
                100.0 * (double)nBad / (double)nAll, mSeed, mFit, meanChi, med, mPt,
                nGood ? 100.0 * (double)nPos / (double)nGood : 0.0 );
    }
    if ( f ) f->Close();
}
