// fwdBlindRegress.C -- THE forward-tracking regression metric.
//
//   root4star -l -b -q 'script/fwdBlindRegress.C("blind_m0.diag.root")'
//   root4star -l -b -q 'script/fwdBlindRegress.C("new.diag.root","base.diag.root")'
//
// WHAT IT MEASURES, and why this and not chi2.
//
// The FTT hits are found but never added to the tracks (fttNoAdd=true), so the
// track-to-hit distance is not influenced by the hit itself. An excess at zero
// in that distribution therefore means the hits really are on the tracks. It is
// the one number that CANNOT be bought with background.
//
// Mean chi2 can be, and is. Measured 2026-11-11 on 60 events, same geometry,
// same code, only the FTT time cut changed:
//
//     time cut           points/event  Primary chi2  THIS METRIC
//     per-VMM DB (3 bx)         260         171.9     12.3 sig  8/8  RMS 0.071
//     [-65,100] (165 bx)       2100          70.5      7.1 sig  4/8  RMS 0.215
//     AcceptAll                3467          73.0      6.7 sig  4/8  RMS 0.180
//
// The arms with 8-13x more hits available have less than HALF the chi2 and no
// blind peak at all -- with thousands of candidates per event the fit finds
// something near every prediction, so chi2 looks good while the matches are
// accidental. Never regress on chi2 alone. Chi2 is a secondary number here; if
// it moves while the blind excess does not, suspect the hit population first.
//
// WHY NOT A GAUSSIAN FIT. script/fitBlindPeak.C fits gaus+pol1 per cell, which
// at these statistics is not stable: on the same files it returned sigmas pinned
// at its own limits (0.050 and 0.900) and amplitude errors larger than the
// amplitude (59 +- 11685). A regression metric has to be reproducible, so this
// macro does not fit anything. It counts, with a sideband subtraction:
//
//     excess   = N(|d| < sigWin) - k * N(bkgLo < |d| < bkgHi),  k = width ratio
//     error    = sqrt( N_sig + k^2 * N_bkg )
//     centre   = sum(d*n) / excess over the signal window
//                (a flat background contributes exactly zero to the numerator
//                 because the window is symmetric, so no correction is needed)
//
// Eight cells: dx from the V strips and dy from the H strips, four stations each.
// Those are the coordinates each orientation actually measures.
//
// THE THREE NUMBERS TO WATCH, in order:
//   combined significance  excess summed over cells, over its own error
//   cells with >2 sigma    how many of the 8 see it independently
//   centre RMS             how well the excesses sit AT zero, in cm
//
// A real improvement raises the first two and lowers the third. A change that
// raises chi2 while leaving all three alone has most likely removed background,
// not broken tracking -- which is exactly what the table above shows.
//
// HOW TO PRODUCE THE INPUT. One arm, 60 events, fttNoAdd=true:
//
//   root4star -l -b -q 'StRoot/StFwdTrackMaker/macro/mudst/fwd_afterburner_db.C(
//     "<MuDst>",60,0,0,"",false,false,false,false,1,false,0,true,450.,-40,100,
//     -1,true,false,true,false)'
//   cp fwd_blind_diag.root blind_<tag>.diag.root
//
// fwd_blind_diag.root is REWRITTEN by every run, so copy it immediately. It is
// not fcstrk.root, which holds the FCS-track histograms and none of these.
//
// 60 events is thin -- see the baseline block at the bottom of this comment.
// Prefer 1000+ for any claim; the metric itself does not change.
//
// BASELINE, mode 0, 60 events of st_fwd_23081001_raw_0000002 (2026-11-12),
// file blind_m0.diag.root:
//   combined significance  12.3
//   cells with >2 sigma    8 of 8   (weakest cell 2.9, strongest 5.9)
//   centre RMS             0.071 cm
//   total excess           621 entries
//   per cell, dx_V disk0-3 then dy_H disk0-3:
//     excess  +94  +76  +64  +46  +119  +64  +79  +80
//     sigma   5.0  4.7  3.5  2.9   5.9  3.6  4.3  4.8
//     centre +.041 +.105 +.033 +.090 +.012 -.120 -.062 +.020
//
// WINDOW STABILITY, measured on that same file. The VERDICT is robust; the
// combined NUMBER is not, so only ever compare runs made with identical windows
// -- which is why the defaults are baked in as arguments and should be left
// alone unless you re-baseline:
//
//     sigWin  sideband    combined  cells  centre RMS
//       0.4    2.0-6.0      10.6     8/8     0.073
//       0.6    2.0-6.0      12.3     8/8     0.071   <- the default
//       0.8    2.0-6.0      13.0     8/8     0.116
//       0.6    1.5-4.0       9.4     7/8     0.095
//       0.6    3.0-8.0      14.3     8/8     0.060
//
// The 1.5 cm sideband start is the one weak config: at a peak sigma of 0.2-0.4
// cm it still catches peak tails, so it over-estimates the background and eats
// its own signal. Keep the sideband at least 5 peak sigma out.
//
// 60 events already gives 8/8 cells and 12.3 sigma, so this is usable as-is for
// a coarse before/after. It is NOT precise: a 0.071 cm centre RMS on ~80 excess
// entries per cell carries roughly 0.02-0.03 cm of statistical scatter by
// itself, so do not read a centre shift below ~0.05 cm as real at this event
// count. Re-establish at 1000 events before judging anything subtle.

void fbrOne( TFile *f, const char *hname, double sigWin, double bkgLo, double bkgHi,
             double &exc, double &var, double &ctr, double &sg, int &nCell, int &nSeen )
{
    exc = 0; var = 0; ctr = 0; sg = 0;
    TH1 *h = (TH1 *) f->Get( hname );
    if ( !h ) { printf("    %-28s MISSING\n", hname); return; }

    const double bw = h->GetBinWidth(1);
    double nSig = 0, nBkg = 0, sumD = 0;
    // One pass over the bins. Signal and sideband are both symmetric in d, so
    // only |centre| matters for the window test.
    for ( int ib = 1; ib <= h->GetNbinsX(); ib++ ){
        const double d = h->GetXaxis()->GetBinCenter(ib);
        const double c = h->GetBinContent(ib);
        const double ad = fabs(d);
        if ( ad < sigWin )                 { nSig += c; sumD += c * d; }
        else if ( ad > bkgLo && ad < bkgHi ) nBkg += c;
    }
    // k scales the sideband COUNT to the signal window, by width.
    const double wSig = 2.0 * sigWin;
    const double wBkg = 2.0 * ( bkgHi - bkgLo );
    const double k    = ( wBkg > 0 ) ? wSig / wBkg : 0;

    exc = nSig - k * nBkg;
    var = nSig + k * k * nBkg;
    sg  = ( var > 0 ) ? exc / sqrt(var) : 0;
    ctr = ( exc > 0 ) ? sumD / exc : 0;

    nCell++;
    if ( sg > 2.0 ) nSeen++;
    printf("    %-28s  N %7.0f  bkg %7.0f  excess %+8.0f  %5.1f sig  centre %+6.3f cm\n",
           hname, nSig, k * nBkg, exc, sg, ctr);
}

// One file. Returns the three headline numbers through the arguments.
void fbrFile( const char *file, double sigWin, double bkgLo, double bkgHi,
              double &combSig, int &nSeen, double &ctrRms, int &nCell )
{
    combSig = 0; nSeen = 0; ctrRms = 0; nCell = 0;
    TFile *f = TFile::Open( file );
    if ( !f || f->IsZombie() ){ printf("  %s -- CANNOT OPEN\n", file); return; }

    printf("  %s\n", file);
    printf("    signal |d| < %.2f cm,  sideband %.2f < |d| < %.2f cm\n", sigWin, bkgLo, bkgHi);

    // Fixed arrays, not std::vector: CINT drops local STL containers in a macro.
    double cExc[8], cVar[8], cCtr[8], cSg[8];
    char   nm[8][64];
    for ( int ia = 0; ia < 4; ia++ ) sprintf( nm[ia],     "hBlindDxAll_V_disk%d", ia );
    for ( int ib2 = 0; ib2 < 4; ib2++ ) sprintf( nm[4+ib2], "hBlindDyAll_H_disk%d", ib2 );

    double sumExc = 0, sumVar = 0, sumC2 = 0;
    int    nCtr = 0;
    for ( int ic = 0; ic < 8; ic++ ){
        fbrOne( f, nm[ic], sigWin, bkgLo, bkgHi,
                cExc[ic], cVar[ic], cCtr[ic], cSg[ic], nCell, nSeen );
        sumExc += cExc[ic];
        sumVar += cVar[ic];
        // Only cells with a positive excess have a meaningful centre.
        if ( cExc[ic] > 0 ){ sumC2 += cCtr[ic] * cCtr[ic]; nCtr++; }
    }
    combSig = ( sumVar > 0 ) ? sumExc / sqrt(sumVar) : 0;
    ctrRms  = ( nCtr > 0 )   ? sqrt( sumC2 / nCtr )  : 0;

    printf("    ---- total excess %+.0f   COMBINED %.1f sigma   cells >2sig %d/%d   centre RMS %.3f cm\n",
           sumExc, combSig, nSeen, nCell, ctrRms);
    f->Close();
}

void fwdBlindRegress( const char *fileA, const char *fileB = "",
                      double sigWin = 0.6, double bkgLo = 2.0, double bkgHi = 6.0 )
{
    printf("\n=== fwdBlindRegress: FTT-blind excess at zero ===\n");
    printf("    the hits were NOT added to the tracks, so this cannot be bought\n");
    printf("    with background the way mean chi2 can be\n\n");

    double sigA = 0, rmsA = 0; int seenA = 0, cellA = 0;
    fbrFile( fileA, sigWin, bkgLo, bkgHi, sigA, seenA, rmsA, cellA );

    if ( !fileB || !fileB[0] ){
        printf("\n    SUMMARY  %-30s  %.1f sigma  %d/%d cells  centre RMS %.3f cm\n\n",
               fileA, sigA, seenA, cellA, rmsA);
        return;
    }

    printf("\n");
    double sigB = 0, rmsB = 0; int seenB = 0, cellB = 0;
    fbrFile( fileB, sigWin, bkgLo, bkgHi, sigB, seenB, rmsB, cellB );

    printf("\n    %-34s %10s %10s %10s\n", "", "A(new)", "B(base)", "delta");
    printf("    %-34s %10.1f %10.1f %+10.1f\n", "combined significance", sigA, sigB, sigA - sigB);
    printf("    %-34s %8d/%-1d %8d/%-1d %+10d\n", "cells above 2 sigma", seenA, cellA, seenB, cellB, seenA - seenB);
    printf("    %-34s %10.3f %10.3f %+10.3f\n", "centre RMS (cm, lower better)", rmsA, rmsB, rmsA - rmsB);
    printf("\n    Read it as: significance and cell count UP, centre RMS DOWN = better.\n");
    printf("    Nothing here is a p-value; the cells share tracks, so the combined\n");
    printf("    figure is a summary statistic for tracking changes, not a discovery\n");
    printf("    claim. Use the same input file and event count on both sides.\n\n");
}
