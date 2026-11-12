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
// THE NUMBERS TO WATCH, in order:
//   combined significance  excess summed over cells, over its own error
//   cells with >2 sigma    how many of the 8 see it independently
//   mean centre dx, dy     the two orientations separately, WITH their errors
//   centre RMS             a single scalar, kept for continuity -- but see below
//
// A real improvement raises the first two and moves a mean centre toward zero by
// more than its error. A change that raises chi2 while leaving all of them alone
// has most likely removed background, not broken tracking -- which is exactly
// what the table above shows.
//
// READ THE TWO MEAN CENTRES, NOT THE RMS. Centre RMS mixes dx and dy and so
// cancels precisely the thing worth seeing: V strips measure dx and H strips
// measure dy, so an offset common to one group and absent in the other is a
// statement about that coordinate. It also has no error attached, and at the
// statistics below it is mostly its own statistical scatter: an RMS of 0.040 cm
// built from cells whose individual errors are 0.02-0.05 cm is not evidence of
// anything. The mean-centre line is inverse-variance weighted and carries an
// error, so it can be compared: in two-file mode this macro prints the dx and dy
// deltas with their combined error and marks one "<- MOVED" only past 2 sigma.
//
// Two-file mode also refuses to be read quietly when the two runs saw different
// numbers of events: the total excess scales with the event count, so a ratio
// outside 1.5x prints a warning across the deltas. Different-length runs are the
// easiest way to fool yourself with this tool -- more events alone raise the
// significance -- so that guard matters more than it looks.
//
// HOW TO PRODUCE THE INPUT -- use script/fwdBlindRegress.sh, which pins the
// configuration. By hand it is:
//
//   root4star -l -b -q 'StRoot/StFwdTrackMaker/macro/mudst/fwd_afterburner_db.C(
//     "<MuDst>",<nEv>,0,0,"",false,false,false,false,1,false,0,true,450.,-40,100,
//     -1,true,false,true,false)'
//   cp fwd_blind_diag.root blind_<tag>.diag.root
//
// fwd_blind_diag.root is REWRITTEN by every run, so copy it immediately. It is
// not fcstrk.root, which holds the FCS-track histograms and none of these.
//
// BASELINE, mode 0, the WHOLE of st_fwd_23081001_raw_0000002, measured 2026-11-12.
// File blind_base1000.diag.root, kept as
//   /gpfs01/star/pwg_tasks/FwdCalib/akio/data/blind_base417.diag.root
// Asking the driver for 1000 events gets 417: that is every event in the file, it
// stops at EOF without saying so, and 417 is therefore the most this MuDst can
// give. The file name says 1000 because that is what was requested; the gpfs copy
// is named for what was actually processed. Count events with
//   tr -d '\000' < blind_<tag>.log | grep -c "StFttClusterPointMaker made"
//
//   combined significance  27.4
//   cells with >2 sigma    8 of 8   (weakest cell 6.1, strongest 14.5)
//   mean centre            dx +0.047 +- 0.020 cm    dy +0.000 +- 0.014 cm
//   centre RMS             0.040 cm
//   total excess           3489 entries
//   per cell, dx_V disk0-3 then dy_H disk0-3:
//     excess  +471  +239  +384  +342   +732  +428  +502  +391
//     sigma    9.8   6.1   8.4   8.1   14.5   9.4  10.8   9.4
//     centre +.056 +.042 +.062 +.023  +.002 -.047 +.002 +.039
//     ctrErr  .033  .053  .038  .039   .022  .035  .030  .034
//
// ONE LEAD THIS BASELINE OPENS, recorded so it is not rediscovered: dx is +0.047
// +- 0.020 cm while dy is +0.000 +- 0.014. That is 2.4 sigma, so it is a LEAD and
// not a result -- but all four V cells are positive and all four errors are of
// the size of the offset, which is the shape a genuine ~0.5 mm offset in the
// V-strip (dx) coordinate would have, and not the shape of noise. The 60-event
// baseline points the same way -- dx +0.065 +- 0.043, dy -0.021 +- 0.036 -- but
// that is NOT independent confirmation: those 60 events are the first 60 of these
// 417, the same data counted twice. Do not chase this before a DIFFERENT file
// reproduces it. One run cannot separate a coordinate offset from a feature of
// run 23081001, and the obvious next test is a second run, not more events of
// this one.
//
// WINDOW STABILITY on the same file. The VERDICT is robust; the combined NUMBER
// is not, so only ever compare runs made with identical windows -- which is why
// the defaults are baked in as arguments and should be left alone unless you
// re-baseline:
//
//     sigWin  sideband    combined  cells  centre RMS
//       0.4    2.0-6.0      23.2     8/8     0.034
//       0.6    2.0-6.0      27.4     8/8     0.040   <- the default
//       0.8    2.0-6.0      30.4     8/8     0.054
//       0.6    1.5-4.0      20.4     8/8     0.057
//       0.6    3.0-8.0      32.8     8/8     0.033
//
// At 60 events the 1.5-4.0 sideband was the one weak config, 7/8. At full
// statistics it is 8/8 like the rest, so that weakness was the statistics and not
// the window -- the earlier reading of it (sidebands catching peak tails) was
// over-read. It is still the lowest combined figure of the five, for that reason,
// so keep the sideband at least 5 peak sigma out anyway.
//
// EARLIER BASELINE, 60 events of the same file, kept only to show what this
// statistics buys: 12.3 sigma, 8/8, centre RMS 0.071 cm, 621 excess. The verdict
// was already right at 60 events, which is what makes the test usable for a quick
// before/after; what 417 events buys is the ERRORS, and with them the ability to
// say that a centre shift of 0.02-0.03 cm is or is not real.

void fbrOne( TFile *f, const char *hname, double sigWin, double bkgLo, double bkgHi,
             double &exc, double &var, double &ctr, double &cte, double &sg,
             int &nCell, int &nSeen )
{
    exc = 0; var = 0; ctr = 0; cte = 0; sg = 0;
    TH1 *h = (TH1 *) f->Get( hname );
    if ( !h ) { printf("    %-28s MISSING\n", hname); return; }

    double nSig = 0, nBkg = 0, sumD = 0, sumD2 = 0;
    // One pass over the bins. Signal and sideband are both symmetric in d, so
    // only |centre| matters for the window test.
    for ( int ib = 1; ib <= h->GetNbinsX(); ib++ ){
        const double d = h->GetXaxis()->GetBinCenter(ib);
        const double c = h->GetBinContent(ib);
        const double ad = fabs(d);
        if ( ad < sigWin )                 { nSig += c; sumD += c * d; sumD2 += c * d * d; }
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
    // Error on the centre. The numerator sumD is Poisson over the bins, so
    // var(sumD) = sum(c*d^2) -- and that sum runs over the BACKGROUND entries in
    // the window too, which contribute nothing to <sumD> but all of their
    // variance. Dividing by the excess is what makes a centre on a weak peak
    // sitting in a thick background come out with an honestly large error. The
    // error on exc itself is a second-order correction and is left out.
    cte = ( exc > 0 ) ? sqrt( sumD2 ) / exc : 0;

    nCell++;
    if ( sg > 2.0 ) nSeen++;
    printf("    %-28s  N %7.0f  bkg %7.0f  excess %+8.0f  %5.1f sig  centre %+6.3f +- %.3f cm\n",
           hname, nSig, k * nBkg, exc, sg, ctr, cte);
}

// One file. Returns the three headline numbers through the arguments.
void fbrFile( const char *file, double sigWin, double bkgLo, double bkgHi,
              double &combSig, int &nSeen, double &ctrRms, int &nCell, double &totExc,
              double &mCtrV, double &eCtrV, double &mCtrH, double &eCtrH )
{
    combSig = 0; nSeen = 0; ctrRms = 0; nCell = 0; totExc = 0;
    mCtrV = 0; eCtrV = 0; mCtrH = 0; eCtrH = 0;
    TFile *f = TFile::Open( file );
    if ( !f || f->IsZombie() ){ printf("  %s -- CANNOT OPEN\n", file); return; }

    printf("  %s\n", file);
    printf("    signal |d| < %.2f cm,  sideband %.2f < |d| < %.2f cm\n", sigWin, bkgLo, bkgHi);

    // Fixed arrays, not std::vector: CINT drops local STL containers in a macro.
    double cExc[8], cVar[8], cCtr[8], cCte[8], cSg[8];
    char   nm[8][64];
    for ( int ia = 0; ia < 4; ia++ ) sprintf( nm[ia],     "hBlindDxAll_V_disk%d", ia );
    for ( int ib2 = 0; ib2 < 4; ib2++ ) sprintf( nm[4+ib2], "hBlindDyAll_H_disk%d", ib2 );

    double sumExc = 0, sumVar = 0, sumC2 = 0;
    int    nCtr = 0;
    for ( int ic = 0; ic < 8; ic++ ){
        fbrOne( f, nm[ic], sigWin, bkgLo, bkgHi,
                cExc[ic], cVar[ic], cCtr[ic], cCte[ic], cSg[ic], nCell, nSeen );
        sumExc += cExc[ic];
        sumVar += cVar[ic];
        // Only cells with a positive excess have a meaningful centre.
        if ( cExc[ic] > 0 ){ sumC2 += cCtr[ic] * cCtr[ic]; nCtr++; }
    }
    combSig = ( sumVar > 0 ) ? sumExc / sqrt(sumVar) : 0;
    ctrRms  = ( nCtr > 0 )   ? sqrt( sumC2 / nCtr )  : 0;
    totExc  = sumExc;

    printf("    ---- total excess %+.0f   COMBINED %.1f sigma   cells >2sig %d/%d   centre RMS %.3f cm\n",
           sumExc, combSig, nSeen, nCell, ctrRms);

    // The two orientations measure DIFFERENT coordinates -- V strips give dx, H
    // strips give dy -- so a common offset in one and not the other is a physical
    // statement about that coordinate, not noise, while centre RMS mixes the two
    // and hides it. Average each group over its four disks, inverse-variance
    // weighted, and print both so the comparison is in front of you.
    double wSumV = 0, wV = 0, wSumH = 0, wH = 0;
    for ( int id = 0; id < 8; id++ ){
        if ( !(cExc[id] > 0) || !(cCte[id] > 0) ) continue;
        const double w = 1.0 / ( cCte[id] * cCte[id] );
        if ( id < 4 ){ wSumV += w * cCtr[id]; wV += w; }
        else         { wSumH += w * cCtr[id]; wH += w; }
    }
    const double mV = ( wV > 0 ) ? wSumV / wV : 0, eV = ( wV > 0 ) ? sqrt(1.0/wV) : 0;
    const double mH = ( wH > 0 ) ? wSumH / wH : 0, eH = ( wH > 0 ) ? sqrt(1.0/wH) : 0;
    printf("    ---- mean centre   dx (V strips) %+6.3f +- %.3f cm   dy (H strips) %+6.3f +- %.3f cm\n",
           mV, eV, mH, eH);
    mCtrV = mV; eCtrV = eV; mCtrH = mH; eCtrH = eH;
    f->Close();
}

void fwdBlindRegress( const char *fileA, const char *fileB = "",
                      double sigWin = 0.6, double bkgLo = 2.0, double bkgHi = 6.0 )
{
    printf("\n=== fwdBlindRegress: FTT-blind excess at zero ===\n");
    printf("    the hits were NOT added to the tracks, so this cannot be bought\n");
    printf("    with background the way mean chi2 can be\n\n");

    double sigA = 0, rmsA = 0, excA = 0, mvA = 0, evA = 0, mhA = 0, ehA = 0;
    int seenA = 0, cellA = 0;
    fbrFile( fileA, sigWin, bkgLo, bkgHi, sigA, seenA, rmsA, cellA, excA, mvA, evA, mhA, ehA );

    if ( !fileB || !fileB[0] ){
        printf("\n    SUMMARY  %-30s  %.1f sigma  %d/%d cells  centre RMS %.3f cm\n\n",
               fileA, sigA, seenA, cellA, rmsA);
        return;
    }

    printf("\n");
    double sigB = 0, rmsB = 0, excB = 0, mvB = 0, evB = 0, mhB = 0, ehB = 0;
    int seenB = 0, cellB = 0;
    fbrFile( fileB, sigWin, bkgLo, bkgHi, sigB, seenB, rmsB, cellB, excB, mvB, evB, mhB, ehB );

    printf("\n    %-34s %10s %10s %10s\n", "", "A(new)", "B(base)", "delta");
    printf("    %-34s %10.1f %10.1f %+10.1f\n", "combined significance", sigA, sigB, sigA - sigB);
    printf("    %-34s %8d/%-1d %8d/%-1d %+10d\n", "cells above 2 sigma", seenA, cellA, seenB, cellB, seenA - seenB);
    printf("    %-34s %10.3f %10.3f %+10.3f\n", "centre RMS (cm, lower better)", rmsA, rmsB, rmsA - rmsB);
    // The deltas that carry an error, so they can actually be judged. The two
    // files are independent runs, so the errors add in quadrature.
    const double dV = mvA - mvB, sdV = sqrt( evA*evA + evB*evB );
    const double dH = mhA - mhB, sdH = sqrt( ehA*ehA + ehB*ehB );
    printf("    %-34s %10.3f %10.3f  %+.3f +- %.3f%s\n", "mean centre dx, V strips (cm)",
           mvA, mvB, dV, sdV, ( sdV > 0 && fabs(dV) > 2.0*sdV ) ? "  <- MOVED" : "");
    printf("    %-34s %10.3f %10.3f  %+.3f +- %.3f%s\n", "mean centre dy, H strips (cm)",
           mhA, mhB, dH, sdH, ( sdH > 0 && fabs(dH) > 2.0*sdH ) ? "  <- MOVED" : "");
    // The easiest way to fool yourself with this tool is to compare two runs of
    // different LENGTH: more events raise the significance on their own, and every
    // headline number here then moves for a reason that has nothing to do with the
    // change under test. The total excess is proportional to the event count, so a
    // large ratio between the two files is the signature. Say so loudly.
    const double rExc = ( excB > 0 ) ? excA / excB : 0;
    if ( excA > 0 && excB > 0 && ( rExc > 1.5 || rExc < 0.667 ) ){
        printf("\n    *** WARNING: total excess differs by %.2fx (%.0f vs %.0f).\n", rExc, excA, excB);
        printf("    *** These two runs almost certainly saw DIFFERENT NUMBERS OF EVENTS,\n");
        printf("    *** and none of the deltas below mean anything until that is fixed.\n");
        printf("    *** Count them:  tr -d '\\000' < blind_<tag>.log | grep -c \"PointMaker made\"\n");
    }
    printf("\n    Read it as: significance and cell count UP, centre RMS DOWN = better.\n");
    printf("    Nothing here is a p-value; the cells share tracks, so the combined\n");
    printf("    figure is a summary statistic for tracking changes, not a discovery\n");
    printf("    claim. Use the same input file and event count on both sides.\n\n");
}
