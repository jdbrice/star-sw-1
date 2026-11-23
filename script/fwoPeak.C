// fwoPeak.C -- the FST wedge-to-wedge overlap width, from the RIDGE POSITION
// of the pair-sum spectrum.
//
//   root -l -b -q 'script/fwoPeak.C("merged.root","peak_summary.root")'
//   root -l -b -q 'script/fwoPeak.C("merged.root","",0)'     // efficiency off
//
// WHAT ONE CELL CONTAINS.
//
// For a junction between two wedges and one radial band, the pair map holds,
// for every pair of hits the two wedges recorded at the same radius, how far
// each hit sat from its own wedge's edge: a from one side, b from the other.
// If the two wedges overlap azimuthally by W strips then EVERY pair inside the
// overlap satisfies
//
//     a + b = W - 1       exactly,
//
// because a + b measures the angular distance between the two wedge edges, not
// where the particle went. So the pair map is a LINE along the anti-diagonal
// and the position of that line IS the overlap width. Rates, efficiencies and
// occupancies scale a spectrum; they cannot translate it.
//
// Around the line sit two things that are not the overlap: a pedestal of
// uncorrelated pairs, flat per CELL, and a falling tail from wide clusters and
// delta rays. The pedestal is flat per cell but NOT flat in s, because the
// number of (a,b) cells with a + b = s grows like (s+1). So this macro works
// in the DENSITY -- counts at sum s divided by the number of cells that have
// that sum -- in which a flat map is flat and a ridge is a ridge.
//
// THE INNER SENSORS HAVE NO RIDGE, and should not: 128 strips at a pitch of
// 30/128 deg is exactly 30 deg on a 30 deg wedge pitch, so their design
// overlap is zero. The macro reports that as "no ridge" rather than inventing
// a number, and everything quantitative here is OUTER ONLY.

#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TString.h"

const int    kPNS     = 12;        // pair-map slots per side
const double kPPitch  = 30.0/128.0;
const double kPRad[8] = {6.4375, 9.3125, 12.1875, 15.0625,
                         17.9375, 20.8125, 23.6875, 26.5625};   // band centres, cm
const double kPDesOut = 4.2667;    // design outer overlap: 1.0 deg = 4.267 strips
// A wedge whose fan vertex sits delta INWARD of the beam axis looks angularly
// wider at radius r by 2 sin(alpha) delta / r, alpha = 15.5 deg for the outer
// silhouette. In strips that is kPKout * delta / r, with
// kPKout = 2 sin(15.5 deg) / (pitch in radians) = 130.66.
const double kPKout   = 130.66;    // strips of apparent widening per (cm / cm)
const double kPMinEnt = 50;
const double kPMinSig = 2.0;       // the ridge must stand this many x above its pedestal

// folded per-wedge efficiency, normalised to the bulk of that wedge
void fwoPEff(TH1F *h, double *eff)
{
   for (int pa = 0; pa < kPNS; pa++) eff[pa] = 1.0;
   if (!h) return;
   double bulk = 0; int nbu = 0;
   for (int pb = 20; pb <= 107; pb++) { bulk += h->GetBinContent(pb + 1); nbu++; }
   if (nbu) bulk /= nbu;
   if (bulk <= 0) return;
   for (int pc = 0; pc < kPNS; pc++)
      eff[pc] = (h->GetBinContent(pc + 1) + h->GetBinContent(127 - pc + 1)) / (2.0 * bulk);
}

// Ridge position for one cell, in strips, by reference in dOut; -1 if none.
//   dropEdge = 1 excludes slot 0 on both sides.
//   mode  0 = 3-bin centroid, 1 = 5-bin centroid, 2 = parabola vertex,
//         3 = half-maximum crossing above the ridge.
//   allowLow = 1 lets the ridge sit at the bottom of the s range. Pass it ONLY
//     for the OUTER bands, where the design overlap is 1.0 deg and a reduced
//     one is exactly what is being measured. The inner sensors have design
//     overlap ZERO, and a narrow peak at the bottom of their range is the
//     edge-cluster population -- finite cluster size and delta rays putting a
//     hit in both wedges' first strips when the two edges coincide. Measured on
//     the 2026-11-18 campaign: inner cells carry 2000-13000 per cell at s = 2,3
//     while OUTER within-half junctions at the same radius, where a healthy
//     ridge sits higher up, carry only 600-830 there. No significance cut
//     separates the two -- a geometric back-extrapolation of the tail still
//     passes the inner peaks at ratio 4 -- so the separation has to come from
//     the design, and with allowLow = 0 the inner bands behave exactly as they
//     did before this was added (they must show no ridge, which is the control).
// The four modes are deliberately different functions of the same numbers:
// agreement between them is the statement that the answer belongs to the data.
double fwoPCell(TH2F *h, double *effA, double *effB, int dropEdge,
                double *dOut, double *pkOut, int mode, int allowLow)
{
   *dOut = -1; *pkOut = 0;
   if (!h) return 0;

   double cor[144];
   for (int qa = 0; qa < kPNS; qa++)
      for (int qb = 0; qb < kPNS; qb++) {
         double raw = h->GetBinContent(qa + 1, qb + 1);
         double wgt = 0.5 * (effA[qa] * effB[qb] + effB[qa] * effA[qb]);
         cor[qa * 12 + qb] = (wgt > 0) ? raw / wgt : 0;
      }

   double den[24]; double ncl[24];
   for (int qc = 0; qc < 24; qc++) { den[qc] = 0; ncl[qc] = 0; }
   int lo = dropEdge ? 1 : 0;
   double nRaw = 0;
   for (int qd = lo; qd < kPNS; qd++)
      for (int qe = lo; qe < kPNS; qe++) {
         int ss = qd + qe;
         den[ss] += cor[qd * 12 + qe];
         ncl[ss] += 1;
         nRaw    += h->GetBinContent(qd + 1, qe + 1);
      }
   for (int qf = 0; qf < 24; qf++) if (ncl[qf] > 0) den[qf] /= ncl[qf];
   if (nRaw < kPMinEnt) return nRaw;

   // The lowest s bin this map may be trusted at, which is NOT simply
   // the lowest one that exists.
   //
   // Slot 0 on each side is where a cluster straddling the physical boundary
   // lands, so with dropEdge = 0 the s = 0 bin can be the biggest in the map
   // without being a ridge -- 8000-10000 per cell at r = 17.9 cm against a
   // pedestal of 500-900 -- and s = 1 carries the asymmetric half of the same
   // population. So route 0 is trusted from s = 1 up and must never USE s = 0,
   // for the search, for a pedestal anchor, or in the centroid.
   //
   // With dropEdge = 1 slot 0 is gone from the map altogether, so there is no
   // straddle population at all and the lowest bin that EXISTS, s = 2, is
   // trustworthy. It used to start at 1 + 2*lo = 3 for symmetry with route 0,
   // which cost route 1 every ridge below W = 4 -- that is, every seam.
   // kPASrc: lowest bin the ridge may be found in. kPAFlr: floor for pedestal
   // anchors and for the centroid. With allowLow = 0 both collapse to what the
   // code did before -- search from 1 + 2*lo, anchors floored at 2*lo.
   int kPASrc = allowLow ? (lo ? 2 * lo : 1) : (1 + 2 * lo);
   int kPAFlr = allowLow ? (lo ? 2 * lo : 1) : (2 * lo);

   int ip = -1; double pv = 0;
   for (int qg = kPASrc; qg <= 10; qg++)
      if (den[qg] > pv) { pv = den[qg]; ip = qg; }
   if (ip < 0) return nRaw;

   // Pedestal under the ridge: a straight line through two anchor bins, one
   // below and one above. When the ridge sits so low that the lower anchor
   // would fall below kPAFlr -- on the straddle bin for route 0, or off the map
   // for route 1 -- take BOTH anchors from the high side and extrapolate back.
   // Anchoring on the straddle bin inflates the pedestal by an order of
   // magnitude and kPMinSig then rejects a real ridge: that is what killed four
   // of the five seam cells in the lowest outer band, which hold ~100k pairs
   // each (note_fwo_r4_seams_20261120.txt). Extrapolating a straight line back
   // under a convex pedestal UNDERSTATES it, so this errs towards accepting a
   // ridge and towards a slightly over-subtracted centroid; the four
   // interpolation modes bracket what that is worth.
   int lb, rb;
   if (allowLow && ip - 2 < kPAFlr) {
      lb = ip + 3; rb = ip + 5;                         // one-sided, extrapolated
   } else {
      lb = ip - 2; rb = ip + 3;
      if (lb < kPAFlr) lb = kPAFlr;                     // the rule as it always was
   }
   if (lb > 22) lb = 22;
   if (rb > 22) rb = 22;
   if (rb == lb) return nRaw;
   double pl = den[lb], pr = den[rb];
   double sl = (pr - pl) / (rb - lb);
   double pedAtPk = pl + sl * (ip - lb);
   if (pedAtPk <= 0 || pv < kPMinSig * pedAtPk) return nRaw;    // no ridge here
   *pkOut = pv / pedAtPk;

   double n0 = den[ip]     - (pl + sl * (ip - lb));
   double nm = den[ip - 1] - (pl + sl * (ip - 1 - lb));
   double np = den[ip + 1] - (pl + sl * (ip + 1 - lb));
   if (ip - 1 < kPAFlr) nm = 0;     // never let the straddle bin into the shape
   if (nm < 0) nm = 0;
   if (np < 0) np = 0;
   if (n0 <= 0) return nRaw;

   if (mode == 2) {
      double dn = nm - 2 * n0 + np;
      if (fabs(dn) < 1e-9) return nRaw;
      double vx = ip - 0.5 * (np - nm) / dn;
      if (vx < ip - 1 || vx > ip + 1) return nRaw;
      *dOut = vx + 1.0;
      return nRaw;
   }
   if (mode == 3) {
      double hx = -1;
      for (int qi = ip; qi < 22; qi++) {
         double va = den[qi]     - (pl + sl * (qi - lb));
         double vb = den[qi + 1] - (pl + sl * (qi + 1 - lb));
         if (va >= 0.5 * n0 && vb < 0.5 * n0) { hx = qi + (va - 0.5 * n0) / (va - vb); break; }
      }
      if (hx < 0) return nRaw;
      *dOut = hx;
      return nRaw;
   }

   int half = (mode == 1) ? 2 : 1;
   double sw = 0, ssw = 0;
   for (int qh = ip - half; qh <= ip + half; qh++) {
      if (qh < kPAFlr || qh > 22) continue;  // same floor as the search
      double net = den[qh] - (pl + sl * (qh - lb));
      if (net < 0) net = 0;
      sw += net; ssw += net * qh;
   }
   if (sw <= 0) return nRaw;
   *dOut = ssw / sw + 1.0;
   return nRaw;
}

void fwoPeak(const char *inFile = "", const char *outSum = "", int useEff = 1)
{
   TFile *f = TFile::Open(inFile);
   if (!f || f->IsZombie()) { printf("cannot open %s\n", inFile); return; }
   printf("\n======== fwoPeak: ridge-position estimator on %s\n", inFile);

   double effO[432]; double effI[432];
   for (int za = 0; za < 432; za++) { effO[za] = 1.0; effI[za] = 1.0; }
   if (useEff) {
      for (int zb = 0; zb < 3; zb++)
         for (int zc = 0; zc < 12; zc++) {
            int zx = zb * 12 + zc;
            fwoPEff((TH1F *) f->Get(Form("hPSWO_D%d_W%02d", zb + 1, zc + 1)), &effO[zx * 12]);
            fwoPEff((TH1F *) f->Get(Form("hPSWI_D%d_W%02d", zb + 1, zc + 1)), &effI[zx * 12]);
         }
   } else {
      printf("   *** efficiency correction DISABLED: control run ***\n");
   }

   // Pall is FLAT: [mode][route][cell], 4 x 2 x 288. CINT will not take a 3D
   // array here, and a flat one is unambiguous anyway.
   double Pall[2304]; double PN[288]; double PK[288];
   for (int zd = 0; zd < 2304; zd++) Pall[zd] = -1;
   for (int ze = 0; ze < 288; ze++) { PN[ze] = 0; PK[ze] = 0; }

   for (int ba = 0; ba < 3; ba++)
      for (int bb = 0; bb < 12; bb++) {
         int xA = ba * 12 + bb, xB = ba * 12 + (bb + 1) % 12;
         for (int bc = 0; bc < 8; bc++) {
            int ix = (ba * 12 + bb) * 8 + bc;
            TH2F *hC = (TH2F *) f->Get(Form("hPairJ_D%d_J%02d_R%d", ba + 1, bb + 1, bc));
            double *eA = (bc < 4) ? &effI[xA * 12] : &effO[xA * 12];
            double *eB = (bc < 4) ? &effI[xB * 12] : &effO[xB * 12];
            for (int bd = 0; bd < 4; bd++)
               for (int be = 0; be < 2; be++) {
                  double vv, kk;
                  // bc 0-3 are the inner sensor (design overlap zero), 4-7 the outer
                  double nn = fwoPCell(hC, eA, eB, be, &vv, &kk, bd, bc >= 4 ? 1 : 0);
                  Pall[(bd * 2 + be) * 288 + ix] = vv;
                  if (bd == 0 && be == 0) { PN[ix] = nn; PK[ix] = kk; }
               }
         }
      }

   double *P0 = &Pall[0];          // mode 0, route 0
   double *P1 = &Pall[288];        // mode 0, route 1

   // machine-readable dump of every cell, for anything downstream
   for (int ya = 0; ya < 288; ya++)
      printf("CELL %d %2d %d %8.4f %8.4f %10.0f\n",
             ya / 96 + 1, (ya / 8) % 12 + 1, ya % 8, P0[ya], P1[ya], PN[ya]);

   printf("\nRIDGE POSITION per cell, route 0 / route 1, in strips.\n");
   printf("'.' = no ridge. The inner sensors have none, which is correct: their\n");
   printf("design overlap is zero. Design outer overlap = %.3f strips.\n", kPDesOut);
   for (int ca = 0; ca < 3; ca++) {
      printf("\n--- DISK %d ---          inner, design 0            |           outer, design %.2f\n  J  |",
             ca + 1, kPDesOut);
      for (int cb = 0; cb < 8; cb++) printf("   r%d       ", cb);
      printf("\n");
      for (int cc = 0; cc < 12; cc++) {
         printf(" %2d  |", cc + 1);
         for (int cd = 0; cd < 8; cd++) {
            int ix = (ca * 12 + cc) * 8 + cd;
            if (P0[ix] < 0 && P1[ix] < 0) printf("    .   .   ");
            else printf(" %5.2f/%5.2f", P0[ix], P1[ix]);
         }
         printf("%s\n", (cc == 5 || cc == 11) ? "  SEAM" : "");
      }
   }

   // ---- the per-junction number: a mean over the bands every junction has --
   // No fit. A two-parameter fit over four bands whose K/r lever arm only runs
   // from 7.9 to 5.2 is degenerate and swings the answer by +-2 strips. The
   // bands themselves do not: the width falls smoothly by ~0.1 strip per band,
   // the same way at every junction, so comparing like with like is enough.
   double WB[288];                 // [mode][route][junction], 4 x 2 x 36
   double NB[288];
   for (int da = 0; da < 288; da++) { WB[da] = -1; NB[da] = 0; }
   for (int db = 0; db < 4; db++)
      for (int dc = 0; dc < 2; dc++)
         for (int dd = 0; dd < 36; dd++) {
            double sm = 0; int sn = 0;
            for (int de = 5; de < 8; de++) {
               double vv = Pall[(db * 2 + dc) * 288 + dd * 8 + de];
               if (vv > 0) { sm += vv; sn++; }
            }
            WB[(db * 2 + dc) * 36 + dd] = (sn == 3) ? sm / sn : -1;
            NB[(db * 2 + dc) * 36 + dd] = sn;
         }

   printf("\n\n======== PER-JUNCTION overlap width, mean over r5-r7 (the bands every\n");
   printf("   junction has, seams included), in strips. Design = %.3f.\n", kPDesOut);
   printf("\n  D  J |  route 0   route 1   diff   |  dev from the within-half mean\n");
   for (int ea = 0; ea < 3; ea++) {
      double wm = 0; int wn = 0;
      for (int eb = 0; eb < 12; eb++) {
         if (eb == 5 || eb == 11) continue;
         double vv = WB[ea * 12 + eb];
         if (vv > 0) { wm += vv; wn++; }
      }
      if (wn) wm /= wn;
      for (int ec = 0; ec < 12; ec++) {
         int jx = ea * 12 + ec;
         double v0 = WB[jx], v1 = WB[36 + jx];
         if (v0 < 0) { printf("  %d %2d |   (no ridge)%s\n", ea + 1, ec + 1,
                              (ec == 5 || ec == 11) ? "                     SEAM" : ""); continue; }
         printf("  %d %2d | %8.3f %8.3f %6.3f  | %+7.3f  %s\n", ea + 1, ec + 1, v0, v1,
                (v1 > 0) ? v1 - v0 : 0, v0 - wm,
                (ec == 5 || ec == 11) ? "SEAM" : ((ec % 2 == 0) ? "odd junction" : "even junction"));
      }
      printf("        disk %d within-half mean %7.3f strips\n", ea + 1, wm);
   }

   // ---- band by band: the seam, with no fit and no extrapolation ----------
   printf("\n\n======== THE HSS HALF SEAM, band by band\n");
   printf("   junctions 6 (wedges 6|7) and 12 (wedges 12|1) are the two half\n");
   printf("   boundaries: half 0 is wedges 1-6, half 1 is wedges 7-12, per\n");
   printf("   StFstDb::halfId. That label comes from code, not from this data.\n");
   printf("\n   r-band   r[cm] | within-half (n) |   seam (n)   |  difference\n");
   for (int fa = 4; fa < 8; fa++) {
      double wm2 = 0; int wn2 = 0; double sm2 = 0; int sn2 = 0;
      for (int fb = 0; fb < 36; fb++) {
         double vv = P0[fb * 8 + fa];
         if (vv < 0) continue;
         int jj = fb % 12;
         if (jj == 5 || jj == 11) { sm2 += vv; sn2++; } else { wm2 += vv; wn2++; }
      }
      if (!wn2 || !sn2) continue;
      double df = sm2 / sn2 - wm2 / wn2;
      printf("     r%d    %6.2f |  %6.3f  (%2d)  |  %6.3f (%d) | %+7.3f strips = %+7.4f deg\n",
             fa, kPRad[fa], wm2 / wn2, wn2, sm2 / sn2, sn2, df, df * kPPitch);
   }

   // ---- the closure sum: the one ABSOLUTE number here ---------------------
   // Each junction measures a width, not a difference, so the twelve of them
   // are tied to the ring:
   //
   //     sum_j W_j(r) = sum_w A_w(r) - 360 deg
   //
   // with A_w the angular extent of wedge w's outer silhouette at radius r.
   // Everything else on this page is a difference between junctions and is
   // blind to this; this is the only place it is visible. The design value is
   // 12 x 1.0 deg, so any wexcess says the twelve silhouettes together look
   // wider than 12 x 31 deg -- and HOW it behaves with radius says why:
   // a wedge seated radially inward looks wider like 1/r, while an error in
   // where the analysis puts the wedge edge is a constant number of strips.
   printf("\n\n======== THE CLOSURE SUM: sum of the 12 overlaps vs the design 12 x 4.267\n");
   printf("   a missing seam is filled from the other seam of the same disk\n");
   printf("\n   band   r[cm] disk |  sum W   excess  per wedge | excess*r | delta[mm] if radial\n");
   double CLO[12]; double CFIT[5];
   for (int na = 0; na < 12; na++) CLO[na] = -999;
   for (int nk = 0; nk < 5; nk++) CFIT[nk] = 0;
   for (int nb = 4; nb < 8; nb++)
      for (int nc = 0; nc < 3; nc++) {
         double wjv[12]; int nbad = 0;
         for (int nd = 0; nd < 12; nd++) wjv[nd] = P0[(nc * 12 + nd) * 8 + nb];
         if (wjv[5] < 0 && wjv[11] > 0)      wjv[5]  = wjv[11];
         else if (wjv[11] < 0 && wjv[5] > 0) wjv[11] = wjv[5];
         double wtot = 0;
         for (int ne = 0; ne < 12; ne++) { if (wjv[ne] < 0) nbad = 1; else wtot += wjv[ne]; }
         if (nbad) { printf("    r%d   %6.2f %4d |  (a junction is missing in this band)\n", nb, kPRad[nb], nc + 1); continue; }
         double wexc = wtot - 12 * kPDesOut;
         double wper = wexc / 12;
         CLO[nc * 4 + nb - 4] = wper;
         printf("    r%d   %6.2f %4d | %6.2f %+8.3f %+10.3f | %8.3f | %8.3f\n",
                nb, kPRad[nb], nc + 1, wtot, wexc, wper, wper * kPRad[nb],
                wper * kPRad[nb] / kPKout * 10.0);
      }

   // which of the two shapes describes it: constant in strips, or C/r?
   printf("\n   averaged over the disks that have the band, and the two hypotheses:\n");
   printf("   band   r[cm]  per wedge [strips]\n");
   double ybar[4]; double rbar[4]; int ny = 0;
   for (int nf = 4; nf < 8; nf++) {
      double sm = 0; int sn = 0;
      for (int ng = 0; ng < 3; ng++) if (CLO[ng * 4 + nf - 4] > -900) { sm += CLO[ng * 4 + nf - 4]; sn++; }
      if (!sn) continue;
      ybar[ny] = sm / sn; rbar[ny] = kPRad[nf]; ny++;
      printf("    r%d   %6.2f  %+8.3f   (%d disk%s)\n", nf, kPRad[nf], sm / sn, sn, (sn == 1) ? "" : "s");
   }
   if (ny > 2) {
      double mflat = 0;
      for (int nh = 0; nh < ny; nh++) mflat += ybar[nh];
      mflat /= ny;
      double cfit = 0, csum = 0;
      for (int ni = 0; ni < ny; ni++) { cfit += ybar[ni] / rbar[ni]; csum += 1.0 / (rbar[ni] * rbar[ni]); }
      cfit /= csum;
      double qflat = 0, qrad = 0;
      for (int nj = 0; nj < ny; nj++) {
         qflat += (ybar[nj] - mflat) * (ybar[nj] - mflat);
         qrad += (ybar[nj] - cfit / rbar[nj]) * (ybar[nj] - cfit / rbar[nj]);
      }
      printf("\n   flat in strips : %+.3f strips            residual rms %.4f\n", mflat, sqrt(qflat / ny));
      printf("   C / r          : C = %.2f                 residual rms %.4f\n", cfit, sqrt(qrad / ny));
      printf("   the C/r reading means every wedge seated %.2f mm INWARD of nominal.\n", cfit / kPKout * 10.0);
      CFIT[0] = mflat;  CFIT[1] = sqrt(qflat / ny);
      CFIT[2] = cfit;   CFIT[3] = sqrt(qrad / ny);
      CFIT[4] = cfit / kPKout * 10.0;
   }

   // ---- the alternating mode, under four readings of the same ridge -------
   // Junction j joins wedge j and wedge j+1, so EVERY junction pairs one
   // odd-numbered wedge with one even-numbered one. An alternating per-wedge
   // RADIAL seating therefore cancels identically in rho_w + rho_(w+1) and
   // cannot produce an alternating junction signal. An alternating per-wedge
   // ROTATION gives exactly one, of amplitude 2 x the rotation.
   printf("\n\n======== THE ALTERNATING MODE, under four readings of the ridge\n");
   const char *inm[4];
   inm[0] = "3-bin centroid"; inm[1] = "5-bin centroid";
   inm[2] = "parabola vertex"; inm[3] = "half-max crossing";
   for (int ga = 0; ga < 4; ga++) {
      printf("\n   --- %s\n", inm[ga]);
      for (int gb = 0; gb < 3; gb++) {
         double wm3 = 0; int wn3 = 0;
         for (int gc = 0; gc < 12; gc++) {
            if (gc == 5 || gc == 11) continue;
            double vv = WB[(ga * 2) * 36 + gb * 12 + gc];
            if (vv > 0) { wm3 += vv; wn3++; }
         }
         if (wn3 < 9) { printf("     disk %d: only %d usable junctions\n", gb + 1, wn3); continue; }
         wm3 /= wn3;
         printf("     disk %d:", gb + 1);
         double od = 0; int on = 0; double ev = 0; int en = 0;
         for (int gd = 0; gd < 12; gd++) {
            double vq = WB[(ga * 2) * 36 + gb * 12 + gd];
            if (vq < 0) { printf("    .  "); continue; }
            printf(" %+6.3f", vq - wm3);
            if (gd == 5 || gd == 11) continue;
            if (gd % 2 == 0) { od += vq - wm3; on++; } else { ev += vq - wm3; en++; }
         }
         printf("  | odd %+6.3f even %+6.3f  ODD-EVEN %+6.3f strips\n",
                (on) ? od / on : 0, (en) ? ev / en : 0,
                ((on) ? od / on : 0) - ((en) ? ev / en : 0));
      }
   }

   printf("\n   and per radial band, to tell a rotation (flat in angle) from a\n");
   printf("   translation (falls like 1/r):\n");
   printf("   band    r[cm]  disk1   disk2   disk3  |  mean    mean[deg]\n");
   for (int ha = 4; ha < 8; ha++) {
      double ms = 0; int mn = 0;
      printf("    r%d   %6.2f", ha, kPRad[ha]);
      for (int hb = 0; hb < 3; hb++) {
         double od2 = 0; int on2 = 0; double ev2 = 0; int en2 = 0;
         for (int hc = 0; hc < 12; hc++) {
            if (hc == 5 || hc == 11) continue;
            double vv = P0[(hb * 12 + hc) * 8 + ha];
            if (vv < 0) continue;
            if (hc % 2 == 0) { od2 += vv; on2++; } else { ev2 += vv; en2++; }
         }
         if (!on2 || !en2) { printf("    .   "); continue; }
         double dq = od2 / on2 - ev2 / en2;
         printf(" %+7.3f", dq);
         ms += dq; mn++;
      }
      if (mn) printf("  | %+6.3f  %+8.4f\n", ms / mn, ms / mn * kPPitch);
      else printf("\n");
   }

   // ---- unfold the per-wedge rotation -------------------------------------
   // junction j measures d_j - d_(j+1). Subtract the mean -- forced, since the
   // differences sum to zero identically round a closed ring -- walk the ring
   // by cumulative sum from d_1 = 0, then fix the one free constant by
   // zero-mean. The null space of the cyclic first difference is exactly the
   // constant vector, a rotation of the whole disk, which no overlap can see.
   double ROT[72]; double ROTA[72];
   for (int ia = 0; ia < 72; ia++) { ROT[ia] = 0; ROTA[ia] = 0; }
   printf("\n\n======== PER-WEDGE ROTATION d_w, unfolded, in strips\n");
   for (int ib = 0; ib < 2; ib++) {
      for (int ic = 0; ic < 3; ic++) {
         // ONE MISSING JUNCTION IS NOT A ZERO.
         // Removing a junction from the ring leaves the chain connected -- it
         // is a path rather than a cycle -- so the eleven measured junctions
         // still fix every wedge relative to its neighbours. What they do NOT
         // fix is the common level: with twelve junctions the closure identity
         // sum(d_j - d_(j+1)) = 0 sets it, and with eleven it is free. Leaving
         // the missing junction at zero quietly asserts that it behaves like a
         // within-half junction, which is exactly what every other seam says it
         // does not. Where the missing junction is a SEAM and the OTHER seam of
         // the same disk is measured, fill it with that one instead. On the two
         // disks where both seams are measured they agree to 0.05 and 0.07
         // strips, so this is the better supported of the two assumptions --
         // but it IS an assumption and is flagged wherever it is used.
         double wf[12]; int nfill = -1;
         for (int iq = 0; iq < 12; iq++) wf[iq] = WB[ib * 36 + ic * 12 + iq];
         if (wf[5] < 0 && wf[11] > 0)      { wf[5]  = wf[11]; nfill = 5; }
         else if (wf[11] < 0 && wf[5] > 0) { wf[11] = wf[5];  nfill = 11; }

         double am = 0; int an = 0;
         for (int id = 0; id < 12; id++) if (wf[id] > 0) { am += wf[id]; an++; }
         if (an < 12) { printf("   route %d disk %d: only %d of 12 junctions, no unfold\n", ib, ic + 1, an); continue; }
         am /= an;
         // 'dlt'/'cum', not 'dd'/'cu': CINT refuses an array whose name was
         // a loop variable earlier in the same function.
         double dlt[12]; double cum[12];
         for (int ie = 0; ie < 12; ie++) dlt[ie] = wf[ie] - am;
         cum[0] = 0;
         for (int ig = 1; ig < 12; ig++) cum[ig] = cum[ig - 1] - dlt[ig - 1];
         double cmn = 0;
         for (int ih = 0; ih < 12; ih++) cmn += cum[ih];
         cmn /= 12;
         printf("   route %d disk %d:", ib, ic + 1);
         for (int ii = 0; ii < 12; ii++) {
            ROT[ib * 36 + ic * 12 + ii] = cum[ii] - cmn;
            printf(" %+6.3f", cum[ii] - cmn);
         }
         if (nfill >= 0) printf("   [junction %d not measured, set equal to the other seam]", nfill + 1);
         printf("\n");

         // THE OTHER ASSUMPTION, kept so the choice can be seen rather than
         // taken on trust: leave the missing junction out of the mean and give
         // it zero deviation, i.e. let it behave like a within-half junction.
         // Identical to the above whenever nothing had to be filled.
         double am2 = 0; int an2 = 0;
         for (int ir = 0; ir < 12; ir++) {
            double vv = WB[ib * 36 + ic * 12 + ir];
            if (vv > 0) { am2 += vv; an2++; }
         }
         if (an2 > 0) {
            am2 /= an2;
            double dl2[12]; double cu2[12];
            for (int is = 0; is < 12; is++) {
               double vv = WB[ib * 36 + ic * 12 + is];
               dl2[is] = (vv > 0) ? (vv - am2) : 0;
            }
            cu2[0] = 0;
            for (int it = 1; it < 12; it++) cu2[it] = cu2[it - 1] - dl2[it - 1];
            double cm2 = 0;
            for (int iu = 0; iu < 12; iu++) cm2 += cu2[iu];
            cm2 /= 12;
            for (int iv = 0; iv < 12; iv++) ROTA[ib * 36 + ic * 12 + iv] = cu2[iv] - cm2;
         }
      }
   }

   // ---- summary file -------------------------------------------------------
   if (outSum && outSum[0]) {
      TFile *fo = new TFile(outSum, "RECREATE");
      TH1F *h0 = new TH1F("hPW0", "ridge W route 0 [strips], bin = (disk*12+jun)*8+r", 288, -0.5, 287.5);
      TH1F *h1 = new TH1F("hPW1", "ridge W route 1 [strips]", 288, -0.5, 287.5);
      TH1F *hN = new TH1F("hPNE", "raw pairs per cell", 288, -0.5, 287.5);
      TH1F *hK = new TH1F("hPPK", "ridge / pedestal ratio", 288, -0.5, 287.5);
      for (int ma = 0; ma < 288; ma++) {
         h0->SetBinContent(ma + 1, P0[ma]);
         h1->SetBinContent(ma + 1, P1[ma]);
         hN->SetBinContent(ma + 1, PN[ma]);
         hK->SetBinContent(ma + 1, PK[ma]);
      }
      for (int mb = 0; mb < 4; mb++)
         for (int mc = 0; mc < 2; mc++) {
            TH1F *hjw = new TH1F(Form("hPWB_I%d_R%d", mb, mc),
                                "junction width r5-r7 mean [strips], bin = disk*12+jun", 36, -0.5, 35.5);
            for (int md = 0; md < 36; md++) hjw->SetBinContent(md + 1, WB[(mb * 2 + mc) * 36 + md]);
         }
      for (int me = 0; me < 2; me++) {
         TH1F *hr = new TH1F(Form("hPRot%d", me), "d_w [strips], bin = disk*12+wedge", 36, -0.5, 35.5);
         for (int mf = 0; mf < 36; mf++) hr->SetBinContent(mf + 1, ROT[me * 36 + mf]);
      }
      // 1 for a junction whose width was filled from the other seam of the same
      // disk rather than measured, so a figure or table can say so.
      TH1F *hcl = new TH1F("hPClose", "silhouette excess per wedge [strips], bin = disk*4 + (band-4)",
                           12, -0.5, 11.5);
      for (int mi = 0; mi < 12; mi++) hcl->SetBinContent(mi + 1, (CLO[mi] > -900) ? CLO[mi] : 0);
      // 0 best flat value, 1 its rms, 2 best C of C/r, 3 its rms, 4 delta in mm
      TH1F *hcf = new TH1F("hPCloseFit", "closure-sum hypotheses", 5, -0.5, 4.5);
      for (int mj = 0; mj < 5; mj++) hcf->SetBinContent(mj + 1, CFIT[mj]);
      TH1F *hra = new TH1F("hPRotAlt", "d_w [strips] with the missing junction left at zero", 36, -0.5, 35.5);
      for (int mh = 0; mh < 36; mh++) hra->SetBinContent(mh + 1, ROTA[mh]);
      TH1F *hfl = new TH1F("hPFill", "junction width filled, not measured", 36, -0.5, 35.5);
      for (int mg = 0; mg < 36; mg++) {
         double vv = WB[mg];
         int    jq = mg % 12;
         int    ot = (jq == 5) ? 6 : ((jq == 11) ? -6 : 0);
         hfl->SetBinContent(mg + 1, (vv < 0 && ot != 0 && WB[mg + ot] > 0) ? 1 : 0);
      }
      fo->Write(); fo->Close();
      printf("\nwrote summary %s\n", outSum);
      f->cd();
   }
}
