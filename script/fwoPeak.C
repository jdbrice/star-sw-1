// fwoPeak.C -- the FST outer-sensor overlap width from the RIDGE POSITION of
// the pair-sum spectrum, instead of from a windowed centroid.
//
//   root -l -b -q 'script/fwoPeak.C("merged.root")'
//   root -l -b -q 'script/fwoPeak.C("merged.root","peak_summary.root")'
//
// WHY A SECOND ESTIMATOR EXISTS.
//
// fwoJunction.C takes W = <s> + 1 with <s> a background-subtracted centroid
// over the window s <= 8. That window contains three different populations:
//
//   * the overlap ridge itself, a near-delta line at s = W - 1, because every
//     pair in a true overlap satisfies a + b = W - 1 exactly;
//   * a pedestal of uncorrelated pairs, flat per CELL, which in s rises like
//     (s+1) because that is how many (a,b) cells have a + b = s;
//   * a falling tail above the ridge from wide clusters, delta rays and the
//     known 80x wide-cluster excess two strips inside the outer wedge edge.
//
// The centroid mixes all three, so it is biased by an amount that depends on
// the pedestal level and the tail shape -- both of which vary junction to
// junction. That bias is what made the per-wedge rotations estimator
// dependent. The ridge POSITION does not care about any of it.
//
// THE INNER SENSORS HAVE NO RIDGE AT ALL, which is correct: 128 strips at a
// pitch of 30/128 deg is exactly 30 deg on a 30 deg wedge pitch, so the design
// overlap is zero and there is nothing to find. This estimator reports that as
// "no peak" rather than returning the centroid of an empty window (which is
// ~6 strips, the value a flat window gives, and has no geometric content).
// Consequently the fit here is OUTER ONLY, two parameters, four radial bands.

#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TString.h"

const int    kPNS     = 12;        // pair-map slots per side
const double kPPitch  = 30.0/128.0;
const double kPRad[8] = {5.000, 7.875, 10.750, 13.625, 16.500, 19.375, 22.250, 25.125};
const double kPKout   = 130.66;    // dW[deg] = K * delta[cm] / r[cm], outer
const double kPDesOut = 1.0;       // design outer overlap, DEGREES
const double kPMinEnt = 50;
const double kPMinSig = 2.0;       // ridge must be this many x the pedestal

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

// Ridge position for one cell.
//   dropEdge = 1 excludes slot 0 on both sides, as route 1 does.
//   dOut receives the ridge centroid + 1, in strips; -1 when there is no ridge.
//   pkOut receives the ridge-to-pedestal ratio, for diagnostics.
double fwoPCell(TH2F *h, double *effA, double *effB, int dropEdge,
                double *dOut, double *pkOut, int mode)
{
   *dOut = -1; *pkOut = 0;
   if (!h) return 0;

   // efficiency-corrected map, symmetrised exactly as fwoJunction.C does
   double cor[144];
   for (int qa = 0; qa < kPNS; qa++)
      for (int qb = 0; qb < kPNS; qb++) {
         double raw = h->GetBinContent(qa + 1, qb + 1);
         double wgt = 0.5 * (effA[qa] * effB[qb] + effB[qa] * effA[qb]);
         cor[qa * 12 + qb] = (wgt > 0) ? raw / wgt : 0;
      }

   // project onto s = a + b as a DENSITY: the sum over the cells with that s,
   // divided by HOW MANY cells those are. A flat map is flat in this variable;
   // the raw projection is not, it rises like (s+1) and would fake a ridge.
   double den[24]; double ncl[24]; double nrw[24];
   for (int qc = 0; qc < 24; qc++) { den[qc] = 0; ncl[qc] = 0; nrw[qc] = 0; }
   int lo = dropEdge ? 1 : 0;
   double nRaw = 0;
   for (int qd = lo; qd < kPNS; qd++)
      for (int qe = lo; qe < kPNS; qe++) {
         int ss = qd + qe;
         den[ss] += cor[qd * 12 + qe];
         ncl[ss] += 1;
         nrw[ss] += h->GetBinContent(qd + 1, qe + 1);
         nRaw    += h->GetBinContent(qd + 1, qe + 1);
      }
   for (int qf = 0; qf < 24; qf++) if (ncl[qf] > 0) den[qf] /= ncl[qf];
   if (nRaw < kPMinEnt) return nRaw;

   // the ridge: the largest density in the physical range. Slot 0 of each side
   // is where a cluster straddling the boundary lands, so with dropEdge = 0 the
   // s = 0 cell can be the largest bin without being a ridge -- start at s = 1.
   int ip = -1; double pv = 0;
   for (int qg = 1 + 2 * lo; qg <= 10; qg++)
      if (den[qg] > pv) { pv = den[qg]; ip = qg; }
   if (ip < 0) return nRaw;

   // pedestal under the ridge: a straight line between the density two bins
   // below and three bins above, which is outside the ridge on both sides.
   int lb = ip - 2; if (lb < 2 * lo) lb = 2 * lo;
   int rb = ip + 3; if (rb > 22) rb = 22;
   double pl = den[lb], pr = den[rb];
   if (rb == lb) return nRaw;
   double sl = (pr - pl) / (rb - lb);

   double pedAtPk = pl + sl * (ip - lb);
   if (pedAtPk <= 0 || pv < kPMinSig * pedAtPk) return nRaw;   // no real ridge
   *pkOut = pv / pedAtPk;

   // sub-strip position of the ridge. FOUR INTERPOLATIONS, because the one
   // thing that must be checked is that the answer is a property of the data
   // and not of how the ridge is read off:
   //   mode 0  pedestal-subtracted centroid over the 3 bins around the ridge
   //   mode 1  the same over 5 bins
   //   mode 2  the vertex of a parabola through the 3 bins
   //   mode 3  the half-maximum crossing on the UPPER side of the ridge only
   // A ridge whose true width falls between two integers splits its counts
   // between those two bins, so the centroid is the natural interpolation; the
   // parabola and the half-max crossing are deliberately different functions
   // of the same three numbers.
   double n0 = den[ip]     - (pl + sl * (ip - lb));
   double nm = den[ip - 1] - (pl + sl * (ip - 1 - lb));
   double np = den[ip + 1] - (pl + sl * (ip + 1 - lb));
   if (ip - 1 < 2 * lo) nm = 0;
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
      // walk up from the ridge until the density falls through half the peak
      double hx = -1;
      for (int qi = ip; qi < 22; qi++) {
         double va = den[qi]     - (pl + sl * (qi - lb));
         double vb = den[qi + 1] - (pl + sl * (qi + 1 - lb));
         if (va >= 0.5 * n0 && vb < 0.5 * n0) { hx = qi + (va - 0.5 * n0) / (va - vb); break; }
      }
      if (hx < 0) return nRaw;
      *dOut = hx;             // the crossing is already about half a bin above the ridge
      return nRaw;
   }

   int half = (mode == 1) ? 2 : 1;
   double sw = 0, ssw = 0;
   for (int qh = ip - half; qh <= ip + half; qh++) {
      if (qh < 2 * lo || qh > 22) continue;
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
   // useEff = 0 leaves every weight at 1: the control that asks whether the
   // per-wedge efficiency correction is itself producing the structure. The
   // ridge POSITION should not care -- an efficiency scales a spectrum, it
   // does not move it -- and this is how that gets checked rather than argued.
   if (useEff)
      for (int zb = 0; zb < 3; zb++)
         for (int zc = 0; zc < 12; zc++) {
            int zx = zb * 12 + zc;
            fwoPEff((TH1F *) f->Get(Form("hPSWO_D%d_W%02d", zb + 1, zc + 1)), &effO[zx * 12]);
            fwoPEff((TH1F *) f->Get(Form("hPSWI_D%d_W%02d", zb + 1, zc + 1)), &effI[zx * 12]);
         }
   else
      printf("   *** efficiency correction DISABLED (control run) ***\n");

   double P0[288]; double P1[288]; double PK[288]; double PN[288];
   for (int zd = 0; zd < 288; zd++) { P0[zd] = P1[zd] = -1; PK[zd] = 0; PN[zd] = 0; }

   for (int ba = 0; ba < 3; ba++)
      for (int bb = 0; bb < 12; bb++) {
         int xA = ba * 12 + bb, xB = ba * 12 + (bb + 1) % 12;
         for (int bc = 0; bc < 8; bc++) {
            int ix = (ba * 12 + bb) * 8 + bc;
            TH2F *hC = (TH2F *) f->Get(Form("hPairJ_D%d_J%02d_R%d", ba + 1, bb + 1, bc));
            double *eA = (bc < 4) ? &effI[xA * 12] : &effO[xA * 12];
            double *eB = (bc < 4) ? &effI[xB * 12] : &effO[xB * 12];
            double v0, v1, k0, k1;
            PN[ix] = fwoPCell(hC, eA, eB, 0, &v0, &k0, 0);
                     fwoPCell(hC, eA, eB, 1, &v1, &k1, 0);
            P0[ix] = v0; P1[ix] = v1; PK[ix] = k0;
         }
      }

   // machine-readable dump, for any downstream test that needs the cells
   for (int ya = 0; ya < 288; ya++)
      printf("CELL %d %2d %d %8.4f %8.4f %10.0f\n",
             ya / 96 + 1, (ya / 8) % 12 + 1, ya % 8, P0[ya], P1[ya], PN[ya]);

   printf("\nW from the RIDGE POSITION, route 0 / route 1, in strips.\n");
   printf("'.' = no ridge found (the inner sensors have none, which is correct:\n");
   printf("their design overlap is zero). Design outer = 4.267 strips.\n");
   for (int ca = 0; ca < 3; ca++) {
      printf("\n--- DISK %d ---            inner (design 0)            |            outer (design 4.267)\n  J  |", ca + 1);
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

   double AoutA[72]; double PfitA[72]; double NokA[72]; double RotA[72]; double RotB[72];
   for (int ea = 0; ea < 72; ea++) { AoutA[ea] = 0; PfitA[ea] = 0; NokA[ea] = 0; RotA[ea] = 0; RotB[ea] = 0; }

   // ---- THE PER-JUNCTION NUMBER, WITHOUT A FIT ---------------------------
   // A two-parameter fit over four radial bands whose K/r lever arm only runs
   // from 7.9 to 5.2 is badly degenerate: A_out and P trade against each other
   // and the per-junction answer swings by +-2 strips. The bands themselves do
   // not: W falls smoothly by ~0.1 strip per band, the same way at every
   // junction. So compare BAND BY BAND and let the junction difference carry
   // the result -- no fit, no extrapolation to 1/r = 0.
   printf("\n\n======== BAND BY BAND: seam junctions vs the ten within-half ones\n");
   printf("   raw ridge position, route 0, in strips. No fit of any kind.\n");
   printf("\n   disk r-band |  within-half mean (n)  |   seam mean (n)   |   difference\n");
   for (int na = 0; na < 3; na++) {
      for (int nb = 4; nb < 8; nb++) {
         double wm = 0; int wn = 0; double sm = 0; int sn = 0;
         for (int nc = 0; nc < 12; nc++) {
            double vv = P0[(na * 12 + nc) * 8 + nb];
            if (vv < 0) continue;
            if (nc == 5 || nc == 11) { sm += vv; sn++; } else { wm += vv; wn++; }
         }
         if (!wn || !sn) { printf("     %d   r%d    |   (incomplete)\n", na + 1, nb); continue; }
         printf("     %d   r%d    |   %7.3f  (%2d)       |  %7.3f  (%d)  |  %+7.3f strips\n",
                na + 1, nb, wm / wn, wn, sm / sn, sn, sm / sn - wm / wn);
      }
   }
   printf("\n   pooled over the three disks:\n");
   for (int oa = 4; oa < 8; oa++) {
      double wm2 = 0; int wn2 = 0; double sm2 = 0; int sn2 = 0;
      for (int ob = 0; ob < 36; ob++) {
         double vv = P0[ob * 8 + oa];
         if (vv < 0) continue;
         int jj = ob % 12;
         if (jj == 5 || jj == 11) { sm2 += vv; sn2++; } else { wm2 += vv; wn2++; }
      }
      if (!wn2 || !sn2) continue;
      printf("     r%d: within-half %7.3f (%2d)   seam %7.3f (%d)   diff %+7.3f strips = %+7.4f deg\n",
             oa, wm2 / wn2, wn2, sm2 / sn2, sn2, sm2 / sn2 - wm2 / wn2,
             (sm2 / sn2 - wm2 / wn2) * kPPitch);
   }

   // per-junction mean over the bands every junction has, r5-r7
   printf("\n\n======== per-junction ridge width, mean over r5-r7 (the bands every\n");
   printf("   junction has, seams included), both routes, in strips\n");
   printf("\n  D  J |  route 0   route 1    diff  |\n");
   double Wb0[36]; double Wb1[36]; double Nb0[36];
   for (int pa = 0; pa < 36; pa++) { Wb0[pa] = 0; Wb1[pa] = 0; Nb0[pa] = 0; }
   for (int pb = 0; pb < 36; pb++) {
      double s0 = 0, s1 = 0; int n0 = 0, n1 = 0;
      for (int pc = 5; pc < 8; pc++) {
         double v0 = P0[pb * 8 + pc], v1 = P1[pb * 8 + pc];
         if (v0 > 0) { s0 += v0; n0++; }
         if (v1 > 0) { s1 += v1; n1++; }
      }
      Wb0[pb] = (n0) ? s0 / n0 : -1;
      Wb1[pb] = (n1) ? s1 / n1 : -1;
      Nb0[pb] = n0;
      printf("  %d %2d | %8.3f %8.3f %7.3f  | %s\n", pb / 12 + 1, pb % 12 + 1,
             Wb0[pb], Wb1[pb], (Wb0[pb] > 0 && Wb1[pb] > 0) ? Wb1[pb] - Wb0[pb] : 0,
             (pb % 12 == 5 || pb % 12 == 11) ? "SEAM" : "");
   }

   printf("\n   unfolded per-wedge rotation from the r5-r7 mean, route 0 then route 1\n");
   for (int qa = 0; qa < 2; qa++) {
      double *Wu = (qa == 0) ? Wb0 : Wb1;
      for (int qb = 0; qb < 3; qb++) {
         double am = 0; int an = 0;
         for (int qc = 0; qc < 12; qc++) { if (Wu[qb * 12 + qc] > 0) { am += Wu[qb * 12 + qc]; an++; } }
         if (an < 11) { printf("     route %d disk %d: only %d usable junctions, skipped\n", qa, qb + 1, an); continue; }
         am /= an;
         double dd[12]; double cu[12];
         for (int qd = 0; qd < 12; qd++) dd[qd] = (Wu[qb * 12 + qd] > 0) ? (Wu[qb * 12 + qd] - am) : 0;
         cu[0] = 0;
         for (int qe = 1; qe < 12; qe++) cu[qe] = cu[qe - 1] - dd[qe - 1];
         double cm = 0;
         for (int qf = 0; qf < 12; qf++) cm += cu[qf];
         cm /= 12;
         printf("     route %d disk %d:", qa, qb + 1);
         for (int qg = 0; qg < 12; qg++) printf(" %+6.3f", cu[qg] - cm);
         printf("   strips\n");
         for (int qh = 0; qh < 12; qh++) RotB[qa * 36 + qb * 12 + qh] = (cu[qh] - cm) * kPPitch;
      }
   }

   // ---- outer-only two-parameter fit, per junction, per route -------------
   for (int ra = 0; ra < 2; ra++) {
      double *Wv = (ra == 0) ? P0 : P1;
      printf("\n\n======== ROUTE %d: outer-only fit  W[deg] = A_out + P * K_out / r\n", ra);
      printf("  (design 1.0 deg removed from A_out; 4 radial bands, 2 parameters)\n");
      printf("\n D  J |  A_out[deg]  A_out[strips]     P[cm]  | npts\n");
      double Ao[36]; int Nk[36];
      for (int fa = 0; fa < 36; fa++) { Ao[fa] = 0; Nk[fa] = 0; }
      for (int ga = 0; ga < 3; ga++)
         for (int gb = 0; gb < 12; gb++) {
            int jx = ga * 12 + gb;
            double m11 = 0, m12 = 0, m22 = 0, b1 = 0, b2 = 0; int npt = 0;
            for (int gc = 4; gc < 8; gc++) {
               int ix = jx * 8 + gc;
               if (Wv[ix] < 0) continue;
               double yy = Wv[ix] * kPPitch - kPDesOut;
               double q2 = kPKout / kPRad[gc];
               m11 += 1; m12 += q2; m22 += q2 * q2;
               b1  += yy; b2 += yy * q2;
               npt++;
            }
            Nk[jx] = npt;
            if (npt < 3) { printf(" %d %2d |   (too few radial bands: %d)\n", ga + 1, gb + 1, npt); continue; }
            double det = m11 * m22 - m12 * m12;
            if (fabs(det) < 1e-18) { printf(" %d %2d |   (singular)\n", ga + 1, gb + 1); Nk[jx] = 0; continue; }
            Ao[jx] = (m22 * b1 - m12 * b2) / det;
            double pp = (m11 * b2 - m12 * b1) / det;
            printf(" %d %2d | %10.4f   %10.3f   %8.4f  | %d%s\n",
                   ga + 1, gb + 1, Ao[jx], Ao[jx] / kPPitch, pp, npt,
                   (gb == 5 || gb == 11) ? "   SEAM" : "");
            AoutA[ra * 36 + jx] = Ao[jx];
            PfitA[ra * 36 + jx] = pp;
            NokA[ra * 36 + jx]  = npt;
         }

      // ---- seam vs within half --------------------------------------------
      printf("\n   seam vs within-half, route %d:\n", ra);
      double gs = 0; int gn = 0; double hs = 0; int hn = 0;
      for (int ha = 0; ha < 3; ha++) {
         double sm = 0; int sn = 0; double wm = 0; int wn = 0;
         for (int hb = 0; hb < 12; hb++) {
            int jx = ha * 12 + hb;
            if (Nk[jx] < 3) continue;
            if (hb == 5 || hb == 11) { sm += Ao[jx]; sn++; }
            else                     { wm += Ao[jx]; wn++; }
         }
         if (sn && wn)
            printf("     disk %d: seam %+7.4f deg (%d)   within-half %+7.4f deg (%d)   diff %+7.4f deg = %+6.3f strips\n",
                   ha + 1, sm / sn, sn, wm / wn, wn, sm / sn - wm / wn, (sm / sn - wm / wn) / kPPitch);
         if (sn) { gs += sm; gn += sn; }
         if (wn) { hs += wm; hn += wn; }
      }
      if (gn && hn)
         printf("     all disks: seam %+7.4f   within-half %+7.4f   DIFF %+7.4f deg = %+6.3f strips\n",
                gs / gn, hs / hn, gs / gn - hs / hn, (gs / gn - hs / hn) / kPPitch);

      // ---- unfold the per-wedge rotation ----------------------------------
      printf("\n   per-wedge rotation d_w, route %d, by cumulative sum from d_1 = 0\n", ra);
      for (int ia = 0; ia < 3; ia++) {
         double am = 0; int an = 0;
         for (int ib = 0; ib < 12; ib++) { int jx = ia * 12 + ib; if (Nk[jx] >= 3) { am += Ao[jx]; an++; } }
         if (an < 10) { printf("     disk %d: only %d usable junctions, skipped\n", ia + 1, an); continue; }
         am /= an;
         double dd[12]; double cu[12];
         for (int ic = 0; ic < 12; ic++) { int jx = ia * 12 + ic; dd[ic] = (Nk[jx] >= 3) ? (Ao[jx] - am) : 0; }
         cu[0] = 0;
         for (int id = 1; id < 12; id++) cu[id] = cu[id - 1] - dd[id - 1];
         double cm = 0;
         for (int ie = 0; ie < 12; ie++) cm += cu[ie];
         cm /= 12;
         printf("     disk %d:", ia + 1);
         for (int ig = 0; ig < 12; ig++) {
            RotA[ra * 36 + ia * 12 + ig] = cu[ig] - cm;
            printf(" %+6.3f", (cu[ig] - cm) / kPPitch);
         }
         printf("   strips\n");
      }
   }

   // ---- the test that matters: do the two routes now agree? ---------------
   printf("\n\n======== DO THE TWO ROUTES AGREE NOW?\n");
   printf("  the centroid estimator disagreed by 0.27-0.42 strips rms, against a\n");
   printf("  signal of 0.5-0.8 strips. That is what killed the rotations.\n");
   printf("\n  D  W |  route1  route0   diff   [strips]\n");
   for (int ja = 0; ja < 3; ja++) {
      double sq = 0; int sn = 0;
      for (int jb = 0; jb < 12; jb++) {
         int jx = ja * 12 + jb;
         double u1 = RotB[36 + jx] / kPPitch, u0 = RotB[jx] / kPPitch;
         printf("  %d %2d | %+7.3f %+7.3f %+7.3f\n", ja + 1, jb + 1, u1, u0, u1 - u0);
         sq += (u1 - u0) * (u1 - u0); sn++;
      }
      printf("        disk %d: rms of the route difference %6.3f strips\n", ja + 1, (sn) ? sqrt(sq / sn) : 0);
   }
   printf("\n  A_out route-to-route difference per junction [strips]:\n");
   for (int ka = 0; ka < 3; ka++) {
      double sq2 = 0; int sn2 = 0;
      printf("   disk %d:", ka + 1);
      for (int kb = 0; kb < 12; kb++) {
         int jx = ka * 12 + kb;
         if (NokA[jx] < 3 || NokA[36 + jx] < 3) { printf("    .  "); continue; }
         double dq = (AoutA[36 + jx] - AoutA[jx]) / kPPitch;
         printf(" %+6.3f", dq);
         sq2 += dq * dq; sn2++;
      }
      printf("   rms %5.3f\n", (sn2) ? sqrt(sq2 / sn2) : 0);
   }

   // ---- THE ALTERNATING PATTERN, under four ways of reading the ridge -----
   // Junction j joins wedge j and wedge j+1, so EVERY junction pairs one
   // odd-numbered wedge with one even-numbered one. An alternating per-wedge
   // rotation d_w = (-1)^w * delta therefore shows up as an alternating
   // JUNCTION signal of amplitude 2*delta -- and an alternating per-wedge
   // RADIAL seating does not show up at all, because the junction measures
   // rho_w + rho_(w+1), whose alternating part cancels identically. So if the
   // alternation is real it is azimuthal, not radial.
   printf("\n\n======== THE ALTERNATING PATTERN, under four interpolations of the ridge\n");
   printf("   deviation of each junction from its disk's within-half mean, strips,\n");
   printf("   mean over r5-r7, route 0. Junctions 6 and 12 (seams) left out of the\n");
   printf("   mean and shown separately.\n");
   const char *inm[4];
   inm[0] = "3-bin centroid"; inm[1] = "5-bin centroid";
   inm[2] = "parabola vertex"; inm[3] = "half-max crossing";
   for (int ta = 0; ta < 4; ta++) {
      double Wm[36];
      for (int tb = 0; tb < 36; tb++) {
         int d0 = tb / 12, j0 = tb % 12;
         double sm = 0; int sn = 0;
         for (int tc = 5; tc < 8; tc++) {
            TH2F *hQ = (TH2F *) f->Get(Form("hPairJ_D%d_J%02d_R%d", d0 + 1, j0 + 1, tc));
            double *qA = &effO[(d0 * 12 + j0) * 12];
            double *qB = &effO[(d0 * 12 + (j0 + 1) % 12) * 12];
            double vv, kk;
            fwoPCell(hQ, qA, qB, 0, &vv, &kk, ta);
            if (vv > 0) { sm += vv; sn++; }
         }
         Wm[tb] = (sn == 3) ? sm / sn : -1;
      }
      printf("\n   --- interpolation %d: %s\n", ta, inm[ta]);
      for (int td = 0; td < 3; td++) {
         double wm = 0; int wn = 0;
         for (int te = 0; te < 12; te++) {
            if (te == 5 || te == 11) continue;
            if (Wm[td * 12 + te] > 0) { wm += Wm[td * 12 + te]; wn++; }
         }
         if (wn < 9) { printf("     disk %d: only %d usable within-half junctions\n", td + 1, wn); continue; }
         wm /= wn;
         printf("     disk %d:", td + 1);
         double od = 0; int on = 0; double ev = 0; int en = 0;
         for (int tf = 0; tf < 12; tf++) {
            double vq = Wm[td * 12 + tf];
            if (vq < 0) { printf("    .  "); continue; }
            printf(" %+6.3f", vq - wm);
            if (tf == 5 || tf == 11) continue;
            if (tf % 2 == 0) { od += vq - wm; on++; }   // junction 1,3,5,.. (1-based odd)
            else             { ev += vq - wm; en++; }
         }
         printf("   | odd %+6.3f  even %+6.3f  odd-even %+6.3f strips\n",
                (on) ? od / on : 0, (en) ? ev / en : 0,
                ((on) ? od / on : 0) - ((en) ? ev / en : 0));
      }
      // seam deficit under the same interpolation
      double sq = 0; int sn2 = 0; double wq = 0; int wn2 = 0;
      for (int tg = 0; tg < 36; tg++) {
         if (Wm[tg] < 0) continue;
         int jj = tg % 12;
         if (jj == 5 || jj == 11) { sq += Wm[tg]; sn2++; } else { wq += Wm[tg]; wn2++; }
      }
      if (sn2 && wn2)
         printf("     seam %6.3f (%d)   within-half %6.3f (%2d)   seam deficit %+6.3f strips\n",
                sq / sn2, sn2, wq / wn2, wn2, sq / sn2 - wq / wn2);
   }

   if (outSum && outSum[0]) {
      TFile *fo = new TFile(outSum, "RECREATE");
      TH1F *hP0 = new TH1F("hPW0", "ridge W route 0 [strips], bin = (disk*12+jun)*8+r", 288, -0.5, 287.5);
      TH1F *hP1 = new TH1F("hPW1", "ridge W route 1 [strips]", 288, -0.5, 287.5);
      TH1F *hPN = new TH1F("hPNE", "entries per cell", 288, -0.5, 287.5);
      TH1F *hPR = new TH1F("hPPK", "ridge / pedestal ratio, route 0", 288, -0.5, 287.5);
      for (int ma = 0; ma < 288; ma++) {
         hP0->SetBinContent(ma + 1, P0[ma]);
         hP1->SetBinContent(ma + 1, P1[ma]);
         hPN->SetBinContent(ma + 1, PN[ma]);
         hPR->SetBinContent(ma + 1, PK[ma]);
      }
      const char *rnm[2]; rnm[0] = "0"; rnm[1] = "1";
      for (int mb = 0; mb < 2; mb++) {
         TH1F *hAO = new TH1F(Form("hPAout%s", rnm[mb]), "A_out [deg], bin = disk*12+jun", 36, -0.5, 35.5);
         TH1F *hPP = new TH1F(Form("hPP%s", rnm[mb]), "P [cm]", 36, -0.5, 35.5);
         TH1F *hRR = new TH1F(Form("hPRot%s", rnm[mb]), "d_w [deg], bin = disk*12+wedge", 36, -0.5, 35.5);
         TH1F *hNN = new TH1F(Form("hPNok%s", rnm[mb]), "radial bands used", 36, -0.5, 35.5);
         for (int mc = 0; mc < 36; mc++) {
            hAO->SetBinContent(mc + 1, AoutA[mb * 36 + mc]);
            hPP->SetBinContent(mc + 1, PfitA[mb * 36 + mc]);
            hRR->SetBinContent(mc + 1, RotB[mb * 36 + mc]);
            hNN->SetBinContent(mc + 1, NokA[mb * 36 + mc]);
         }
      }
      fo->Write(); fo->Close();
      printf("\nwrote %s\n", outSum);
      f->cd();
   }
}
