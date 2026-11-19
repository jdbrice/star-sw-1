// fwoJunction.C -- the per-junction FST overlap measurement and its two
// cyclic unfoldings.
//
//   root -l -b -q 'script/fwoJunction.C("fwo_juntest.root")'
//   root -l -b -q 'script/fwoJunction.C("fwo.root","out.pdf",1)'   // dump all 288 raw s plots
//
// WHAT THIS IS FOR
//     The averaged overlap width is mathematically BLIND to a per-wedge phi
//     rotation. With wedge w rotated by d_w, the junction between w and w+1
//     measures
//
//         O_w = (2a - 30) + (d_w - d_{w+1}) + K_s (rho_w + rho_{w+1})/r + 2 m_s
//                ^design     ^odd, flat       ^even, 1/r                  ^even, flat
//
//     and summing round a closed 12-ring telescopes the rotation term to
//     exactly zero. That is why "excess at both ends of a wedge, so it cannot
//     be a phi shift" and "the residuals show a phi shift" are both true and
//     do not contradict: they are the EVEN and ODD parts of the same
//     edge-offset vector. Averaging kept the even part and threw the odd part
//     away. This macro keeps both.
//
// THE THREE SIGNATURES, which is what makes them separable
//     effect              junction dependence   r dependence
//     ----------------    -------------------   -----------
//     mapping / gap       none                  NONE
//     radial seating      none                  1/r
//     per-wedge rotation  d_w - d_{w+1}         none
//
// THE TWO UNFOLDINGS DO NOT BEHAVE THE SAME
//     rotations come from a cyclic FIRST DIFFERENCE -- eigenvalues
//     1 - exp(2 pi i k/12), zero only at k = 0 -- so rank 11 of 12 and only the
//     global rotation is lost, which is unobservable anyway. Cumulative sum
//     recovers every d_w.
//
//     seating comes from a cyclic ADJACENT-PAIR SUM -- eigenvalues
//     1 + exp(2 pi i k/12), zero at k = 6 because 12 is EVEN -- so the mode
//     (+1,-1,+1,-1,...) is invisible. Not statistics-limited; rank-deficient.
//     And that null vector is kFstzDirct = {1,-1,1,-1,...}, the front/back
//     mounting pattern. So the one seating mode the overlap can never see is
//     exactly the front/back question. It is reported as UNMEASURED, and the
//     closure residual sum_j (-1)^j P_j is printed as the check.
//
// ESTIMATOR: the same pair centroid as fwoPairRead.C -- efficiency correction
//     applied TWICE (mine and the partner's), accidental floor measured at
//     large s and subtracted, centroid restricted to s <= kSMax. Two routes
//     are printed (all d, and edge strip dropped); their spread is the
//     systematic, which is 100-400x the statistical error and is what the old
//     chi2 = 1379 "rejection" of A + B/r got wrong.
//
//     Efficiency here is PER WEDGE, not global. That is required, not a
//     refinement: a per-wedge edge-efficiency difference charged to a junction
//     is indistinguishable from the rotation this macro extracts.

#include <math.h>
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TString.h"

// Plain sqrt/fabs rather than TMath:: throughout -- CINT reported
// "Symbol TMath is not defined in current scope" inside the helper even with
// TMath.h included, and <math.h> is never in doubt.
const double kDeg2mrad = 17.453292519943295;     // pi/180 * 1000

const int    kNS      = 12;      // pair-map slots per side
const int    kSMax    = 8;       // centroid window in s
const int    kBkgFrom = 14;      // accidental floor measured from s >= this
const double kMinEnt  = 50;      // minimum raw pairs in a cell before W is quoted
const double kPitch   = 30.0/128.0;              // deg per strip
const double kRad[8]  = {5.000, 7.875, 10.750, 13.625, 16.500, 19.375, 22.250, 25.125};
const double kKin     = 126.54; // dW[deg] = K * delta[cm] / r[cm], inner (alpha=15.0)
const double kKout    = 130.66; // outer (alpha=15.5)
const double kDesIn   = 0.0;    // design overlap, inner: 30 deg silicon on a 30 deg pitch
const double kDesOut  = 1.0;    // design overlap, outer, in DEGREES

// folded per-wedge efficiency, normalised to the bulk of that wedge
void fwoJEff(TH1F *h, double *eff)
{
   for (int ea = 0; ea < kNS; ea++) eff[ea] = 1.0;
   if (!h) return;
   double bulk = 0; int nbu = 0;
   for (int eb = 20; eb <= 107; eb++) { bulk += h->GetBinContent(eb + 1); nbu++; }
   if (nbu) bulk /= nbu;
   if (bulk <= 0) return;
   for (int ec = 0; ec < kNS; ec++)
      eff[ec] = (h->GetBinContent(ec + 1) + h->GetBinContent(127 - ec + 1)) / (2.0 * bulk);
}

// W for one cell. Returns entries used; W and its statistical error by reference.
// dropEdge = 1 excludes slot 0 on both sides (the systematic cross-check).
double fwoJCell(TH2F *h, double *effA, double *effB, int dropEdge, double *wOut, double *wErr)
{
   *wOut = -1; *wErr = -1;
   if (!h) return 0;

   // efficiency weight, symmetrised: the cell receives BOTH orderings (a hit in
   // wedge A pairing with B, and one in B pairing with A) and the map does not
   // record which, so the correct weight is the mean of the two products.
   double cor[144];                      // 12x12 FLAT: CINT cannot do a 2D array here
   for (int ia = 0; ia < kNS; ia++)
      for (int ib = 0; ib < kNS; ib++) {
         double raw = h->GetBinContent(ia + 1, ib + 1);
         double wgt = 0.5 * (effA[ia] * effB[ib] + effB[ia] * effA[ib]);
         cor[ia * 12 + ib] = (wgt > 0) ? raw / wgt : 0;
      }

   double bkg = 0; int nbk = 0;
   for (int ic = 0; ic < kNS; ic++)
      for (int id = 0; id < kNS; id++)
         if (ic + id >= kBkgFrom) { bkg += cor[ic * 12 + id]; nbk++; }
   if (nbk) bkg /= nbk;

   // centroid of s over the peak window, floor subtracted, NO clipping
   double sw = 0, ssw = 0, s2w = 0, nRaw = 0, swAbs = 0;
   int lo = dropEdge ? 1 : 0;
   for (int ie = lo; ie < kNS; ie++)
      for (int ig = lo; ig < kNS; ig++) {
         int ss = ie + ig;
         if (ss > kSMax) continue;
         double v = cor[ie * 12 + ig] - bkg;
         sw  += v;
         swAbs += fabs(v);
         ssw += v * ss;
         s2w += v * ss * ss;
         nRaw += h->GetBinContent(ie + 1, ig + 1);
      }

   // GUARD. A centroid over s <= kSMax cannot legitimately exceed kSMax, but if
   // the floor subtraction very nearly cancels the peak -- which happens in
   // low-occupancy inner cells -- sw goes to a small positive number and
   // ssw/sw blows up. The 20k-event test produced |dW| = 66.6 strips that way.
   // Require the net signal to be a real fraction of the scatter around it,
   // and bound the answer by the window it was taken over.
   if (swAbs <= 0 || sw < 0.05 * swAbs) return nRaw;
   if (sw <= 0 || nRaw < kMinEnt) return nRaw;

   double mean = ssw / sw;
   if (mean < 0 || mean > kSMax) return nRaw;   // outside its own window: unusable
   double var  = s2w / sw - mean * mean;
   if (var < 0) var = 0;
   *wOut = mean + 1.0;
   *wErr = (nRaw > 0) ? sqrt(var / nRaw) : -1;
   return nRaw;
}

void fwoJunction(const char *inFile = "fwo_juntest.root",
                 const char *outPdf = "fwoJunction.pdf",
                 int dumpAllRaw = 0,
                 const char *outSum = "")
{
   TFile *f = TFile::Open(inFile);
   if (!f || f->IsZombie()) { printf("cannot open %s\n", inFile); return; }
   printf("\n======== fwoJunction: %s\n", inFile);

   // ---- per-wedge folded efficiencies ------------------------------------
   // FLAT, literal size, and NOT static: CINT refuses a static 2D array here
   // ("No memory for static effO"). 36 wedges x 12 folded slots = 432.
   double effO[432];
   double effI[432];
   for (int pz = 0; pz < 432; pz++) { effO[pz] = 1.0; effI[pz] = 1.0; }
   for (int pa = 0; pa < 3; pa++)
      for (int pb = 0; pb < 12; pb++) {
         int px = pa * 12 + pb;
         fwoJEff((TH1F *) f->Get(Form("hPSWO_D%d_W%02d", pa + 1, pb + 1)), &effO[px * 12]);
         fwoJEff((TH1F *) f->Get(Form("hPSWI_D%d_W%02d", pa + 1, pb + 1)), &effI[px * 12]);
      }

   // ---- W for all 288 cells, both estimator routes ------------------------
   double W[288]; double Werr[288]; double Wdrop[288]; double Nent[288];
   for (int qa = 0; qa < 288; qa++) { W[qa] = Wdrop[qa] = Werr[qa] = -1; Nent[qa] = 0; }

   for (int da = 0; da < 3; da++) {
      for (int jb = 0; jb < 12; jb++) {
         int wA = jb;                  // junction j is between wedge j and j+1
         int wB = (jb + 1) % 12;
         int xA = da * 12 + wA, xB = da * 12 + wB;
         for (int rc = 0; rc < 8; rc++) {
            int ix = (da * 12 + jb) * 8 + rc;
            TH2F *hCell = (TH2F *) f->Get(Form("hPairJ_D%d_J%02d_R%d", da + 1, jb + 1, rc));
            double *eA = (rc < 4) ? &effI[xA * 12] : &effO[xA * 12];
            double *eB = (rc < 4) ? &effI[xB * 12] : &effO[xB * 12];
            double w1, e1, w2, e2;
            Nent[ix] = fwoJCell(hCell, eA, eB, 0, &w1, &e1);
                       fwoJCell(hCell, eA, eB, 1, &w2, &e2);
            W[ix] = w1; Werr[ix] = e1; Wdrop[ix] = w2;
         }
      }
   }

   // ---- the 288-cell table ------------------------------------------------
   printf("\nW = <s>+1 in STRIPS per cell. '.' = too few entries (<20).\n");
   printf("rows = junction, cols = r-strip 0-3 inner | 4-7 outer\n");
   for (int ta = 0; ta < 3; ta++) {
      printf("\n--- DISK %d ---\n  J  |", ta + 1);
      for (int tb = 0; tb < 8; tb++) printf("  r%d   ", tb);
      printf("|   N(r7)\n");
      for (int tc = 0; tc < 12; tc++) {
         printf(" %2d  |", tc + 1);
         for (int td = 0; td < 8; td++) {
            int ix = (ta * 12 + tc) * 8 + td;
            if (W[ix] < 0) printf("   .   ");
            else           printf(" %6.3f", W[ix]);
         }
         printf("| %8.0f\n", Nent[(ta * 12 + tc) * 8 + 7]);
      }
   }

   // ---- per-junction fit: W(r) = A_in or A_out, plus P * K_s / r ----------
   // three linear parameters (A_in, A_out, P) by normal equations; P is the
   // pair-sum (rho_w + rho_{w+1}) in cm. Everything converted to DEGREES here,
   // and the DESIGN pedestal removed, so A is the mapping excess.
   // THE WHOLE CHAIN IS RUN TWICE, once per estimator route: route 0 is the
   // pair centroid over all d, route 1 drops the edge strip. The point is NOT
   // to have two numbers -- it is that the aggregate |dW| between the routes
   // (printed at the end) is about 1 strip, which is the SAME SIZE as the
   // rotation signal. A common bias cancels in a junction difference, but
   // nothing proved it is common, so the test is whether the UNFOLDED
   // rotations agree. If they do, the pattern survives the method; if they do
   // not, the pattern IS the method and must not be used as an alignment.
   double rotAll[72];
   double AinAll[72]; double AoutAll[72]; double PAll[72]; double NokAll[72];
   for (int rza = 0; rza < 72; rza++) {
      rotAll[rza] = 0; AinAll[rza] = 0; AoutAll[rza] = 0; PAll[rza] = 0; NokAll[rza] = 0;
   }

   for (int routeA = 0; routeA < 2; routeA++) {

   double *Wv = (routeA == 0) ? W : Wdrop;
   printf("\n\n################################################################\n");
   printf("################ ESTIMATOR ROUTE %d: %s\n", routeA,
          (routeA == 0) ? "pair centroid over all d" : "edge strip dropped");
   printf("################################################################\n");

   double Aout[36]; double Ain[36]; double Pfit[36];
   int    Nok[36];
   for (int ua = 0; ua < 36; ua++) { Aout[ua] = Ain[ua] = Pfit[ua] = 0; Nok[ua] = 0; }

   printf("\n\n======== per-junction fit   W[deg] = A_s + P * K_s / r,  A = mapping excess\n");
   printf("  (A_in has design 0 removed, A_out has design 1.0 deg removed)\n");
   printf("  SEAM marks junctions 6 and 12, the two HSS HALF BOUNDARIES: half 0 is\n");
   printf("  wedges 1-6 and half 1 is wedges 7-12 (StFstDb::halfId), so junction 6\n");
   printf("  (wedges 6|7) and junction 12 (wedges 12|1) are the only two junctions\n");
   printf("  whose two wedges sit on DIFFERENT support structures.\n");
   printf("\n D  J |   A_in[deg]  A_out[deg]    P[cm]  | npts\n");
   for (int va = 0; va < 3; va++) {
      for (int vb = 0; vb < 12; vb++) {
         int jx = va * 12 + vb;
         // design matrix columns: q0 = 1 if inner, q1 = 1 if outer, q2 = K_s/r
         double m00=0,m01=0,m02=0,m11=0,m12=0,m22=0,b0=0,b1=0,b2=0;
         int npt = 0;
         for (int vc = 0; vc < 8; vc++) {
            int ix = (va * 12 + vb) * 8 + vc;
            if (Wv[ix] < 0) continue;
            double y  = Wv[ix] * kPitch - ((vc < 4) ? kDesIn : kDesOut);  // deg, design removed
            double q0 = (vc < 4) ? 1.0 : 0.0;
            double q1 = (vc < 4) ? 0.0 : 1.0;
            double q2 = ((vc < 4) ? kKin : kKout) / kRad[vc];
            m00 += q0*q0; m01 += q0*q1; m02 += q0*q2;
            m11 += q1*q1; m12 += q1*q2; m22 += q2*q2;
            b0  += q0*y;  b1  += q1*y;  b2  += q2*y;
            npt++;
         }
         Nok[jx] = npt;
         if (npt < 3) { printf(" %d %2d |     (too few points: %d)\n", va + 1, vb + 1, npt); continue; }
         // solve the 3x3 symmetric system by cofactors
         double A11=m00,A12=m01,A13=m02,A22=m11,A23=m12,A33=m22;
         double det = A11*(A22*A33-A23*A23) - A12*(A12*A33-A23*A13) + A13*(A12*A23-A22*A13);
         if (fabs(det) < 1e-18) { printf(" %d %2d |     (singular)\n", va + 1, vb + 1); Nok[jx]=0; continue; }
         double i11=(A22*A33-A23*A23)/det, i12=-(A12*A33-A23*A13)/det, i13=(A12*A23-A22*A13)/det;
         double i22=(A11*A33-A13*A13)/det, i23=-(A11*A23-A12*A13)/det, i33=(A11*A22-A12*A12)/det;
         Ain[jx]  = i11*b0 + i12*b1 + i13*b2;
         Aout[jx] = i12*b0 + i22*b1 + i23*b2;
         Pfit[jx] = i13*b0 + i23*b1 + i33*b2;
         printf(" %d %2d | %10.4f  %10.4f  %8.4f  | %d%s\n",
                va + 1, vb + 1, Ain[jx], Aout[jx], Pfit[jx], npt,
                (vb == 5 || vb == 11) ? "   SEAM" : "");
         AinAll[routeA*36 + jx]  = Ain[jx];
         AoutAll[routeA*36 + jx] = Aout[jx];
         PAll[routeA*36 + jx]    = Pfit[jx];
         NokAll[routeA*36 + jx]  = npt;
      }
   }

   // ---- UNFOLDING 1: rotations, from the junction-dependent part of A -----
   // The rotation is r-independent AND sensor-independent, so it sits in both
   // A_in and A_out. Use A_out (better statistics) and subtract the disk mean:
   // what is left is d_w - d_{w+1}. Cumulative sum gives d_w up to the global
   // rotation, which is unobservable.
   printf("\n\n======== UNFOLDING 1: per-wedge ROTATION   (rank 11 of 12 -- this works)\n");
   for (int xa = 0; xa < 3; xa++) {
      double am = 0; int an = 0;
      for (int xb = 0; xb < 12; xb++) { int jx = xa*12+xb; if (Nok[jx] >= 3) { am += Aout[jx]; an++; } }
      if (an < 8) { printf("\n--- DISK %d: only %d usable junctions, skipping unfold\n", xa+1, an); continue; }
      am /= an;
      double dd[12], cum[12];
      for (int xc = 0; xc < 12; xc++) { int jx = xa*12+xc; dd[xc] = (Nok[jx] >= 3) ? (Aout[jx] - am) : 0; }
      // d_w - d_{w+1} = dd[w]  ->  d_w = sum of dd over junctions already passed
      cum[0] = 0;
      for (int xd = 1; xd < 12; xd++) cum[xd] = cum[xd-1] - dd[xd-1];
      double cm = 0;
      for (int xe = 0; xe < 12; xe++) cm += cum[xe];
      cm /= 12;
      printf("\n--- DISK %d   (mean A_out = %+.4f deg = %+.3f strips)\n", xa+1, am, am/kPitch);
      printf("  wedge |  rotation d_w [deg]   [strips]   [mrad]  | within its own half\n");
      double hm0 = 0, hm1 = 0;
      for (int xg = 0; xg < 6; xg++)  hm0 += (cum[xg] - cm);
      for (int xh = 6; xh < 12; xh++) hm1 += (cum[xh] - cm);
      hm0 /= 6; hm1 /= 6;
      for (int xf = 0; xf < 12; xf++) {
         double dw = cum[xf] - cm;
         double hmm = (xf < 6) ? hm0 : hm1;
         rotAll[routeA * 36 + xa * 12 + xf] = dw;
         printf("   %2d   |      %+8.4f       %+7.3f   %+7.3f  |   %+8.4f\n",
                xf + 1, dw, dw/kPitch, dw*kDeg2mrad, dw - hmm);
      }
      printf("  (zero-mean by construction: a global rotation of all 12 is unobservable)\n");
      printf("  HALF MEANS: half0 (w1-6) %+.4f deg, half1 (w7-12) %+.4f deg,\n", hm0, hm1);
      printf("              relative half-to-half rotation %+.4f deg = %+.3f strips = %+.3f mrad\n",
             hm0 - hm1, (hm0 - hm1)/kPitch, (hm0 - hm1)*kDeg2mrad);
      printf("  BUT THAT NUMBER IS NOT MEASURED HERE. The cumsum assumes all 12\n");
      printf("  junctions share one design overlap. The two SEAM junctions do not\n");
      printf("  (see their A_out above), and two equal offsets at j=6 and j=12\n");
      printf("  cumsum into exactly a half-vs-half square wave. So the half-to-half\n");
      printf("  term is degenerate with the seam design constant: only the LAST\n");
      printf("  column, the pattern WITHIN each half, is measured by the overlap.\n");
   }

   // ---- UNFOLDING 2: seating, with the alternating mode projected out -----
   printf("\n\n======== UNFOLDING 2: radial SEATING   (rank 11 of 12 -- ONE MODE IS LOST)\n");
   printf("  rho_w + rho_{w+1} = P_j is a cyclic adjacent-pair sum on an EVEN ring,\n");
   printf("  so the (+1,-1,+1,-1,...) mode is invisible -- and that is exactly\n");
   printf("  kFstzDirct, the front/back mounting pattern. Reported as UNMEASURED.\n");
   for (int ya = 0; ya < 3; ya++) {
      int nok2 = 0;
      for (int yb = 0; yb < 12; yb++) if (Nok[ya*12+yb] >= 3) nok2++;
      if (nok2 < 12) { printf("\n--- DISK %d: %d/12 junctions usable, cyclic solve needs all 12\n", ya+1, nok2); continue; }
      double P[12];
      for (int yc = 0; yc < 12; yc++) P[yc] = Pfit[ya*12+yc];
      // rho_{j+1} = P_j - rho_j  ->  rho_j = (-1)^j t + c_j
      double cc[13];
      cc[0] = 0;
      for (int yd = 0; yd < 12; yd++) cc[yd+1] = P[yd] - cc[yd];
      double closure = cc[12];           // must be 0: sum_j (-1)^j P_j
      double st = 0;
      for (int ye = 0; ye < 12; ye++) st += ((ye % 2) ? -1.0 : 1.0) * cc[ye];
      double t = -st / 12.0;            // fix the free alternating amplitude to zero-sum
      printf("\n--- DISK %d   closure sum_j (-1)^j P_j = %+.4f cm", ya+1, closure);
      printf("   %s\n", (fabs(closure) < 0.05) ? "(consistent)" : "(LARGE -- noise or model failure)");
      printf("  wedge |  seating rho_w [cm]  [mm]   (alternating part set to zero, UNMEASURED)\n");
      for (int yf = 0; yf < 12; yf++) {
         double rho = ((yf % 2) ? -1.0 : 1.0) * t + cc[yf];
         printf("   %2d   |      %+8.4f      %+7.3f\n", yf + 1, rho, rho * 10);
      }
   }

   }   // routeA -- end of the two estimator routes

   // ---- do the two routes give the SAME rotation pattern? -----------------
   // This is the test that decides whether the rotations above are a
   // measurement or an artefact of the W estimator.
   printf("\n\n======== ROUTE 0 vs ROUTE 1: does the rotation pattern survive?\n");
   printf("  d_w from each route, and their difference, in STRIPS.\n");
   for (int sa = 0; sa < 3; sa++) {
      printf("\n--- DISK %d\n  wedge |  route0   route1    diff\n", sa + 1);
      double sdif = 0, sr0 = 0, sr1 = 0, smax = 0;
      for (int sb = 0; sb < 12; sb++) {
         double r0 = rotAll[sa*12 + sb] / kPitch;
         double r1 = rotAll[36 + sa*12 + sb] / kPitch;
         double dq = r1 - r0;
         if (fabs(dq) > smax) smax = fabs(dq);
         sdif += dq*dq; sr0 += r0*r0; sr1 += r1*r1;
         printf("   %2d   | %+7.3f  %+7.3f  %+7.3f\n", sb + 1, r0, r1, dq);
      }
      printf("   rms  |  %6.3f   %6.3f   %6.3f   (max diff %.3f strips)\n",
             sqrt(sr0/12), sqrt(sr1/12), sqrt(sdif/12), smax);
      printf("   If the diff rms is well under the route rms, the pattern is in the\n");
      printf("   DATA. If it is comparable, the pattern is in the ESTIMATOR.\n");
   }

   // ---- where does the method bias sit? per junction, not just aggregate --
   printf("\n\n======== METHOD BIAS BY JUNCTION, mean |W0-W1| over the 8 r cells\n");
   printf("  A bias that is the SAME at every junction cancels in d_w. One that\n");
   printf("  varies junction to junction does not, and is a direct error on it.\n");
   for (int ma = 0; ma < 3; ma++) {
      printf("\n--- DISK %d\n  J   :", ma + 1);
      for (int mb = 0; mb < 12; mb++) printf(" %5d", mb + 1);
      printf("\n  |dW|:");
      for (int mc = 0; mc < 12; mc++) {
         double ms = 0; int mn = 0;
         for (int md = 0; md < 8; md++) {
            int ix = (ma*12 + mc)*8 + md;
            if (W[ix] > 0 && Wdrop[ix] > 0) { ms += fabs(W[ix] - Wdrop[ix]); mn++; }
         }
         if (mn) printf(" %5.2f", ms/mn); else printf("     .");
      }
      printf("\n");
   }

   // ---- systematic: the two estimator routes ------------------------------
   double dmax = 0, dsum = 0; int dn = 0;
   for (int za = 0; za < 288; za++)
      if (W[za] > 0 && Wdrop[za] > 0) {
         double dq = fabs(W[za] - Wdrop[za]);
         if (dq > dmax) dmax = dq;
         dsum += dq; dn++;
      }
   printf("\n\n======== ESTIMATOR SYSTEMATIC (all d vs edge strip dropped)\n");
   if (dn) printf("  %d cells compared: mean |dW| = %.4f strips, max = %.4f strips\n", dn, dsum/dn, dmax);
   printf("  Compare against the statistical error per cell, printed above.\n");
   printf("  The rotation is a DIFFERENCE of junctions, so a common method bias\n");
   printf("  largely cancels in it -- it hurts the absolute A, not the pattern.\n");

   // ---- derived quantities out to a file, so NOTHING downstream refits ----
   // The web page and its plots must show the same numbers this printout
   // shows. The only way to guarantee that is for the fit to live in exactly
   // one place and be written out, rather than re-implemented in a plotting
   // macro where it can drift. Histograms, not text: CINT's sscanf caps at 12
   // arguments and TString parsing of 288 rows is its own source of bugs.
   if (outSum && outSum[0]) {
      TFile *fo = new TFile(outSum, "RECREATE");
      TH1F *hSW0 = new TH1F("hSW0", "W route 0 [strips], bin = (disk*12+jun)*8+r", 288, -0.5, 287.5);
      TH1F *hSW1 = new TH1F("hSW1", "W route 1 [strips], bin = (disk*12+jun)*8+r", 288, -0.5, 287.5);
      TH1F *hSWE = new TH1F("hSWE", "stat error on W route 0 [strips]", 288, -0.5, 287.5);
      TH1F *hSNE = new TH1F("hSNE", "entries per cell", 288, -0.5, 287.5);
      for (int oa = 0; oa < 288; oa++) {
         hSW0->SetBinContent(oa + 1, W[oa]);
         hSW1->SetBinContent(oa + 1, Wdrop[oa]);
         hSWE->SetBinContent(oa + 1, Werr[oa]);
         hSNE->SetBinContent(oa + 1, Nent[oa]);
      }
      const char *rnm[2];
      rnm[0] = "0"; rnm[1] = "1";
      for (int ob = 0; ob < 2; ob++) {
         TH1F *hAI = new TH1F(Form("hSAin%s", rnm[ob]), "A_in [deg], bin = disk*12+jun", 36, -0.5, 35.5);
         TH1F *hAO = new TH1F(Form("hSAout%s", rnm[ob]), "A_out [deg], bin = disk*12+jun", 36, -0.5, 35.5);
         TH1F *hPP = new TH1F(Form("hSP%s", rnm[ob]), "P [cm], bin = disk*12+jun", 36, -0.5, 35.5);
         TH1F *hRR = new TH1F(Form("hSRot%s", rnm[ob]), "d_w [deg], bin = disk*12+wedge", 36, -0.5, 35.5);
         TH1F *hNN = new TH1F(Form("hSNok%s", rnm[ob]), "npts in the fit", 36, -0.5, 35.5);
         for (int oc = 0; oc < 36; oc++) {
            hAI->SetBinContent(oc + 1, AinAll[ob*36 + oc]);
            hAO->SetBinContent(oc + 1, AoutAll[ob*36 + oc]);
            hPP->SetBinContent(oc + 1, PAll[ob*36 + oc]);
            hRR->SetBinContent(oc + 1, rotAll[ob*36 + oc]);
            hNN->SetBinContent(oc + 1, NokAll[ob*36 + oc]);
         }
      }
      fo->Write();
      fo->Close();
      printf("\nwrote summary %s\n", outSum);
      f->cd();
   }

   // ---- plots -------------------------------------------------------------
   gStyle->SetOptStat(0);
   TCanvas *cnv = new TCanvas("cnv", "fwoJunction", 1400, 1000);
   cnv->Print(Form("%s[", outPdf));

   // (1) W vs junction, one graph per disk: FLAT = no rotation, SAWTOOTH = rotation
   cnv->Clear(); cnv->Divide(1, 3);
   for (int pAa = 0; pAa < 3; pAa++) {
      cnv->cd(pAa + 1);
      TH1F *hPlotA = new TH1F(Form("hWj%d", pAa), Form("disk %d: outer W per junction (flat = no rotation);junction;W [strips]", pAa+1), 12, 0.5, 12.5);
      for (int pAb = 0; pAb < 12; pAb++) {
         int ixA = (pAa * 12 + pAb) * 8 + 7;
         if (W[ixA] > 0) { hPlotA->SetBinContent(pAb + 1, W[ixA]); hPlotA->SetBinError(pAb + 1, (Werr[ixA] > 0) ? Werr[ixA] : 0); }
      }
      hPlotA->SetMarkerStyle(20); hPlotA->Draw("E1P");
   }
   cnv->Print(outPdf);

   // (2) W vs r, all 12 junctions overlaid, per disk -- slope is the seating
   cnv->Clear(); cnv->Divide(1, 3);
   for (int pBa = 0; pBa < 3; pBa++) {
      cnv->cd(pBa + 1);
      TH2F *hFrmB = new TH2F(Form("frm%d", pBa), Form("disk %d: W vs r, 12 junctions overlaid;r [cm];W [strips]", pBa+1),
                          100, 0, 30, 100, 0, 12);
      hFrmB->Draw();
      for (int pBb = 0; pBb < 12; pBb++) {
         TGraph *gGrB = new TGraph();
         int nGrB = 0;
         for (int pBc = 0; pBc < 8; pBc++) {
            int ixB = (pBa * 12 + pBb) * 8 + pBc;
            if (W[ixB] > 0) { gGrB->SetPoint(nGrB, kRad[pBc], W[ixB]); nGrB++; }
         }
         if (nGrB >= 2) { gGrB->SetMarkerStyle(20); gGrB->SetMarkerColor(1 + pBb % 9); gGrB->SetLineColor(1 + pBb % 9); gGrB->Draw("LP same"); }
      }
   }
   cnv->Print(outPdf);

   // (3) raw s distributions -- a sample grid, or all 288 with dumpAllRaw
   int nrawPages = dumpAllRaw ? 3 : 1;
   for (int pCa = 0; pCa < nrawPages; pCa++) {
      cnv->Clear(); cnv->Divide(4, 3);
      for (int pCb = 0; pCb < 12; pCb++) {
         cnv->cd(pCb + 1);
         TH1F *hSumC = (TH1F *) f->Get(Form("hSumJ_D%d_J%02d_R%d", pCa + 1, pCb + 1, 7));
         if (hSumC) { hSumC->SetLineColor(kBlue+1); hSumC->Draw(); }
      }
      cnv->Print(outPdf);
   }
   if (dumpAllRaw) {
      for (int pDa = 0; pDa < 3; pDa++)
         for (int pDb = 0; pDb < 12; pDb++) {
            cnv->Clear(); cnv->Divide(4, 2);
            for (int pDc = 0; pDc < 8; pDc++) {
               cnv->cd(pDc + 1);
               TH1F *hSumD = (TH1F *) f->Get(Form("hSumJ_D%d_J%02d_R%d", pDa + 1, pDb + 1, pDc));
               if (hSumD) { hSumD->SetLineColor(kBlue+1); hSumD->Draw(); }
            }
            cnv->Print(outPdf);
         }
   }

   cnv->Print(Form("%s]", outPdf));
   printf("\nwrote %s\n", outPdf);
}
