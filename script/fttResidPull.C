// Unbiased residual PULL for FST and FTT hits, and the residual width against
// the hit's own sigma.
//
// THE QUESTION this answers. script/fttResidWidth.C measured the leave-one-out
// FTT residual width inside one chamber at 18.7-26.4 mm against a claimed hit
// sigma of 0.92 mm, which is where the x36.7 chi2 per FTT hit comes from. But
// dividing a leave-one-out residual by sigma_hit alone is not a pull: the hit
// was REMOVED and the track refitted without it, so the residual is spread by
//
//     sqrt( sigma_hit^2 + sigma_proj^2 )
//
// and sigma_proj at the end of the lever arm can be large on its own. If the
// pull comes out near 1 the error model is fine and the width is just the
// projection; if it comes out far above 1 something is genuinely missing --
// material/multiple scattering in the forward geometry being the first suspect.
// StFwdAlignmentMaker used to discard the projection covariance; it now writes
// projErrX/projErrY, so the pull can be formed.
//
// It also answers the review question on StFttCluster::sigma(): the stored sigma
// IS the cluster charge width, so binning in sigma_hit is binning in cluster
// size (0.92 mm = single strip, 1.47 / 2.11 / 2.62 mm = 2 / 3 / 4 strips -- see
// script/fttClusterSigma.C). If the residual width does not grow with sigma_hit,
// the charge width is not measuring resolution at all.
//
// Input: the alignTree from StFwdAlignmentMaker (enableAlignment=true).
//
//   root4star -l -b -q 'script/fttResidPull.C("...FwdAlignment_BLCVtx.root")'

double fpQuant(TH1F *h, double frac)
{
   double tt = h->Integral();
   if (tt <= 0) return 0;
   double rr = 0;
   int nb = h->GetNbinsX();
   for (int ib = 1; ib <= nb; ib++) {
      rr += h->GetBinContent(ib);
      if (rr / tt >= frac) return h->GetBinCenter(ib);
   }
   return h->GetBinCenter(nb);
}

// half-width of the central 68%, which is insensitive to the tails an rms
// follows. Returned in the histogram's own units.
double fpW68(TH1F *h)
{
   double lo = fpQuant(h, 0.16);
   double hi = fpQuant(h, 0.84);
   return 0.5 * (hi - lo);
}

void fttResidPull(const char *fname = "")
{
   TFile *f = TFile::Open(fname);
   if (!f || f->IsZombie()) { printf("cannot open %s\n", fname); return; }
   TTree *t = (TTree *) f->Get("alignTree");
   if (!t) { printf("no alignTree in %s\n", fname); return; }
   if (!t->GetBranch("projErrX")) {
      printf("this alignTree has no projErrX branch -- it predates the pull\n");
      printf("branches; rerun with the current StFwdAlignmentMaker\n");
      return;
   }

   Int_t   q_detType, q_stripDir, q_nPts;
   UChar_t q_trackType;
   Float_t q_hitX, q_hitY, q_projX, q_projY;
   Float_t q_hitSigX, q_hitSigY, q_projErrX, q_projErrY, q_chi2;
   Bool_t  q_conv;
   t->SetBranchAddress("detType",   &q_detType);
   t->SetBranchAddress("stripDir",  &q_stripDir);
   t->SetBranchAddress("trackType", &q_trackType);
   t->SetBranchAddress("hitX",      &q_hitX);
   t->SetBranchAddress("hitY",      &q_hitY);
   t->SetBranchAddress("projX",     &q_projX);
   t->SetBranchAddress("projY",     &q_projY);
   t->SetBranchAddress("hitSigX",   &q_hitSigX);
   t->SetBranchAddress("hitSigY",   &q_hitSigY);
   t->SetBranchAddress("projErrX",  &q_projErrX);
   t->SetBranchAddress("projErrY",  &q_projErrY);
   t->SetBranchAddress("chi2ndf",   &q_chi2);
   t->SetBranchAddress("converged", &q_conv);

   Long64_t nent = t->GetEntries();
   printf("\n%s\n  alignTree entries %lld\n", fname, nent);

   // classes: 0 = FST x, 1 = FST y, 2 = FTT V-strip (measures x),
   //          3 = FTT H-strip (measures y)
   const int kNC = 4;
   TH1F *hR[4]; TH1F *hP[4];
   const char *cName[4] = {"FST x", "FST y", "FTT V (x)", "FTT H (y)"};
   for (int ja = 0; ja < kNC; ja++) {
      hR[ja] = new TH1F(Form("hFpR%d", ja), "residual [cm]", 2000, -10, 10);
      hP[ja] = new TH1F(Form("hFpP%d", ja), "pull",          2000, -50, 50);
   }
   double sSig[4], sPrj[4], sN[4], sNoPrj[4];
   for (int jb = 0; jb < kNC; jb++) { sSig[jb] = 0; sPrj[jb] = 0; sN[jb] = 0; sNoPrj[jb] = 0; }

   // the sigma_hit bins are the cluster-size values of StFttCluster::sigma(),
   // in cm: single strip 0.0924, then 2, 3, 4, 5 and 6+ strips
   const int kNS = 6;
   double sEdge[7] = {0.0, 0.11, 0.18, 0.24, 0.29, 0.34, 99.0};
   TH1F *hRS[6]; TH1F *hPS[6];
   double sgN[6], sgSig[6], sgPrj[6];
   for (int jc = 0; jc < kNS; jc++) {
      hRS[jc] = new TH1F(Form("hFpRS%d", jc), "residual [cm]", 2000, -10, 10);
      hPS[jc] = new TH1F(Form("hFpPS%d", jc), "pull",          2000, -50, 50);
      sgN[jc] = 0; sgSig[jc] = 0; sgPrj[jc] = 0;
   }

   for (Long64_t ke = 0; ke < nent; ke++) {
      t->GetEntry(ke);
      if (!q_conv) continue;

      // which axis this hit actually measures, and its two errors
      int ncls = 0; int cls[2]; double res[2], sig[2], prj[2];
      if (q_detType == 0) {                       // FST: 2D, take both axes
         cls[0] = 0; res[0] = q_hitX - q_projX; sig[0] = q_hitSigX; prj[0] = q_projErrX;
         cls[1] = 1; res[1] = q_hitY - q_projY; sig[1] = q_hitSigY; prj[1] = q_projErrY;
         ncls = 2;
      } else if (q_stripDir == 1) {               // FTT V strip: x is the precise one
         cls[0] = 2; res[0] = q_hitX - q_projX; sig[0] = q_hitSigX; prj[0] = q_projErrX;
         ncls = 1;
      } else if (q_stripDir == 2) {               // FTT H strip: y
         cls[0] = 3; res[0] = q_hitY - q_projY; sig[0] = q_hitSigY; prj[0] = q_projErrY;
         ncls = 1;
      }

      for (int kc = 0; kc < ncls; kc++) {
         int ic = cls[kc];
         sN[ic] += 1;
         sSig[ic] += sig[kc];
         if (prj[kc] <= 0) { sNoPrj[ic] += 1; continue; }
         sPrj[ic] += prj[kc];
         hR[ic]->Fill(res[kc]);
         double den = sqrt(sig[kc] * sig[kc] + prj[kc] * prj[kc]);
         if (den > 0) hP[ic]->Fill(res[kc] / den);

         // sigma_hit bins, FTT only: for FST the sigma is not a cluster width
         if (ic >= 2) {
            int ib = -1;
            for (int kd = 0; kd < kNS; kd++)
               if (sig[kc] >= sEdge[kd] && sig[kc] < sEdge[kd + 1]) { ib = kd; break; }
            if (ib >= 0) {
               sgN[ib] += 1; sgSig[ib] += sig[kc]; sgPrj[ib] += prj[kc];
               hRS[ib]->Fill(res[kc]);
               if (den > 0) hPS[ib]->Fill(res[kc] / den);
            }
         }
      }
   }

   printf("\n  %-10s %9s  %9s %9s %9s   %9s %9s %9s\n",
          "class", "n", "sig_hit", "sig_proj", "quad sum", "resid w68", "pull w68", "pull rms");
   printf("  %-10s %9s  %9s %9s %9s   %9s %9s %9s\n",
          "", "", "[mm]", "[mm]", "[mm]", "[mm]", "", "");
   for (int je = 0; je < kNC; je++) {
      if (sN[je] < 1) continue;
      double nn = sN[je] - sNoPrj[je];
      if (nn < 1) {
         printf("  %-10s %9.0f  %9.3f  (no usable projection covariance)\n",
                cName[je], sN[je], 10.0 * sSig[je] / sN[je]);
         continue;
      }
      double ms = 10.0 * sSig[je] / sN[je];
      double mp = 10.0 * sPrj[je] / nn;
      printf("  %-10s %9.0f  %9.3f %9.3f %9.3f   %9.3f %9.3f %9.3f\n",
             cName[je], nn, ms, mp, sqrt(ms * ms + mp * mp),
             10.0 * fpW68(hR[je]), fpW68(hP[je]), hP[je]->GetRMS());
      if (sNoPrj[je] > 0)
         printf("    (%.0f of %.0f had no usable projection covariance and were dropped)\n",
                sNoPrj[je], sN[je]);
   }

   printf("\n  FTT, split by the hit's own sigma, i.e. by cluster size:\n");
   printf("  %-14s %9s  %9s %9s   %9s %9s\n",
          "sigma_hit bin", "n", "<sig_hit>", "<sig_proj>", "resid w68", "pull w68");
   printf("  %-14s %9s  %9s %9s   %9s %9s\n", "[mm]", "", "[mm]", "[mm]", "[mm]", "");
   const char *sLab[6] = {"1 strip (0.92)", "2 strips", "3 strips", "4 strips",
                          "5 strips", "6+ strips"};
   for (int jf = 0; jf < kNS; jf++) {
      if (sgN[jf] < 20) continue;
      printf("  %-14s %9.0f  %9.3f %9.3f   %9.3f %9.3f\n",
             sLab[jf], sgN[jf], 10.0 * sgSig[jf] / sgN[jf], 10.0 * sgPrj[jf] / sgN[jf],
             10.0 * fpW68(hRS[jf]), fpW68(hPS[jf]));
   }

   printf("\n  w68 = half-width of the central 68%%, which the tails do not drag.\n");
   printf("  pull = (measured - projected) / sqrt(sigma_hit^2 + sigma_proj^2).\n");
   printf("  A pull w68 near 1 means the error model accounts for the spread;\n");
   printf("  far above 1 means something is missing from it.\n");
}
