// fwoSeam.C -- is the half-seam junction a REAL but smaller overlap, or no
// overlap at all with only the accidental floor left?
//
// The per-junction fit says the two HSS half boundaries (junction 6 = wedges
// 6|7 and junction 12 = wedges 12|1) show ~1.0 strip LESS outer overlap than
// the ten within-half junctions, on all three disks. Two readings fit that:
//
//   (a) the two halves really are seated ~0.24 deg apart in phi, or
//   (b) there is no true overlap at a seam at all, and what the estimator
//       returns there is the accidental coincidence floor.
//
// They are told apart by the SHAPE of the raw s = strip_me + strip_neighbour
// spectrum, not by its mean: a real overlap peaks at small s and falls, an
// accidental floor is flat in s. So print the spectra side by side.
void fwoSeam(const char *inFile = "", const char *outPdf = "")
{
   TFile *fs = TFile::Open(inFile);
   if (!fs || fs->IsZombie()) { printf("cannot open %s\n", inFile); return; }
   printf("\n======== fwoSeam: %s\n", inFile);
   printf("\nOUTER s-spectra, r-strips 4-7 summed, normalised to the s=0-3 integral\n");
   printf("so the SHAPE is comparable between a high- and a low-occupancy cell.\n");
   printf("A real overlap of width W falls to the floor by s ~ W; a pure\n");
   printf("accidental floor is flat all the way across.\n");

   for (int da = 0; da < 3; da++) {
      printf("\n--- DISK %d   (S = seam junction 6 or 12)\n", da + 1);
      printf("  J    |");
      for (int sb = 0; sb < 16; sb++) printf(" %5d", sb);
      printf("  |  entries\n");
      for (int jb = 0; jb < 12; jb++) {
         TH1F *hAcc = 0;
         for (int rc = 4; rc < 8; rc++) {
            TH1F *hOne = (TH1F *) fs->Get(Form("hSumJ_D%d_J%02d_R%d", da + 1, jb + 1, rc));
            if (!hOne) continue;
            if (!hAcc) { hAcc = (TH1F *) hOne->Clone(Form("acc_%d_%d", da, jb)); }
            else       { hAcc->Add(hOne); }
         }
         if (!hAcc) { printf("  %2d    |  (missing)\n", jb + 1); continue; }
         double tot = hAcc->Integral();
         double nrm = 0;
         for (int sd = 1; sd <= 4; sd++) nrm += hAcc->GetBinContent(sd);
         if (nrm <= 0) { printf("  %2d    |  (empty)\n", jb + 1); continue; }
         printf("  %2d %s |", jb + 1, (jb == 5 || jb == 11) ? "S" : " ");
         for (int se = 0; se < 16; se++)
            printf(" %5.2f", 100.0 * hAcc->GetBinContent(se + 1) / nrm);
         printf("  | %8.0f\n", tot);
      }
   }

   // The floor level itself: the mean of s = 16-23, far outside any plausible
   // overlap, per bin, in the same normalisation. If the seam cells sit at the
   // same floor as the others, the seam deficit is a real geometry difference;
   // if the seam's whole spectrum IS that floor, reading (b) holds.
   printf("\n\nFAR TAIL s=16-23, mean per bin, same normalisation (the floor)\n");
   printf("  D  J    | floor%%  | peak%% (s=0)  | ratio peak/floor\n");
   for (int ea = 0; ea < 3; ea++) {
      for (int eb = 0; eb < 12; eb++) {
         TH1F *hAc2 = 0;
         for (int ec = 4; ec < 8; ec++) {
            TH1F *hTwo = (TH1F *) fs->Get(Form("hSumJ_D%d_J%02d_R%d", ea + 1, eb + 1, ec));
            if (!hTwo) continue;
            if (!hAc2) { hAc2 = (TH1F *) hTwo->Clone(Form("ac2_%d_%d", ea, eb)); }
            else       { hAc2->Add(hTwo); }
         }
         if (!hAc2) continue;
         double nr2 = 0;
         for (int ed = 1; ed <= 4; ed++) nr2 += hAc2->GetBinContent(ed);
         if (nr2 <= 0) continue;
         double fl = 0; int nf = 0;
         for (int ee = 17; ee <= 24; ee++) { fl += hAc2->GetBinContent(ee); nf++; }
         fl = (nf ? fl / nf : 0) * 100.0 / nr2;
         double pk = 100.0 * hAc2->GetBinContent(1) / nr2;
         printf("  %d %2d %s | %6.2f  | %6.2f       | %8.2f\n",
                ea + 1, eb + 1, (eb == 5 || eb == 11) ? "S" : " ", fl, pk,
                (fl > 0) ? pk / fl : -1);
      }
   }

   if (outPdf && outPdf[0]) {
      gStyle->SetOptStat(0);
      TCanvas *cs = new TCanvas("cs", "fwoSeam", 1400, 1000);
      cs->Divide(3, 1);
      for (int pa = 0; pa < 3; pa++) {
         cs->cd(pa + 1); gPad->SetLogy();
         TH1F *hFrm = new TH1F(Form("frmS%d", pa),
            Form("disk %d: outer s-spectrum, seam (red) vs within-half (black);s = strip_me + strip_neighbour;normalised", pa + 1),
            24, -0.5, 23.5);
         hFrm->SetMinimum(0.05); hFrm->SetMaximum(200); hFrm->Draw();
         for (int pb = 0; pb < 12; pb++) {
            TH1F *hAc3 = 0;
            for (int pc = 4; pc < 8; pc++) {
               TH1F *hThr = (TH1F *) fs->Get(Form("hSumJ_D%d_J%02d_R%d", pa + 1, pb + 1, pc));
               if (!hThr) continue;
               if (!hAc3) { hAc3 = (TH1F *) hThr->Clone(Form("ac3_%d_%d", pa, pb)); }
               else       { hAc3->Add(hThr); }
            }
            if (!hAc3) continue;
            double nr3 = 0;
            for (int pd = 1; pd <= 4; pd++) nr3 += hAc3->GetBinContent(pd);
            if (nr3 <= 0) continue;
            hAc3->Scale(100.0 / nr3);
            hAc3->SetLineColor((pb == 5 || pb == 11) ? kRed : kBlack);
            hAc3->SetLineWidth((pb == 5 || pb == 11) ? 3 : 1);
            hAc3->Draw("hist same");
         }
      }
      cs->Print(outPdf);
      printf("\nwrote %s\n", outPdf);
   }
}
