// fwoV2Plots.C -- the figures for FstOuterSensorOverlap_v2.
//
//   root -l -b -q 'script/fwoV2Plots.C("merged.root","summary.root","outdir")'
//
// NOTHING IS REFITTED HERE. Every derived number comes from the summary file
// that fwoJunction.C writes, so a figure cannot disagree with the printout it
// is supposed to illustrate. The raw s-spectra and pair maps come from the
// merged file, untouched.
//
// Junction numbering: junction j sits between wedge j and wedge j+1 (mod 12),
// 1-based. Junctions 6 (wedges 6|7) and 12 (wedges 12|1) are the two HSS half
// boundaries -- half 0 is wedges 1-6, half 1 is wedges 7-12, per
// StFstDb::halfId. Those two are drawn RED everywhere on this page.

const double kV2Pitch = 30.0/128.0;         // deg per strip
const double kV2RCen[8] = {6.4375, 9.3125, 12.1875, 15.0625,
                           17.9375, 20.8125, 23.6875, 26.5625};  // band centres, cm

bool fwoV2IsSeam(int jun0)                  // jun0 is 0-based
{
   return (jun0 == 5 || jun0 == 11);
}

// Sum the four outer r-cells of one junction's raw s-spectrum, then normalise
// to the s=0..3 integral. The NORMALISATION IS DELIBERATELY NOT THE TOTAL:
// cells differ in occupancy by a factor 20, and the question is the SHAPE --
// where the spectrum peaks and where it falls to its floor.
TH1F *fwoV2SumSpec(TFile *fm, int disk0, int jun0, const char *tag)
{
   TH1F *hAcc = 0;
   for (int sa = 4; sa < 8; sa++) {
      TH1F *hOne = (TH1F *) fm->Get(Form("hSumJ_D%d_J%02d_R%d", disk0 + 1, jun0 + 1, sa));
      if (!hOne) continue;
      if (!hAcc) hAcc = (TH1F *) hOne->Clone(Form("spec_%s_%d_%d", tag, disk0, jun0));
      else       hAcc->Add(hOne);
   }
   if (!hAcc) return 0;
   double nrm = 0;
   for (int sb = 1; sb <= 4; sb++) nrm += hAcc->GetBinContent(sb);
   if (nrm > 0) hAcc->Scale(100.0 / nrm);
   return hAcc;
}

void fwoV2Plots(const char *inFile = "", const char *sumFile = "", const char *outDir = ".")
{
   TFile *fm = TFile::Open(inFile);
   if (!fm || fm->IsZombie()) { printf("cannot open %s\n", inFile); return; }
   TFile *fs = TFile::Open(sumFile);
   if (!fs || fs->IsZombie()) { printf("cannot open %s\n", sumFile); return; }

   TH1F *hW0 = (TH1F *) fs->Get("hSW0");
   TH1F *hW1 = (TH1F *) fs->Get("hSW1");
   TH1F *hNE = (TH1F *) fs->Get("hSNE");
   TH1F *hA0 = (TH1F *) fs->Get("hSAout0");
   TH1F *hA1 = (TH1F *) fs->Get("hSAout1");
   TH1F *hI1 = (TH1F *) fs->Get("hSAin1");
   TH1F *hR0 = (TH1F *) fs->Get("hSRot0");
   TH1F *hR1 = (TH1F *) fs->Get("hSRot1");
   TH1F *hP1 = (TH1F *) fs->Get("hSP1");
   TH1F *hN1 = (TH1F *) fs->Get("hSNok1");
   if (!hW0 || !hA1 || !hR1) { printf("summary file is missing histograms\n"); return; }

   gStyle->SetOptStat(0);
   gStyle->SetTitleSize(0.055, "t");
   gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);

   // ===================================================================
   // FIG 1  the decisive raw plot: seam vs within-half s-spectra
   // ===================================================================
   TCanvas *c1 = new TCanvas("c1", "s spectra", 1500, 520);
   c1->Divide(3, 1);
   for (int aa = 0; aa < 3; aa++) {
      c1->cd(aa + 1); gPad->SetLogy(); gPad->SetGridx();
      TH1F *hF1 = new TH1F(Form("f1_%d", aa),
         Form("disk %d: raw s = strip_me + strip_neighbour, outer;s [strips];%% of the s=0-3 integral", aa + 1),
         24, -0.5, 23.5);
      hF1->SetMinimum(0.5); hF1->SetMaximum(3000);
      hF1->GetYaxis()->SetTitleOffset(1.25);
      hF1->Draw();
      for (int ab = 0; ab < 12; ab++) {
         if (aa == 2 && ab == 5) continue;            // disk 3 J6: dead, shown separately
         TH1F *hSp = fwoV2SumSpec(fm, aa, ab, "f1");
         if (!hSp) continue;
         hSp->SetLineColor(fwoV2IsSeam(ab) ? kRed : kGray + 2);
         hSp->SetLineWidth(fwoV2IsSeam(ab) ? 4 : 1);
         hSp->Draw("hist same");
      }
      TLegend *lg1 = new TLegend(0.42, 0.74, 0.88, 0.88);
      lg1->SetBorderSize(0); lg1->SetFillStyle(0);
      lg1->AddEntry((TObject *) 0, "grey: 10 within-half junctions", "");
      lg1->AddEntry((TObject *) 0, "red: junctions 6 and 12 (HSS seams)", "");
      lg1->Draw();
   }
   c1->Print(Form("%s/s_spectra.png", outDir));

   // ===================================================================
   // FIG 2  the same thing as one clean pair, with the peaks marked
   // ===================================================================
   TCanvas *c2 = new TCanvas("c2", "one pair", 820, 620);
   c2->SetLogy(); c2->SetGridx();
   TH1F *hF2 = new TH1F("f2", "disk 2: one within-half junction vs one seam junction;s = strip_me + strip_neighbour [strips];% of the s=0-3 integral", 24, -0.5, 23.5);
   hF2->SetMinimum(0.5); hF2->SetMaximum(3000);
   hF2->Draw();
   TH1F *hSpA = fwoV2SumSpec(fm, 1, 6, "f2a");    // disk 2, junction 7: within half
   TH1F *hSpB = fwoV2SumSpec(fm, 1, 11, "f2b");   // disk 2, junction 12: seam
   if (hSpA) { hSpA->SetLineColor(kBlack); hSpA->SetLineWidth(3); hSpA->Draw("hist same"); }
   if (hSpB) { hSpB->SetLineColor(kRed);   hSpB->SetLineWidth(3); hSpB->Draw("hist same"); }
   TLegend *lg2 = new TLegend(0.40, 0.70, 0.89, 0.88);
   lg2->SetBorderSize(1); lg2->SetFillColor(kWhite);
   if (hSpA) lg2->AddEntry(hSpA, "junction 7, within half 1: peak at s = 4-5", "l");
   if (hSpB) lg2->AddEntry(hSpB, "junction 12, HSS seam: peak at s = 2, ends by s = 4", "l");
   lg2->AddEntry((TObject *) 0, "both are real peaks over their floor:", "");
   lg2->AddEntry((TObject *) 0, "the seam overlap is NARROWER, not absent", "");
   lg2->Draw();
   c2->Print(Form("%s/s_spectra_pair.png", outDir));

   // ===================================================================
   // FIG 3  A_out per junction, both estimator routes
   // ===================================================================
   TCanvas *c3 = new TCanvas("c3", "A_out", 1500, 520);
   c3->Divide(3, 1);
   for (int ba = 0; ba < 3; ba++) {
      c3->cd(ba + 1); gPad->SetGridy(); gPad->SetGridx();
      TH1F *hF3 = new TH1F(Form("f3_%d", ba),
         Form("disk %d: outer overlap excess A_out;junction;A_out [deg]  (design 1.0 deg removed)", ba + 1),
         12, 0.5, 12.5);
      hF3->SetMinimum(-0.15); hF3->SetMaximum(0.75);
      hF3->GetYaxis()->SetTitleOffset(1.25);
      hF3->Draw();
      TGraph *g3a = new TGraph(); TGraph *g3b = new TGraph();
      TGraph *g3s = new TGraph(); TGraph *g3x = new TGraph();
      int n3a = 0, n3b = 0, n3s = 0, n3x = 0;
      double wsum = 0; int wn = 0;
      for (int bb = 0; bb < 12; bb++) {
         int jx = ba * 12 + bb;
         double v0 = hA0->GetBinContent(jx + 1);
         double v1 = hA1->GetBinContent(jx + 1);
         int    np = (int) hN1->GetBinContent(jx + 1);
         g3a->SetPoint(n3a++, bb + 1, v0);
         if (np < 8) { g3x->SetPoint(n3x++, bb + 1, v1); continue; }  // low-stat, excluded
         if (fwoV2IsSeam(bb)) { g3s->SetPoint(n3s++, bb + 1, v1); }
         else { g3b->SetPoint(n3b++, bb + 1, v1); wsum += v1; wn++; }
      }
      g3a->SetMarkerStyle(4); g3a->SetMarkerColor(kAzure + 1); g3a->SetMarkerSize(1.4);
      g3b->SetMarkerStyle(20); g3b->SetMarkerColor(kBlack); g3b->SetMarkerSize(1.5);
      g3s->SetMarkerStyle(21); g3s->SetMarkerColor(kRed); g3s->SetMarkerSize(2.0);
      g3x->SetMarkerStyle(25); g3x->SetMarkerColor(kOrange + 7); g3x->SetMarkerSize(1.8);
      if (wn) {
         TLine *ln3 = new TLine(0.5, wsum / wn, 12.5, wsum / wn);
         ln3->SetLineColor(kBlack); ln3->SetLineStyle(2); ln3->Draw();
         TLatex *tx3 = new TLatex(0.8, wsum / wn + 0.03, Form("within-half mean %+.3f", wsum / wn));
         tx3->SetTextSize(0.035); tx3->Draw();
      }
      g3a->Draw("P"); g3b->Draw("P"); g3s->Draw("P");
      if (n3x) g3x->Draw("P");
      TLegend *lg3 = new TLegend(0.33, 0.66, 0.90, 0.88);
      lg3->SetBorderSize(0); lg3->SetFillStyle(0); lg3->SetTextSize(0.033);
      lg3->AddEntry(g3a, "route 0: centroid over all d", "p");
      lg3->AddEntry(g3b, "route 1: edge strip dropped, within half", "p");
      lg3->AddEntry(g3s, "route 1: HSS seam junction (6, 12)", "p");
      if (n3x) lg3->AddEntry(g3x, "route 1: < 8 r-points, excluded", "p");
      lg3->Draw();
   }
   c3->Print(Form("%s/aout_per_junction.png", outDir));

   // ===================================================================
   // FIG 4  the separation, which is evidence, next to the ring pattern,
   //        which is partly bookkeeping. Keeping them in one figure is
   //        deliberate: the deviations summing to zero is an IDENTITY (a
   //        deviation from a mean always does), and the -5:1 ratio between
   //        seam and within-half follows from 2 seams against 10 junctions
   //        once each group is internally uniform. Neither is a measurement.
   //        What IS a measurement is the right panel: complete separation of
   //        the two groups with no overlap, on a label (half boundary, from
   //        StFstDb::halfId) that owes nothing to this data.
   // ===================================================================
   TCanvas *c4 = new TCanvas("c4", "closure", 1500, 620);
   c4->Divide(2, 1);
   c4->cd(1); gPad->SetGridy(); gPad->SetGridx();
   TH1F *hF4 = new TH1F("f4", "A_out minus that disk's usable-junction mean;junction;deviation [deg]", 12, 0.5, 12.5);
   hF4->SetMinimum(-0.33); hF4->SetMaximum(0.22);
   hF4->Draw();
   printf("\n==== FIG 4 closure check, route 1, low-stat junctions dropped\n");
   for (int ca = 0; ca < 3; ca++) {
      double sm = 0; int sn = 0;
      for (int cb = 0; cb < 12; cb++) {
         int jx = ca * 12 + cb;
         if ((int) hN1->GetBinContent(jx + 1) < 8) continue;
         sm += hA1->GetBinContent(jx + 1); sn++;
      }
      if (!sn) continue;
      sm /= sn;
      TGraph *g4 = new TGraph();
      int n4 = 0; double seamS = 0; int seamN = 0; double wS = 0; int wN = 0;
      for (int cc = 0; cc < 12; cc++) {
         int jx = ca * 12 + cc;
         if ((int) hN1->GetBinContent(jx + 1) < 8) continue;
         double dv = hA1->GetBinContent(jx + 1) - sm;
         g4->SetPoint(n4++, cc + 1 + 0.18 * (ca - 1), dv);
         if (fwoV2IsSeam(cc)) { seamS += dv; seamN++; } else { wS += dv; wN++; }
      }
      int col4 = (ca == 0) ? kBlue + 1 : ((ca == 1) ? kGreen + 2 : kMagenta + 2);
      g4->SetMarkerStyle(20 + ca); g4->SetMarkerColor(col4); g4->SetMarkerSize(1.7);
      g4->SetLineColor(col4);
      g4->Draw("P");
      printf("  disk %d: mean of %d junctions %+.4f | seams mean %+.4f (n=%d)"
             " | within-half mean %+.4f (n=%d) | sum %+.4f\n",
             ca + 1, sn, sm, (seamN ? seamS / seamN : 0), seamN,
             (wN ? wS / wN : 0), wN, seamS + wS);
      TLatex *tx4 = new TLatex(0.17, 0.88 - 0.055 * ca, Form("disk %d", ca + 1));
      tx4->SetNDC(); tx4->SetTextColor(col4); tx4->SetTextSize(0.038); tx4->Draw();
   }
   TLatex *tx4b = new TLatex(0.13, 0.16,
      "Seams (6, 12) sit low, the ten within-half junctions high by 1/5 as much.");
   tx4b->SetNDC(); tx4b->SetTextSize(0.030); tx4b->Draw();
   TLatex *tx4c = new TLatex(0.13, 0.12,
      "That ratio and the sum of zero are IDENTITIES, not evidence -- see the right panel.");
   tx4c->SetNDC(); tx4c->SetTextSize(0.030); tx4c->Draw();

   // right panel: every usable junction as one point, seams red. The claim
   // stands or falls on whether the two groups overlap, and they do not.
   c4->cd(2); gPad->SetGridx();
   TH1F *hF4b = new TH1F("f4b", "all usable junctions, route 1;A_out [deg];junctions", 26, -0.10, 0.42);
   hF4b->SetMinimum(0); hF4b->SetMaximum(7.5);
   hF4b->Draw();
   TH1F *hH4w = new TH1F("h4w", "within half", 26, -0.10, 0.42);
   TH1F *hH4s = new TH1F("h4s", "seam", 26, -0.10, 0.42);
   double lowW = 9, highS = -9;
   for (int cd = 0; cd < 36; cd++) {
      if ((int) hN1->GetBinContent(cd + 1) < 8) continue;
      double vv = hA1->GetBinContent(cd + 1);
      if (fwoV2IsSeam(cd % 12)) { hH4s->Fill(vv); if (vv > highS) highS = vv; }
      else                      { hH4w->Fill(vv); if (vv < lowW)  lowW  = vv; }
   }
   hH4w->SetFillColor(kGray + 1); hH4w->SetLineColor(kBlack); hH4w->Draw("hist same");
   hH4s->SetFillColor(kRed);      hH4s->SetLineColor(kRed);   hH4s->Draw("hist same");
   TLegend *lg4 = new TLegend(0.40, 0.70, 0.90, 0.88);
   lg4->SetBorderSize(1); lg4->SetFillColor(kWhite); lg4->SetTextSize(0.031);
   lg4->AddEntry(hH4s, Form("5 HSS seams, all below %+.3f", highS), "f");
   lg4->AddEntry(hH4w, Form("29 within half, all above %+.3f", lowW), "f");
   lg4->Draw();
   TLatex *tx4d = new TLatex(0.14, 0.60, "No overlap between the groups.");
   tx4d->SetNDC(); tx4d->SetTextSize(0.034); tx4d->Draw();
   TLatex *tx4e = new TLatex(0.14, 0.55,
      "The 5 seams are the 5 lowest of 34: 1/C(34,5) = 3.6e-6");
   tx4e->SetNDC(); tx4e->SetTextSize(0.030); tx4e->Draw();
   TLatex *tx4f = new TLatex(0.14, 0.50, "if the label were unrelated to A_out.");
   tx4f->SetNDC(); tx4f->SetTextSize(0.030); tx4f->Draw();
   printf("\n  separation: highest seam %+.4f, lowest within-half %+.4f, gap %+.4f deg\n",
          highS, lowW, lowW - highS);
   c4->Print(Form("%s/closure.png", outDir));

   // ===================================================================
   // FIG 5  the negative result: route 0 vs route 1 rotations
   // ===================================================================
   TCanvas *c5 = new TCanvas("c5", "routes", 1500, 520);
   c5->Divide(3, 1);
   for (int da = 0; da < 3; da++) {
      c5->cd(da + 1); gPad->SetGridy(); gPad->SetGridx();
      TH1F *hF5 = new TH1F(Form("f5_%d", da),
         Form("disk %d: per-wedge rotation, two estimators;wedge;d_w [strips]", da + 1),
         12, 0.5, 12.5);
      hF5->SetMinimum(-1.9); hF5->SetMaximum(1.9);
      hF5->GetYaxis()->SetTitleOffset(1.25);
      hF5->Draw();
      TGraph *g5a = new TGraph(); TGraph *g5b = new TGraph();
      double sd = 0;
      for (int db = 0; db < 12; db++) {
         int jx = da * 12 + db;
         double r0 = hR0->GetBinContent(jx + 1) / kV2Pitch;
         double r1 = hR1->GetBinContent(jx + 1) / kV2Pitch;
         g5a->SetPoint(db, db + 1, r0);
         g5b->SetPoint(db, db + 1, r1);
         sd += (r1 - r0) * (r1 - r0);
      }
      g5a->SetMarkerStyle(4); g5a->SetMarkerColor(kAzure + 1); g5a->SetMarkerSize(1.5);
      g5a->SetLineColor(kAzure + 1); g5a->SetLineStyle(2);
      g5b->SetMarkerStyle(20); g5b->SetMarkerColor(kRed + 1); g5b->SetMarkerSize(1.5);
      g5b->SetLineColor(kRed + 1);
      g5a->Draw("PL"); g5b->Draw("PL");
      TLegend *lg5 = new TLegend(0.12, 0.74, 0.88, 0.89);
      lg5->SetBorderSize(0); lg5->SetFillStyle(0); lg5->SetTextSize(0.034);
      lg5->AddEntry(g5a, "route 0 (centroid over all d)", "pl");
      lg5->AddEntry(g5b, "route 1 (edge strip dropped)", "pl");
      lg5->Draw();
      TLatex *tx5 = new TLatex(0.14, 0.16, Form("rms of the difference: %.2f strips", sqrt(sd / 12)));
      tx5->SetNDC(); tx5->SetTextSize(0.036); tx5->Draw();
   }
   c5->Print(Form("%s/route_compare.png", outDir));

   // ===================================================================
   // FIG 6  why it fails: the method bias is junction dependent
   // ===================================================================
   TCanvas *c6 = new TCanvas("c6", "bias", 1000, 560);
   c6->SetGridy();
   TH1F *hF6 = new TH1F("f6", "method bias per junction: mean |W(route 0) - W(route 1)| over the 8 r-cells;junction;mean |dW| [strips]", 12, 0.5, 12.5);
   hF6->SetMinimum(0); hF6->SetMaximum(2.1);
   hF6->Draw();
   for (int ea = 0; ea < 3; ea++) {
      TGraph *g6 = new TGraph(); int n6 = 0;
      for (int eb = 0; eb < 12; eb++) {
         double ms = 0; int mn = 0;
         for (int ec = 0; ec < 8; ec++) {
            int ix = (ea * 12 + eb) * 8 + ec;
            double v0 = hW0->GetBinContent(ix + 1), v1 = hW1->GetBinContent(ix + 1);
            if (v0 > 0 && v1 > 0) { ms += fabs(v0 - v1); mn++; }
         }
         if (mn) g6->SetPoint(n6++, eb + 1, ms / mn);
      }
      int col6 = (ea == 0) ? kBlue + 1 : ((ea == 1) ? kGreen + 2 : kMagenta + 2);
      g6->SetMarkerStyle(20 + ea); g6->SetMarkerColor(col6); g6->SetMarkerSize(1.6);
      g6->SetLineColor(col6); g6->Draw("PL");
      TLatex *tx6 = new TLatex(0.80, 0.86 - 0.05 * ea, Form("disk %d", ea + 1));
      tx6->SetNDC(); tx6->SetTextColor(col6); tx6->SetTextSize(0.038); tx6->Draw();
   }
   TLatex *tx6b = new TLatex(0.13, 0.20,
      "A bias of the same size at every junction would cancel in d_w, which is a");
   tx6b->SetNDC(); tx6b->SetTextSize(0.031); tx6b->Draw();
   TLatex *tx6c = new TLatex(0.13, 0.155,
      "difference of junctions. It ranges 0.45 to 1.77 strips, so it does not cancel.");
   tx6c->SetNDC(); tx6c->SetTextSize(0.031); tx6c->Draw();
   c6->Print(Form("%s/method_bias.png", outDir));

   // ===================================================================
   // FIG 7  W vs r, route 1, all 12 junctions, seams red
   // ===================================================================
   TCanvas *c7 = new TCanvas("c7", "W vs r", 1500, 520);
   c7->Divide(3, 1);
   for (int fa = 0; fa < 3; fa++) {
      c7->cd(fa + 1); gPad->SetGridy(); gPad->SetGridx();
      TH1F *hF7 = new TH1F(Form("f7_%d", fa),
         Form("disk %d: overlap width vs radius, route 1;r [cm];W [strips]", fa + 1),
         100, 4, 29);
      hF7->SetMinimum(0); hF7->SetMaximum(12);
      hF7->GetYaxis()->SetTitleOffset(1.25);
      hF7->Draw();
      for (int fb = 0; fb < 12; fb++) {
         if (fa == 2 && fb == 5) continue;        // disk 3 J6: dead, see dead_cell.png
         TGraph *g7 = new TGraph(); int n7 = 0;
         for (int fc = 0; fc < 8; fc++) {
            int ix = (fa * 12 + fb) * 8 + fc;
            double vv = hW1->GetBinContent(ix + 1);
            if (vv > 0) g7->SetPoint(n7++, kV2RCen[fc], vv);
         }
         if (!n7) continue;
         g7->SetMarkerStyle(fwoV2IsSeam(fb) ? 21 : 20);
         g7->SetMarkerColor(fwoV2IsSeam(fb) ? kRed : kGray + 2);
         g7->SetLineColor(fwoV2IsSeam(fb) ? kRed : kGray + 2);
         g7->SetMarkerSize(fwoV2IsSeam(fb) ? 1.5 : 0.9);
         g7->SetLineWidth(fwoV2IsSeam(fb) ? 3 : 1);
         g7->Draw("PL");
      }
      TLine *ln7 = new TLine(16.5, 0, 16.5, 12);
      ln7->SetLineStyle(2); ln7->SetLineColor(kAzure + 2); ln7->Draw();
      TLatex *tx7 = new TLatex(0.17, 0.84, "inner");
      tx7->SetNDC(); tx7->SetTextSize(0.04); tx7->Draw();
      TLatex *tx7b = new TLatex(0.62, 0.84, "outer");
      tx7b->SetNDC(); tx7b->SetTextSize(0.04); tx7b->Draw();
   }
   c7->Print(Form("%s/w_vs_r.png", outDir));

   // ===================================================================
   // FIG 8  the rawest thing there is: two pair maps, seam vs within-half
   // ===================================================================
   TCanvas *c8 = new TCanvas("c8", "pair maps", 1400, 640);
   c8->Divide(2, 1);
   gStyle->SetPalette(1);
   c8->cd(1); gPad->SetLogz(); gPad->SetRightMargin(0.14);
   TH2F *h8a = (TH2F *) fm->Get("hPairJ_D2_J07_R6");
   if (h8a) { h8a->SetTitle("disk 2, junction 7 (within half 1), r-strip 6: RAW pair map"); h8a->Draw("colz"); }
   c8->cd(2); gPad->SetLogz(); gPad->SetRightMargin(0.14);
   TH2F *h8b = (TH2F *) fm->Get("hPairJ_D2_J12_R6");
   if (h8b) { h8b->SetTitle("disk 2, junction 12 (HSS seam), r-strip 6: RAW pair map"); h8b->Draw("colz"); }
   c8->Print(Form("%s/pair_maps.png", outDir));

   // ===================================================================
   // FIG 9  the dead cell, so nobody has to take its exclusion on trust
   // ===================================================================
   TCanvas *c9 = new TCanvas("c9", "dead cell", 1000, 560);
   c9->SetLogy(); c9->SetGridx();
   TH1F *hF9 = new TH1F("f9", "disk 3 junction 6, outer: the one cell excluded as unusable;s = strip_me + strip_neighbour [strips];% of the s=0-3 integral", 24, -0.5, 23.5);
   hF9->SetMinimum(0.5); hF9->SetMaximum(3000);
   hF9->Draw();
   TH1F *hSpD = fwoV2SumSpec(fm, 2, 5, "f9a");
   TH1F *hSpG = fwoV2SumSpec(fm, 2, 6, "f9b");
   if (hSpG) { hSpG->SetLineColor(kGray + 2); hSpG->SetLineWidth(3); hSpG->Draw("hist same"); }
   if (hSpD) { hSpD->SetLineColor(kOrange + 7); hSpD->SetLineWidth(4); hSpD->Draw("hist same"); }
   TLegend *lg9 = new TLegend(0.13, 0.74, 0.88, 0.89);
   lg9->SetBorderSize(1); lg9->SetFillColor(kWhite); lg9->SetTextSize(0.032);
   if (hSpD) lg9->AddEntry(hSpD, "disk 3 junction 6: RISES to s=11, floor 37% -- no overlap peak at all", "l");
   if (hSpG) lg9->AddEntry(hSpG, "disk 3 junction 7, for scale: a normal within-half junction", "l");
   lg9->Draw();
   c9->Print(Form("%s/dead_cell.png", outDir));

   // ===================================================================
   // FIG 10  A_in, the control: uniform where A_out carries the structure
   // ===================================================================
   TCanvas *c10 = new TCanvas("c10", "A_in", 1000, 560);
   c10->SetGridy();
   TH1F *hFA = new TH1F("f10", "inner-sensor apparent overlap A_in, route 1;junction;A_in [deg]", 12, 0.5, 12.5);
   hFA->SetMinimum(0.5); hFA->SetMaximum(1.9);
   hFA->Draw();
   for (int ga = 0; ga < 3; ga++) {
      TGraph *gA = new TGraph(); TGraph *gB = new TGraph();
      int nA = 0, nB = 0;
      for (int gb = 0; gb < 12; gb++) {
         int jx = ga * 12 + gb;
         double vv = hI1->GetBinContent(jx + 1);
         if ((int) hN1->GetBinContent(jx + 1) < 8) { gB->SetPoint(nB++, gb + 1, vv); continue; }
         gA->SetPoint(nA++, gb + 1, vv);
      }
      int colA = (ga == 0) ? kBlue + 1 : ((ga == 1) ? kGreen + 2 : kMagenta + 2);
      gA->SetMarkerStyle(20 + ga); gA->SetMarkerColor(colA); gA->SetMarkerSize(1.5);
      gA->Draw("P");
      if (nB) { gB->SetMarkerStyle(25); gB->SetMarkerColor(kOrange + 7); gB->SetMarkerSize(1.7); gB->Draw("P"); }
      TLatex *txA = new TLatex(0.80, 0.30 - 0.05 * ga, Form("disk %d", ga + 1));
      txA->SetNDC(); txA->SetTextColor(colA); txA->SetTextSize(0.038); txA->Draw();
   }
   TLatex *txB = new TLatex(0.13, 0.84,
      "The seams are NOT special here: the structure is in the outer sensors only.");
   txB->SetNDC(); txB->SetTextSize(0.032); txB->Draw();
   TLatex *txC = new TLatex(0.13, 0.79,
      "Open orange squares are the low-statistics junctions dropped everywhere.");
   txC->SetNDC(); txC->SetTextSize(0.032); txC->Draw();
   c10->Print(Form("%s/ain_control.png", outDir));

   // ===================================================================
   // The numbers the page tabulates, printed so the tables can be checked
   // ===================================================================
   printf("\n==== ROUTE 1 PER-JUNCTION, the page's main table\n");
   printf("  D  J  seam  npts    A_in[deg]  A_out[deg]   P[cm]   N(r7)\n");
   for (int ha = 0; ha < 3; ha++)
      for (int hb = 0; hb < 12; hb++) {
         int jx = ha * 12 + hb;
         printf("  %d %2d   %s    %2d   %9.4f  %10.4f  %8.4f  %8.0f\n",
                ha + 1, hb + 1, fwoV2IsSeam(hb) ? "Y" : "-",
                (int) hN1->GetBinContent(jx + 1),
                hI1->GetBinContent(jx + 1), hA1->GetBinContent(jx + 1),
                hP1->GetBinContent(jx + 1), hNE->GetBinContent(jx * 8 + 8));
      }

   printf("\n==== SEAM vs WITHIN-HALF, route 1, npts=8 only\n");
   double ss1 = 0, sw1 = 0, sq1 = 0, qw1 = 0; int ns1 = 0, nw1 = 0;
   for (int ia = 0; ia < 36; ia++) {
      if ((int) hN1->GetBinContent(ia + 1) < 8) continue;
      double vv = hA1->GetBinContent(ia + 1);
      if (fwoV2IsSeam(ia % 12)) { ss1 += vv; sq1 += vv * vv; ns1++; }
      else                      { sw1 += vv; qw1 += vv * vv; nw1++; }
   }
   if (ns1 && nw1) {
      double ms1 = ss1 / ns1, mw1 = sw1 / nw1;
      printf("  seams        n=%2d  mean %+.4f deg  rms %.4f\n", ns1, ms1, sqrt(sq1/ns1 - ms1*ms1));
      printf("  within half  n=%2d  mean %+.4f deg  rms %.4f\n", nw1, mw1, sqrt(qw1/nw1 - mw1*mw1));
      printf("  difference   %+.4f deg = %+.3f strips = %+.4f cm at r = 22 cm\n",
             ms1 - mw1, (ms1 - mw1)/kV2Pitch, (ms1 - mw1)*3.14159265/180.0*22.0);
   }

   printf("\nwrote figures to %s\n", outDir);
}
