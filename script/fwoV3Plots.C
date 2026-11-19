// fwoV3Plots.C -- every figure on FstOuterSensorOverlap_v2.
//
//   root -l -b -q 'script/fwoV3Plots.C("merged.root","peak.root","jackdir","outdir")'
//
// Nothing is re-measured here. Every derived number comes from the summary
// file fwoPeak.C writes; the spectra and pair maps come from the merged file
// untouched. Statistical errors come from eight independent subsamples of the
// 48 condor outputs, each put through the same macro.

const double kV3Pitch = 30.0/128.0;                 // deg per strip
const double kV3Des   = 4.2667;                     // design outer overlap, strips
const double kV3R[8]  = {6.4375, 9.3125, 12.1875, 15.0625,
                         17.9375, 20.8125, 23.6875, 26.5625};

bool fwoV3Seam(int jun0) { return (jun0 == 5 || jun0 == 11); }

// number of (a,b) cells in a 12x12 map whose sum is s
double fwoV3NCell(int s)
{
   if (s < 0 || s > 22) return 0;
   return (s <= 11) ? (s + 1) : (23 - s);
}

// the s spectrum of one cell as a DENSITY: counts at sum s divided by how many
// cells have that sum. A flat map is flat in this variable; the overlap is a
// ridge. Normalised to 100 at its own ridge so shapes can be compared.
TH1F *fwoV3Den(TFile *fm, int d0, int j0, int r0, const char *tag, int norm)
{
   TH1F *hr = (TH1F *) fm->Get(Form("hSumJ_D%d_J%02d_R%d", d0 + 1, j0 + 1, r0));
   if (!hr) return 0;
   TH1F *hd = new TH1F(Form("den_%s_%d_%d_%d", tag, d0, j0, r0), "", 23, -0.5, 22.5);
   for (int ia = 0; ia < 23; ia++) {
      double nc = fwoV3NCell(ia);
      hd->SetBinContent(ia + 1, (nc > 0) ? hr->GetBinContent(ia + 1) / nc : 0);
   }
   if (norm) {
      double mx = 0;
      for (int ib = 2; ib <= 12; ib++) if (hd->GetBinContent(ib) > mx) mx = hd->GetBinContent(ib);
      if (mx > 0) hd->Scale(100.0 / mx);
   }
   return hd;
}

// sum of the three outer bands r5-r7, as a density, normalised to its ridge
TH1F *fwoV3DenSum(TFile *fm, int d0, int j0, const char *tag)
{
   TH1F *ha = 0;
   for (int ic = 5; ic < 8; ic++) {
      TH1F *hq = (TH1F *) fm->Get(Form("hSumJ_D%d_J%02d_R%d", d0 + 1, j0 + 1, ic));
      if (!hq) continue;
      if (!ha) ha = (TH1F *) hq->Clone(Form("acc_%s_%d_%d", tag, d0, j0));
      else      ha->Add(hq);
   }
   if (!ha) return 0;
   TH1F *hd = new TH1F(Form("dsum_%s_%d_%d", tag, d0, j0), "", 23, -0.5, 22.5);
   for (int id = 0; id < 23; id++) {
      double nc = fwoV3NCell(id);
      hd->SetBinContent(id + 1, (nc > 0) ? ha->GetBinContent(id + 1) / nc : 0);
   }
   double mx2 = 0;
   for (int ie = 2; ie <= 12; ie++) if (hd->GetBinContent(ie) > mx2) mx2 = hd->GetBinContent(ie);
   if (mx2 > 0) hd->Scale(100.0 / mx2);
   return hd;
}

void fwoV3Plots(const char *inFile = "", const char *sumFile = "",
                const char *jackDir = "", const char *outDir = ".")
{
   TFile *fm = TFile::Open(inFile);
   if (!fm || fm->IsZombie()) { printf("cannot open %s\n", inFile); return; }
   TFile *fs = TFile::Open(sumFile);
   if (!fs || fs->IsZombie()) { printf("cannot open %s\n", sumFile); return; }

   TH1F *hW  = (TH1F *) fs->Get("hPW0");          // per cell, strips
   TH1F *hB0 = (TH1F *) fs->Get("hPWB_I0_R0");    // per junction, strips
   TH1F *hB1 = (TH1F *) fs->Get("hPWB_I1_R0");
   TH1F *hB2 = (TH1F *) fs->Get("hPWB_I2_R0");
   TH1F *hB3 = (TH1F *) fs->Get("hPWB_I3_R0");
   TH1F *hBr = (TH1F *) fs->Get("hPWB_I0_R1");    // route 1
   TH1F *hRt = (TH1F *) fs->Get("hPRot0");
   TH1F *hRa = (TH1F *) fs->Get("hPRotAlt");
   TH1F *hFl = (TH1F *) fs->Get("hPFill");
   TH1F *hCl = (TH1F *) fs->Get("hPClose");
   TH1F *hCf = (TH1F *) fs->Get("hPCloseFit");
   if (!hW || !hB0) { printf("summary file is missing histograms\n"); return; }

   // statistical error per junction, from eight independent subsamples
   double eJ[36];
   for (int ja = 0; ja < 36; ja++) eJ[ja] = 0;
   double sj[36]; double qj[36]; double nj[36];
   for (int jb = 0; jb < 36; jb++) { sj[jb] = 0; qj[jb] = 0; nj[jb] = 0; }
   for (int jc = 0; jc < 8; jc++) {
      TFile *fg = TFile::Open(Form("%s/peak%d.root", jackDir, jc));
      if (!fg || fg->IsZombie()) continue;
      TH1F *hg = (TH1F *) fg->Get("hPWB_I0_R0");
      if (hg)
         for (int jd = 0; jd < 36; jd++) {
            double v = hg->GetBinContent(jd + 1);
            if (v > 0) { sj[jd] += v; qj[jd] += v * v; nj[jd] += 1; }
         }
      fg->Close();
   }
   for (int je = 0; je < 36; je++) {
      if (nj[je] < 2) continue;
      double mu = sj[je] / nj[je];
      double vr = qj[je] / nj[je] - mu * mu;
      if (vr < 0) vr = 0;
      eJ[je] = sqrt(vr / (nj[je] - 1));
   }

   gStyle->SetOptStat(0);
   gStyle->SetTitleSize(0.052, "t");
   gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);

   // ====================================================================
   // FIG 1  one cell: the raw map, and the ridge that IS the width
   // ====================================================================
   TCanvas *c1 = new TCanvas("c1", "one cell", 1300, 560);
   c1->Divide(2, 1);
   c1->cd(1); gPad->SetLogz(); gPad->SetRightMargin(0.145);
   gStyle->SetPalette(1);
   TH2F *h1a = (TH2F *) fm->Get("hPairJ_D2_J07_R6");
   if (h1a) {
      h1a->SetTitle("disk 2 junction 7, r = 23.7 cm: RAW pair map;"
                    "my distance from the wedge edge [strips];partner distance [strips]");
      h1a->Draw("colz");
   }
   c1->cd(2); gPad->SetLogy(); gPad->SetGridx();
   TH1F *h1b = fwoV3Den(fm, 1, 6, 6, "f1", 1);
   if (h1b) {
      h1b->SetTitle("the same cell projected on s = a + b, as a density;"
                    "s = a + b [strips];counts / number of cells with that s");
      h1b->SetMinimum(0.2); h1b->SetMaximum(900);
      h1b->SetLineColor(kBlue + 1); h1b->SetLineWidth(3);
      h1b->Draw("hist");
      double wv = hW->GetBinContent((12 + 6) * 8 + 6 + 1);
      TLine *l1 = new TLine(wv - 1, 0.2, wv - 1, 300);
      l1->SetLineColor(kRed + 1); l1->SetLineWidth(2); l1->SetLineStyle(2); l1->Draw();
      TLatex *t1 = new TLatex(0.45, 0.80, Form("ridge at s = %.2f", wv - 1));
      t1->SetNDC(); t1->SetTextSize(0.042); t1->SetTextColor(kRed + 1); t1->Draw();
      TLatex *t1b = new TLatex(0.45, 0.74, Form("W = s + 1 = %.2f strips", wv));
      t1b->SetNDC(); t1b->SetTextSize(0.042); t1b->SetTextColor(kRed + 1); t1b->Draw();
      TLatex *t1c = new TLatex(0.45, 0.66, "design = 4.27 strips");
      t1c->SetNDC(); t1c->SetTextSize(0.038); t1c->Draw();
   }
   c1->Print(Form("%s/one_cell.png", outDir));

   // ====================================================================
   // FIG 2  inner vs outer: the inner sensors have no ridge, as designed
   // ====================================================================
   TCanvas *c2 = new TCanvas("c2", "inner outer", 1000, 560);
   c2->SetLogy(); c2->SetGridx();
   TH1F *hF2 = new TH1F("f2", "disk 1 junction 1: inner band and outer band, same junction;"
                              "s = a + b [strips];density, % of the outer ridge", 23, -0.5, 22.5);
   hF2->SetMinimum(0.05); hF2->SetMaximum(900);
   hF2->Draw();
   TH1F *h2o = fwoV3Den(fm, 0, 0, 6, "f2o", 1);
   TH1F *h2i = (TH1F *) fm->Get("hSumJ_D1_J01_R1");
   if (h2i && h2o) {
      // put the inner on the same scale as the outer: same normalisation factor
      TH1F *h2d = new TH1F("f2i", "", 23, -0.5, 22.5);
      double nrm = 0;
      TH1F *h2oRaw = (TH1F *) fm->Get("hSumJ_D1_J01_R6");
      for (int ka = 0; ka < 23; ka++) {
         double nc = fwoV3NCell(ka);
         h2d->SetBinContent(ka + 1, (nc > 0) ? h2i->GetBinContent(ka + 1) / nc : 0);
      }
      // scale the inner so its s = 2 density matches the outer's, i.e. compare
      // the two PEDESTALS, which is the fair comparison for "is there a ridge"
      double sc = (h2d->GetBinContent(3) > 0) ? h2o->GetBinContent(3) / h2d->GetBinContent(3) : 1;
      h2d->Scale(sc);
      h2o->SetLineColor(kBlue + 1); h2o->SetLineWidth(3); h2o->Draw("hist same");
      h2d->SetLineColor(kGreen + 3); h2d->SetLineWidth(3); h2d->Draw("hist same");
      TLegend *lg2 = new TLegend(0.33, 0.73, 0.90, 0.88);
      lg2->SetBorderSize(1); lg2->SetFillColor(kWhite); lg2->SetTextSize(0.034);
      lg2->AddEntry(h2o, "outer band, r = 23.7 cm: design overlap 4.27 strips", "l");
      lg2->AddEntry(h2d, "inner band, r = 9.3 cm: design overlap ZERO", "l");
      lg2->Draw();
      TLatex *t2 = new TLatex(0.44, 0.56, "the inner band has no ridge anywhere:");
      t2->SetNDC(); t2->SetTextSize(0.034); t2->Draw();
      TLatex *t2b = new TLatex(0.44, 0.51, "a falling pedestal and nothing else");
      t2b->SetNDC(); t2b->SetTextSize(0.034); t2b->Draw();
   }
   c2->Print(Form("%s/inner_outer.png", outDir));

   // ====================================================================
   // FIG 3  every junction's ridge, three disks, seams in red
   // ====================================================================
   TCanvas *c3 = new TCanvas("c3", "ridges", 1500, 520);
   c3->Divide(3, 1);
   for (int la = 0; la < 3; la++) {
      c3->cd(la + 1); gPad->SetLogy(); gPad->SetGridx();
      TH1F *hF3 = new TH1F(Form("f3_%d", la),
         Form("disk %d: the overlap ridge, outer, r5-r7 summed;s = a + b [strips];density, %% of the ridge", la + 1),
         18, -0.5, 17.5);
      hF3->SetMinimum(0.4); hF3->SetMaximum(900);
      hF3->GetYaxis()->SetTitleOffset(1.25);
      hF3->Draw();
      for (int lb = 0; lb < 12; lb++) {
         if (la == 2 && lb == 5) continue;      // no ridge at all; see no_ridge.png
         TH1F *hs = fwoV3DenSum(fm, la, lb, "f3");
         if (!hs) continue;
         hs->SetLineColor(fwoV3Seam(lb) ? kRed : kGray + 2);
         hs->SetLineWidth(fwoV3Seam(lb) ? 4 : 1);
         hs->Draw("hist same");
      }
      TLegend *lg3 = new TLegend(0.36, 0.76, 0.90, 0.88);
      lg3->SetBorderSize(0); lg3->SetFillStyle(0); lg3->SetTextSize(0.034);
      lg3->AddEntry((TObject *) 0, "grey: the 10 within-half junctions", "");
      lg3->AddEntry((TObject *) 0, "red: junctions 6 and 12, the HSS seams", "");
      lg3->Draw();
   }
   c3->Print(Form("%s/ridge_spectra.png", outDir));

   // ====================================================================
   // FIG 4  the result: overlap width per junction
   // ====================================================================
   TCanvas *c4 = new TCanvas("c4", "per junction", 1500, 540);
   c4->Divide(3, 1);
   for (int ma = 0; ma < 3; ma++) {
      c4->cd(ma + 1); gPad->SetGridy(); gPad->SetGridx();
      TH1F *hF4 = new TH1F(Form("f4_%d", ma),
         Form("disk %d: outer overlap width per junction;junction;W [strips]", ma + 1),
         12, 0.5, 12.5);
      hF4->SetMinimum(2.2); hF4->SetMaximum(5.8);
      hF4->GetYaxis()->SetTitleOffset(1.25);
      hF4->Draw();
      TGraphErrors *g4o = new TGraphErrors(); int n4o = 0;   // odd junctions
      TGraphErrors *g4e = new TGraphErrors(); int n4e = 0;   // even junctions
      TGraphErrors *g4s = new TGraphErrors(); int n4s = 0;   // seams
      double wm = 0; int wn = 0;
      for (int mb = 0; mb < 12; mb++) {
         int jx = ma * 12 + mb;
         double v = hB0->GetBinContent(jx + 1);
         if (v <= 0) continue;
         double e = (eJ[jx] > 0) ? eJ[jx] : 0;
         if (fwoV3Seam(mb)) { g4s->SetPoint(n4s, mb + 1, v); g4s->SetPointError(n4s, 0, e); n4s++; }
         else {
            wm += v; wn++;
            if (mb % 2 == 0) { g4o->SetPoint(n4o, mb + 1, v); g4o->SetPointError(n4o, 0, e); n4o++; }
            else             { g4e->SetPoint(n4e, mb + 1, v); g4e->SetPointError(n4e, 0, e); n4e++; }
         }
      }
      TLine *ld = new TLine(0.5, kV3Des, 12.5, kV3Des);
      ld->SetLineColor(kAzure + 2); ld->SetLineWidth(2); ld->Draw();
      TLatex *td = new TLatex(0.62, kV3Des - 0.17, "design 4.27");
      td->SetTextSize(0.034); td->SetTextColor(kAzure + 2); td->Draw();
      if (wn) {
         TLine *lm = new TLine(0.5, wm / wn, 12.5, wm / wn);
         lm->SetLineColor(kBlack); lm->SetLineStyle(2); lm->Draw();
         TLatex *tm = new TLatex(0.62, wm / wn + 0.08, Form("within-half mean %.3f", wm / wn));
         tm->SetTextSize(0.034); tm->Draw();
      }
      g4o->SetMarkerStyle(20); g4o->SetMarkerColor(kBlack);     g4o->SetMarkerSize(1.6);
      g4e->SetMarkerStyle(24); g4e->SetMarkerColor(kGreen + 3); g4e->SetMarkerSize(1.6);
      g4e->SetLineColor(kGreen + 3);
      g4s->SetMarkerStyle(21); g4s->SetMarkerColor(kRed);       g4s->SetMarkerSize(2.0);
      g4s->SetLineColor(kRed);
      if (n4o) g4o->Draw("P");
      if (n4e) g4e->Draw("P");
      if (n4s) g4s->Draw("P");
      // in the empty band between the seam points and the within-half ones
      TLegend *lg4 = new TLegend(0.14, 0.30, 0.72, 0.50);
      lg4->SetBorderSize(1); lg4->SetFillColor(kWhite); lg4->SetTextSize(0.032);
      lg4->AddEntry(g4o, "odd junction (1,3,5,7,9,11)", "p");
      lg4->AddEntry(g4e, "even junction (2,4,8,10)", "p");
      if (n4s) lg4->AddEntry(g4s, "HSS seam (6, 12)", "p");
      lg4->Draw();
   }
   c4->Print(Form("%s/w_per_junction.png", outDir));

   // ====================================================================
   // FIG 5  the alternating mode, and what it does with radius
   // ====================================================================
   TCanvas *c5 = new TCanvas("c5", "alternation", 1300, 540);
   c5->Divide(2, 1);
   c5->cd(1); gPad->SetGridy(); gPad->SetGridx();
   TH1F *hF5 = new TH1F("f5", "deviation from the disk's within-half mean;junction;W - mean [strips]",
                        12, 0.5, 12.5);
   hF5->SetMinimum(-0.75); hF5->SetMaximum(0.75);
   hF5->Draw();
   for (int na = 0; na < 3; na++) {
      double wm2 = 0; int wn2 = 0;
      for (int nb = 0; nb < 12; nb++) {
         if (fwoV3Seam(nb)) continue;
         double v = hB0->GetBinContent(na * 12 + nb + 1);
         if (v > 0) { wm2 += v; wn2++; }
      }
      if (!wn2) continue;
      wm2 /= wn2;
      TGraph *g5 = new TGraph(); int n5 = 0;
      // 'nz', not 'nc': 'nc' is a double earlier in this function and CINT
      // refuses to see the same name as two types in one scope.
      for (int nz = 0; nz < 12; nz++) {
         if (fwoV3Seam(nz)) continue;
         double v = hB0->GetBinContent(na * 12 + nz + 1);
         if (v > 0) { g5->SetPoint(n5++, nz + 1, v - wm2); }
      }
      int col = (na == 0) ? kBlue + 1 : ((na == 1) ? kGreen + 3 : kMagenta + 2);
      g5->SetMarkerStyle(20 + na); g5->SetMarkerColor(col); g5->SetMarkerSize(1.5);
      g5->SetLineColor(col); g5->SetLineWidth(2);
      g5->Draw("PL");
   }
   TLegend *lg5 = new TLegend(0.13, 0.73, 0.55, 0.89);
   lg5->SetBorderSize(1); lg5->SetFillColor(kWhite); lg5->SetTextSize(0.033);
   lg5->AddEntry((TObject *) 0, "disk 1 blue, disk 2 green, disk 3 magenta", "");
   lg5->AddEntry((TObject *) 0, "odd junctions up, even junctions down", "");
   lg5->Draw();

   c5->cd(2); gPad->SetGridy(); gPad->SetGridx();
   TH1F *hF5b = new TH1F("f5b", "alternation vs radius: rotation or translation?;r [cm];odd - even [deg]",
                         100, 15, 29);
   hF5b->SetMinimum(0); hF5b->SetMaximum(0.14);
   hF5b->Draw();
   TGraph *g5b = new TGraph(); int n5b = 0;
   for (int oa = 4; oa < 8; oa++) {
      double ms = 0; int mn = 0;
      for (int ob = 0; ob < 3; ob++) {
         double od = 0; int on = 0; double ev = 0; int en = 0;
         for (int oc = 0; oc < 12; oc++) {
            if (fwoV3Seam(oc)) continue;
            double v = hW->GetBinContent((ob * 12 + oc) * 8 + oa + 1);
            if (v <= 0) continue;
            if (oc % 2 == 0) { od += v; on++; } else { ev += v; en++; }
         }
         if (on && en) { ms += od / on - ev / en; mn++; }
      }
      if (mn) g5b->SetPoint(n5b++, kV3R[oa], ms / mn * kV3Pitch);
   }
   g5b->SetMarkerStyle(20); g5b->SetMarkerSize(1.8); g5b->SetMarkerColor(kBlack);
   g5b->SetLineWidth(2); g5b->Draw("PL");
   if (n5b > 1) {
      double y0, x0;
      g5b->GetPoint(1, x0, y0);
      TF1 *fr = new TF1("fr", "[0]/x", 15, 29);
      fr->SetParameter(0, y0 * x0);
      fr->SetLineColor(kRed + 1); fr->SetLineStyle(2); fr->SetLineWidth(2);
      fr->Draw("same");
      TLine *lf = new TLine(15, y0, 29, y0);
      lf->SetLineColor(kAzure + 2); lf->SetLineWidth(2); lf->Draw();
      TLegend *lg5b = new TLegend(0.14, 0.72, 0.78, 0.89);
      lg5b->SetBorderSize(1); lg5b->SetFillColor(kWhite); lg5b->SetTextSize(0.032);
      lg5b->AddEntry(g5b, "measured", "pl");
      lg5b->AddEntry(lf, "flat in angle: a ROTATION", "l");
      lg5b->AddEntry(fr, "falling like 1/r: a TRANSLATION", "l");
      lg5b->Draw();
   }
   c5->Print(Form("%s/alternation.png", outDir));

   // ====================================================================
   // FIG 6  the same pattern under four ways of reading the ridge
   // ====================================================================
   TCanvas *c6 = new TCanvas("c6", "interpolations", 1500, 520);
   c6->Divide(3, 1);
   for (int pa = 0; pa < 3; pa++) {
      c6->cd(pa + 1); gPad->SetGridy(); gPad->SetGridx();
      TH1F *hF6 = new TH1F(Form("f6_%d", pa),
         Form("disk %d: four readings of the same ridge;junction;W - within-half mean [strips]", pa + 1),
         12, 0.5, 12.5);
      hF6->SetMinimum(-0.75); hF6->SetMaximum(0.85);
      hF6->GetYaxis()->SetTitleOffset(1.25);
      hF6->Draw();
      for (int pb = 0; pb < 4; pb++) {
         TH1F *hu = (pb == 0) ? hB0 : ((pb == 1) ? hB1 : ((pb == 2) ? hB2 : hB3));
         if (!hu) continue;
         double wm3 = 0; int wn3 = 0;
         for (int pc = 0; pc < 12; pc++) {
            if (fwoV3Seam(pc)) continue;
            double v = hu->GetBinContent(pa * 12 + pc + 1);
            if (v > 0) { wm3 += v; wn3++; }
         }
         if (!wn3) continue;
         wm3 /= wn3;
         TGraph *g6 = new TGraph(); int n6 = 0;
         for (int pd = 0; pd < 12; pd++) {
            if (fwoV3Seam(pd)) continue;
            double v = hu->GetBinContent(pa * 12 + pd + 1);
            if (v > 0) g6->SetPoint(n6++, pd + 1, v - wm3);
         }
         int cc6 = (pb == 0) ? kBlack : ((pb == 1) ? kAzure + 2 : ((pb == 2) ? kGreen + 3 : kOrange + 7));
         g6->SetMarkerStyle(20 + pb); g6->SetMarkerColor(cc6); g6->SetMarkerSize(1.3);
         g6->SetLineColor(cc6); g6->SetLineWidth(2);
         g6->Draw("PL");
      }
      if (pa == 0) {
         TLegend *lg6 = new TLegend(0.13, 0.72, 0.62, 0.89);
         lg6->SetBorderSize(1); lg6->SetFillColor(kWhite); lg6->SetTextSize(0.030);
         lg6->AddEntry((TObject *) 0, "black 3-bin centroid, blue 5-bin,", "");
         lg6->AddEntry((TObject *) 0, "green parabola, orange half-max", "");
         lg6->Draw();
      }
   }
   c6->Print(Form("%s/interpolations.png", outDir));

   // ====================================================================
   // FIG 7  width vs radius, all junctions, seams red
   // ====================================================================
   TCanvas *c7 = new TCanvas("c7", "W vs r", 1500, 520);
   c7->Divide(3, 1);
   for (int qa = 0; qa < 3; qa++) {
      c7->cd(qa + 1); gPad->SetGridy(); gPad->SetGridx();
      TH1F *hF7 = new TH1F(Form("f7_%d", qa),
         Form("disk %d: overlap width vs radius;r [cm];W [strips]", qa + 1), 100, 15, 29);
      hF7->SetMinimum(2.0); hF7->SetMaximum(6.4);
      hF7->GetYaxis()->SetTitleOffset(1.25);
      hF7->Draw();
      for (int qb = 0; qb < 12; qb++) {
         TGraph *g7 = new TGraph(); int n7 = 0;
         for (int qc = 4; qc < 8; qc++) {
            double v = hW->GetBinContent((qa * 12 + qb) * 8 + qc + 1);
            if (v > 0) g7->SetPoint(n7++, kV3R[qc], v);
         }
         if (!n7) continue;
         g7->SetMarkerStyle(fwoV3Seam(qb) ? 21 : 20);
         g7->SetMarkerColor(fwoV3Seam(qb) ? kRed : kGray + 2);
         g7->SetLineColor(fwoV3Seam(qb) ? kRed : kGray + 2);
         g7->SetMarkerSize(fwoV3Seam(qb) ? 1.5 : 0.9);
         g7->SetLineWidth(fwoV3Seam(qb) ? 3 : 1);
         g7->Draw("PL");
      }
      TLine *l7 = new TLine(15, kV3Des, 29, kV3Des);
      l7->SetLineColor(kAzure + 2); l7->SetLineWidth(2); l7->Draw();
   }
   c7->Print(Form("%s/w_vs_r.png", outDir));

   // ====================================================================
   // FIG 8  the unfolded per-wedge rotation
   // ====================================================================
   TCanvas *c8 = new TCanvas("c8", "rotations", 1500, 520);
   c8->Divide(3, 1);
   for (int ra = 0; ra < 3; ra++) {
      c8->cd(ra + 1); gPad->SetGridy(); gPad->SetGridx();
      TH1F *hF8 = new TH1F(Form("f8_%d", ra),
         Form("disk %d: per-wedge rotation d_w;wedge;d_w [strips]", ra + 1), 12, 0.5, 12.5);
      hF8->SetMinimum(-1.5); hF8->SetMaximum(1.5);
      hF8->GetYaxis()->SetTitleOffset(1.25);
      hF8->Draw();
      // was any junction on this disk filled from the other seam rather than
      // measured? If so, show BOTH readings, so the assumption is visible.
      int filled = -1;
      if (hFl)
         for (int rz = 0; rz < 12; rz++)
            if (hFl->GetBinContent(ra * 12 + rz + 1) > 0.5) filled = rz;

      if (filled >= 0 && hRa) {
         TGraph *g8a = new TGraph(); int n8a = 0;
         for (int rc = 0; rc < 12; rc++)
            g8a->SetPoint(n8a++, rc + 1, hRa->GetBinContent(ra * 12 + rc + 1));
         g8a->SetMarkerStyle(24); g8a->SetMarkerColor(kGray + 2); g8a->SetMarkerSize(1.4);
         g8a->SetLineColor(kGray + 2); g8a->SetLineStyle(2); g8a->SetLineWidth(2);
         g8a->Draw("PL");
      }
      TGraph *g8 = new TGraph(); int n8 = 0;
      for (int rb = 0; rb < 12; rb++) g8->SetPoint(n8++, rb + 1, hRt->GetBinContent(ra * 12 + rb + 1));
      g8->SetMarkerStyle(20); g8->SetMarkerColor(kBlack); g8->SetMarkerSize(1.5);
      g8->SetLineColor(kBlack); g8->SetLineWidth(2);
      g8->Draw("PL");
      TLine *l8 = new TLine(6.5, -1.5, 6.5, 1.5);
      l8->SetLineColor(kRed); l8->SetLineStyle(2); l8->SetLineWidth(2); l8->Draw();
      if (filled >= 0) {
         TLegend *lg8 = new TLegend(0.12, 0.12, 0.95, 0.28);
         lg8->SetBorderSize(1); lg8->SetFillColor(kWhite); lg8->SetTextSize(0.028);
         lg8->AddEntry(g8, Form("junction %d set equal to the other seam", filled + 1), "pl");
         lg8->AddEntry((TObject *) 0, Form("open grey: junction %d left at zero instead", filled + 1), "");
         lg8->Draw();
      }
      TLatex *t8 = new TLatex(0.17, 0.84, "half 0: wedges 1-6");
      t8->SetNDC(); t8->SetTextSize(0.036); t8->Draw();
      TLatex *t8b = new TLatex(0.56, 0.84, "half 1: wedges 7-12");
      t8b->SetNDC(); t8b->SetTextSize(0.036); t8b->Draw();
   }
   c8->Print(Form("%s/rotations.png", outDir));

   // ====================================================================
   // FIG 9  the one cell with no ridge at all
   // ====================================================================
   TCanvas *c9 = new TCanvas("c9", "no ridge", 1000, 540);
   c9->SetLogy(); c9->SetGridx();
   TH1F *hF9 = new TH1F("f9", "disk 3 junction 6: the one junction with no measurable ridge;"
                              "s = a + b [strips];density, % of the comparison ridge", 18, -0.5, 17.5);
   hF9->SetMinimum(0.4); hF9->SetMaximum(900);
   hF9->Draw();
   TH1F *h9g = fwoV3DenSum(fm, 2, 6, "f9g");
   TH1F *h9d = (TH1F *) fm->Get("hSumJ_D3_J06_R6");
   if (h9g) { h9g->SetLineColor(kGray + 2); h9g->SetLineWidth(3); h9g->Draw("hist same"); }
   if (h9d && h9g) {
      TH1F *h9n = new TH1F("f9n", "", 23, -0.5, 22.5);
      TH1F *h9a = 0;
      for (int sa = 5; sa < 8; sa++) {
         TH1F *hq = (TH1F *) fm->Get(Form("hSumJ_D3_J06_R%d", sa));
         if (!hq) continue;
         if (!h9a) h9a = (TH1F *) hq->Clone("f9acc"); else h9a->Add(hq);
      }
      if (h9a) {
         for (int sb = 0; sb < 23; sb++) {
            double nc = fwoV3NCell(sb);
            h9n->SetBinContent(sb + 1, (nc > 0) ? h9a->GetBinContent(sb + 1) / nc : 0);
         }
         double sc9 = (h9n->GetBinContent(3) > 0) ? h9g->GetBinContent(3) / h9n->GetBinContent(3) : 1;
         h9n->Scale(sc9);
         h9n->SetLineColor(kOrange + 7); h9n->SetLineWidth(4); h9n->Draw("hist same");
         TLegend *lg9 = new TLegend(0.30, 0.74, 0.90, 0.89);
         lg9->SetBorderSize(1); lg9->SetFillColor(kWhite); lg9->SetTextSize(0.032);
         lg9->AddEntry(h9n, "disk 3 junction 6: no ridge, so no number is quoted", "l");
         lg9->AddEntry(h9g, "disk 3 junction 7, for scale: a normal junction", "l");
         lg9->Draw();
      }
   }
   c9->Print(Form("%s/no_ridge.png", outDir));

   // ====================================================================
   // FIG 10  the closure sum, the only absolute number, and what shape it has
   // ====================================================================
   if (hCl && hCf) {
      TCanvas *cb = new TCanvas("cb", "closure", 1000, 560);
      cb->SetGridy(); cb->SetGridx();
      TH1F *hFb = new TH1F("fb", "silhouette excess per wedge, from the sum of the 12 overlaps;"
                                 "r [cm];(sum of the 12 W) / 12 - design [strips]", 100, 15, 29);
      hFb->SetMinimum(0); hFb->SetMaximum(0.72);
      hFb->Draw();
      for (int ua = 0; ua < 3; ua++) {
         TGraph *gb = new TGraph(); int nb2 = 0;
         for (int ub = 0; ub < 4; ub++) {
            double v = hCl->GetBinContent(ua * 4 + ub + 1);
            if (v > 0) gb->SetPoint(nb2++, kV3R[ub + 4], v);
         }
         if (!nb2) continue;
         int cu = (ua == 0) ? kBlue + 1 : ((ua == 1) ? kGreen + 3 : kMagenta + 2);
         gb->SetMarkerStyle(20 + ua); gb->SetMarkerColor(cu); gb->SetMarkerSize(1.6);
         gb->SetLineColor(cu); gb->Draw("P");
      }
      double mfl = hCf->GetBinContent(1), efl = hCf->GetBinContent(2);
      double cra = hCf->GetBinContent(3), era = hCf->GetBinContent(4);
      double dmm = hCf->GetBinContent(5);
      // "lflat", not "lb": lb is an int loop variable earlier in this macro
      TLine *lflat = new TLine(15, mfl, 29, mfl);
      lflat->SetLineColor(kAzure + 2); lflat->SetLineWidth(2); lflat->Draw();
      TF1 *fb2 = new TF1("fb2", "[0]/x", 15, 29);
      fb2->SetParameter(0, cra);
      fb2->SetLineColor(kRed + 1); fb2->SetLineStyle(2); fb2->SetLineWidth(2);
      fb2->Draw("same");
      TLegend *lgb = new TLegend(0.33, 0.68, 0.93, 0.89);
      lgb->SetBorderSize(1); lgb->SetFillColor(kWhite); lgb->SetTextSize(0.031);
      lgb->AddEntry((TObject *) 0, "disk 1 blue, disk 2 green, disk 3 magenta", "");
      lgb->AddEntry(lflat, Form("flat in strips: an edge-definition offset  (rms %.3f)", efl), "l");
      lgb->AddEntry(fb2, Form("C/r: wedges seated %.2f mm inward  (rms %.3f)", dmm, era), "l");
      lgb->Draw();
      cb->Print(Form("%s/closure.png", outDir));
   }

   // ====================================================================
   // the 36 raw pair maps, one fixed radial band, for the raw-data section
   // ====================================================================
   TCanvas *ca = new TCanvas("ca", "one cell", 420, 400);
   ca->SetLogz(); ca->SetRightMargin(0.145); ca->SetLeftMargin(0.135);
   for (int ta = 0; ta < 3; ta++)
      for (int tb = 0; tb < 12; tb++) {
         ca->Clear();
         TH2F *hc = (TH2F *) fm->Get(Form("hPairJ_D%d_J%02d_R6", ta + 1, tb + 1));
         if (!hc) continue;
         hc->SetTitle(Form("disk %d junction %d%s;my distance from the wedge edge;partner distance",
                           ta + 1, tb + 1, fwoV3Seam(tb) ? "  (HSS SEAM)" : ""));
         hc->GetXaxis()->SetTitleSize(0.047); hc->GetYaxis()->SetTitleSize(0.047);
         hc->Draw("colz");
         ca->Print(Form("%s/pairmap_D%d_J%02d.png", outDir, ta + 1, tb + 1));
      }

   printf("\nfigures written to %s\n", outDir);
}
