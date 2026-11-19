// fwoV3Tables.C -- the HTML data tables for FstOuterSensorOverlap_v2.
//
//   root -l -b -q 'script/fwoV3Tables.C("merged.root","peak.root","jackdir","outdir")'
//
// Writes tab_junction.html, tab_cells.html, tab_seam.html, tab_alt.html,
// tab_rot.html and tab_spec.html, which the page template pastes in at its
// @@TAB_*@@ markers. Every number comes from the summary fwoPeak.C wrote or
// from the merged file directly; nothing is re-measured.

const double kT3Pitch = 30.0/128.0;
const double kT3Des   = 4.2667;
const double kT3R[8]  = {6.4375, 9.3125, 12.1875, 15.0625,
                         17.9375, 20.8125, 23.6875, 26.5625};

bool fwoT3Seam(int jun0) { return (jun0 == 5 || jun0 == 11); }

double fwoT3NCell(int s)
{
   if (s < 0 || s > 22) return 0;
   return (s <= 11) ? (s + 1) : (23 - s);
}


void fwoV3Tables(const char *inFile = "", const char *sumFile = "",
                 const char *jackDir = "", const char *outDir = ".")
{
   TFile *fm = TFile::Open(inFile);
   if (!fm || fm->IsZombie()) { printf("cannot open %s\n", inFile); return; }
   TFile *fs = TFile::Open(sumFile);
   if (!fs || fs->IsZombie()) { printf("cannot open %s\n", sumFile); return; }

   TH1F *hW  = (TH1F *) fs->Get("hPW0");
   TH1F *hW1 = (TH1F *) fs->Get("hPW1");
   TH1F *hNE = (TH1F *) fs->Get("hPNE");
   TH1F *hB0 = (TH1F *) fs->Get("hPWB_I0_R0");
   TH1F *hB1 = (TH1F *) fs->Get("hPWB_I1_R0");
   TH1F *hB2 = (TH1F *) fs->Get("hPWB_I2_R0");
   TH1F *hB3 = (TH1F *) fs->Get("hPWB_I3_R0");
   TH1F *hBr = (TH1F *) fs->Get("hPWB_I0_R1");
   TH1F *hRt = (TH1F *) fs->Get("hPRot0");
   TH1F *hRa = (TH1F *) fs->Get("hPRotAlt");
   TH1F *hFl = (TH1F *) fs->Get("hPFill");
   TH1F *hCl = (TH1F *) fs->Get("hPClose");
   TH1F *hCf = (TH1F *) fs->Get("hPCloseFit");
   if (!hW || !hB0) { printf("summary file is missing histograms\n"); return; }

   // statistical error per junction from the eight subsamples
   double eJ[36]; double sj[36]; double qj[36]; double nj[36];
   for (int aa = 0; aa < 36; aa++) { eJ[aa] = 0; sj[aa] = 0; qj[aa] = 0; nj[aa] = 0; }
   for (int ab = 0; ab < 8; ab++) {
      TFile *fg = TFile::Open(Form("%s/peak%d.root", jackDir, ab));
      if (!fg || fg->IsZombie()) continue;
      TH1F *hg = (TH1F *) fg->Get("hPWB_I0_R0");
      if (hg)
         for (int ac = 0; ac < 36; ac++) {
            double v = hg->GetBinContent(ac + 1);
            if (v > 0) { sj[ac] += v; qj[ac] += v * v; nj[ac] += 1; }
         }
      fg->Close();
   }
   for (int ad = 0; ad < 36; ad++) {
      if (nj[ad] < 2) continue;
      double mu = sj[ad] / nj[ad];
      double vr = qj[ad] / nj[ad] - mu * mu;
      if (vr < 0) vr = 0;
      eJ[ad] = sqrt(vr / (nj[ad] - 1));
   }

   // disk within-half means
   double wmD[3];
   for (int ba = 0; ba < 3; ba++) {
      double sm = 0; int sn = 0;
      for (int bb = 0; bb < 12; bb++) {
         if (fwoT3Seam(bb)) continue;
         double v = hB0->GetBinContent(ba * 12 + bb + 1);
         if (v > 0) { sm += v; sn++; }
      }
      wmD[ba] = (sn) ? sm / sn : 0;
   }

   // =====================================================================
   // TABLE 1: the result, one row per junction
   // =====================================================================
   FILE *f1 = fopen(Form("%s/tab_junction.html", outDir), "w");
   fprintf(f1, "<TABLE BORDER=\"1\" CELLPADDING=\"3\" CELLSPACING=\"0\" style=\"font-family:monospace;font-size:90%%\">\n");
   fprintf(f1, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH><TH>junction</TH><TH>wedges</TH><TH>kind</TH>"
               "<TH>W [strips]</TH><TH>stat</TH><TH>W &minus; design<br>[strips]</TH>"
               "<TH>W &minus; disk mean<br>[strips]</TH><TH>route 1<br>[strips]</TH></TR>\n");
   for (int ca = 0; ca < 3; ca++) {
      for (int cb = 0; cb < 12; cb++) {
         int jx = ca * 12 + cb;
         double v = hB0->GetBinContent(jx + 1);
         double v1 = hBr->GetBinContent(jx + 1);
         const char *bg = fwoT3Seam(cb) ? " BGCOLOR=\"#ffdddd\"" : "";
         const char *kind = fwoT3Seam(cb) ? "HSS seam" : ((cb % 2 == 0) ? "odd" : "even");
         fprintf(f1, "<TR%s><TD align=center>%d</TD><TD align=center>%d</TD>"
                     "<TD align=center>%d&#124;%d</TD><TD align=center>%s</TD>",
                 bg, ca + 1, cb + 1, cb + 1, (cb + 1) % 12 + 1, kind);
         if (v <= 0) {
            fprintf(f1, "<TD colspan=5 align=center><i>no ridge &mdash; not measured</i></TD></TR>\n");
            continue;
         }
         fprintf(f1, "<TD align=right>%.3f</TD><TD align=right>&plusmn;%.3f</TD>"
                     "<TD align=right>%+.3f</TD><TD align=right>%+.3f</TD>",
                 v, eJ[jx], v - kT3Des, v - wmD[ca]);
         if (v1 > 0) fprintf(f1, "<TD align=right>%.3f</TD></TR>\n", v1);
         else        fprintf(f1, "<TD align=center>&mdash;</TD></TR>\n");
      }
      fprintf(f1, "<TR BGCOLOR=\"#eeeeff\"><TD align=center><b>%d</b></TD>"
                  "<TD colspan=3><b>within-half mean of the ten</b></TD>"
                  "<TD align=right><b>%.3f</b></TD><TD></TD><TD align=right><b>%+.3f</b></TD>"
                  "<TD></TD><TD></TD></TR>\n", ca + 1, wmD[ca], wmD[ca] - kT3Des);
   }
   fprintf(f1, "</TABLE>\n");
   fclose(f1);

   // =====================================================================
   // TABLE 2: every cell, the raw 36 x 8
   // =====================================================================
   FILE *f2 = fopen(Form("%s/tab_cells.html", outDir), "w");
   fprintf(f2, "<TABLE BORDER=\"1\" CELLPADDING=\"2\" CELLSPACING=\"0\" style=\"font-family:monospace;font-size:85%%\">\n");
   fprintf(f2, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH><TH>junc</TH>");
   for (int da = 0; da < 8; da++)
      fprintf(f2, "<TH>r%d<br>%.1f cm</TH>", da, kT3R[da]);
   fprintf(f2, "<TH>pairs<br>in r6</TH></TR>\n");
   fprintf(f2, "<TR BGCOLOR=\"#e8e8f4\"><TD colspan=2></TD>"
               "<TD colspan=4 align=center><i>inner sensor, design overlap 0</i></TD>"
               "<TD colspan=4 align=center><i>outer sensor, design overlap 4.267 strips</i></TD></TR>\n");
   for (int db = 0; db < 3; db++)
      for (int dc = 0; dc < 12; dc++) {
         const char *bg = fwoT3Seam(dc) ? " BGCOLOR=\"#ffdddd\"" : "";
         fprintf(f2, "<TR%s><TD align=center>%d</TD><TD align=center>%d</TD>", bg, db + 1, dc + 1);
         for (int dd = 0; dd < 8; dd++) {
            double v = hW->GetBinContent((db * 12 + dc) * 8 + dd + 1);
            if (v > 0) fprintf(f2, "<TD align=right>%.2f</TD>", v);
            else       fprintf(f2, "<TD align=center>&mdash;</TD>");
         }
         fprintf(f2, "<TD align=right>%.0f</TD></TR>\n", hNE->GetBinContent((db * 12 + dc) * 8 + 6 + 1));
      }
   fprintf(f2, "</TABLE>\n");
   fclose(f2);

   // =====================================================================
   // TABLE 3: the seam, band by band
   // =====================================================================
   FILE *f3 = fopen(Form("%s/tab_seam.html", outDir), "w");
   fprintf(f3, "<TABLE BORDER=\"1\" CELLPADDING=\"4\" CELLSPACING=\"0\">\n");
   fprintf(f3, "<TR BGCOLOR=\"#ccccee\"><TH>radial band</TH><TH>r [cm]</TH>"
               "<TH>within-half mean<br>[strips]</TH><TH>n</TH>"
               "<TH>seam mean<br>[strips]</TH><TH>n</TH>"
               "<TH>difference<br>[strips]</TH><TH>difference<br>[deg]</TH>"
               "<TH>difference<br>r&middot;d&phi; [mm]</TH></TR>\n");
   for (int ea = 4; ea < 8; ea++) {
      double wm = 0; int wn = 0; double sm = 0; int sn = 0;
      for (int eb = 0; eb < 36; eb++) {
         double v = hW->GetBinContent(eb * 8 + ea + 1);
         if (v <= 0) continue;
         if (fwoT3Seam(eb % 12)) { sm += v; sn++; } else { wm += v; wn++; }
      }
      if (!wn || !sn) continue;
      double df = sm / sn - wm / wn;
      fprintf(f3, "<TR><TD align=center>r%d</TD><TD align=center>%.1f</TD>"
                  "<TD align=right>%.3f</TD><TD align=center>%d</TD>"
                  "<TD align=right>%.3f</TD><TD align=center>%d</TD>"
                  "<TD align=right>%+.3f</TD><TD align=right>%+.4f</TD>"
                  "<TD align=right>%+.2f</TD></TR>\n",
              ea, kT3R[ea], wm / wn, wn, sm / sn, sn, df, df * kT3Pitch,
              df * kT3Pitch * 3.14159265358979 / 180.0 * kT3R[ea] * 10.0);
   }
   fprintf(f3, "</TABLE>\n");
   fclose(f3);

   // =====================================================================
   // TABLE 4: the alternating mode, four readings x three disks, and vs r
   // =====================================================================
   FILE *f4 = fopen(Form("%s/tab_alt.html", outDir), "w");
   fprintf(f4, "<TABLE BORDER=\"1\" CELLPADDING=\"4\" CELLSPACING=\"0\">\n");
   fprintf(f4, "<TR BGCOLOR=\"#ccccee\"><TH>how the ridge is read</TH>"
               "<TH>disk 1</TH><TH>disk 2</TH><TH>disk 3</TH>"
               "<TH>mean<br>[strips]</TH><TH>mean<br>[deg]</TH></TR>\n");
   const char *inm[4];
   inm[0] = "3-bin centroid (used everywhere else)";
   inm[1] = "5-bin centroid";
   inm[2] = "parabola vertex";
   inm[3] = "half-maximum crossing";
   for (int fa = 0; fa < 4; fa++) {
      TH1F *hu = (fa == 0) ? hB0 : ((fa == 1) ? hB1 : ((fa == 2) ? hB2 : hB3));
      fprintf(f4, "<TR%s><TD>%s</TD>", (fa == 0) ? " BGCOLOR=\"#eeeeff\"" : "", inm[fa]);
      double gm = 0; int gn = 0;
      for (int fb = 0; fb < 3; fb++) {
         double od = 0; int on = 0; double ev = 0; int en = 0;
         for (int fc = 0; fc < 12; fc++) {
            if (fwoT3Seam(fc)) continue;
            double v = hu->GetBinContent(fb * 12 + fc + 1);
            if (v <= 0) continue;
            if (fc % 2 == 0) { od += v; on++; } else { ev += v; en++; }
         }
         if (!on || !en) { fprintf(f4, "<TD align=center>&mdash;</TD>"); continue; }
         double dq = od / on - ev / en;
         fprintf(f4, "<TD align=right>%+.3f</TD>", dq);
         gm += dq; gn++;
      }
      if (gn) fprintf(f4, "<TD align=right><b>%+.3f</b></TD><TD align=right>%+.4f</TD></TR>\n",
                      gm / gn, gm / gn * kT3Pitch);
      else    fprintf(f4, "<TD></TD><TD></TD></TR>\n");
   }
   fprintf(f4, "</TABLE>\n");
   fprintf(f4, "<P>\n");
   fprintf(f4, "<TABLE BORDER=\"1\" CELLPADDING=\"4\" CELLSPACING=\"0\">\n");
   fprintf(f4, "<TR BGCOLOR=\"#ccccee\"><TH>radial band</TH><TH>r [cm]</TH>"
               "<TH>disk 1</TH><TH>disk 2</TH><TH>disk 3</TH>"
               "<TH>mean [strips]</TH><TH>mean [deg]</TH><TH>mean r&middot;d&phi; [&micro;m]</TH></TR>\n");
   for (int ga = 4; ga < 8; ga++) {
      fprintf(f4, "<TR><TD align=center>r%d</TD><TD align=center>%.1f</TD>", ga, kT3R[ga]);
      double hm = 0; int hn = 0;
      for (int gb = 0; gb < 3; gb++) {
         double od = 0; int on = 0; double ev = 0; int en = 0;
         for (int gc = 0; gc < 12; gc++) {
            if (fwoT3Seam(gc)) continue;
            double v = hW->GetBinContent((gb * 12 + gc) * 8 + ga + 1);
            if (v <= 0) continue;
            if (gc % 2 == 0) { od += v; on++; } else { ev += v; en++; }
         }
         if (!on || !en) { fprintf(f4, "<TD align=center>&mdash;</TD>"); continue; }
         double dq = od / on - ev / en;
         fprintf(f4, "<TD align=right>%+.3f</TD>", dq);
         hm += dq; hn++;
      }
      if (hn)
         fprintf(f4, "<TD align=right><b>%+.3f</b></TD><TD align=right>%+.4f</TD>"
                     "<TD align=right>%+.0f</TD></TR>\n",
                 hm / hn, hm / hn * kT3Pitch,
                 hm / hn * kT3Pitch * 3.14159265358979 / 180.0 * kT3R[ga] * 1e4);
      else fprintf(f4, "<TD></TD><TD></TD><TD></TD></TR>\n");
   }
   fprintf(f4, "</TABLE>\n");
   fclose(f4);

   // =====================================================================
   // TABLE 5: the unfolded per-wedge rotation
   // =====================================================================
   FILE *f5 = fopen(Form("%s/tab_rot.html", outDir), "w");
   fprintf(f5, "<TABLE BORDER=\"1\" CELLPADDING=\"3\" CELLSPACING=\"0\" style=\"font-family:monospace;font-size:90%%\">\n");
   fprintf(f5, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH><TH>wedge</TH><TH>HSS half</TH>"
               "<TH>d<sub>w</sub> [strips]</TH><TH>d<sub>w</sub> [deg]</TH>"
               "<TH>d<sub>w</sub> [mrad]</TH><TH>r&middot;d<sub>w</sub> at r = 22 cm<br>[&micro;m]</TH>"
               "<TH>if the unmeasured junction<br>were left at zero [strips]</TH></TR>\n");
   for (int ha = 0; ha < 3; ha++) {
      double ss = 0; int sn = 0;
      int fdisk = 0;
      if (hFl)
         for (int hz = 0; hz < 12; hz++) if (hFl->GetBinContent(ha * 12 + hz + 1) > 0.5) fdisk = 1;
      for (int hb = 0; hb < 12; hb++) {
         double v = hRt->GetBinContent(ha * 12 + hb + 1);
         fprintf(f5, "<TR%s><TD align=center>%d</TD><TD align=center>%d</TD>"
                     "<TD align=center>%d</TD><TD align=right>%+.3f</TD>"
                     "<TD align=right>%+.4f</TD><TD align=right>%+.3f</TD>"
                     "<TD align=right>%+.0f</TD>",
                 fdisk ? " BGCOLOR=\"#ffeecc\"" : "",
                 ha + 1, hb + 1, (hb < 6) ? 0 : 1, v, v * kT3Pitch,
                 v * kT3Pitch * 3.14159265358979 / 180.0 * 1000.0,
                 v * kT3Pitch * 3.14159265358979 / 180.0 * 22.0 * 1e4);
         if (fdisk && hRa) fprintf(f5, "<TD align=right>%+.3f</TD></TR>\n",
                                   hRa->GetBinContent(ha * 12 + hb + 1));
         else              fprintf(f5, "<TD align=center>&mdash;</TD></TR>\n");
         ss += v * v; sn++;
      }
      fprintf(f5, "<TR BGCOLOR=\"#eeeeff\"><TD align=center><b>%d</b></TD>"
                  "<TD colspan=2><b>rms</b></TD><TD align=right><b>%.3f</b></TD>"
                  "<TD align=right>%.4f</TD><TD align=right>%.3f</TD>"
                  "<TD align=right>%.0f</TD><TD></TD></TR>\n",
              ha + 1, sqrt(ss / sn), sqrt(ss / sn) * kT3Pitch,
              sqrt(ss / sn) * kT3Pitch * 3.14159265358979 / 180.0 * 1000.0,
              sqrt(ss / sn) * kT3Pitch * 3.14159265358979 / 180.0 * 22.0 * 1e4);
   }
   fprintf(f5, "</TABLE>\n");
   fclose(f5);

   // =====================================================================
   // TABLE 6: the raw ridge spectra as numbers
   // =====================================================================
   FILE *f6 = fopen(Form("%s/tab_spec.html", outDir), "w");
   fprintf(f6, "<TABLE BORDER=\"1\" CELLPADDING=\"2\" CELLSPACING=\"0\" style=\"font-family:monospace;font-size:85%%\">\n");
   fprintf(f6, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH><TH>junc</TH>");
   for (int ia = 0; ia <= 9; ia++) fprintf(f6, "<TH>s=%d</TH>", ia);
   fprintf(f6, "</TR>\n");
   for (int ib = 0; ib < 3; ib++)
      for (int ic = 0; ic < 12; ic++) {
         TH1F *ha2 = 0;
         for (int id = 5; id < 8; id++) {
            TH1F *hq = (TH1F *) fm->Get(Form("hSumJ_D%d_J%02d_R%d", ib + 1, ic + 1, id));
            if (!hq) continue;
            if (!ha2) ha2 = (TH1F *) hq->Clone(Form("t6_%d_%d", ib, ic));
            else       ha2->Add(hq);
         }
         if (!ha2) continue;
         double dmax = 0;
         for (int ie = 2; ie <= 12; ie++) {
            double nc = fwoT3NCell(ie - 1);
            double vv = (nc > 0) ? ha2->GetBinContent(ie) / nc : 0;
            if (vv > dmax) dmax = vv;
         }
         // Shade the largest bin of the row and the second largest, in two
         // different colours: which SIDE of the ridge the runner-up falls on
         // says whether the ridge sits above or below that integer, which is
         // the sub-strip information the width is built from.
         double pcv[10];
         for (int ih = 0; ih <= 9; ih++) {
            double nc = fwoT3NCell(ih);
            double vv = (nc > 0) ? ha2->GetBinContent(ih + 1) / nc : 0;
            pcv[ih] = (dmax > 0) ? 100.0 * vv / dmax : 0;
         }
         int i1st = 0;
         for (int ii = 1; ii <= 9; ii++) if (pcv[ii] > pcv[i1st]) i1st = ii;
         int i2nd = -1;
         for (int ij = 0; ij <= 9; ij++)
            if (ij != i1st && (i2nd < 0 || pcv[ij] > pcv[i2nd])) i2nd = ij;
         const char *bg = fwoT3Seam(ic) ? " BGCOLOR=\"#ffdddd\"" : "";
         fprintf(f6, "<TR%s><TD align=center>%d</TD><TD align=center>%d</TD>", bg, ib + 1, ic + 1);
         for (int ig = 0; ig <= 9; ig++) {
            // "hilite", not "cb": cb is an int loop variable earlier in this macro
            const char *hilite = "";
            if (ig == i1st)      hilite = " BGCOLOR=\"#ffff66\"";
            else if (ig == i2nd) hilite = " BGCOLOR=\"#ffcc66\"";
            fprintf(f6, "<TD align=right%s>%.1f</TD>", hilite, pcv[ig]);
         }
         fprintf(f6, "</TR>\n");
      }
   fprintf(f6, "</TABLE>\n");
   fclose(f6);

   // =====================================================================
   // TABLE 7: the closure sum
   // =====================================================================
   if (hCl && hCf) {
      FILE *f7 = fopen(Form("%s/tab_closure.html", outDir), "w");
      fprintf(f7, "<TABLE BORDER=\"1\" CELLPADDING=\"4\" CELLSPACING=\"0\">\n");
      fprintf(f7, "<TR BGCOLOR=\"#ccccee\"><TH>radial band</TH><TH>r [cm]</TH>"
                  "<TH>disk 1</TH><TH>disk 2</TH><TH>disk 3</TH>"
                  "<TH>mean<br>[strips]</TH><TH>mean<br>[deg]</TH>"
                  "<TH>seating it implies<br>[mm inward]</TH></TR>\n");
      for (int ja = 0; ja < 4; ja++) {
         fprintf(f7, "<TR><TD align=center>r%d</TD><TD align=center>%.1f</TD>", ja + 4, kT3R[ja + 4]);
         double sm = 0; int sn = 0;
         for (int jb = 0; jb < 3; jb++) {
            double v = hCl->GetBinContent(jb * 4 + ja + 1);
            if (v > 0) { fprintf(f7, "<TD align=right>%+.3f</TD>", v); sm += v; sn++; }
            else         fprintf(f7, "<TD align=center>&mdash;</TD>");
         }
         if (!sn) { fprintf(f7, "<TD colspan=3 align=center>&mdash;</TD></TR>\n"); continue; }
         fprintf(f7, "<TD align=right><b>%+.3f</b></TD><TD align=right>%+.4f</TD>"
                     "<TD align=right>%.2f</TD></TR>\n",
                 sm / sn, sm / sn * kT3Pitch, sm / sn * kT3R[ja + 4] / 130.66 * 10.0);
      }
      fprintf(f7, "</TABLE>\n<P>\n");
      fprintf(f7, "<TABLE BORDER=\"1\" CELLPADDING=\"4\" CELLSPACING=\"0\">\n");
      fprintf(f7, "<TR BGCOLOR=\"#ccccee\"><TH>shape</TH><TH>what it would mean</TH>"
                  "<TH>best value</TH><TH>residual rms<br>[strips]</TH></TR>\n");
      fprintf(f7, "<TR><TD>flat in strips</TD><TD>a constant offset in where the analysis "
                  "puts the wedge edge</TD><TD align=right>%+.3f strips</TD>"
                  "<TD align=right>%.4f</TD></TR>\n",
              hCf->GetBinContent(1), hCf->GetBinContent(2));
      fprintf(f7, "<TR BGCOLOR=\"#eeeeff\"><TD><b>C / r</b></TD><TD>every wedge seated radially "
                  "inward, which widens its silhouette like 1/r</TD>"
                  "<TD align=right><b>%.2f mm inward</b></TD>"
                  "<TD align=right><b>%.4f</b></TD></TR>\n",
              hCf->GetBinContent(5), hCf->GetBinContent(4));
      fprintf(f7, "</TABLE>\n");
      fclose(f7);
   }

   // =====================================================================
   // TABLE 7b: is the seam an ANGLE or a LENGTH?
   // =====================================================================
   // Half 0 is wedges 1-6 and half 1 is wedges 7-12, and with kFstphiStart
   // that puts half 0 at x > 0, half 1 at x < 0, and the two seams on the +y
   // and -y axes. Two different things open both seams by the SAME amount:
   //
   //   * the six wedges of each half packed tighter than 30 deg -- an ANGLE,
   //     the same at every radius;
   //   * the two halves pulled apart along x -- a LENGTH. At the +y seam a
   //     displacement delta of each half along +-x moves the edge in phi by
   //     delta/r, and the same at the -y seam, so the deficit is 2 delta / r
   //     at BOTH seams and falls like 1/r.
   //
   // A relative ROTATION of the halves is excluded either way: it would widen
   // one seam and narrow the other.
   FILE *f7b = fopen(Form("%s/tab_seamshape.html", outDir), "w");
   fprintf(f7b, "<TABLE BORDER=\"1\" CELLPADDING=\"4\" CELLSPACING=\"0\">\n");
   fprintf(f7b, "<TR BGCOLOR=\"#ccccee\"><TH>radial band</TH><TH>r [cm]</TH>"
                "<TH>seams<br>measured</TH><TH>deficit<br>[strips]</TH><TH>deficit<br>[deg]</TH>"
                "<TH>as an arc<br>r&middot;d&phi; [mm]</TH>"
                "<TH>x separation<br>per half [mm]</TH></TR>\n");
   double sy[4]; double sr[4]; int sn4[4]; int nsb = 0;
   for (int la = 4; la < 8; la++) {
      double wm = 0; int wn = 0; double sm = 0; int sn = 0;
      for (int lb = 0; lb < 36; lb++) {
         double v = hW->GetBinContent(lb * 8 + la + 1);
         if (v <= 0) continue;
         if (fwoT3Seam(lb % 12)) { sm += v; sn++; } else { wm += v; wn++; }
      }
      if (!wn || !sn) continue;
      double df = sm / sn - wm / wn;
      double dg = df * kT3Pitch;
      double arc = dg * 3.14159265358979 / 180.0 * kT3R[la] * 10.0;
      sy[nsb] = -dg; sr[nsb] = kT3R[la]; sn4[nsb] = sn; nsb++;
      fprintf(f7b, "<TR%s><TD align=center>r%d</TD><TD align=center>%.1f</TD>"
                   "<TD align=center>%d of 5</TD><TD align=right>%+.3f</TD>"
                   "<TD align=right>%+.4f</TD><TD align=right>%+.2f</TD>"
                   "<TD align=right>%.3f</TD></TR>\n",
              (sn < 5) ? " BGCOLOR=\"#ffeecc\"" : "", la, kT3R[la], sn, df, dg, arc, -arc / 2.0);
   }
   fprintf(f7b, "</TABLE>\n<P>\n");
   // the two shapes, fitted over the bands where all five seams are measured
   fprintf(f7b, "<TABLE BORDER=\"1\" CELLPADDING=\"4\" CELLSPACING=\"0\">\n");
   fprintf(f7b, "<TR BGCOLOR=\"#ccccee\"><TH>shape</TH><TH>what it would mean</TH>"
                "<TH>best value</TH><TH>residual rms<br>[deg]</TH></TR>\n");
   double gy[4]; double gr[4]; int ng = 0;
   for (int lc = 0; lc < nsb; lc++) if (sn4[lc] == 5) { gy[ng] = sy[lc]; gr[ng] = sr[lc]; ng++; }
   if (ng > 1) {
      double mang = 0;
      for (int ld = 0; ld < ng; ld++) mang += gy[ld];
      mang /= ng;
      double cl = 0, c2l = 0;
      for (int le = 0; le < ng; le++) { cl += gy[le] / gr[le]; c2l += 1.0 / (gr[le] * gr[le]); }
      cl /= c2l;
      double qa = 0, qb = 0;
      for (int lf = 0; lf < ng; lf++) {
         qa += (gy[lf] - mang) * (gy[lf] - mang);
         qb += (gy[lf] - cl / gr[lf]) * (gy[lf] - cl / gr[lf]);
      }
      fprintf(f7b, "<TR><TD>constant ANGLE</TD>"
                   "<TD>the six wedges of each half packed tighter than 30&deg;</TD>"
                   "<TD align=right>%.4f&deg; per seam<br>each half spans %.2f&deg;</TD>"
                   "<TD align=right>%.4f</TD></TR>\n",
              mang, 180.0 - mang, sqrt(qa / ng));
      fprintf(f7b, "<TR BGCOLOR=\"#eeeeff\"><TD><b>constant LENGTH (C/r)</b></TD>"
                   "<TD>the two halves pulled apart along <b>x</b></TD>"
                   "<TD align=right><b>%.2f mm per half</b><br>%.2f mm total</TD>"
                   "<TD align=right><b>%.4f</b></TD></TR>\n",
              cl * 3.14159265358979 / 180.0 * 10.0 / 2.0,
              cl * 3.14159265358979 / 180.0 * 10.0, sqrt(qb / ng));
   }
   fprintf(f7b, "</TABLE>\n");
   fclose(f7b);

   printf("\ntables written to %s\n", outDir);
}
