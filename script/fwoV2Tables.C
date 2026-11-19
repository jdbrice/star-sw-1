// fwoV2Tables.C -- emit the HTML data tables for FstOuterSensorOverlap_v2
// straight out of the summary file, so the numbers on the page cannot drift
// from the numbers in the fit. Writes <outDir>/tab_*.html fragments.
//
//   root -l -b -q 'script/fwoV2Tables.C("merged.root","summary.root","outdir")'

const double kT2Pitch = 30.0/128.0;

bool fwoT2Seam(int jun0) { return (jun0 == 5 || jun0 == 11); }

void fwoT2CellRows(FILE *fp, TH1F *hv, TH1F *hn, const char *what)
{
   fprintf(fp, "<p><b>%s</b> &mdash; W in STRIPS per cell. r0&ndash;r3 are the inner\n", what);
   fprintf(fp, "sensor (band centres 6.44, 9.31, 12.19, 15.06&nbsp;cm), r4&ndash;r7 the outer\n");
   fprintf(fp, "(17.94, 20.81, 23.69, 26.56&nbsp;cm). A dash is a cell with too few pairs.\n");
   fprintf(fp, "Shading marks the <b>outer</b> cells of the two seam junctions, which is\n");
   fprintf(fp, "where the effect lives; their inner cells are ordinary and are left plain.</p>\n");
   fprintf(fp, "<TABLE BORDER=\"1\" CELLPADDING=\"3\" CELLSPACING=\"0\" style=\"font-family:monospace;font-size:90%%\">\n");
   fprintf(fp, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH><TH>junction</TH><TH>wedges</TH>");
   for (int ha = 0; ha < 8; ha++) fprintf(fp, "<TH>r%d</TH>", ha);
   fprintf(fp, "<TH>pairs at r7</TH></TR>\n");
   for (int hb = 0; hb < 3; hb++)
      for (int hc = 0; hc < 12; hc++) {
         // Shade the OUTER cells of a seam junction only. The inner sensors show
         // no seam structure at all (A_in is flat across all 12 junctions), so
         // colouring r0-r3 would advertise an effect that is not there.
         fprintf(fp, "<TR><TD>%d</TD><TD>%d%s</TD><TD>%d|%d</TD>", hb + 1, hc + 1,
                 fwoT2Seam(hc) ? " <b>S</b>" : "", hc + 1, (hc + 1) % 12 + 1);
         for (int hd = 0; hd < 8; hd++) {
            double vv = hv->GetBinContent((hb * 12 + hc) * 8 + hd + 1);
            const char *cbg = (fwoT2Seam(hc) && hd >= 4) ? " BGCOLOR=\"#ffdddd\"" : "";
            if (vv < 0) fprintf(fp, "<TD align=right%s>&ndash;</TD>", cbg);
            else        fprintf(fp, "<TD align=right%s>%.3f</TD>", cbg, vv);
         }
         fprintf(fp, "<TD align=right>%.0f</TD></TR>\n",
                 hn->GetBinContent((hb * 12 + hc) * 8 + 8));
      }
   fprintf(fp, "</TABLE>\n");
}

void fwoV2Tables(const char *inFile = "", const char *sumFile = "", const char *outDir = ".")
{
   TFile *fm = TFile::Open(inFile);
   TFile *fs = TFile::Open(sumFile);
   if (!fm || fm->IsZombie() || !fs || fs->IsZombie()) { printf("cannot open inputs\n"); return; }

   TH1F *hW0 = (TH1F *) fs->Get("hSW0");
   TH1F *hW1 = (TH1F *) fs->Get("hSW1");
   TH1F *hNE = (TH1F *) fs->Get("hSNE");
   TH1F *hA0 = (TH1F *) fs->Get("hSAout0");
   TH1F *hA1 = (TH1F *) fs->Get("hSAout1");
   TH1F *hI0 = (TH1F *) fs->Get("hSAin0");
   TH1F *hI1 = (TH1F *) fs->Get("hSAin1");
   TH1F *hP0 = (TH1F *) fs->Get("hSP0");
   TH1F *hP1 = (TH1F *) fs->Get("hSP1");
   TH1F *hR0 = (TH1F *) fs->Get("hSRot0");
   TH1F *hR1 = (TH1F *) fs->Get("hSRot1");
   TH1F *hN1 = (TH1F *) fs->Get("hSNok1");

   // ---- raw W tables, both routes ----------------------------------------
   FILE *f1 = fopen(Form("%s/tab_cells.html", outDir), "w");
   fwoT2CellRows(f1, hW1, hNE, "ROUTE 1 (edge strip dropped) &mdash; the estimator used for every result on this page");
   fprintf(f1, "<p>&nbsp;</p>\n");
   fwoT2CellRows(f1, hW0, hNE, "ROUTE 0 (centroid over all d) &mdash; shown so the method dependence can be checked by eye");
   fclose(f1);

   // ---- per-junction fit, both routes ------------------------------------
   FILE *f2 = fopen(Form("%s/tab_fit.html", outDir), "w");
   fprintf(f2, "<TABLE BORDER=\"1\" CELLPADDING=\"3\" CELLSPACING=\"0\" style=\"font-family:monospace;font-size:90%%\">\n");
   fprintf(f2, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH><TH>junction</TH><TH>HSS seam?</TH><TH>r-points</TH>");
   fprintf(f2, "<TH>A_in [deg]<br>route 1</TH><TH>A_out [deg]<br>route 1</TH><TH>P [cm]<br>route 1</TH>");
   fprintf(f2, "<TH>A_in [deg]<br>route 0</TH><TH>A_out [deg]<br>route 0</TH><TH>P [cm]<br>route 0</TH></TR>\n");
   for (int ja = 0; ja < 3; ja++)
      for (int jb = 0; jb < 12; jb++) {
         int jx = ja * 12 + jb;
         int np = (int) hN1->GetBinContent(jx + 1);
         // orange marks an excluded junction, which IS a whole-row property.
         // pink marks the seam effect, which is an A_out property only.
         const char *bg = (np < 8) ? " BGCOLOR=\"#ffeecc\"" : "";
         const char *ao = (fwoT2Seam(jb) && np >= 8) ? " BGCOLOR=\"#ffdddd\"" : "";
         fprintf(f2, "<TR%s><TD>%d</TD><TD>%d</TD><TD align=center>%s</TD><TD align=right>%d</TD>",
                 bg, ja + 1, jb + 1, fwoT2Seam(jb) ? "<b>yes</b>" : "&ndash;", np);
         fprintf(f2, "<TD align=right>%.4f</TD><TD align=right%s><b>%+.4f</b></TD><TD align=right>%+.4f</TD>",
                 hI1->GetBinContent(jx + 1), ao, hA1->GetBinContent(jx + 1), hP1->GetBinContent(jx + 1));
         fprintf(f2, "<TD align=right>%.4f</TD><TD align=right%s>%+.4f</TD><TD align=right>%+.4f</TD></TR>\n",
                 hI0->GetBinContent(jx + 1), ao, hA0->GetBinContent(jx + 1), hP0->GetBinContent(jx + 1));
      }
   fprintf(f2, "</TABLE>\n");
   fclose(f2);

   // ---- seam vs within-half summary --------------------------------------
   FILE *f3 = fopen(Form("%s/tab_seam.html", outDir), "w");
   fprintf(f3, "<TABLE BORDER=\"1\" CELLPADDING=\"5\" CELLSPACING=\"0\">\n");
   fprintf(f3, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH><TH>seam junctions<br>A_out [deg]</TH>");
   fprintf(f3, "<TH>within-half mean<br>A_out [deg]</TH>");
   fprintf(f3, "<TH>seam &minus; within-half<br>[deg of &phi;]</TH>");
   fprintf(f3, "<TH>same, in strips<br>[&div; 0.234375&deg;]</TH>");
   fprintf(f3, "<TH>same, as arc length<br>at r = 22 cm [mm]</TH></TR>\n");
   double gs = 0, gw = 0, gq = 0, gr = 0; int ns = 0, nw = 0;
   for (int ka = 0; ka < 3; ka++) {
      double ss = 0, ws = 0; int sn = 0, wn = 0;
      for (int kb = 0; kb < 12; kb++) {
         int jx = ka * 12 + kb;
         if ((int) hN1->GetBinContent(jx + 1) < 8) continue;
         double vv = hA1->GetBinContent(jx + 1);
         if (fwoT2Seam(kb)) { ss += vv; sn++; gs += vv; gq += vv*vv; ns++; }
         else               { ws += vv; wn++; gw += vv; gr += vv*vv; nw++; }
      }
      if (!sn || !wn) continue;
      double dd = ss/sn - ws/wn;
      fprintf(f3, "<TR><TD align=center>%d</TD><TD align=right>%+.4f  (n=%d)</TD>"
                  "<TD align=right>%+.4f  (n=%d)</TD><TD align=right><b>%+.4f</b></TD>"
                  "<TD align=right>%+.3f</TD><TD align=right>%+.2f</TD></TR>\n",
              ka + 1, ss/sn, sn, ws/wn, wn, dd, dd/kT2Pitch, dd*3.14159265/180.0*220.0);
   }
   if (ns && nw) {
      double ms = gs/ns, mw = gw/nw, dd = ms - mw;
      fprintf(f3, "<TR BGCOLOR=\"#eeeeff\"><TD align=center><b>all</b></TD>"
                  "<TD align=right><b>%+.4f</b> &plusmn; %.4f (n=%d)</TD>"
                  "<TD align=right><b>%+.4f</b> &plusmn; %.4f (n=%d)</TD>"
                  "<TD align=right><b>%+.4f</b></TD><TD align=right><b>%+.3f</b></TD>"
                  "<TD align=right><b>%+.2f</b></TD></TR>\n",
              ms, sqrt(gq/ns - ms*ms), ns, mw, sqrt(gr/nw - mw*mw), nw,
              dd, dd/kT2Pitch, dd*3.14159265/180.0*220.0);
   }
   fprintf(f3, "</TABLE>\n");
   fclose(f3);

   // ---- rotation, both routes, with the within-half column ---------------
   FILE *f4 = fopen(Form("%s/tab_rot.html", outDir), "w");
   fprintf(f4, "<TABLE BORDER=\"1\" CELLPADDING=\"3\" CELLSPACING=\"0\" style=\"font-family:monospace;font-size:90%%\">\n");
   fprintf(f4, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH><TH>wedge</TH><TH>half</TH>"
               "<TH>d_w route 0<br>[strips]</TH><TH>d_w route 1<br>[strips]</TH>"
               "<TH>difference<br>[strips]</TH></TR>\n");
   for (int la = 0; la < 3; la++) {
      double sd = 0, s0 = 0, s1 = 0;
      for (int lb = 0; lb < 12; lb++) {
         int jx = la * 12 + lb;
         double r0 = hR0->GetBinContent(jx + 1) / kT2Pitch;
         double r1 = hR1->GetBinContent(jx + 1) / kT2Pitch;
         sd += (r1-r0)*(r1-r0); s0 += r0*r0; s1 += r1*r1;
         fprintf(f4, "<TR><TD>%d</TD><TD>%d</TD><TD align=center>%d</TD>"
                     "<TD align=right>%+.3f</TD><TD align=right>%+.3f</TD>"
                     "<TD align=right>%+.3f</TD></TR>\n",
                 la + 1, lb + 1, (lb < 6) ? 0 : 1, r0, r1, r1 - r0);
      }
      fprintf(f4, "<TR BGCOLOR=\"#eeeeff\"><TD><b>%d</b></TD><TD colspan=2><b>rms</b></TD>"
                  "<TD align=right><b>%.3f</b></TD><TD align=right><b>%.3f</b></TD>"
                  "<TD align=right><b>%.3f</b></TD></TR>\n",
              la + 1, sqrt(s0/12), sqrt(s1/12), sqrt(sd/12));
   }
   fprintf(f4, "</TABLE>\n");
   fclose(f4);

   // ---- raw s spectra, the numbers behind the money plot ------------------
   FILE *f5 = fopen(Form("%s/tab_spec.html", outDir), "w");
   fprintf(f5, "<TABLE BORDER=\"1\" CELLPADDING=\"2\" CELLSPACING=\"0\" style=\"font-family:monospace;font-size:85%%\">\n");
   fprintf(f5, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH><TH>junc</TH>");
   for (int ma = 0; ma < 14; ma++) fprintf(f5, "<TH>s=%d</TH>", ma);
   fprintf(f5, "<TH>floor<br>s=16-23</TH><TH>raw<br>pairs</TH></TR>\n");
   for (int mb = 0; mb < 3; mb++)
      for (int mc = 0; mc < 12; mc++) {
         TH1F *hAcc = 0;
         for (int md = 4; md < 8; md++) {
            TH1F *hOne = (TH1F *) fm->Get(Form("hSumJ_D%d_J%02d_R%d", mb + 1, mc + 1, md));
            if (!hOne) continue;
            if (!hAcc) hAcc = (TH1F *) hOne->Clone(Form("tsp_%d_%d", mb, mc));
            else       hAcc->Add(hOne);
         }
         if (!hAcc) continue;
         double tot = hAcc->Integral();
         double nrm = 0;
         for (int me = 1; me <= 4; me++) nrm += hAcc->GetBinContent(me);
         if (nrm <= 0) continue;
         double fl = 0;
         for (int mf = 17; mf <= 24; mf++) fl += hAcc->GetBinContent(mf);
         fl = fl / 8.0 * 100.0 / nrm;
         const char *bg = fwoT2Seam(mc) ? " BGCOLOR=\"#ffdddd\"" : "";
         fprintf(f5, "<TR%s><TD>%d</TD><TD>%d%s</TD>", bg, mb + 1, mc + 1,
                 fwoT2Seam(mc) ? "<b>S</b>" : "");
         for (int mg = 0; mg < 14; mg++)
            fprintf(f5, "<TD align=right>%.1f</TD>", 100.0 * hAcc->GetBinContent(mg + 1) / nrm);
         fprintf(f5, "<TD align=right>%.2f</TD><TD align=right>%.0f</TD></TR>\n", fl, tot);
      }
   fprintf(f5, "</TABLE>\n");
   fclose(f5);

   printf("wrote tab_cells.html tab_fit.html tab_seam.html tab_rot.html tab_spec.html to %s\n", outDir);
}
