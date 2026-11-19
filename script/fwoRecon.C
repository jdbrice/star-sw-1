// fwoRecon.C -- reconcile the overlap measurement against the per-wedge phi
// correction that was derived from leave-one-out track residuals.
//
//   root -l -b -q 'script/fwoRecon.C("peak.root","tabdir","plotdir")'
//
// Writes tab_recon.html and recon.png for FstOuterSensorOverlap_v2.
//
// THE RESIDUAL CORRECTION TABLE IS TRANSCRIBED HERE AND NOWHERE ELSE. It is
// not a product of this campaign -- it comes from another page -- so it lives
// in exactly one file, with its provenance beside it, and both the table and
// the figure on the page are made from that one copy.
//
// WHAT THE COMPARISON HAS TO GET RIGHT, and neither is obvious:
//
//   NUMBERING. The residual page indexes wedges by phi sector, W0 starting at
//   -180 deg and running up. kFstphiStart/kFstphiStop run the other way: our
//   wedge 1 is 60-90 deg, wedge 2 is 30-60, wedge 3 is 0-30. The map is a
//   REVERSAL, not an offset.
//
//   SIGN. Because the wedge index runs backwards in phi, wedge j+1 is the
//   LOWER-phi neighbour of wedge j, so the overlap at junction j is
//   W_j = design + psi_(j+1) - psi_j while the unfold is defined by
//   W_j - mean = d_j - d_(j+1). Hence d_w = -psi_w. The residual table is
//   quoted as SUBTRACTED from hit phi, so its c_w = +psi_w. The two
//   conventions are opposite and the comparison is d_w = -c_w.

#include "TFile.h"
#include "TH1.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"

// ---- small helpers used by the reconciliation section -------------------
double fwoT3Rms(double *v, int n)
{
   double q = 0;
   for (int ra = 0; ra < n; ra++) q += v[ra] * v[ra];
   return (n > 0) ? sqrt(q / n) : 0;
}

double fwoT3Corr(double *a, double *b, int n)
{
   double ma = 0, mb = 0;
   for (int rb = 0; rb < n; rb++) { ma += a[rb]; mb += b[rb]; }
   ma /= n; mb /= n;
   double sab = 0, saa = 0, sbb = 0;
   for (int rc = 0; rc < n; rc++) {
      sab += (a[rc] - ma) * (b[rc] - mb);
      saa += (a[rc] - ma) * (a[rc] - ma);
      sbb += (b[rc] - mb) * (b[rc] - mb);
   }
   return (saa > 0 && sbb > 0) ? sab / sqrt(saa * sbb) : 0;
}

void fwoRecon(const char *sumFile = "", const char *outDir = ".", const char *plotDir = ".")
{
   TFile *fs = TFile::Open(sumFile);
   if (!fs || fs->IsZombie()) { printf("cannot open %s\n", sumFile); return; }
   TH1F *hRt = (TH1F *) fs->Get("hPRot0");
   if (!hRt) { printf("%s has no hPRot0\n", sumFile); return; }

   // =====================================================================
   // TABLE 8: reconciliation with the per-wedge phi correction derived from
   // leave-one-out track residuals
   // =====================================================================
   // Transcribed from residual/data/alignment/wedgecorrection/index.html,
   // "Correction table (mrad, subtracted from hit phi per disk/wedge)",
   // derived from 150 files of BLCVtx leave-one-out residuals. Rows FST0,
   // FST1, FST2; columns W0..W11 indexed by PHI RANGE with W0 = [-180,-150).
   double rcor[36];
   rcor[ 0] = -7.271; rcor[ 1] = +1.096; rcor[ 2] = -1.476; rcor[ 3] = +2.857;
   rcor[ 4] = -1.234; rcor[ 5] = +6.262; rcor[ 6] = -5.856; rcor[ 7] = +1.923;
   rcor[ 8] = -4.920; rcor[ 9] = +0.666; rcor[10] = -4.712; rcor[11] = +2.365;
   rcor[12] = +2.934; rcor[13] = -5.147; rcor[14] = +4.865; rcor[15] = -2.575;
   rcor[16] = +3.776; rcor[17] = -2.012; rcor[18] = +2.006; rcor[19] = -2.858;
   rcor[20] = +1.207; rcor[21] = -1.799; rcor[22] = +1.198; rcor[23] = -3.505;
   rcor[24] = +1.411; rcor[25] = +4.961; rcor[26] = -3.647; rcor[27] = +2.564;
   rcor[28] = -3.000; rcor[29] = -1.889; rcor[30] = +1.911; rcor[31] = +4.294;
   rcor[32] = +1.591; rcor[33] = +1.295; rcor[34] = +0.639; rcor[35] = +2.373;

   // kFstphiStart / kFstphiStop from StRoot/StEvent/StFstConsts.h, in units of
   // 30 deg, indexed by (our wedge number) - 1. The FST wedge index runs
   // BACKWARDS in phi, which is the whole reason a map is needed.
   double phiA[12]; double phiB[12];
   phiA[0]= 2; phiA[1]= 2; phiA[2]= 0; phiA[3]=12; phiA[4]=10; phiA[5]=10;
   phiA[6]= 8; phiA[7]= 8; phiA[8]= 6; phiA[9]= 6; phiA[10]=4; phiA[11]=4;
   phiB[0]= 3; phiB[1]= 1; phiB[2]= 1; phiB[3]=11; phiB[4]=11; phiB[5]= 9;
   phiB[6]= 9; phiB[7]= 7; phiB[8]= 7; phiB[9]= 5; phiB[10]=5; phiB[11]=3;

   int    mcol[12]; double mlo[12]; double mhi[12];
   for (int ka = 0; ka < 12; ka++) {
      double a1 = phiA[ka] * 30.0, b1 = phiB[ka] * 30.0;
      double lo = (a1 < b1) ? a1 : b1, hi = (a1 < b1) ? b1 : a1;
      if (lo >= 180) { lo -= 360; hi -= 360; }
      mlo[ka] = lo; mhi[ka] = hi;
      mcol[ka] = (int) ((lo + 180) / 30);        // the residual page's W index
   }

   const double kMrad = 30.0 / 128.0 * 3.14159265358979 / 180.0 * 1000.0;  // one strip

   double ourD[36]; double comm[12]; double spec[36]; double obsv[36];
   for (int kb = 0; kb < 36; kb++) ourD[kb] = hRt->GetBinContent(kb + 1) * kMrad;
   for (int kc = 0; kc < 12; kc++) {
      comm[kc] = (ourD[kc] + ourD[12 + kc] + ourD[24 + kc]) / 3.0;
      for (int kd = 0; kd < 3; kd++) {
         spec[kd * 12 + kc] = ourD[kd * 12 + kc] - comm[kc];
         obsv[kd * 12 + kc] = rcor[kd * 12 + mcol[kc]];
      }
   }

   FILE *f8 = fopen(Form("%s/tab_recon.html", outDir), "w");

   fprintf(f8, "<TABLE BORDER=\"1\" CELLPADDING=\"3\" CELLSPACING=\"0\" style=\"font-family:monospace;font-size:90%%\">\n");
   fprintf(f8, "<TR BGCOLOR=\"#ccccee\"><TH>our wedge</TH>");
   for (int ke = 0; ke < 12; ke++) fprintf(f8, "<TH>%d</TH>", ke + 1);
   fprintf(f8, "</TR>\n<TR><TD BGCOLOR=\"#e8e8f4\">&phi; range [deg]</TD>");
   for (int kf = 0; kf < 12; kf++) fprintf(f8, "<TD align=center>%.0f<br>%.0f</TD>", mlo[kf], mhi[kf]);
   fprintf(f8, "</TR>\n<TR><TD BGCOLOR=\"#e8e8f4\">residual page column</TD>");
   for (int kg = 0; kg < 12; kg++) fprintf(f8, "<TD align=center><b>W%d</b></TD>", mcol[kg]);
   fprintf(f8, "</TR>\n</TABLE>\n<P>\n");

   // --- is our signal common to the three disks?
   fprintf(f8, "<TABLE BORDER=\"1\" CELLPADDING=\"5\" CELLSPACING=\"0\">\n");
   fprintf(f8, "<TR BGCOLOR=\"#ccccee\"><TH colspan=2>how much of our d<sub>w</sub> is shared by all three disks</TH></TR>\n");
   fprintf(f8, "<TR><TD>correlation disk 1 &ndash; disk 2</TD><TD align=right><b>%+.3f</b></TD></TR>\n",
           fwoT3Corr(&ourD[0], &ourD[12], 12));
   fprintf(f8, "<TR><TD>correlation disk 1 &ndash; disk 3</TD><TD align=right><b>%+.3f</b></TD></TR>\n",
           fwoT3Corr(&ourD[0], &ourD[24], 12));
   fprintf(f8, "<TR><TD>correlation disk 2 &ndash; disk 3</TD><TD align=right><b>%+.3f</b></TD></TR>\n",
           fwoT3Corr(&ourD[12], &ourD[24], 12));
   fprintf(f8, "<TR BGCOLOR=\"#eeeeff\"><TD>rms of the part common to all three disks</TD>"
               "<TD align=right><b>%.2f mrad</b></TD></TR>\n", fwoT3Rms(comm, 12));
   fprintf(f8, "<TR><TD>rms of the disk-specific part (disk 1 / 2 / 3)</TD>"
               "<TD align=right>%.2f / %.2f / %.2f mrad</TD></TR>\n",
           fwoT3Rms(&spec[0], 12), fwoT3Rms(&spec[12], 12), fwoT3Rms(&spec[24], 12));
   fprintf(f8, "</TABLE>\n<P>\n");

   // --- does the residual table behave like a zero-sum of three?
   double ssum[12];
   for (int kh = 0; kh < 12; kh++) ssum[kh] = obsv[kh] + obsv[12 + kh] + obsv[24 + kh];
   double rind = fwoT3Rms(obsv, 36);
   double rpair = (fwoT3Corr(&obsv[0], &obsv[12], 12)
                 + fwoT3Corr(&obsv[0], &obsv[24], 12)
                 + fwoT3Corr(&obsv[12], &obsv[24], 12)) / 3.0;
   fprintf(f8, "<TABLE BORDER=\"1\" CELLPADDING=\"5\" CELLSPACING=\"0\">\n");
   fprintf(f8, "<TR BGCOLOR=\"#ccccee\"><TH>test of the leave-one-out model on the residual table itself</TH>"
               "<TH>model says</TH><TH>observed</TH></TR>\n");
   fprintf(f8, "<TR><TD>rms of c<sub>1</sub>+c<sub>2</sub>+c<sub>3</sub>, wedge by wedge</TD>"
               "<TD align=right>0, vs %.2f mrad if independent</TD>"
               "<TD align=right><b>%.2f mrad</b></TD></TR>\n", rind * sqrt(3.0), fwoT3Rms(ssum, 12));
   fprintf(f8, "<TR><TD>mean pairwise correlation between the three disks</TD>"
               "<TD align=right>&minus;0.500</TD><TD align=right><b>%+.3f</b></TD></TR>\n", rpair);
   fprintf(f8, "</TABLE>\n<P>\n");

   // --- like with like
   fprintf(f8, "<TABLE BORDER=\"1\" CELLPADDING=\"5\" CELLSPACING=\"0\">\n");
   fprintf(f8, "<TR BGCOLOR=\"#ccccee\"><TH>disk</TH>"
               "<TH>predicted rms<br>1.5 &times; our disk-specific part</TH>"
               "<TH>observed rms<br>residual table</TH><TH>ratio</TH>"
               "<TH>correlation</TH></TR>\n");
   for (int ki = 0; ki < 3; ki++) {
      double pr[12];
      for (int kj = 0; kj < 12; kj++) pr[kj] = -1.5 * spec[ki * 12 + kj];
      double rp = fwoT3Rms(pr, 12), ro = fwoT3Rms(&obsv[ki * 12], 12);
      fprintf(f8, "<TR><TD align=center>%d (FST%d)</TD><TD align=right>%.2f mrad</TD>"
                  "<TD align=right>%.2f mrad</TD><TD align=right><b>%.1f&times;</b></TD>"
                  "<TD align=right>%+.3f</TD></TR>\n",
              ki + 1, ki, rp, ro, (rp > 0) ? ro / rp : 0, fwoT3Corr(pr, &obsv[ki * 12], 12));
   }
   fprintf(f8, "</TABLE>\n");
   fclose(f8);


   // ---- the figure: our pattern, and theirs, on the same wedge axis ------
   gStyle->SetOptStat(0);
   gStyle->SetTitleSize(0.055, "t");
   gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);
   TCanvas *cr = new TCanvas("cr", "recon", 1300, 540);
   cr->Divide(2, 1);
   for (int za = 0; za < 2; za++) {
      cr->cd(za + 1); gPad->SetGridy(); gPad->SetGridx();
      TH1F *hf = new TH1F(Form("fr_%d", za),
         (za == 0) ? "overlap: d_{w}, the three disks on top of each other;wedge;mrad"
                   : "leave-one-out residual: the three disks cancel;wedge;mrad",
         12, 0.5, 12.5);
      hf->SetMinimum(-9); hf->SetMaximum(9);
      hf->GetYaxis()->SetTitleOffset(1.2);
      hf->Draw();
      for (int zb = 0; zb < 3; zb++) {
         TGraph *gr = new TGraph();
         for (int zc = 0; zc < 12; zc++)
            gr->SetPoint(zc, zc + 1, (za == 0) ? ourD[zb * 12 + zc] : obsv[zb * 12 + zc]);
         int cz = (zb == 0) ? kBlue + 1 : ((zb == 1) ? kGreen + 3 : kMagenta + 2);
         gr->SetMarkerStyle(20 + zb); gr->SetMarkerColor(cz); gr->SetMarkerSize(1.4);
         gr->SetLineColor(cz); gr->SetLineWidth(2);
         gr->Draw("PL");
      }
      if (za == 1) {
         TGraph *gs = new TGraph();
         for (int zd = 0; zd < 12; zd++)
            gs->SetPoint(zd, zd + 1, obsv[zd] + obsv[12 + zd] + obsv[24 + zd]);
         gs->SetMarkerStyle(25); gs->SetMarkerColor(kBlack); gs->SetMarkerSize(1.5);
         gs->SetLineColor(kBlack); gs->SetLineStyle(2); gs->SetLineWidth(2);
         gs->Draw("PL");
      }
      TLegend *lr = new TLegend(0.12, 0.12, 0.93, 0.27);
      lr->SetBorderSize(1); lr->SetFillColor(kWhite); lr->SetTextSize(0.031);
      lr->AddEntry((TObject *) 0, "disk 1 blue, disk 2 green, disk 3 magenta", "");
      lr->AddEntry((TObject *) 0,
                   (za == 0) ? "they agree: r = +0.91, +0.96, +0.97"
                             : "open squares, dashed: the sum of the three", "");
      lr->Draw();
   }
   cr->Print(Form("%s/recon.png", plotDir));

   printf("wrote %s/tab_recon.html and %s/recon.png\n", outDir, plotDir);
}
