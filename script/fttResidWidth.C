// FTT unbiased (leave-one-out) residual width, split per chamber.
//
// THE QUESTION: the FTT hit penalty on chi2 is x36.7 (Primary 4.438 -> 163.0).
// chi2 per hit ~ (residual width / claimed sigma)^2, and the claimed sigma is the
// single-strip floor, 0.924 mm. So either
//   (a) the per-chamber MEANS scatter by ~5 mm while each chamber's own width is
//       ~1 mm   -> residual misalignment, fixable, run another iteration;
//   (b) each chamber's own width IS ~7-8 mm
//       -> projection error (lever arm, low pt, scattering), and the error model
//          needs that term in quadrature, the way FST already does it.
// This script measures which.
//
// Input: the alignTree from StFwdAlignmentMaker (enableAlignment=true), whose
// residuals are UNBIASED -- the hit was removed and the track refitted without it.
//
// Usage:
//   root4star -l -b -q 'script/fttResidWidth.C("...FwdAlignment_Global.root")'
//   root4star -l -b -q 'script/fttResidWidth.C("...FwdAlignment_Global.root",0.0924)'
// Second argument is the claimed sigma in cm (default 0.0924 = the 0.924 mm floor).

void fttResidWidth(const char* fname = "st_fwd_23081001_raw_0000002.FwdAlignment_Global.root",
                   double sigmaClaim = 0.0924)
{
    TFile* f = TFile::Open(fname);
    if (!f || f->IsZombie()) { printf("cannot open %s\n", fname); return; }
    TTree* t = (TTree*)f->Get("alignTree");
    if (!t) { printf("no alignTree in %s\n", fname); return; }

    Int_t   a_detType, a_planeIdx, a_stripDir, a_nPts;
    UChar_t a_trackType;
    Float_t a_hitX, a_hitY, a_hitZ, a_projX, a_projY, a_projZ, a_chi2ndf;
    Bool_t  a_conv;
    t->SetBranchAddress("detType",         &a_detType);
    t->SetBranchAddress("genfitPlaneIndex",&a_planeIdx);
    t->SetBranchAddress("stripDir",        &a_stripDir);
    t->SetBranchAddress("trackType",       &a_trackType);
    t->SetBranchAddress("hitX",  &a_hitX);
    t->SetBranchAddress("hitY",  &a_hitY);
    t->SetBranchAddress("hitZ",  &a_hitZ);
    t->SetBranchAddress("projX", &a_projX);
    t->SetBranchAddress("projY", &a_projY);
    t->SetBranchAddress("projZ", &a_projZ);
    t->SetBranchAddress("chi2ndf",     &a_chi2ndf);
    t->SetBranchAddress("nPointsUsed", &a_nPts);
    t->SetBranchAddress("converged",   &a_conv);

    Long64_t nent = t->GetEntries();
    printf("\n%s : alignTree has %lld entries\n", fname, nent);

    // ---- disk z values, discovered not hardcoded (genfitPlaneIndex is unreliable
    // here -- StFwdAlignmentMaker.cxx says it reads back 0 for every hit) ----
    const int kMaxDisk = 8;
    double zOfDisk[kMaxDisk];
    int    nzOfDisk[kMaxDisk];
    int    nDisk = 0;
    int id1;
    for (id1 = 0; id1 < kMaxDisk; id1++) { zOfDisk[id1] = 0; nzOfDisk[id1] = 0; }

    Long64_t ie1;
    for (ie1 = 0; ie1 < nent; ie1++) {
        t->GetEntry(ie1);
        if (a_detType != 1) continue;          // FTT only
        int found = -1;
        int id2;
        for (id2 = 0; id2 < nDisk; id2++) {
            if (fabs(a_hitZ - zOfDisk[id2]) < 2.0) { found = id2; break; }
        }
        if (found < 0 && nDisk < kMaxDisk) {
            zOfDisk[nDisk] = a_hitZ; nzOfDisk[nDisk] = 1; nDisk++;
        } else if (found >= 0) {
            // running mean so the slot's z stays representative
            nzOfDisk[found]++;
            zOfDisk[found] += (a_hitZ - zOfDisk[found]) / (double)nzOfDisk[found];
        }
    }
    // sort the disks by z (simple insertion, nDisk <= 8)
    int id3, id4;
    for (id3 = 1; id3 < nDisk; id3++) {
        double zt = zOfDisk[id3]; int nt = nzOfDisk[id3];
        for (id4 = id3 - 1; id4 >= 0 && zOfDisk[id4] > zt; id4--) {
            zOfDisk[id4+1] = zOfDisk[id4]; nzOfDisk[id4+1] = nzOfDisk[id4];
        }
        zOfDisk[id4+1] = zt; nzOfDisk[id4+1] = nt;
    }
    printf("FTT disks found: %d\n", nDisk);
    int id5;
    for (id5 = 0; id5 < nDisk; id5++)
        printf("   disk %d : z = %8.3f cm, %d hit records\n", id5, zOfDisk[id5], nzOfDisk[id5]);
    if (nDisk == 0) { printf("no FTT records -- wrong file or alignment ran on FST only\n"); return; }

    // ---- cells: disk x quadrant x stripDir(1=V measures x, 2=H measures y) ----
    const int kNCell = kMaxDisk * 4 * 3;
    double c_n[kNCell], c_s[kNCell], c_s2[kNCell];
    double c_tn[kNCell], c_ts[kNCell], c_ts2[kNCell];
    double c_zres[kNCell];
    int ic1;
    for (ic1 = 0; ic1 < kNCell; ic1++) {
        c_n[ic1]=0; c_s[ic1]=0; c_s2[ic1]=0;
        c_tn[ic1]=0; c_ts[ic1]=0; c_ts2[ic1]=0; c_zres[ic1]=0;
    }

    // ---- pass 1: full mean/rms ----
    Long64_t ie2;
    Long64_t nftt = 0, nskipdir = 0, nskipconv = 0;
    for (ie2 = 0; ie2 < nent; ie2++) {
        t->GetEntry(ie2);
        if (a_detType != 1) continue;
        nftt++;
        if (!a_conv) { nskipconv++; continue; }
        if (a_stripDir != 1 && a_stripDir != 2) { nskipdir++; continue; }
        int dsk = -1; int id6;
        for (id6 = 0; id6 < nDisk; id6++) if (fabs(a_hitZ - zOfDisk[id6]) < 2.0) { dsk = id6; break; }
        if (dsk < 0) continue;
        int quad = (a_hitX > 0 ? 0 : 1) + (a_hitY > 0 ? 0 : 2);
        double d = (a_stripDir == 1) ? (a_hitX - a_projX) : (a_hitY - a_projY);
        int cell = (dsk * 4 + quad) * 3 + a_stripDir;
        c_n[cell]  += 1.0;
        c_s[cell]  += d;
        c_s2[cell] += d * d;
        c_zres[cell] += fabs(a_hitZ - a_projZ);
    }
    printf("\nFTT records %lld : %lld non-converged skipped, %lld with no strip direction\n",
           nftt, nskipconv, nskipdir);

    // ---- pass 2: truncated at +-3 rms of pass 1 (a restricted gaussian fit is
    // unusable on these distributions -- it ran away to +11 and -44 cm once) ----
    Long64_t ie3;
    for (ie3 = 0; ie3 < nent; ie3++) {
        t->GetEntry(ie3);
        if (a_detType != 1) continue;
        if (!a_conv) continue;
        if (a_stripDir != 1 && a_stripDir != 2) continue;
        int dsk2 = -1; int id7;
        for (id7 = 0; id7 < nDisk; id7++) if (fabs(a_hitZ - zOfDisk[id7]) < 2.0) { dsk2 = id7; break; }
        if (dsk2 < 0) continue;
        int quad2 = (a_hitX > 0 ? 0 : 1) + (a_hitY > 0 ? 0 : 2);
        double d2 = (a_stripDir == 1) ? (a_hitX - a_projX) : (a_hitY - a_projY);
        int cell2 = (dsk2 * 4 + quad2) * 3 + a_stripDir;
        if (c_n[cell2] < 2) continue;
        double m = c_s[cell2] / c_n[cell2];
        double v = c_s2[cell2] / c_n[cell2] - m * m;
        double r = (v > 0) ? sqrt(v) : 0;
        if (r > 0 && fabs(d2 - m) > 3.0 * r) continue;
        c_tn[cell2]  += 1.0;
        c_ts[cell2]  += d2;
        c_ts2[cell2] += d2 * d2;
    }

    // ---- report ----
    const char* qname[4] = {"x+y+", "x-y+", "x+y-", "x-y-"};
    printf("\n  claimed sigma = %.4f cm (%.3f mm)\n", sigmaClaim, sigmaClaim*10.0);
    printf("\n disk quad dir      N    mean[cm]   rms[cm]  trunc.mean  trunc.rms   (rms/sig)^2  |dz|\n");
    printf(" ---------------------------------------------------------------------------------------\n");

    // collect the per-chamber means for the scatter test
    double meanList[kNCell]; double rmsList[kNCell]; double wList[kNCell];
    int nList = 0;
    int id8, iq1, idir1;
    for (id8 = 0; id8 < nDisk; id8++) {
        for (iq1 = 0; iq1 < 4; iq1++) {
            for (idir1 = 1; idir1 <= 2; idir1++) {
                int cl = (id8 * 4 + iq1) * 3 + idir1;
                if (c_n[cl] < 1) continue;
                double m1 = c_s[cl] / c_n[cl];
                double v1 = c_s2[cl] / c_n[cl] - m1 * m1;
                double r1 = (v1 > 0) ? sqrt(v1) : 0;
                double tm = (c_tn[cl] > 0) ? c_ts[cl] / c_tn[cl] : 0;
                double tv = (c_tn[cl] > 0) ? c_ts2[cl] / c_tn[cl] - tm * tm : 0;
                double tr = (tv > 0) ? sqrt(tv) : 0;
                double chiPerHit = (sigmaClaim > 0) ? (tr / sigmaClaim) * (tr / sigmaClaim) : 0;
                printf("  %2d   %s  %s %7.0f  %9.4f %9.4f  %9.4f  %9.4f  %10.1f  %5.2f\n",
                       id8, qname[iq1], (idir1 == 1 ? "V(x)" : "H(y)"), c_n[cl],
                       m1, r1, tm, tr, chiPerHit, c_zres[cl] / c_n[cl]);
                if (c_tn[cl] >= 20) {
                    meanList[nList] = tm; rmsList[nList] = tr; wList[nList] = c_tn[cl]; nList++;
                }
            }
        }
    }

    // ---- the discriminator ----
    if (nList < 2) { printf("\ntoo few populated chambers (%d) for the scatter test\n", nList); return; }
    double sw = 0, swm = 0, swm2 = 0, swr = 0;
    int il1;
    for (il1 = 0; il1 < nList; il1++) {
        sw   += wList[il1];
        swm  += wList[il1] * meanList[il1];
        swm2 += wList[il1] * meanList[il1] * meanList[il1];
        swr  += wList[il1] * rmsList[il1];
    }
    double gm  = swm / sw;
    double gv  = swm2 / sw - gm * gm;
    double spreadOfMeans = (gv > 0) ? sqrt(gv) : 0;
    double typicalWidth  = swr / sw;

    printf("\n ======================= THE DISCRIMINATOR =======================\n");
    printf("  chambers used (>=20 entries)        : %d\n", nList);
    printf("  hit-weighted mean of the means      : %+.4f cm\n", gm);
    printf("  SPREAD of the per-chamber means     :  %.4f cm  (%.2f mm)\n", spreadOfMeans, spreadOfMeans*10);
    printf("  TYPICAL within-chamber width        :  %.4f cm  (%.2f mm)\n", typicalWidth,  typicalWidth*10);
    printf("  claimed sigma                       :  %.4f cm  (%.2f mm)\n", sigmaClaim, sigmaClaim*10);
    printf("  implied chi2/hit from width alone   :  %.1f\n", (typicalWidth/sigmaClaim)*(typicalWidth/sigmaClaim));
    printf("  measured chi2 per added FTT hit     :  83.3   (Primary 4.438 -> 163.0, x36.7)\n");
    printf("\n  READ IT LIKE THIS:\n");
    if (spreadOfMeans > 2.0 * typicalWidth) {
        printf("   spread of means (%.2f mm) >> within-chamber width (%.2f mm)\n", spreadOfMeans*10, typicalWidth*10);
        printf("   -> MISALIGNMENT. The chambers are individually sharp and sitting in the\n");
        printf("      wrong places. Fixable: run another alignment iteration, do NOT inflate\n");
        printf("      sigma.\n");
    } else if (typicalWidth > 3.0 * sigmaClaim) {
        printf("   within-chamber width (%.2f mm) is itself >> claimed sigma (%.2f mm),\n", typicalWidth*10, sigmaClaim*10);
        printf("   and the means agree to %.2f mm\n", spreadOfMeans*10);
        printf("   -> PROJECTION/SCATTERING, not alignment. The geometry is right and the\n");
        printf("      error model is wrong: it needs this term in quadrature, the way FST\n");
        printf("      already does. No alignment iteration will touch it.\n");
    } else {
        printf("   width %.2f mm vs claimed %.2f mm, spread of means %.2f mm\n",
               typicalWidth*10, sigmaClaim*10, spreadOfMeans*10);
        printf("   -> neither mechanism dominates at this sample size; the x36.7 is not in\n");
        printf("      this quantity. Look elsewhere (wrong coordinate, double-counted hit).\n");
    }
    printf(" =================================================================\n\n");
}
