// fttClusterSigma.C -- what an FTT cluster's sigma actually is, measured on data.
//
// Written to answer two review comments on the StFttClusterMaker PR:
//
//  (a) the cluster CHARGE WIDTH is not the centroid's position uncertainty. The
//      noise-propagation uncertainty of a charge-weighted centroid is
//
//          sigma(xbar) = sigma_n * sqrt( SUM_i (x_i - xbar)^2 ) / Q
//
//      with sigma_n the per-strip ADC noise and Q the cluster charge. The factor
//      multiplying sigma_n is a property of the cluster alone, so this macro
//      measures its distribution: call it the LEVER ARM, in mm per ADC channel.
//      Then sigma(xbar) follows for any assumed sigma_n without rerunning.
//      Note it is identically ZERO for a single-strip cluster -- that formula
//      knows nothing about the pitch, which is the whole uncertainty there.
//
//  (b) var = (m2 - m1*m1/m0)/m0 accumulated in FLOAT subtracts two nearly equal
//      large numbers, because x is an absolute strip centre in quadrant-local mm
//      (up to ~722). This recomputes each cluster three ways -- one-pass float
//      (what the maker does), one-pass double, two-pass double -- and reports the
//      spread, so the size of the cancellation is measured rather than argued.
//
// FTT-only chain off a MuDst (StFttDbMaker -> StFttHitCalibMaker ->
// StFttClusterMaker), no tracking, so it is cheap.
//
//   root4star -l -b -q 'script/fttClusterSigma.C("file.MuDst.root", 200, "ftt_clu_sigma.root")'
void loadLibsCS();

void fttClusterSigma(const Char_t *fileList = "st_physics.MuDst.root",
                     size_t nEvents = 200, const char *outRoot = "ftt_clu_sigma.root")
{
    loadLibsCS();

    StChain *chain = new StChain("StChain");
    StMuDstMaker *muDstMaker = new StMuDstMaker(0, 0, "", fileList, "MuDst.root", 1);
    TChain &muDstChain = *muDstMaker.chain();
    printf("fttClusterSigma: %d events in tree\n", muDstChain.GetEntries());

    St_db_Maker *dbMk = new St_db_Maker("db", "MySQL:StarDb", "$STAR/StarDb", "StarDb");
    StMuDst2StEventMaker *mu2ev = new StMuDst2StEventMaker();

    StFttDbMaker *fttDbMk = new StFttDbMaker();
    chain->AddMaker(fttDbMk);
    StFttHitCalibMaker *ftthcm = new StFttHitCalibMaker();
    StFttClusterMaker *fttclu = new StFttClusterMaker();
    fttclu->SetTimeCut(2, -40, 100);   // production config
    // no point maker: clusters are all this needs

    Int_t iInit = chain->Init();
    if (iInit) chain->Fatal(iInit, "on init");

    TFile *fout = new TFile(outRoot, "RECREATE");
    TH1F *hCNS   = new TH1F("hCNS",  "strips per cluster;nStrips;clusters", 11, -0.5, 10.5);
    TH1F *hCSig  = new TH1F("hCSig", "charge width as stored in sigma();sigma [mm];clusters", 120, 0, 6);
    TH1F *hCLev  = new TH1F("hCLev", "lever arm sqrt(S2)/Q;mm per ADC channel;clusters", 200, 0, 0.02);
    TH1F *hCQ    = new TH1F("hCQ",   "cluster charge;sumAdc;clusters", 200, 0, 4000);
    TH1F *hCDVar = new TH1F("hCDVar", "one-pass float minus two-pass double;#Deltavar [mm^{2}];clusters",
                            200, -0.2, 0.2);
    TH2F *hCSigNS = new TH2F("hCSigNS", "charge width vs cluster size;nStrips;sigma [mm]",
                             11, -0.5, 10.5, 120, 0, 6);
    TH2F *hCLevNS = new TH2F("hCLevNS", "lever arm vs cluster size;nStrips;mm per ADC",
                             11, -0.5, 10.5, 200, 0, 0.02);

    // per-nStrips accumulators, index 0..6 with 6 = "6 or more". CINT dislikes
    // local std::vector here, so fixed arrays.
    const int kNB = 7;
    double aN[7], aQ[7], aW[7], aWW[7], aLev[7], aDAbs[7], aDMax[7];
    double aNeg[7], aFloor[7], aDSig[7], aDSigMax[7], aDSig1[7];
    for (int iz = 0; iz < kNB; iz++) {
        aN[iz] = 0; aQ[iz] = 0; aW[iz] = 0; aWW[iz] = 0; aLev[iz] = 0;
        aDAbs[iz] = 0; aDMax[iz] = 0; aNeg[iz] = 0; aFloor[iz] = 0;
        aDSig[iz] = 0; aDSigMax[iz] = 0; aDSig1[iz] = 0;
    }

    const double kPitchCS = 3.2;
    const double kFloorCS = 3.2 / sqrt(12.0);   // 0.9238 mm, the kSigmaMin in the maker

    size_t nEntries = muDstChain.GetEntries();
    if (nEntries > nEvents && nEvents > 0) nEntries = nEvents;

    long nClu = 0;
    int  nEvtSeen = 0;
    double maxMakerDev = 0;   // max | clu->sigma() - two-pass value | over all clusters
    for (size_t iev = 0; iev < nEntries; iev++) {
        chain->Clear();
        if (kStOK != chain->Make()) { printf("event %d: Make() non-OK, stopping\n", (int)iev); break; }
        nEvtSeen++;

        StEvent *event = (StEvent *)chain->GetInputDS("StEvent");
        if (!event || !event->fttCollection()) continue;

        StSPtrVecFttCluster &clus = event->fttCollection()->clusters();
        for (size_t ic = 0; ic < clus.size(); ic++) {
            StFttCluster *clu = clus[ic];
            if (!clu) continue;
            StPtrVecFttRawHit &rh = clu->rawHits();
            int ns = rh.size();
            if (ns < 1) continue;

            // first pass, in double
            double q0 = 0, q1 = 0, q2 = 0;
            float f0 = 0, f1 = 0, f2 = 0;    // and the same in float, as the maker does it
            int nUsed = 0;
            for (int ih = 0; ih < ns; ih++) {
                StFttRawHit *h = rh[ih];
                if (!h) continue;
                double xx = h->stripCenter();
                if (xx < 0) continue;        // unmapped strip: charge but no position
                double qq = h->adc();
                nUsed++;
                q0 += qq;  q1 += qq * xx;  q2 += qq * xx * xx;
                f0 += (float)qq;
                f1 += (float)(qq * xx);
                f2 += (float)(qq * xx * xx);
            }
            if (nUsed < 1 || q0 <= 0) continue;

            double xbar = q1 / q0;
            double varOneD = (q2 - q1 * q1 / q0) / q0;
            float  varOneF = (f2 - f1 * f1 / f0) / f0;

            // second pass: the two-pass variance, and Barak's unweighted S2
            double s2w = 0, s2u = 0;
            for (int ig = 0; ig < ns; ig++) {
                StFttRawHit *g = rh[ig];
                if (!g) continue;
                double xg = g->stripCenter();
                if (xg < 0) continue;
                double dx = xg - xbar;
                s2w += ((double)g->adc()) * dx * dx;
                s2u += dx * dx;
            }
            double varTwo = s2w / q0;
            double width  = sqrt(varTwo > 0 ? varTwo : 0);
            double lever  = sqrt(s2u) / q0;      // mm per ADC channel of noise

            int ib = nUsed > 6 ? 6 : nUsed;
            if (ib < 1) ib = 1;
            aN[ib]   += 1;
            aQ[ib]   += q0;
            aW[ib]   += width;
            aWW[ib]  += width * width;
            aLev[ib] += lever;
            double dv = (double)varOneF - varTwo;
            aDAbs[ib] += fabs(dv);
            if (fabs(dv) > aDMax[ib]) aDMax[ib] = fabs(dv);
            if (varOneF < 0) aNeg[ib] += 1;
            if (width < kFloorCS) aFloor[ib] += 1;

            // what the cluster actually ends up carrying, both ways, floor included:
            // this is the only part of the cancellation that reaches the track fit
            double sigF = sqrt(varOneF < 0 ? 0 : (double)varOneF);
            if (sigF < kFloorCS) sigF = kFloorCS;
            double sigD = width < kFloorCS ? kFloorCS : width;
            // and what the MAKER stored, which is the end-to-end check on it
            double dm = fabs(clu->sigma() - sigD);
            if (dm > maxMakerDev) { maxMakerDev = dm; }
            double ds = fabs(sigF - sigD);
            aDSig[ib] += ds;
            if (ds > aDSigMax[ib]) aDSigMax[ib] = ds;
            if (ds > 0.01 * sigD) aDSig1[ib] += 1;

            hCNS->Fill(nUsed);
            hCSig->Fill(clu->sigma());
            hCLev->Fill(lever);
            hCQ->Fill(q0);
            hCDVar->Fill(dv);
            hCSigNS->Fill(nUsed, clu->sigma());
            hCLevNS->Fill(nUsed, lever);
            nClu++;
        }
    }

    printf("\nfttClusterSigma: %d events, %ld clusters, pitch %.2f mm, floor %.4f mm\n",
           nEvtSeen, nClu, kPitchCS, kFloorCS);
    printf("\n  nStrips      N   frac    <Q>   <width>   <lever>      sigma(xbar) for sigma_n =      "
           " |dvar| mean    max   var<0\n");
    printf("                      [%%]  [ADC]     [mm]  [mm/ADC]    1      5     20 ADC [mm]        "
           "   [mm^2]   [mm^2]    [%%]\n");
    double tot = 0;
    for (int ja = 1; ja < kNB; ja++) tot += aN[ja];
    if (tot < 1) tot = 1;
    for (int jb = 1; jb < kNB; jb++) {
        if (aN[jb] < 1) continue;
        double nn = aN[jb];
        double lv = aLev[jb] / nn;
        printf("  %s%d   %8.0f  %5.1f %6.1f  %7.4f  %8.6f  %5.3f  %5.3f  %5.3f        "
               "%8.5f %8.5f  %5.1f\n",
               jb == 6 ? ">=" : "  ", jb, nn, 100.0 * nn / tot, aQ[jb] / nn, aW[jb] / nn, lv,
               1.0 * lv, 5.0 * lv, 20.0 * lv,
               aDAbs[jb] / nn, aDMax[jb], 100.0 * aNeg[jb] / nn);
    }
    printf("\n  stored sigma, float one-pass vs double two-pass, WITH the pitch/sqrt12 floor:\n");
    printf("  nStrips    <|dsigma|>    max |dsigma|    frac over 1%%   at the floor\n");
    printf("                  [mm]            [mm]             [%%]            [%%]\n");
    double floored = 0;
    for (int jc = 1; jc < kNB; jc++) {
        if (aN[jc] < 1) continue;
        floored += aFloor[jc];
        printf("  %s%d      %9.5f       %9.5f       %9.2f      %9.1f\n",
               jc == 6 ? ">=" : "  ", jc, aDSig[jc] / aN[jc], aDSigMax[jc],
               100.0 * aDSig1[jc] / aN[jc], 100.0 * aFloor[jc] / aN[jc]);
    }
    printf("  clusters whose charge width is below the floor: %.1f%% of all\n", 100.0 * floored / tot);

    printf("\n  max | sigma() as the maker stored it - two-pass double + floor | = %.6f mm\n", maxMakerDev);

    printf("\n  width   = charge-weighted rms of the strip positions, two-pass in double\n");
    printf("  lever   = sqrt( SUM (x_i-xbar)^2 ) / Q, so sigma(xbar) = sigma_n * lever\n");
    printf("  |dvar|  = | one-pass float variance - two-pass double variance |\n");
    printf("  var<0   = fraction where the one-pass float variance came out negative\n");

    fout->Write();
    fout->Close();
    printf("\nfttClusterSigma: wrote %s\n", outRoot);
}

void loadLibsCS() {
    gSystem->Load("libStarClassLibrary.so");
    gSystem->Load("libStarRoot.so");
    gROOT->LoadMacro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    loadSharedLibraries();
    gSystem->Load("StarMagField");       gSystem->Load("StMagF");
    gSystem->Load("StDetectorDbMaker");  gSystem->Load("StTpcDb");
    gSystem->Load("StDaqLib");           gSystem->Load("StDbBroker");
    gSystem->Load("StDbUtilities");      gSystem->Load("St_db_Maker");
    gSystem->Load("StEvent");            gSystem->Load("StEventMaker");
    gSystem->Load("St_base.so");         gSystem->Load("StUtilities.so");
    gSystem->Load("libPhysics.so");      gSystem->Load("StarClassLibrary");
    gSystem->Load("StStrangeMuDstMaker");gSystem->Load("StMuDSTMaker");
    gSystem->Load("StFttDbMaker");       gSystem->Load("StFttHitCalibMaker");
    gSystem->Load("StFttClusterMaker");  gSystem->Load("StStarLogger.so");
}
