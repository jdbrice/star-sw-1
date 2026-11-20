// fttAdcNoise.C -- is the per-strip ADC noise sigma_n visible in the data?
//
// sigma_n is what the noise-propagation uncertainty of a cluster centroid is
// proportional to (see script/fttClusterSigma.C), and the VMM zero-suppresses,
// so the question is whether anything below the hardware threshold reaches us.
// Three things to look at, all from the raw hits of one production MuDst:
//
//  1. the low edge of the inclusive ADC spectrum. A sharp turn-on IS the
//     threshold, and then sigma_n is only bounded, not measured: a VMM
//     threshold set at N sigma gives sigma_n = ADC_thr / N. A spectrum that
//     runs smoothly down to zero instead means sub-threshold channels are
//     being read out (VMM neighbour logic), and the width of that low
//     population is sigma_n directly.
//
//  2. the same per VMM, since the threshold is a per-channel DAC setting: the
//     spread of the turn-on across VMMs says how uniform it is.
//
//  3. the ADC of the SMALLEST strip in a multi-strip cluster against the
//     inclusive spectrum. Cluster tails are where a sub-threshold neighbour
//     read would show up first: if the minimum-strip spectrum extends below
//     the inclusive turn-on, neighbour logic is on.
//
//   root4star -l -b -q 'script/fttAdcNoise.C("file.MuDst.root", 200, "ftt_adc_noise.root")'
void loadLibsAN();

// quantile of a TH1, by hand so ROOT 5 needs no TH1::GetQuantiles call
double fttAdcQuant(TH1F *h, double frac) {
    double tt = h->Integral();
    if (tt <= 0) return -1;
    double rr = 0;
    for (int ib = 1; ib <= h->GetNbinsX(); ib++) {
        rr += h->GetBinContent(ib);
        if (rr / tt >= frac) return h->GetBinCenter(ib);
    }
    return -1;
}

void fttAdcNoise(const Char_t *fileList = "st_physics.MuDst.root",
                 size_t nEvents = 200, const char *outRoot = "ftt_adc_noise.root")
{
    loadLibsAN();

    StChain *chain = new StChain("StChain");
    StMuDstMaker *muDstMaker = new StMuDstMaker(0, 0, "", fileList, "MuDst.root", 1);
    TChain &muDstChain = *muDstMaker.chain();
    printf("fttAdcNoise: %d events in tree\n", muDstChain.GetEntries());

    St_db_Maker *dbMk = new St_db_Maker("db", "MySQL:StarDb", "$STAR/StarDb", "StarDb");
    StMuDst2StEventMaker *mu2ev = new StMuDst2StEventMaker();

    StFttDbMaker *fttDbMk = new StFttDbMaker();
    chain->AddMaker(fttDbMk);
    StFttHitCalibMaker *ftthcm = new StFttHitCalibMaker();
    StFttClusterMaker *fttclu = new StFttClusterMaker();
    fttclu->SetTimeCut(2, -40, 100);   // production config

    Int_t iInit = chain->Init();
    if (iInit) chain->Fatal(iInit, "on init");

    TFile *fout = new TFile(outRoot, "RECREATE");
    TH1F *hAAll  = new TH1F("hAAll",  "all FTT raw hits;ADC;hits", 1024, -0.5, 1023.5);
    TH1F *hALow  = new TH1F("hALow",  "all FTT raw hits, low end;ADC;hits", 120, -0.5, 119.5);
    TH1F *hAMin  = new TH1F("hAMin",  "smallest strip of a multi-strip cluster;ADC;clusters",
                            120, -0.5, 119.5);
    TH1F *hAMax  = new TH1F("hAMax",  "largest strip of a cluster;ADC;clusters", 1024, -0.5, 1023.5);
    TH1F *hA1    = new TH1F("hA1",    "single-strip clusters;ADC;clusters", 120, -0.5, 119.5);
    TH1F *hATurn = new TH1F("hATurn", "per-VMM 1st-percentile ADC;ADC;VMMs", 120, -0.5, 119.5);
    // full ADC range on these two: a 120-bin axis would drop everything above 119
    // into the overflow and make GetMean()/Integral() a truncated-range answer
    TH1F *hAOut  = new TH1F("hAOut",  "hits far off the time peak;ADC;hits", 1024, -0.5, 1023.5);
    TH1F *hAIn   = new TH1F("hAIn",   "hits on the time peak;ADC;hits", 1024, -0.5, 1023.5);
    TH1F *hTime  = new TH1F("hTime",  "calibrated hit time;time;hits", 1000, -4500, 500);

    // per-VMM ADC spectrum, as a TH2 rather than a local array: CINT is unreliable
    // with large static arrays, and a TH2 gives the per-slice quantile for free.
    const int kNV = 2048;       // slot = rdo*256 + feb*16 + vmm, generous
    const int kNA = 120;
    TH2F *hVmmAdc = new TH2F("hVmmAdc", "ADC per VMM;slot = rdo*256+feb*16+vmm;ADC",
                             kNV, -0.5, kNV - 0.5, kNA, -0.5, kNA - 0.5);

    size_t nEntries = muDstChain.GetEntries();
    if (nEntries > nEvents && nEvents > 0) nEntries = nEvents;

    long nRaw = 0, nClu = 0;
    int  nEvtSeen = 0;
    int  adcMin = 99999;
    for (size_t iev = 0; iev < nEntries; iev++) {
        chain->Clear();
        if (kStOK != chain->Make()) { printf("event %d: Make() non-OK, stopping\n", (int)iev); break; }
        nEvtSeen++;

        StEvent *event = (StEvent *)chain->GetInputDS("StEvent");
        if (!event || !event->fttCollection()) continue;

        StSPtrVecFttRawHit &raw = event->fttCollection()->rawHits();
        for (size_t ir = 0; ir < raw.size(); ir++) {
            StFttRawHit *h = raw[ir];
            if (!h) continue;
            int a = h->adc();
            hAAll->Fill(a);
            hALow->Fill(a);
            if (a < adcMin) adcMin = a;
            // time() is the calibrated BCID delta; the physics peak is near 0 and
            // the production cut keeps -40..100. Anything well outside that window
            // is not from this crossing.
            int t = h->time();
            hTime->Fill(t);
            if (t > -4000) {                      // -4097 means not calibrated
                if (t > -40 && t < 100) hAIn->Fill(a);
                else                    hAOut->Fill(a);
            }
            int slot = ((int)h->rdo()) * 256 + ((int)h->feb()) * 16 + (int)h->vmm();
            if (slot >= 0 && slot < kNV && a >= 0 && a < kNA) hVmmAdc->Fill(slot, a);
            nRaw++;
        }

        StSPtrVecFttCluster &clus = event->fttCollection()->clusters();
        for (size_t ic = 0; ic < clus.size(); ic++) {
            StFttCluster *clu = clus[ic];
            if (!clu) continue;
            StPtrVecFttRawHit &rh = clu->rawHits();
            int ns = rh.size();
            if (ns < 1) continue;
            int amin = 99999, amax = -1;
            for (int ih = 0; ih < ns; ih++) {
                if (!rh[ih]) continue;
                int a = rh[ih]->adc();
                if (a < amin) amin = a;
                if (a > amax) amax = a;
            }
            if (amax >= 0) hAMax->Fill(amax);
            if (ns == 1) hA1->Fill(amax);
            else if (amin < 99999) hAMin->Fill(amin);
            nClu++;
        }
    }

    // per-VMM turn-on: the ADC below which 1% of that VMM's hits sit
    int nVmm = 0;
    double tSum = 0, tSum2 = 0;
    int tLo = 9999, tHi = -1;
    for (int jv = 1; jv <= kNV; jv++) {
        double nv = 0;
        for (int ka = 1; ka <= kNA; ka++) nv += hVmmAdc->GetBinContent(jv, ka);
        if (nv < 200) continue;                  // need statistics for a percentile
        double want = nv / 100.0;
        double acc = 0;
        int q1 = -1;
        for (int kb = 1; kb <= kNA; kb++) {
            acc += hVmmAdc->GetBinContent(jv, kb);
            if (acc >= want) { q1 = (int)hVmmAdc->GetYaxis()->GetBinCenter(kb); break; }
        }
        if (q1 < 0) continue;
        hATurn->Fill(q1);
        nVmm++;
        tSum += q1; tSum2 += (double)q1 * q1;
        if (q1 < tLo) tLo = q1;
        if (q1 > tHi) tHi = q1;
    }

    printf("\nfttAdcNoise: %d events, %ld raw hits, %ld clusters\n", nEvtSeen, nRaw, nClu);
    printf("  lowest ADC seen anywhere            : %d\n", adcMin);
    // quantiles of the inclusive spectrum, done by hand so ROOT 5 is happy
    double tot = hAAll->Integral();
    double run = 0;
    double q01 = -1, q05 = -1, q50 = -1;
    for (int jb = 1; jb <= hAAll->GetNbinsX(); jb++) {
        run += hAAll->GetBinContent(jb);
        double f = run / tot;
        if (q01 < 0 && f >= 0.01) q01 = hAAll->GetBinCenter(jb);
        if (q05 < 0 && f >= 0.05) q05 = hAAll->GetBinCenter(jb);
        if (q50 < 0 && f >= 0.50) q50 = hAAll->GetBinCenter(jb);
    }
    printf("  inclusive ADC quantiles             : 1%% %.0f, 5%% %.0f, 50%% %.0f, mean %.1f\n",
           q01, q05, q50, hAAll->GetMean());
    printf("  smallest strip of a multi-strip clu : mean %.1f, lowest bin with entries %.0f\n",
           hAMin->GetMean(), hAMin->GetBinCenter(hAMin->FindFirstBinAbove(0)));
    printf("  single-strip clusters               : mean %.1f, lowest bin with entries %.0f\n",
           hA1->GetMean(), hA1->GetBinCenter(hA1->FindFirstBinAbove(0)));
    printf("  hits with no calibrated time        : %.0f of %ld\n",
           hTime->Integral(1, hTime->FindBin(-4000.)), nRaw);
    printf("  on the time peak  (-40 < t < 100)   : %.0f hits, mean ADC %.1f, 1%% below %.0f\n",
           hAIn->Integral(), hAIn->GetMean(), fttAdcQuant(hAIn, 0.01));
    printf("  off the time peak                   : %.0f hits, mean ADC %.1f, 1%% below %.0f\n",
           hAOut->Integral(), hAOut->GetMean(), fttAdcQuant(hAOut, 0.01));
    if (nVmm > 0) {
        double tm = tSum / nVmm;
        double tr = sqrt(tSum2 / nVmm - tm * tm);
        printf("  per-VMM 1%%-quantile ADC             : %d VMMs, mean %.1f, rms %.1f, range %d..%d\n",
               nVmm, tm, tr, tLo, tHi);
    }

    fout->Write();
    fout->Close();
    printf("\nfttAdcNoise: wrote %s\n", outRoot);
}

void loadLibsAN() {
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
