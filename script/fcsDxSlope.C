// fcsDxSlope.C -- the slope of dx = fcsX - trkX against fcsX, for the C5 A/B.
//
//   root4star -l -b -q 'script/fcsDxSlope.C("pico.root","out.root")'
//
// WHY THIS NUMBER. An FCS cluster's position is reported at shower max
// (getStarXYZfromColumnRow defaults to FcsZ = getShowerMaxZ()). If the track is
// projected to the detector FRONT FACE instead, the two live on planes d apart
// in z, and for a track from the vertex x grows with z, so
//
//     dx = fcsX - trkX = fcsX * d/(z_front + d)
//
// i.e. a SLOPE, not an offset. With d = 15 cm and z_front = 710.16 cm that is
// +2.07% for ECAL; d = 25, z_front = 782.63 gives +3.10% for HCAL. Projecting
// to shower max should drive it to ~0.
//
// Pairing follows script/picoMatch.C exactly: same-side (fcsX*trkX>0), |dy|<25,
// cluster xyz from getStarXYZfromColumnRow, track from ecal/hcalProjection().
// Default trackType 2 = Primary, where sigma_track << sigma_pos.
void fcsDxSlope(const char *picoFile, const char *outName,
                int trackType = 2, double dCut = 25.0, long maxEv = 0)
{
   gSystem->Load("libStarClassLibrary.so");
   gSystem->Load("libStarRoot.so");
   gROOT->LoadMacro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
   loadSharedLibraries();
   gSystem->Load("StDbBroker");  gSystem->Load("StDbUtilities");
   gSystem->Load("St_db_Maker"); gSystem->Load("libStDb_Tables.so");
   gSystem->Load("StFcsDbMaker");
   gSystem->Load("libStPicoEvent");

   StChain *chainDx = new StChain("chainDx");
   St_db_Maker *dbMkDx = new St_db_Maker("db","MySQL:StarDb","$STAR/StarDb","StarDb");
   new StFcsDbMaker();

   StPicoDstReader *rdrDx = new StPicoDstReader((char *)picoFile);
   rdrDx->Init();
   rdrDx->SetStatus("*",1);
   long nEvDx = rdrDx->chain()->GetEntries();
   printf("fcsDxSlope: %ld events in %s\n", nEvDx, picoFile);
   if (maxEv > 0 && nEvDx > maxEv) nEvDx = maxEv;

   chainDx->Init();

   TFile *fOutDx = new TFile(outName,"RECREATE");
   // ehp 0 = Ecal, 1 = Hcal
   TH2F *hXdx[2]; TProfile *pXdx[2];
   for (int ie = 0; ie < 2; ie++) {
      hXdx[ie] = new TH2F(Form("xdx_%s", ie==0?"Ecal":"Hcal"),
                          Form("dx vs fcsX %s; fcsX [cm]; dx = fcsX-trkX [cm]", ie==0?"Ecal":"Hcal"),
                          60,-150,150, 200,-100,100);
      pXdx[ie] = new TProfile(Form("pxdx_%s", ie==0?"Ecal":"Hcal"),
                              Form("<dx> vs fcsX %s; fcsX [cm]; <dx> [cm]", ie==0?"Ecal":"Hcal"),
                              60,-150,150, -40,40);
   }

   int didRunDx = 0;
   StFcsDb *fcsDbDx = 0;   // fetched once, after InitRun -- NOT per event
   long nPairDx = 0;
   for (long ievDx = 0; ievDx < nEvDx; ievDx++) {
      if (!rdrDx->readPicoEvent(ievDx)) continue;
      StPicoDst *dstDx = rdrDx->picoDst();
      StPicoEvent *evDx = dstDx->event();
      if (!evDx) continue;
      if (!didRunDx) {            // same as fwd_afterburner_db.C: date/time from the event
         unsigned int tmDx = evDx->time();
         TDatime dtDx(tmDx);
         dbMkDx->SetDateTime(dtDx.GetDate(), dtDx.GetTime());
         chainDx->InitRun(evDx->runId());
         printf("fcsDxSlope: run %d, DB date/time %d %06d\n",
                evDx->runId(), dtDx.GetDate(), dtDx.GetTime());
         fcsDbDx = (StFcsDb *) chainDx->GetDataSet("fcsDb");
         if (!fcsDbDx) { printf("fcsDxSlope: no fcsDb dataset -- stopping\n"); break; }
         didRunDx = 1;
      }
      int nCluDx = dstDx->numberOfFcsClusters();
      int nTrkDx = dstDx->numberOfFwdTracks();
      for (int icDx = 0; icDx < nCluDx; icDx++) {
         StPicoFcsCluster *cDx = dstDx->fcsCluster(icDx);
         int detDx = cDx->detectorId();
         int ehpDx = fcsDbDx->ecalHcalPres(detDx);
         if (ehpDx != 0 && ehpDx != 1) continue;
         StThreeVectorD xyzDx = fcsDbDx->getStarXYZfromColumnRow(detDx, cDx->x(), cDx->y());
         double fcsxDx = xyzDx.x(), fcsyDx = xyzDx.y();
         for (int itDx = 0; itDx < nTrkDx; itDx++) {
            StPicoFwdTrack *trkDx = dstDx->fwdTrack(itDx);
            if (trkDx->trackType() != trackType) continue;
            if (!trkDx->didFitConvergeFully()) continue;
            TVector3 prjDx = (ehpDx == 0) ? trkDx->ecalProjection() : trkDx->hcalProjection();
            double trkxDx = prjDx.X(), trkyDx = prjDx.Y();
            if (trkxDx == 0 && trkyDx == 0) continue;
            if (fcsxDx * trkxDx <= 0) continue;              // same side
            double ddxDx = fcsxDx - trkxDx;
            double ddyDx = fcsyDx - trkyDx;
            if (fabs(ddyDx) >= dCut) continue;
            hXdx[ehpDx]->Fill(fcsxDx, ddxDx);
            pXdx[ehpDx]->Fill(fcsxDx, ddxDx);
            nPairDx++;
         }
      }
   }
   printf("fcsDxSlope: %ld cluster-track pairs\n", nPairDx);

   for (int ieDx = 0; ieDx < 2; ieDx++) {
      const char *nmDx = (ieDx==0) ? "Ecal" : "Hcal";
      if (pXdx[ieDx]->GetEntries() < 50) { printf("%s: too few pairs\n", nmDx); continue; }
      TF1 *fDx = new TF1(Form("f_%s",nmDx),"pol1",-140,140);
      pXdx[ieDx]->Fit(fDx,"QR");
      double pr = (ieDx==0) ? 15.0/725.16 : 25.0/807.63;
      printf("%s: entries %8.0f  intercept %8.4f +- %6.4f cm   SLOPE %9.5f +- %7.5f  (= %6.3f%%)  predicted %6.3f%%\n",
             nmDx, pXdx[ieDx]->GetEntries(),
             fDx->GetParameter(0), fDx->GetParError(0),
             fDx->GetParameter(1), fDx->GetParError(1),
             100.0*fDx->GetParameter(1), 100.0*pr);
   }
   fOutDx->Write();
   fOutDx->Close();
}
