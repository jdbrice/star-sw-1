/***************************************************************************
 *
 * StFstSlowSimMaker.cxx
 *
 * See header file for scope and known limitations.
 * Adapted from StRoot/StIstSimMaker/StIstSlowSimMaker.cxx.
 *
 ****************************************************************************/

#include "StFstSlowSimMaker.h"

#include "StMessMgr.h"
#include "TDataSetIter.h"
#include "TObjectSet.h"
#include "TF1.h"
#include "TRandom3.h"
#include "TMath.h"
#include "TGeoMatrix.h"

#include "tables/St_g2t_fts_hit_Table.h"
#include "tables/St_g2t_track_Table.h"
#include "tables/St_fstMapping_Table.h"
#include "tables/St_fstControl_Table.h"

#include "StFstDbMaker/StFstDb.h"
#include "StFstUtil/StFstCollection.h"
#include "StFstUtil/StFstRawHitCollection.h"
#include "StEvent/StFstRawHit.h"
#include "StEvent/StFstConsts.h"

ClassImp(StFstSlowSimMaker)

//______________________________________________________________________________
StFstSlowSimMaker::StFstSlowSimMaker(const char *name)
   : StMaker(name),
     mFstDb(0), mFstCollectionPtr(0), fAdc(0), mRndGen(0),
     mDefaultTimeBin(4), mCurrentTimeBinNum(kFstNumTimeBins),
     mHitEff(1.0), mAdcPerGev(0.), mStripSource(kStripFromConsts),
     mNHitsSeen(0), mNHitsUsed(0), mNHitsBadGeo(0), mNModuleMismatch(0), mNSensorMismatch(0),
     mNOuterHits(0)
{
   mMappingGeomVec.resize(kFstNumElecIds, -1);

   for (int i = 0; i < 12; i++) mSectorToModule[i] = -1;

   // Landau used only for the relative weight of each ADC time bin, same shape
   // as StIstSlowSimMaker. Not an FST measurement.
   fAdc = new TF1("fAdcFstSlowSim", "landau", 0, kFstNumTimeBins);
   fAdc->SetParameters(1.14288, 3.8, 1.168);

   // Silicon dE/dx 3.87 MeV/cm over a 300 um sensor, MIP = 441 ADC counts
   // (IST numbers -- FST needs its own calibration).
   const Double_t sidEdx          = 3.87;   // MeV/cm
   const Double_t sensorThickness = 0.03;   // cm
   const Double_t mip             = 441.0;  // ADC counts for a MIP
   mAdcPerGev = mip / (sidEdx * 1e-3 * sensorThickness);
}

//______________________________________________________________________________
StFstSlowSimMaker::~StFstSlowSimMaker()
{
   if (fAdc) { delete fAdc; fAdc = 0; }
}

//______________________________________________________________________________
Int_t StFstSlowSimMaker::Init()
{
   LOG_INFO << "StFstSlowSimMaker::Init()" << endm;

   // This is the whole point of the maker: StFstRawHitMaker::Make() looks for
   // exactly this dataset name (StFstRawHitMaker.cxx:195).
   mFstCollectionPtr = new StFstCollection();

   if (!mFstCollectionPtr) {
      LOG_ERROR << "StFstSlowSimMaker::Init() - failed to construct StFstCollection" << endm;
      return kStErr;
   }

   ToWhiteConst("fstRawAdcSimu", mFstCollectionPtr);

   return kStOk;
}

//______________________________________________________________________________
Int_t StFstSlowSimMaker::InitRun(Int_t runnumber)
{
   LOG_INFO << "StFstSlowSimMaker::InitRun() " << runnumber << endm;

   Int_t ierr = kStOk;

   // NOTE: StFstDb inherits StObject, not TDataSet, so ToWhiteConst wraps it --
   // GetDataSet() returns the wrapper and a direct cast silently yields garbage.
   // Go through GetObject(). (Same trap as script/dumpFstMapping.C.)
   TObjectSet *fstDbDataSet = (TObjectSet *) GetDataSet("fst_db");

   if (!fstDbDataSet) {
      LOG_ERROR << "StFstSlowSimMaker::InitRun() - no 'fst_db' dataset. "
                << "Is StFstDbMaker in the chain, before this maker?" << endm;
      return kStErr;
   }

   mFstDb = (StFstDb *) fstDbDataSet->GetObject();

   if (!mFstDb) {
      LOG_ERROR << "StFstSlowSimMaker::InitRun() - 'fst_db' holds no StFstDb" << endm;
      return kStErr;
   }

   // ---- control table: number of ADC time bins -----------------------------
   const fstControl_st *fstControlTable = mFstDb->getControl();

   if (!fstControlTable) {
      LOG_WARN << "StFstSlowSimMaker::InitRun() - no FST control table, "
               << "using defaults (" << (int) kFstNumTimeBins << " time bins)" << endm;
   }
   else {
      mDefaultTimeBin    = fstControlTable[0].kFstDefaultTimeBin;
      mCurrentTimeBinNum = fstControlTable[0].kFstCurrentTimeBinNum;
   }

   if (mCurrentTimeBinNum < 1 || mCurrentTimeBinNum > kFstNumTimeBins) {
      LOG_ERROR << "StFstSlowSimMaker::InitRun() - fstControl.kFstCurrentTimeBinNum is "
                << (int) mCurrentTimeBinNum << ", outside 1.." << (int) kFstNumTimeBins
                << " -- fix the database entry" << endm;
      return kStErr;
   }

   // kFstDefaultTimeBin names which bin the pulse peaks in. This maker used to
   // read it and then ignore it, hardcoding the peak as mCurrentTimeBinNum/2
   // where the waveform is built; that matched the database only by coincidence
   // of the two rows that exist (9 bins with default 4, 3 bins with default 1,
   // and 9/2 == 4, 3/2 == 1). The field is used now.
   //
   // A peak at or past the last bin is not a configuration this maker can
   // simulate -- the pulse maximum would fall outside the waveform it builds --
   // so it is an invalid row rather than something to work around.
   if (mDefaultTimeBin >= mCurrentTimeBinNum) {
      LOG_ERROR << "StFstSlowSimMaker::InitRun() - fstControl.kFstDefaultTimeBin is "
                << (int) mDefaultTimeBin << ", not inside the " << (int) mCurrentTimeBinNum
                << " bins kFstCurrentTimeBinNum declares -- fix the database entry" << endm;
      return kStErr;
   }

   // ---- mapping table: invert elecId -> geoId ------------------------------
   // Inheriting the real electronics<->geometry relation from the DB is what
   // makes the sensor/phiStrip pairing (sensor 1 <- phiStrip 0-63,
   // sensor 2 <- 64-127) come out automatically instead of being assumed.
   const fstMapping_st *gM = mFstDb->getMapping();

   if (!gM) {
      LOG_ERROR << "StFstSlowSimMaker::InitRun() - FST mapping table is null" << endm;
      return kStErr;
   }

   for (Int_t i = 0; i < kFstNumElecIds; i++) mMappingGeomVec[i] = -1;

   Int_t nBadMap = 0;

   for (Int_t elecId = 0; elecId < kFstNumElecIds; elecId++) {
      Int_t geoId = (Int_t) gM[0].mapping[elecId];   // FST ids are 0-based

      if (geoId < 0 || geoId >= kFstNumElecIds) { nBadMap++; continue; }

      mMappingGeomVec[geoId] = elecId;
   }

   if (nBadMap)
      LOG_WARN << "StFstSlowSimMaker::InitRun() - " << nBadMap
               << " entries of fstMapping out of range" << endm;

   // ---- sector (phi/30deg) -> moduleIdx ------------------------------------
   // Built from kFstphiStart/kFstphiStop so we never depend on the GEANT
   // volume_id wedge numbering, which is not the reco wedge numbering.
   // NOT StFstDb::moduleFromSector(), which is the same loop: that one is
   // private today, and making it public collides with the open PR #41. Once
   // #41 lands this block is three lines.
   for (Int_t m = 0; m < 12; m++) {
      Int_t a   = (Int_t) kFstphiStart[m];
      Int_t b   = (Int_t) kFstphiStop[m];
      Int_t sec = (a < b) ? a : b;
      sec %= 12;

      if (sec < 0 || sec > 11) {
         LOG_ERROR << "StFstSlowSimMaker::InitRun() - bad sector " << sec
                   << " for module " << m + 1 << endm;
         ierr = kStErr;
         continue;
      }

      if (mSectorToModule[sec] > 0)
         LOG_WARN << "StFstSlowSimMaker::InitRun() - sector " << sec
                  << " claimed twice (modules " << mSectorToModule[sec]
                  << " and " << m + 1 << ")" << endm;

      mSectorToModule[sec] = m + 1;
   }

   for (Int_t s = 0; s < 12; s++) {
      if (mSectorToModule[s] < 0) {
         LOG_ERROR << "StFstSlowSimMaker::InitRun() - sector " << s << " has no module" << endm;
         ierr = kStErr;
      }
   }

   mRndGen = (TRandom3 *) gRandom;

   if (mStripSource == kStripFromTGeo) {
      LOG_WARN << "StFstSlowSimMaker::InitRun() - kStripFromTGeo is not implemented yet, "
               << "falling back to kStripFromConsts (see header, KNOWN LIMITATION)" << endm;
      mStripSource = kStripFromConsts;
   }

   LOG_INFO << "StFstSlowSimMaker::InitRun() - " << (int) mCurrentTimeBinNum
            << " time bins, peak at bin " << (int) mDefaultTimeBin
            << ", hit efficiency " << mHitEff
            << ", " << mAdcPerGev << " ADC/GeV" << endm;

   return ierr;
}

//______________________________________________________________________________
Int_t StFstSlowSimMaker::Make()
{
   if (!mFstCollectionPtr) {
      LOG_ERROR << "StFstSlowSimMaker::Make() - no output collection" << endm;
      return kStErr;
   }

   mFstCollectionPtr->setNumTimeBins(mCurrentTimeBinNum);

   // FST GEANT hits live in the g2t table, NOT in StMcEvent -- there is no
   // StMcFstHit. (This is the main structural difference from IST, whose slow
   // sim reads mcEvent->istHitCollection().) Same dataset name the fast sim
   // uses, StFstFastSimMaker.cxx:167.
   St_g2t_fts_hit *hitTable = static_cast<St_g2t_fts_hit *>(GetDataSet("g2t_fsi_hit"));

   if (!hitTable) {
      LOG_INFO << "StFstSlowSimMaker::Make() - no g2t_fsi_hit table" << endm;
      return kStWarn;
   }

   const Int_t nHits = hitTable->GetNRows();

   if (nHits <= 0) {
      LOG_INFO << "StFstSlowSimMaker::Make() - g2t_fsi_hit table is empty" << endm;
      return kStWarn;
   }

   St_g2t_track *trkTable = static_cast<St_g2t_track *>(GetDataSet("g2t_track"));

   Int_t nUsed = 0, nBadGeo = 0;

   for (Int_t i = 0; i < nHits; i++) {

      const g2t_fts_hit_st *hit = (const g2t_fts_hit_st *) hitTable->At(i);

      if (!hit) continue;

      // volume_id encoding, cf. StFstFastSimMaker.cxx:203-206.
      //
      // CAREFUL: the FST disks are numbered 4, 5, 6 in the GEANT volume_id --
      // matching FSTD_4/5/6 in the TGeo tree (HALL/CAVE_1/FSTM_1/FSTD_n/FSTW_m/
      // FTUS_k) -- NOT 1, 2, 3. StFstFastSimMaker keeps that convention and
      // indexes its RMIN/RMAX[6] arrays with disk-1 = 3,4,5. Here we convert to
      // the reco disk numbering 1-3 that StFstHitMaker and StFstConsts use.
      //
      // The wedge and sensor digits are deliberately NOT used: they are the
      // GEANT numbering, which is not the reco wedge numbering, and getting
      // that wrong is one of the classic FST failure modes. Both are derived
      // from the hit position instead, in getStripsFromConsts().
      const Int_t volume_id = hit->volume_id;

      // StFstDb owns the volume_id digits: it checks the disk digit is 4-6 and
      // returns the 1-3 numbering StFstConsts uses, which is what this maker
      // wants. Same guard, same arithmetic, one owner.
      const Int_t disk = mFstDb->getDiskFromG2TVolumeId(volume_id);

      if (disk < 1) continue;                     // not an FST disk

      mNHitsSeen++;

      if (mHitEff < 1.0 && mRndGen && mRndGen->Rndm() > mHitEff) continue;

      Int_t wedge = -1, sensor = -1, rStrip = -1, phiStrip = -1;

      // Both digits come from StFstDb, which owns the volume_id layout.
      // g2t_fst_volume_id normalises the wedge digit to the phi sector for
      // BOTH FSTM layouts, so this no longer has to know which one built the
      // geometry -- which is what the hardcoded table here used to encode,
      // correctly for FSTMv1 and wrongly for the misaligned tags.
      const Int_t moduleIn = mFstDb->getModuleFromG2TVolumeId(volume_id);
      const Int_t sensorIn = mFstDb->getSensorFromG2TVolumeId(volume_id);

      if (!getStripsFromConsts(hit->x[0], hit->x[1], hit->x[2], disk, moduleIn, sensorIn,
                               wedge, sensor, rStrip, phiStrip)) {
         nBadGeo++;
         continue;
      }

      // idTruth is the g2t track key, which is what StFstRawHitMaker propagates
      // through to the cluster and hit for embedding.
      Int_t idTruth = 0;

      if (trkTable && hit->track_p >= 0 && hit->track_p < trkTable->GetNRows()) {
         const g2t_track_st *trk = (const g2t_track_st *) trkTable->At(hit->track_p);
         if (trk) idTruth = trk->id;
      }

      generateRawHit(wedge, sensor, rStrip, phiStrip, hit->de, idTruth);
      nUsed++;
   }

   mNHitsUsed   += nUsed;
   mNHitsBadGeo += nBadGeo;

   LOG_INFO << "StFstSlowSimMaker::Make() - " << nUsed << "/" << nHits
            << " g2t hits -> " << mFstCollectionPtr->getNumRawHits()
            << " raw hits (" << nBadGeo << " outside active area)" << endm;

   // Zero in an ideal geometry. A non-zero count means a hit sits on the far
   // side of an IDEAL sector boundary from the module it actually crossed,
   // which is exactly what a misalignment table does -- and exactly the case
   // where taking the module from phi instead of volume_id would be wrong.
   // The denominator is OUTER hits, not all hits: an inner hit has no second
   // half to be wrong about, so it can never contribute. Reported, because a
   // bare count cannot be told apart from a plausible one -- the gap is about
   // two strips of 128, so boundary ambiguity alone should be a few percent of
   // the outer hits, and anything near half of them is a systematic swap.
   if (mNSensorMismatch > 0)
      LOG_INFO << "StFstSlowSimMaker::Make() - sensor from volume_id disagreed with the "
               << "phi guess for " << mNSensorMismatch << " of " << mNOuterHits
               << " outer hits ("
               << (mNOuterHits ? 100.0 * mNSensorMismatch / mNOuterHits : 0.0)
               << "%, volume_id wins; expect a few % from the gap alone)" << endm;

   if (mNModuleMismatch > 0)
      LOG_INFO << "StFstSlowSimMaker::Make() - module from volume_id disagreed with "
               << "module from phi for " << mNModuleMismatch << " of " << mNHitsSeen
               << " hits so far (volume_id wins; expect 0 for an ideal geometry)" << endm;

   return kStOk;
}

//______________________________________________________________________________
/**
 * Invert StFstHitMaker.cxx:130-165.
 *
 * WARNING, and it is the reason this maker exists: the outer-sensor gap term
 * below has to track StFstHitMaker.cxx:159,163. Those two lines are believed to
 * carry the wrong sign (fstgap/index.html, validated four ways on ~58M rows).
 * This inverts the code AS IT IS TODAY, so that MC and data agree. If the gap
 * fix lands in StFstHitMaker, THIS MUST BE FLIPPED TOO or MC and data will
 * disagree by one full kFstStripGapPhi. Having to say that is exactly the
 * duplication argument for doing the strip lookup from TGeo instead.
 */
//____________________________________________________________________________
// Fold a degree value onto (-180, 180]. sensorShape() states its azimuthal
// limits on a 360-centred branch (the wedge bisector at 360), and ATan2 returns
// (-pi, pi]; this puts the two on the same branch before they are differenced.
static inline Double_t fstFoldDeg(Double_t d)
{
   while (d >   180.0) d -= 360.0;
   while (d <= -180.0) d += 360.0;
   return d;
}

//______________________________________________________________________________
Bool_t StFstSlowSimMaker::getStripsFromConsts(Double_t x, Double_t y, Double_t z,
                                              Int_t disk, Int_t moduleIn, Int_t sensorIn,
                                              Int_t &wedge, Int_t &sensor,
                                              Int_t &rStrip, Int_t &phiStrip) const
{
   const Double_t r = TMath::Sqrt(x * x + y * y);

   // ---- radial strip -------------------------------------------------------
   if (r < kFstrStart[0]) return kFALSE;

   rStrip = (Int_t) ((r - kFstrStart[0]) / kFstStripPitchR);

   if (rStrip < 0 || rStrip >= kFstNumRStripsPerWedge) return kFALSE;

   // ---- which wedge --------------------------------------------------------
   Double_t phi = TMath::ATan2(y, x);

   while (phi <  0.0)             phi += TMath::TwoPi();
   while (phi >= TMath::TwoPi())  phi -= TMath::TwoPi();

   Int_t sec = (Int_t) (phi / (TMath::Pi() / 6.0));

   if (sec < 0)  sec = 0;
   if (sec > 11) sec = 11;

   // The module comes from the GEANT volume_id when we have it: that is the
   // module the particle physically crossed. Deriving it from phi instead
   // assumes the IDEAL phi boundaries, so once a misalignment table shifts a
   // module, a hit near a sector edge would be attributed to the neighbouring
   // module -- which sits at a different z and is a different physical object.
   // The phi-derived value is still computed, as a cross-check.
   const Int_t moduleFromPhi = mSectorToModule[sec];
   const Int_t moduleIdx     = (moduleIn >= 1 && moduleIn <= 12) ? moduleIn : moduleFromPhi;

   if (moduleIdx < 1 || moduleIdx > 12) return kFALSE;

   if (moduleIn >= 1 && moduleIn <= 12 && moduleFromPhi != moduleIn)
      mNModuleMismatch++;   // expected to be 0 in an ideal geometry

   wedge = moduleIdx + (disk - 1) * 12;

   // ---- which half, and which strip: from the sensor's OWN local frame -----
   //
   // Inside a wedge the geometry is FIXED. The inner sensor spans the wedge;
   // the two outer halves sit half a gap either side of the bisector and run
   // outward; and a 1 degree gap is 1 degree, never minus 1. The mounting flip
   // belongs to the PLACEMENT, applied once, which is what
   // StFstDb::sensorPlacement() carries:
   //
   //      global = Rz(azimuth) * Rx(flip) * local + T(0,0,z)
   //
   // with the flip from wedgeOrientation(). So transform the hit into the
   // sensor's own frame and read the half and the strip off the fixed local
   // limits sensorShape() owns.
   //
   // This replaces a THIRD formulation of the strip-to-phi relation -- rebuilt
   // here from kFstphiStart/kFstphiStop, an sgn = kFstzFilp*kFstzDirct, a
   // disk==2 branch, and a gap term whose SIGN depended on the very answer
   // being searched for. That circularity is why the outer half was ambiguous
   // enough to want the volume_id digit as a tie-break; in the local frame the
   // gap is present, so there is nothing left to break a tie about and the
   // digit goes back to being a pure cross-check.
   //
   // The rotation is common to all three sensors of a wedge -- AGML gives the
   // three FTUS copies one wedge_xrot and one wedge_zrot, and only z differs --
   // so the inner sensor's matrix yields the correct local azimuth for an outer
   // hit as well.
   const Bool_t isInner = (rStrip < kFstNumRStripsPerWedge / 2);

   TGeoHMatrix mSensor = StFstDb::sensorPlacement(disk, wedge, isInner ? 0 : 1);

   Double_t globalXYZ[3] = {x, y, z};
   Double_t localXYZ[3]  = {0., 0., 0.};

   mSensor.MasterToLocal(globalXYZ, localXYZ);

   // Signed azimuth from the wedge bisector, in degrees to match sensorShape().
   const Double_t dPhiDeg  = TMath::ATan2(localXYZ[1], localXYZ[0]) * TMath::RadToDeg();
   const Double_t pitchDeg = kFstStripPitchPhi * TMath::RadToDeg();

   Double_t lo1 = 0., hi1 = 0., lo2 = 0., hi2 = 0., rLo = 0., rHi = 0.;

   if (isInner) {
      sensor = 0;

      if (!StFstDb::sensorShape(0, lo1, hi1, rLo, rHi)) return kFALSE;

      lo1 = fstFoldDeg(lo1);                 // -15 deg
      hi1 = fstFoldDeg(hi1);                 // +15 deg

      phiStrip = (Int_t) TMath::Floor((dPhiDeg - lo1) / pitchDeg);
   }
   else {
      mNOuterHits++;

      if (!StFstDb::sensorShape(1, lo1, hi1, rLo, rHi)) return kFALSE;
      if (!StFstDb::sensorShape(2, lo2, hi2, rLo, rHi)) return kFALSE;

      lo1 = fstFoldDeg(lo1);  hi1 = fstFoldDeg(hi1);   // -15.5 .. -0.5 deg
      lo2 = fstFoldDeg(lo2);  hi2 = fstFoldDeg(hi2);   //  +0.5 .. +15.5 deg

      // Which half, by CONTAINMENT in the local limits -- no sign convention of
      // our own. A hit that falls in neither is inside the gap or a rounding
      // step off an edge; give it the nearer half and let the strip range check
      // below reject it if it is really outside the silicon.
      if      (dPhiDeg >= lo1 && dPhiDeg <= hi1) sensor = 1;
      else if (dPhiDeg >= lo2 && dPhiDeg <= hi2) sensor = 2;
      else sensor = (TMath::Abs(dPhiDeg - 0.5 * (lo1 + hi1)) <
                     TMath::Abs(dPhiDeg - 0.5 * (lo2 + hi2))) ? 1 : 2;

      // The volume_id digit is now a CROSS-CHECK, not the answer. It should
      // agree with the local frame in an ideal geometry; see the header.
      if ((sensorIn == 1 || sensorIn == 2) && sensorIn != sensor)
         mNSensorMismatch++;

      // The wedge-level phiStrip runs the OTHER WAY to the local azimuth, and
      // sensor 1 -- the half BELOW the bisector -- owns 64-127 while sensor 2
      // owns 0-63. Both facts are MEASURED, not assumed: closing this inverse
      // against StFstDb::stripPosition() over all 128 candidates gives
      // phiStrip = 127 - (ascending-from-lo numbering) on every outer hit, with
      // a sub-pitch residual once the right strip is picked. Hence k counted
      // DOWN from the sensor's upper limit, and the (2 - sensor) offset.
      //
      // generateRawHit() depends on this: geoId carries phiStrip and not the
      // sensor id, so the half has to be implicit in the strip number.
      const Double_t hi = (1 == sensor) ? hi1 : hi2;

      const Int_t k = (Int_t) TMath::Floor((hi - dPhiDeg) / pitchDeg);

      if (k < 0 || k >= kFstNumPhiSegPerWedge / 2) return kFALSE;   // in the gap

      phiStrip = k + (2 - sensor) * (kFstNumPhiSegPerWedge / 2);
   }
   if (phiStrip < 0 || phiStrip >= kFstNumPhiSegPerWedge) return kFALSE;

   return kTRUE;
}

//______________________________________________________________________________
void StFstSlowSimMaker::generateRawHit(Int_t wedge, Int_t sensor, Int_t rStrip,
                                       Int_t phiStrip, Double_t de, Int_t idTruth)
{
   // geoId layout, from StFstRawHit's accessors:
   //   geoId % 1024 -> sg,  phiStrip = sg % 128,  rStrip = sg / 128
   //   wedge        =  1 + geoId / 1024
   const Int_t geoId = (wedge - 1) * (kFstApvsPerWedge * kFstNumApvChannels)
                     + rStrip * kFstNumPhiSegPerWedge + phiStrip;

   if (geoId < 0 || geoId >= kFstNumElecIds) {
      LOG_WARN << "StFstSlowSimMaker - geoId " << geoId << " out of range" << endm;
      return;
   }

   const Int_t elecId = mMappingGeomVec[geoId];

   if (elecId < 0 || elecId >= kFstNumElecIds) {
      LOG_WARN << "StFstSlowSimMaker - geoId " << geoId
               << " has no elecId in fstMapping" << endm;
      return;
   }

   StFstRawHitCollection *rawHitCollectionPtr = mFstCollectionPtr->getRawHitCollection(wedge - 1);

   if (!rawHitCollectionPtr) {
      LOG_WARN << "StFstSlowSimMaker - no raw hit collection for wedge " << wedge << endm;
      return;
   }

   StFstRawHit *rawHit = rawHitCollectionPtr->getRawHit(elecId);

   if (!rawHit) {
      LOG_WARN << "StFstSlowSimMaker - no raw hit slot for elecId " << elecId << endm;
      return;
   }

   // ---- distribute the charge over the ADC time bins ------------------------
   // The peak bin comes from the database (fstControl.kFstDefaultTimeBin),
   // range-checked in InitRun(). It was mCurrentTimeBinNum/2 here, which is the
   // same number for both rows that exist but ignores the field whose whole job
   // is to say where the peak sits.
   const Int_t    maxTB = mDefaultTimeBin;
   const Double_t mean  = fAdc->GetParameter(1);
   const Double_t sum   = fAdc->Integral(mean - 0.5 - maxTB,
                                         mean - 0.5 + (mCurrentTimeBinNum - maxTB));

   if (TMath::Abs(sum) < 1e-6) {
      LOG_WARN << "StFstSlowSimMaker - ADC time-bin shape integrates to zero" << endm;
      return;
   }

   const Double_t peakFrac = fAdc->Integral(mean - 0.5, mean + 0.5) / sum;

   if (TMath::Abs(peakFrac) < 1e-9) return;

   Float_t chargeMax = 0.;

   for (UChar_t t = 0; t < mCurrentTimeBinNum; t++) {

      // accumulate on top of whatever is already in this channel, so two GEANT
      // hits landing on the same strip add up instead of overwriting
      Float_t adcSum = (rawHit->getChannelId() >= 0) ? rawHit->getCharge(t) : 0.;

      const Double_t frac = fAdc->Integral(mean - 0.5 - maxTB + t,
                                           mean - 0.5 - maxTB + t + 1) / sum;

      const Float_t charge = de * mAdcPerGev * frac / peakFrac;

      adcSum += charge;

      rawHit->setCharge(adcSum, t);
      rawHit->setChargeErr(0., t);

      if (charge > chargeMax) chargeMax = charge;
   }

   rawHit->setChannelId(elecId);
   rawHit->setGeoId(geoId);
   rawHit->setMaxTimeBin(maxTB);
   rawHit->setIdTruth(idTruth);

   // CRITICAL: StFstScanRadiusClusterAlgo only creates a cluster when at least
   // one of its raw hits has the seed flag set (nToSeedhit > 0). Without this
   // the chain runs cleanly and produces zero clusters.
   rawHit->setSeedhitflag(1);
}

//______________________________________________________________________________
void StFstSlowSimMaker::Clear(Option_t *opts)
{
   if (mFstCollectionPtr) {
      for (UChar_t i = 0; i < kFstNumWedges; ++i) {
         StFstRawHitCollection *c = mFstCollectionPtr->getRawHitCollection(i);
         if (c) c->Clear(opts);
      }
   }

   return StMaker::Clear();
}
