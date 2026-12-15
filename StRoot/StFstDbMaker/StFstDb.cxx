/* $Id: StFstDb.cxx,v */

#include <assert.h>
#include "TMath.h"
#include <fstream>
#include <ctime>
#include <cstring>
#include "StFstDb.h"
#include "StMessMgr.h"
#include "StTpcDb/StTpcDb.h"
#include "St_db_Maker/St_db_Maker.h"

#include "tables/St_Survey_Table.h"
#include "tables/St_fstPedNoise_Table.h"
#include "tables/St_fstGain_Table.h"
#include "tables/St_fstMapping_Table.h"
#include "tables/St_fstControl_Table.h"
#include "tables/St_fstChipConfig_Table.h"

THashList *StFstDb::mgRotList = 0;
int      StFstDb::mgFstmConfig = StFstDb::kFstmAsInstalled;
bool     StFstDb::mgApplySurvey = false;

ClassImp(StFstDb)


/**
 * \author Shenghui Zhang
 * \date Oct 2021
 */
StFstDb::StFstDb() : StObject()
{
  mGeoHMatrixTpcOnGlobal = NULL;
  mFstPedNoise           = NULL;
  mFstGain               = NULL;
  mFstMapping            = NULL;
  mFstControl            = NULL;
  mFstChipStatus         = NULL;
}
//_____________________________________________________________________________
// GEANT g2t volume_id -> reco numbering.
//
//   volume_id = diskDigit*1000 + sectorDigit*10 + sensorDigit
//
// with diskDigit 4, 5, 6 -- matching FSTD_4/5/6 in the TGeo tree of the
// hierarchical geometries, NOT 1, 2, 3 -- sensorDigit 1 for the inner sensor and
// 2, 3 for the two halves of the outer one, and sectorDigit the PHI SECTOR plus
// one, sector = floor(phi / 30deg), so 1-12.
//
// All three digits are normalised by g2t_fst_volume_id itself, which is the only
// place that knows which FSTM layout produced the hit:
//
//   FSTG < 1.2  FstmGeo, FstmGeoS -- FSTM/FSTD/FSTW/FTUS, FSTW placed in two
//               loops of six with no ncopy, so its copy number interleaves phi,
//               and FSTD_5 carries its own 30 degree rotation
//   FSTG >= 1.2 FstmGeoM, FstmGeoSM -- FTUS placed flat in FSTM, 108 copies,
//               wedge at alphaz = 75 - 30*iwedgem
//
// Before 2026-11 g2t handed out the raw copy number, which meant two different
// things on the two layouts, and this decode carried the >= 1.2 one:
//
//   gWedge   1  2  3  4  5  6  7  8  9 10 11 12
//   sector   2  1  0 11 10  9  8  7  6  5  4  3      = (3 - gWedge) mod 12
//
// Measured on a 2pi electron-gun sample (script/fstWedgeMap.C, 1566 hits,
// dev2022sm / sdt20211112.000004): each of the 36 (disk, gWedge) cells puts
// 82-100% of its hits in that sector and the three disks agree exactly. The
// remainder falls in the neighbouring sector, which is expected -- the sector is
// the IDEAL 30 degree bin while the wedges are surveyed. That measurement is
// what the >= 1.2 branch of g2t now applies at the source, so this function no
// longer has to choose: it reads the sector straight off the digit.
//
// kFstphiStart/kFstphiStop then map the sector to a module, and that half is
// geometry INDEPENDENT -- it is a property of the reco numbering, not of the
// XML -- which is why it stays here rather than moving into g2t with the rest.
//
// static: pure arithmetic over kFstphiStart/kFstphiStop, no member read, so the
// GEANT hit loader can decode a volume_id without an StFstDb instance.
int StFstDb::getModuleFromG2TVolumeId(int volumeId)
{
   const int diskDigit   = volumeId / 1000;
   const int sectorDigit = (volumeId % 1000) / 10;

   if (diskDigit < 4 || diskDigit > 6)                       return -1;
   if (sectorDigit < 1 || sectorDigit > kFstNumWedgePerDisk) return -1;

   return moduleFromSector(sectorDigit - 1);
}
//_____________________________________________________________________________
int StFstDb::getDiskFromG2TVolumeId(int volumeId)
{
   const int diskDigit = volumeId / 1000;

   if (diskDigit < 4 || diskDigit > 6) return -1;

   return diskDigit - 3;   // -> 1, 2, 3, the numbering StFstConsts uses
}
//_____________________________________________________________________________
double StFstDb::diskNominalZ(int disk)
{
   // FstmGeoSM.xml, <var name="zdisk" value="{151.750, 165.248, 178.781}" />.
   // These are the same three numbers StFstHitMaker.cxx used to hardcode; the
   // nominal z is unavoidably duplicated between the XML and here, so keep them
   // in one place on this side at least.
   static const double kZDisk[kFstNumDisk] = { 151.750, 165.248, 178.781 };

   if (disk < 1 || disk > kFstNumDisk) return 0.0;

   return kZDisk[disk - 1];
}
//_____________________________________________________________________________
void StFstDb::setFstmConfig(int config)
{
   if (kFstmPreMirror != config && kFstmAsInstalled != config) {
      LOG_WARN << "StFstDb::setFstmConfig(" << config << "): only "
               << (int) kFstmPreMirror << " (pre-mirror) and "
               << (int) kFstmAsInstalled << " (as installed) exist; ignored" << endm;
      return;
   }

   mgFstmConfig = config;
   LOG_INFO << "StFstDb: FST wedge mounting set to "
            << (kFstmAsInstalled == config ? "AS INSTALLED (mirrored, AGML wholewedge 2.0)"
                                           : "PRE-MIRROR (AGML wholewedge 1.0)") << endm;
}
//_____________________________________________________________________________
int StFstDb::fstmConfig()
{
   return mgFstmConfig;
}
//_____________________________________________________________________________
bool StFstDb::mirrorAgmlLocalPhi()
{
   return kFstmAsInstalled == mgFstmConfig;
}
//_____________________________________________________________________________
double StFstDb::agmlLocalPhi(double phiLocalDeg)
{
   if (!mirrorAgmlLocalPhi()) return phiLocalDeg;

   // Mirror about the wedge bisector, which the FTUS shapes put at local 360 deg:
   // the inner sensor spans 345..375 and the two outer halves 344.5..359.5 and
   // 0.5..15.5, i.e. -+15 and -+(0.5..15.5) about 360. Reflecting there is
   // phi -> 720 - phi, folded back into [0,360).
   double phi = 720.0 - phiLocalDeg;

   while (phi >= 360.0) phi -= 360.0;
   while (phi <    0.0) phi += 360.0;

   return phi;
}
//_____________________________________________________________________________
int StFstDb::wedgeOrientation(int disk, int wedge)
{
   if (disk < 1 || disk > kFstNumDisk) return 0;
   if (wedge < 1 || wedge > kFstNumWedges) return 0;

   const int iwedgem = (wedge - 1) % kFstNumWedgePerDisk;   // 0-based within the disk

   // The two arrays this needs already exist in StFstConsts.h and are the ones
   // StFstHitMaker (and StFstSlowSimMaker, line ~362) use for the strip-to-phi
   // direction, so take the front/back sense from them rather than restating it:
   //
   // CAREFUL: fstmConfig() flips the Z sense only, NOT the phi sense. That is
   // deliberate. Physically, turning a wedge over reverses both -- but our phi
   // convention is already the one the INSTALLED detector has, because it was
   // judged on data: the 36 measured per-wedge corrections are
   // (script/computeWedgeCorrection.C)
   // 1-3 mrad, where a reversed strip direction would be hundreds (half a wedge
   // is ~300 mrad). MC cannot judge it at all, since the slow sim and the hit
   // maker apply the same sign and the error cancels. So before 2026-10-25 the
   // phi sense was as-installed while this z sense was pre-mirror: the two
   // disagreed with each other, and kFstmAsInstalled is what makes them agree.
   //     kFstzDirct[iwedgem] = {1,-1,1,-1,...}  the alternation with wedge parity
   //     kFstzFilp[disk-1]   = {1,-1,1}         the inversion on disk 2
   // FstmGeoSM.xml is the authority behind them: a wedge goes to the BACK (-z,
   // plus <Rotation alphax="180">) when modulus2 == 0 on disks 1 and 3 but when
   // modulus2 == 1 on disk 2.
   //     <If expr="idisk.ne.1"> <If expr="...modulus2....eq.0"> ... </If> </If>
   //     <If expr="idisk.eq.1"> <If expr="...modulus2....eq.1"> ... </If> </If>
   // The sign in front is the whole question. kFstzFilp x kFstzDirct reproduces
   // AGML's wholewedge version 1.0 (modulus2 {0,1,0,1,...}) with a leading
   // MINUS: disk 1 wedge 1 has both array entries +1 and sits at -1.7408 cm in
   // every geometry built before 2026-10-25, measured on all 36 wedges.
   //
   // But that parity is not the detector. The wedges are mounted mirrored --
   // seen on the detector itself and on the installation photographs -- which is
   // why Flemming added AGML wholewedge version 2.0, modulus2 {1,0,1,0,...}, and
   // made it the module default. So kFstmAsInstalled drops the minus, and that
   // is this function's default; kFstmPreMirror restores it for reconstructing
   // samples built on the old geometry. Measured, by azimuth, on the built
   // caches: y2022c/ft2022c (wholewedge 2.0) have the opposite sign to
   // y2022b/dev2022sm (wholewedge 1.0) at all 36 wedges, and nothing else about
   // the sensor positions differs.
   const int mirror = (kFstmPreMirror == mgFstmConfig) ? -1 : +1;

   return mirror * kFstzFilp[disk - 1] * kFstzDirct[iwedgem];
}
//_____________________________________________________________________________
double StFstDb::sensorZOffset(int disk, int wedge, int sensor)
{
   // FstmGeoSM.xml:
   //   innersilicon_z = ibase2 + HybridThickness + 0.03/2
   //                  = (sRingThickness + oBaseThickness + ioTubeLength
   //                     + iBaseThicknessAB + iBaseThickness) + 0.035 + 0.015
   //                  = (0.3969 + 0.20 + 0.835 + 0.06 + 0.20) + 0.05 = 1.7419
   //   outersilicon_z = sRingThickness - HybridThickness - 0.03/2
   //                  = 0.3969 - 0.035 - 0.015                        = 0.3469
   // Sensor 0 is the inner one; 1 and 2 are the two halves of the outer, which
   // share a z.
   static const double kInnerZ = 1.7419;   // cm
   static const double kOuterZ = 0.3469;   // cm

   if (sensor < 0 || sensor >= kFstNumSensorsPerWedge) return 0.0;

   const int orientation = wedgeOrientation(disk, wedge);
   if (0 == orientation) return 0.0;

   return orientation * ((0 == sensor) ? kInnerZ : kOuterZ);
}
//_____________________________________________________________________________
double StFstDb::sensorZ(int disk, int wedge, int sensor)
{
   const double z0 = diskNominalZ(disk);
   if (0.0 == z0) return 0.0;

   return z0 + sensorZOffset(disk, wedge, sensor);
}
//_____________________________________________________________________________
void StFstDb::setApplySurvey(bool v)
{
   mgApplySurvey = v;
}
//_____________________________________________________________________________
bool StFstDb::applySurvey()
{
   return mgApplySurvey;
}
//_____________________________________________________________________________
double StFstDb::wedgeAzimuth(int wedge)
{
   if (wedge < 1 || wedge > kFstNumWedges) return 0.0;

   // FstmGeoSM.xml / FstmGeoM.xml:  wedge_zrot = 75.0 - 30.0*iwedgem
   // iwedgem runs 0-11 inside a disk, so the 12 wedges sit at 75, 45, 15, -15,
   // ... -255 deg. Not reduced to [0,360): the XML's own reduction is commented
   // out there, and a TGeoRotation does not care.
   const int iwedgem = (wedge - 1) % kFstNumWedgePerDisk;

   return 75.0 - 30.0 * iwedgem;
}
//_____________________________________________________________________________
TGeoHMatrix StFstDb::sensorPlacement(int disk, int wedge, int sensor, bool applySurvey)
{
   TGeoHMatrix nominal;                 // identity until we know the indices are good
   nominal.SetName(Form("sensorPlacement%02i%03i%02i", disk, wedge, sensor));

   if (disk   < 1 || disk   > kFstNumDisk)             return nominal;
   if (wedge  < 1 || wedge  > kFstNumWedges)           return nominal;
   if (sensor < 0 || sensor >= kFstNumSensorsPerWedge) return nominal;

   const int orientation = wedgeOrientation(disk, wedge);
   if (0 == orientation) return nominal;

   // R = Rz(azimuth) * Rx(flip), the order the two <Rotation> tags are written
   // in, with Rx(180) = diag(1,-1,-1):
   //     Rz(t)*diag(1,-1,-1) = [ c  s  0 ; s -c  0 ; 0  0 -1 ]
   //     Rz(t)               = [ c -s  0 ; s  c  0 ; 0  0 +1 ]
   // so one sign f = +-1 covers both. Written out rather than built with
   // TGeoRotation::RotateX/RotateZ, whose composition order is easy to get
   // backwards and impossible to see in the source.
   const double th = wedgeAzimuth(wedge) * TMath::DegToRad();
   const double c  = TMath::Cos(th);
   const double si = TMath::Sin(th);
   const double f  = (orientation < 0) ? -1.0 : +1.0;

   double rot[9] = {   c, -si * f, 0.0,
                      si,   c * f, 0.0,
                     0.0,     0.0,   f };
   double tr[3]  = { 0.0, 0.0, sensorZ(disk, wedge, sensor) };

   nominal.SetRotation(rot);
   nominal.SetTranslation(tr);

   if (!applySurvey) return nominal;

   // The survey delta, in the global frame, so it LEFT-multiplies. This is the
   // matrix getSurveyDeltaSensorOnGlobal() already composes, from the same tables
   // StFstHitMaker applies -- see the header for why that is the point, and for
   // the fstOnTpc caveat.
   const TGeoHMatrix *survey = getSurveyDeltaSensorOnGlobal(wedge, sensor);

   if (!survey) {
      LOG_WARN << "StFstDb::sensorPlacement: no survey matrix for wedge " << wedge
               << " sensor " << sensor << "; returning the nominal placement" << endm;
      return nominal;
   }

   TGeoHMatrix placed = (*survey) * nominal;
   placed.SetName(nominal.GetName());

   return placed;
}
//_____________________________________________________________________________
TGeoHMatrix StFstDb::sensorPlacementByIndex(int index, bool applySurvey)
{
   int wedge = 0, sensor = 0;

   if (!decodeSensorIndex(index, wedge, sensor)) {
      TGeoHMatrix identity;
      return identity;
   }

   const int disk = 1 + (wedge - 1) / kFstNumWedgePerDisk;

   return sensorPlacement(disk, wedge, sensor, applySurvey);
}
//_____________________________________________________________________________
double StFstDb::stripR(int rStrip)
{
   if (rStrip < 0 || rStrip >= kFstNumRStripsPerWedge) return 0.0;

   return kFstrStart[rStrip] + 0.5 * kFstStripPitchR;
}
//_____________________________________________________________________________
bool StFstDb::sensorShape(int sensor, double &phi1Deg, double &phi2Deg,
                          double &rmin, double &rmax)
{
   if (sensor < 0 || sensor >= kFstNumSensorsPerWedge) return false;

   // Everything below is DERIVED, so that a change to StFstConsts moves the fit
   // with it instead of leaving a literal behind. The measured AGML values the
   // expressions reproduce are in the header.
   const double kPitchDeg = kFstStripPitchPhi * TMath::RadToDeg(); // 30/128 deg
   const double kGapDeg   = kFstStripGapPhi   * TMath::RadToDeg(); // 1 deg
   const int    kNInner   = kFstNumPhiSegPerSensor;                // 128
   const int    kNOuter   = kFstNumPhiSegPerSensor / 2;            // 64, per half

   if (sensor == 0) {                        // inner, one full wedge of strips
      rmin = kFstrStart[0];
      rmax = kFstrStop[kFstNumRStripsPerSensor - 1];
      const double half = 0.5 * kNInner * kPitchDeg;               // 15 deg
      phi1Deg = 360.0 - half;
      phi2Deg = 360.0 + half;
      return true;
   }

   // Both outer halves span the sensor's OWN 64 strips, starting half a gap off
   // the wedge centre and running outward -- not inward from the wedge edge.
   rmin = kFstrStart[kFstNumRStripsPerSensor];
   rmax = kFstrStop[kFstNumRStripsPerWedge - 1];
   const double span = kNOuter * kPitchDeg;                        // 15 deg
   if (sensor == 1) {                        // the half at phi < the bisector
      phi2Deg = 360.0 - 0.5 * kGapDeg;
      phi1Deg = phi2Deg - span;
   } else {                                  // the half at phi > the bisector
      phi1Deg = 0.5 * kGapDeg;
      phi2Deg = phi1Deg + span;
   }
   return true;
}
//_____________________________________________________________________________
double StFstDb::stripPhi(int disk, int wedge, int sensor, int rStrip, double phiStrip)
{
   if (disk < 1 || disk > kFstNumDisk) return 0.0;
   if (wedge < 1 || wedge > kFstNumWedges) return 0.0;
   if (sensor < 0 || sensor >= kFstNumSensorsPerWedge) return 0.0;
   if (rStrip < 0 || rStrip >= kFstNumRStripsPerWedge) return 0.0;

   const int    m     = 1 + (wedge - 1) % kFstNumWedgePerDisk;   // module 1-12 in the disk
   const double pitch = kFstStripPitchPhi;
   const double dirct = kFstzDirct[m - 1];
   const double sgn   = kFstzFilp[disk - 1] * dirct;

   // The wedge's two phi edges. Disk 2 is mounted the other way round, so its
   // start and stop swap roles -- the same inversion kFstzFilp carries for z.
   double phiInner = 0.0, phiOuter = 0.0;

   if (2 == disk) {
      phiInner = kFstphiStop [m - 1] * TMath::Pi() / 6.0 - 0.5 * dirct * pitch;
      phiOuter = kFstphiStart[m - 1] * TMath::Pi() / 6.0 + 0.5 * dirct * pitch;
   }
   else {
      phiInner = kFstphiStart[m - 1] * TMath::Pi() / 6.0 + 0.5 * dirct * pitch;
      phiOuter = kFstphiStop [m - 1] * TMath::Pi() / 6.0 - 0.5 * dirct * pitch;
   }

   // INNER vs OUTER is decided by rStrip, not by sensor, which is how
   // StFstHitMaker has always done it and is reproduced here exactly. The two
   // disagree for a handful of hits (36 of 6812 in a 2000-event closure land at
   // +-1.390 cm, i.e. an inner rStrip on an outer sensor id), and those hits get
   // the inner phi with the outer z. Pre-existing; fixing it is a separate
   // change with its own before/after, not something to slip in here.
   if (rStrip < kFstNumRStripsPerWedge / 2) return phiInner + sgn * phiStrip * pitch;

   // Outer: the two halves sit either side of the 1 degree gap on the wedge
   // centreline, sensor 1 before it and sensor 2 after it.
   // BENCH EXPERIMENT 2026-12-10, NOT A FIX: Xihe's gap sign, flipped.
   const double gap = (1 == sensor) ?  sgn * 0.5 * kFstStripGapPhi
                                    : (2 == sensor ? -sgn * 0.5 * kFstStripGapPhi : 0.0);

   return phiOuter - sgn * phiStrip * pitch + gap;
}
//_____________________________________________________________________________
bool StFstDb::stripPosition(int disk, int wedge, int sensor, int rStrip,
                            double phiStrip, double xyz[3])
{
   if (disk < 1 || disk > kFstNumDisk) return false;
   if (wedge < 1 || wedge > kFstNumWedges) return false;
   if (sensor < 0 || sensor >= kFstNumSensorsPerWedge) return false;
   if (rStrip < 0 || rStrip >= kFstNumRStripsPerWedge) return false;

   // An OUTER rStrip carried on sensor id 0 has no phi in this convention: the
   // gap term is defined for the two outer halves only. StFstHitMaker left
   // local[0] = local[1] = 0 in that case, i.e. put the hit on the beam line at
   // the sensor's z, and that is reproduced exactly rather than quietly improved
   // -- it is the same rStrip-vs-sensor mismatch described in stripPhi() and it
   // belongs in its own change.
   if (rStrip >= kFstNumRStripsPerWedge / 2 && 0 == sensor) {
      LOG_WARN << "StFstDb::stripPosition: outer rStrip " << rStrip
               << " on sensor id 0 (disk " << disk << " wedge " << wedge
               << "); no phi is defined, placing it on the beam line as"
               << " StFstHitMaker always has" << endm;
      xyz[0] = 0.0;
      xyz[1] = 0.0;
      xyz[2] = sensorZ(disk, wedge, sensor);
      return true;
   }

   const double r   = stripR(rStrip);
   const double phi = stripPhi(disk, wedge, sensor, rStrip, phiStrip);

   xyz[0] = r * TMath::Cos(phi);
   xyz[1] = r * TMath::Sin(phi);
   xyz[2] = sensorZ(disk, wedge, sensor);

   return true;
}
//_____________________________________________________________________________
int StFstDb::getWedgeFromG2TVolumeId(int volumeId)
{
   const int disk   = getDiskFromG2TVolumeId(volumeId);
   const int module = getModuleFromG2TVolumeId(volumeId);

   if (disk < 1 || module < 1) return -1;

   return module + (disk - 1) * kFstNumWedgePerDisk;   // reco wedge 1-36
}
//_____________________________________________________________________________
// The sensor digit is 1 for the inner sensor and 2, 3 for the two halves of the
// outer one, which StFstConsts counts as 0, 1, 2.
int StFstDb::getSensorFromG2TVolumeId(int volumeId)
{
   const int diskDigit = volumeId / 1000;

   if (diskDigit < 4 || diskDigit > 6) return -1;

   const int sensorDigit = volumeId % 10;

   if (sensorDigit < 1 || sensorDigit > kFstNumSensorsPerWedge) return -1;

   return sensorDigit - 1;
}
//_____________________________________________________________________________
int StFstDb::moduleFromSector(int sector)
{
   if (sector < 0 || sector >= kFstNumWedgePerDisk) return -1;

   // kFstphiStart/kFstphiStop are in units of pi/6, one entry per module, and a
   // module spans the sector given by the lower of the two.
   for (int m = 0; m < kFstNumWedgePerDisk; m++) {
      const int a = (int) kFstphiStart[m];
      const int b = (int) kFstphiStop[m];

      if (((a < b) ? a : b) % kFstNumWedgePerDisk == sector) return m + 1;
   }

   return -1;
}
//_____________________________________________________________________________
int StFstDb::setGeoHMatrices(Survey_st **tables, const int *nRows)
{
   //using namespace StFstConsts;

   SafeDelete(mgRotList);
   mgRotList = new THashList(kFstNumWedges * kFstNumSensorsPerWedge, 0);
   mgRotList->SetOwner(kFALSE);

   // TPC positioning relative to STAR. Loaded for the record only -- see the
   // composition below: it is NOT applied to the FST, because AGML does not.
   if (gStTpcDb) {
      mGeoHMatrixTpcOnGlobal = (TGeoHMatrix *)&gStTpcDb->Tpc2GlobalMatrix();
   }
   else {
      if (mGeoHMatrixTpcOnGlobal) delete mGeoHMatrixTpcOnGlobal;

      mGeoHMatrixTpcOnGlobal = new TGeoHMatrix("tpcOnGlobal");
      LOG_WARN << "No gStTpcDb, use null transformation for tpc on global" << endm;
   }

   //obtain FST geomery tables
   Survey_st *fstOnTpc        = tables[0];
   Survey_st *hssOnFst        = tables[1];
   Survey_st *wedgeOnHss      = tables[2];
   Survey_st *sensorsOnWedges = tables[3];

   mGeoHMatrixFstOnTpc.SetName("fstOnTpc");
   mGeoHMatrixFstOnTpc.SetRotation(&fstOnTpc->r00);
   mGeoHMatrixFstOnTpc.SetTranslation(&fstOnTpc->t0);

   // hssOnFst has one row PER HALF and fstWedgeOnHss one row PER WEDGE. Both used
   // to be read as a single matrix from row 0 and then applied to all 36 wedges,
   // so every wedge got half 0's survey and wedge 1's survey. Harmless only while
   // the tables are identity (fstWedgeOnHss is, in every lane we carry) or while
   // the caller cancels the matrix again, which StFstHitMaker did: with the Run 22
   // tables it would have handed the x<0 half the x>0 half's offset, wrong by
   // 2 x (0.0775, -0.016) cm. FstmGeoSM.xml indexes them the same way we do here:
   //     <Misalign table="Geometry/fst/fstWedgeOnHss" row="iwedgem+12*idisk" />
   //     <Misalign table="Geometry/fst/hssOnFst"      row="halfid" />
   const int nHss   = (nRows && nRows[1] > 0) ? nRows[1] : kFstNumHss;
   const int nWedge = (nRows && nRows[2] > 0) ? nRows[2] : kFstNumWedges;

   if (nHss < kFstNumHss || nWedge < kFstNumWedges) {
      LOG_WARN << "StFstDb: hssOnFst has " << nHss << " rows (expected " << kFstNumHss
               << ") and fstWedgeOnHss " << nWedge << " (expected " << kFstNumWedges
               << "); missing rows are left as the identity" << endm;
   }

   for (int half = 0; half < kFstNumHss; half++) {
      mGeoHMatrixHssOnFst[half].SetName(Form("hssOnFst%i", half));
      if (half >= nHss) continue;
      mGeoHMatrixHssOnFst[half].SetRotation(&hssOnFst[half].r00);
      mGeoHMatrixHssOnFst[half].SetTranslation(&hssOnFst[half].t0);
   }

   for (int iw = 0; iw < kFstNumWedges; iw++) {
      mGeoHMatrixWedgeOnHss[iw].SetName(Form("wedgeOnHss%02i", iw + 1));
      if (iw >= nWedge) continue;
      mGeoHMatrixWedgeOnHss[iw].SetRotation(&wedgeOnHss[iw].r00);
      mGeoHMatrixWedgeOnHss[iw].SetTranslation(&wedgeOnHss[iw].t0);
   }
   for (int i = 0; i < kFstNumSensors; i++, sensorsOnWedges++) {
      int id = sensorsOnWedges->Id;
      TGeoHMatrix *comb = (TGeoHMatrix *) mgRotList->FindObject(Form("R%04i", id));

      if (comb) continue;

      comb = new TGeoHMatrix(Form("R%04i", id));
      int wedge = 0, sensor = 0;
      if (!decodeSensorSurveyId(id, wedge, sensor)) continue;  // 1<=wedge<=36, 0<=sensor<=2

      if (wedge <= 0 || wedge > kFstNumWedges) {
         LOG_WARN << "Wedge ID is out of range (1 - 36)!" << endm;
         continue;
      }

      if (sensor < 0 || sensor >= kFstNumSensorsPerWedge) {
         LOG_WARN << "Sensor ID is out of range (0 - 2)!" << endm;
         continue;
      }

      //setting rotation/translation for sensor geometry matrix
      mGeoHMatrixSensorOnWedge[wedge - 1][sensor].SetName(Form("sensorOnWedge%4i%4i", wedge, sensor));
      mGeoHMatrixSensorOnWedge[wedge - 1][sensor].SetRotation(&sensorsOnWedges->r00);
      mGeoHMatrixSensorOnWedge[wedge - 1][sensor].SetTranslation(&sensorsOnWedges->t0);

      TGeoHMatrix *sensorLocal = (TGeoHMatrix *) mgRotList->FindObject(Form("sensorLocal%04i", id));

      if (!sensorLocal) {
         sensorLocal = new  TGeoHMatrix(Form("sensorLocal%04i", id));
         sensorLocal->SetRotation(mGeoHMatrixSensorOnWedge[wedge - 1][sensor].GetRotationMatrix());
         sensorLocal->SetTranslation(mGeoHMatrixSensorOnWedge[wedge - 1][sensor].GetTranslation());
         mgRotList->Add(sensorLocal);
      }

      //calculate sensor global position
      const int half = halfId(wedge);
      if (half < 0) continue;

      // tpcOnGlobal is deliberately NOT in this product. It is the TPC's own
      // alignment, not part of the FST survey, and AGML does not apply it to the
      // FST: FstmGeoSM.xml places FSTM straight into CAVE and misaligns it with
      // Geometry/fst/* only, so the TGeo nodes -- which are what
      // FwdGeomUtils::buildFstSensorMap hands GenFit as the sensor planes -- are
      // displaced by fstOnTpc * hssOnFst[half] alone. Including tpcOnGlobal here
      // put every FST hit in a different frame from the plane it is fitted on:
      // 2.4/1.7/2.0 mm of translation plus 0.8 mm from the -0.48 mrad R02 acting
      // on the FST's 165 cm z lever arm, which no table of ours accounts for.
      // Without it the composed matrix equals the AGML node displacement exactly,
      // so hit and plane agree to the bit. Put it back when, and only when, the
      // XML starts misaligning the TPC-to-global step as well.
      TGeoHMatrix sensorGlobal = mGeoHMatrixFstOnTpc * mGeoHMatrixHssOnFst[half] * mGeoHMatrixWedgeOnHss[wedge - 1] * mGeoHMatrixSensorOnWedge[wedge - 1][sensor];

      comb->SetRotation(sensorGlobal.GetRotationMatrix());
      comb->SetTranslation(sensorGlobal.GetTranslation());
      mgRotList->Add(comb);
   }

   return kStOk;
}


/**
 * The survey DELTA for one sensor: the composed misalignment
 * fstOnTpc * hssOnFst[half] * fstWedgeOnHss[wedge] * fstSensorOnWedge, in the
 * global frame. It is NOT a placement -- it carries no wedge azimuth, no disk z
 * and no mounting flip, and comes out as identity rotation plus a few mm, the
 * same for every wedge of a half. sensorPlacement() is the placement, and this
 * left-multiplies it.
 *
 * Called getHMatrixSensorOnGlobal() until 2026-10-30, a name inherited from
 * StIstDb/StSstDbMaker, where the survey tables ARE full placements. The FST
 * ones are deltas, and reading the old name literally is what put all 108 FST
 * GenFit planes at (0.07, -0.30, 0.00) cm.
 *
 * The wedge and sensor id-s follow the human friendly numbering scheme.
 */
const TGeoHMatrix *StFstDb::getSurveyDeltaSensorOnGlobal(int wedge, int sensor)
{
   if (wedge < 1 || wedge > kFstNumWedges || sensor < 0 || sensor >= kFstNumSensorsPerWedge)
      return 0;

   int id = sensorSurveyId(wedge, sensor);
   return mgRotList ? (const TGeoHMatrix *) mgRotList->FindObject(Form("R%04i", id)) : 0;
}


/**
 * The fstSensorOnWedge Id convention, in one place and both directions.
 * Id = 1000 + (wedge-1)*kFstNumSensorsPerWedge + sensor, so the 108 sensors
 * occupy 1000..1107. Verified to round trip over all of them.
 */
//_____________________________________________________________________________
// The flat sensor index, 0..kFstNumSensors-1.
//
// Same packing as sensorSurveyId() without the +1000 tag, which is also
// StMuFstHit::mHardwarePosition - 1 and the forward tracker's GenFit plane
// index. One place, so that no caller has to remember whether its disk counts
// from 0 or 1 and whether its wedge is the per-disk 0-11 or the global 1-36.
int StFstDb::sensorIndex(int wedge, int sensor)
{
   if (wedge < 1 || wedge > kFstNumWedges) return -1;
   if (sensor < 0 || sensor >= kFstNumSensorsPerWedge) return -1;
   return (wedge - 1) * kFstNumSensorsPerWedge + sensor;
}

//_____________________________________________________________________________
bool StFstDb::decodeSensorIndex(int index, int &wedge, int &sensor)
{
   if (index < 0 || index >= kFstNumSensors) return false;
   wedge  = index / kFstNumSensorsPerWedge + 1;
   sensor = index % kFstNumSensorsPerWedge;
   return true;
}

//_____________________________________________________________________________
int StFstDb::sensorIndexWedge(int index)
{
   int wedge = 0, sensor = 0;
   return decodeSensorIndex(index, wedge, sensor) ? wedge : 0;
}

//_____________________________________________________________________________
int StFstDb::sensorIndexSensor(int index)
{
   int wedge = 0, sensor = 0;
   return decodeSensorIndex(index, wedge, sensor) ? sensor : -1;
}

//_____________________________________________________________________________
const TGeoHMatrix *StFstDb::getSurveyDeltaSensorOnGlobal(int index)
{
   int wedge = 0, sensor = 0;
   if (!decodeSensorIndex(index, wedge, sensor)) return 0;
   return getSurveyDeltaSensorOnGlobal(wedge, sensor);
}

//_____________________________________________________________________________
// Reading a placement matrix.
//
// GetRotationMatrix() is ROW-major, so the node's local axes expressed in
// global coordinates are its COLUMNS: [0],[3],[6] for local x, [1],[4],[7] for
// local y, [2],[5],[8] for local z. Reading rows gives the transpose, i.e. the
// inverse rotation -- a mirrored frame, and invisible on a node at phi = 0.
TVector3 StFstDb::matrixOrigin(const TGeoHMatrix &m)
{
   const double *t = m.GetTranslation();
   return TVector3(t[0], t[1], t[2]);
}

//_____________________________________________________________________________
TVector3 StFstDb::matrixLocalX(const TGeoHMatrix &m)
{
   const double *r = m.GetRotationMatrix();
   return TVector3(r[0], r[3], r[6]);
}

//_____________________________________________________________________________
TVector3 StFstDb::matrixLocalY(const TGeoHMatrix &m)
{
   const double *r = m.GetRotationMatrix();
   return TVector3(r[1], r[4], r[7]);
}

//_____________________________________________________________________________
TVector3 StFstDb::matrixLocalZ(const TGeoHMatrix &m)
{
   const double *r = m.GetRotationMatrix();
   return TVector3(r[2], r[5], r[8]);
}

//_____________________________________________________________________________
int StFstDb::sensorSurveyId(int wedge, int sensor)
{
   if (wedge < 1 || wedge > kFstNumWedges) return -1;
   if (sensor < 0 || sensor >= kFstNumSensorsPerWedge) return -1;
   return 1000 + (wedge - 1) * kFstNumSensorsPerWedge + sensor;
}


bool StFstDb::decodeSensorSurveyId(int id, int &wedge, int &sensor)
{
   wedge  = (id - 1000) / kFstNumSensorsPerWedge + 1;
   sensor = (id - 1000) % kFstNumSensorsPerWedge;
   if (id < 1000 || wedge < 1 || wedge > kFstNumWedges ||
       sensor < 0 || sensor >= kFstNumSensorsPerWedge) {
      LOG_WARN << "StFstDb: fstSensorOnWedge Id " << id << " is out of range, "
               << "expected 1000.." << 1000 + kFstNumSensors - 1 << endm;
      return false;
   }
   return true;
}


/**
 * Which half of the support structure a wedge sits on, i.e. which of the two
 * hssOnFst rows applies to it.
 *
 * FstmGeoSM.xml decides this with a cut on the wedge number,
 *
 *     halfid = 0
 *     <If expr="iwedgem.ge.6"> halfid = 1 </If>           (0-based iwedgem)
 *
 * and we deliberately do NOT restate that cut. A wedge-number cut is only as
 * good as the assumption that reco wedge numbering and AGML's iwedgem run the
 * same way round, which is exactly the kind of assumption that produced the
 * FTT positional-row bug and the FST module reflection. The halves are a
 * PHYSICAL split of the disk, so take it from the wedge's own azimuth:
 *
 *     AGML:  wedge_zrot      = 75.0 - 30.0*iwedgem        iwedgem = 0..11
 *     reco:  centre azimuth  = 15*(kFstphiStart + kFstphiStop)  degrees
 *                            = 75, 45, 15, -15, -45, -75, -105, -135, -165,
 *                              165, 135, 105     for module 1..12
 *
 * The two agree term by term, so module i IS iwedgem i-1 -- but the point is
 * that the six wedges with halfid 0 are precisely those with |azimuth| < 90,
 * i.e. the x>0 half. cos(centre) > 0 is therefore the same answer, derived
 * from geometry instead of from numbering, and it stays right if either
 * numbering is ever changed.
 *
 * NOTE this reproduces AGML's FIXED form, iwedgem.ge.6, which splits the disk
 * 6/6. The pre-generated geometry the release ships still has the original
 * .ge.5 and splits it 5/7 (see d4378cbde9: 45 and 63 sensors move, not 54 and
 * 54). Where that difference is live -- a misaligned geometry built from the
 * shipped sources, with reco applying the survey -- it shows up as exactly the
 * wedges at azimuth -75 taking the wrong half's row, 1.55 mm in x.
 */
int StFstDb::halfId(int wedge)
{
   if (wedge < 1 || wedge > kFstNumWedges) return -1;

   const int m = (wedge - 1) % kFstNumWedgePerDisk;   // module, 0-based
   const double centre = 0.5 * (kFstphiStart[m] + kFstphiStop[m]) * TMath::Pi() / 6.0;

   return (TMath::Cos(centre) > 0.0) ? 0 : 1;
}


/**
 * Apply the survey delta to a point that is ALREADY in global coordinates at
 * its nominal position, and take it back again. NOT local -> global: see
 * getSurveyDeltaSensorOnGlobal(). This is the step StFstHitMaker takes with the
 * R%04i matrix when SetApplySurvey() is on.
 */
bool StFstDb::sensorNominalToSurveyed(int wedge, int sensor, const double nominal[3], double surveyed[3])
{
   const TGeoHMatrix *m = getSurveyDeltaSensorOnGlobal(wedge, sensor);
   if (!m) return false;
   m->LocalToMaster(nominal, surveyed);
   return true;
}


bool StFstDb::surveyedToSensorNominal(int wedge, int sensor, const double surveyed[3], double nominal[3])
{
   const TGeoHMatrix *m = getSurveyDeltaSensorOnGlobal(wedge, sensor);
   if (!m) return false;
   m->MasterToLocal(surveyed, nominal);
   return true;
}


void StFstDb::Print(Option_t *opt) const
{
   mGeoHMatrixTpcOnGlobal->Print();
   mGeoHMatrixFstOnTpc.Print();

   for (int half = 0; half < kFstNumHss; half++) mGeoHMatrixHssOnFst[half].Print();

   for (int iw = 0; iw < kFstNumWedges; iw++) mGeoHMatrixWedgeOnHss[iw].Print();

   for (int iL = 0; iL < kFstNumWedges; iL++) {
      for (int iS = 0; iS < kFstNumSensorsPerWedge; iS++) {
         mGeoHMatrixSensorOnWedge[iL][iS].Print();
      }
   }

   for (int iS = 0; iS < kFstNumSensors; iS++) {
      TGeoHMatrix *sensorOnGlobal = (TGeoHMatrix *) mgRotList->FindObject(Form("R%04i", iS + 1000));
      sensorOnGlobal->Print();
   }
}

// ===========================================================================
// Writing a Geometry/fst Survey table as a StarDb .C file.
// See the block comment in StFstDb.h for the conventions, and
// fst_alignment_input_spec.txt for what the alignment person must supply.
// ===========================================================================

TString StFstDb::surveyFileName(const Char_t *dir, const Char_t *tableName,
                                Int_t beginDate, Int_t iteration)
{
   // The DAY in beginDate is the lane; the SECONDS field is the iteration
   // number within it. See StRoot/StFstDbMaker/macro/README:
   //     <yyyy><mm>15   the baseline kept in macro/fst -- the survey
   //     <yyyy><mm>16   the alignment program's lane
   // Iterations start at 1, because the alignment day's 00:00:00 is left
   // deliberately EMPTY so that an sdt naming just that date resolves to the
   // baseline rather than to an alignment (build_geom.C uses sdt20211016).
   if (iteration <= 0) iteration = 1;

   // Gene's answer (2026-10-16) is that a five-day window is safe, so -15
   // through -20 is ours. A day outside it is not wrong by construction, but
   // it is almost always a date typed from memory rather than a chosen lane.
   const Int_t day = beginDate % 100;
   if (day < 15 || day > 20)
      LOG_WARN << "StFstDb::surveyFileName: " << tableName << " day " << day
               << " is outside the 15-20 lane window. In that month the "
               << "alignment lane would be " << (beginDate / 100) * 100 + 16
               << ", but check the MONTH too: Run 22 is 20211016, Run 23 "
               << "20230416, Run 24 20231216, Run 25 20241216" << endm;

   TString d = (dir && dir[0]) ? dir : ".";
   return TString::Format("%s/%s.%08d.%06d.C", d.Data(), tableName, beginDate, iteration);
}

Bool_t StFstDb::checkSurveyPars(const Char_t *tableName, Int_t nRows, const Double_t *par)
{
   if (!par || nRows <= 0) {
      LOG_ERROR << "StFstDb::checkSurveyPars: no parameters for " << tableName << endm;
      return kFALSE;
   }
   // Thresholds are deliberately loose -- they catch a unit mistake (mm for cm,
   // mrad for rad), not a real misalignment. A genuine FST wedge offset is
   // O(0.1 cm) and a genuine angle O(1e-3 rad).
   const Double_t kMaxTr  = 5.0;    // cm
   const Double_t kMaxRot = 0.05;   // rad ~ 3 deg; beyond this "small angle" is a lie
   Int_t nBad = 0;
   for (Int_t ir = 0; ir < nRows; ir++) {
      const Double_t *p = par + 6 * ir;
      for (Int_t ic = 0; ic < 6; ic++) {
         if (!TMath::Finite(p[ic])) {
            LOG_ERROR << "StFstDb::checkSurveyPars: " << tableName << " row " << ir
                      << " column " << ic << " is not finite" << endm;
            nBad++;
         }
      }
      for (Int_t it = 0; it < 3; it++)
         if (TMath::Abs(p[it]) > kMaxTr) {
            LOG_ERROR << "StFstDb::checkSurveyPars: " << tableName << " row " << ir
                      << " translation " << p[it] << " cm exceeds " << kMaxTr
                      << " cm -- is this millimetres?" << endm;
            nBad++;
         }
      for (Int_t ia = 3; ia < 6; ia++)
         if (TMath::Abs(p[ia]) > kMaxRot) {
            LOG_ERROR << "StFstDb::checkSurveyPars: " << tableName << " row " << ir
                      << " angle " << p[ia] << " rad exceeds " << kMaxRot
                      << " rad -- is this milliradians, or degrees?" << endm;
            nBad++;
         }
   }
   if (nBad) {
      LOG_ERROR << "StFstDb::checkSurveyPars: " << nBad << " bad value(s) in "
                << tableName << "; NOT writing a table" << endm;
      return kFALSE;
   }
   return kTRUE;
}

Bool_t StFstDb::writeSurveyTableC(const Char_t *fileName, const Char_t *tableName,
                                  Int_t nRows, const Double_t *par,
                                  const Double_t *sig, const Int_t *ids,
                                  const Char_t *provenance)
{
   if (!checkSurveyPars(tableName, nRows, par)) return kFALSE;

   // Convert (du,dv,dw,alpha,beta,gamma) to the exact orthonormal
   // Rz(gamma)Ry(beta)Rx(alpha) and hand it to the one emitter, so a composed
   // table and a from-scratch table cannot drift apart in how they are written.
   Double_t *rot = new Double_t[9 * nRows];
   Double_t *tr  = new Double_t[3 * nRows];
   for (Int_t ir = 0; ir < nRows; ir++) {
      const Double_t *p = par + 6 * ir;
      const Double_t ca = TMath::Cos(p[3]), sa = TMath::Sin(p[3]);
      const Double_t cb = TMath::Cos(p[4]), sb = TMath::Sin(p[4]);
      const Double_t cg = TMath::Cos(p[5]), sg = TMath::Sin(p[5]);
      Double_t *r = rot + 9 * ir;
      r[0] =  cg * cb;  r[1] = cg * sb * sa - sg * ca;  r[2] = cg * sb * ca + sg * sa;
      r[3] =  sg * cb;  r[4] = sg * sb * sa + cg * ca;  r[5] = sg * sb * ca - cg * sa;
      r[6] = -sb;       r[7] = cb * sa;                 r[8] = cb * ca;
      tr[3 * ir]     = p[0];
      tr[3 * ir + 1] = p[1];
      tr[3 * ir + 2] = p[2];
   }
   const Bool_t okw = writeSurveyTableRT(fileName, tableName, nRows, rot, tr,
                                         sig, ids, provenance, par);
   delete [] rot;
   delete [] tr;
   return okw;
}

Bool_t StFstDb::writeSurveyTableRT(const Char_t *fileName, const Char_t *tableName,
                                   Int_t nRows, const Double_t *rot, const Double_t *tr,
                                   const Double_t *sig, const Int_t *ids,
                                   const Char_t *provenance, const Double_t *parForComment)
{
   if (!rot || !tr) {
      LOG_ERROR << "StFstDb::writeSurveyTableRT: null rotation or translation" << endm;
      return kFALSE;
   }

   std::ofstream out(fileName);
   if (!out) {
      LOG_ERROR << "StFstDb::writeSurveyTableC: cannot open " << fileName << endm;
      return kFALSE;
   }

   TString stamp;
   {  time_t tnow = time(0);
      struct tm tmv;
      localtime_r(&tnow, &tmv);
      char buf[64];
      strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S %Z", &tmv);
      stamp = buf;
   }

   out << "// " << tableName << " -- Geometry/fst Survey table\n"
       << "//\n"
       << "// GENERATED by StFstDb::writeSurveyTableRT() on " << stamp << ".\n"
       << "// Do not hand-edit: regenerate, so the conventions below stay enforced.\n"
       << "//\n"
       << "// Provenance: " << ((provenance && provenance[0]) ? provenance : "(not stated)") << "\n"
       << "//\n"
       << "// CONVENTION. Each row is a small misalignment of the element in its own\n"
       << "// local frame, given as (du, dv, dw) in CENTIMETRES and (alpha, beta,\n"
       << "// gamma) in RADIANS, with alpha and beta tilting the plane out of w and\n"
       << "// gamma rotating it in plane. The rotation written below is the exact\n"
       << "// orthonormal Rz(gamma)Ry(beta)Rx(alpha), which to first order is the\n"
       << "// Survey table's own small-angle form\n"
       << "//     R ~ ( 1 -gamma beta ; gamma 1 -alpha ; -beta alpha 1 )\n"
       << "// and the translation is t = (du, dv, dw). m = R*l + t, local to master.\n"
       << "//\n";

   const Bool_t isWedge  = (TString(tableName) == "fstWedgeOnHss");
   const Bool_t isSensor = (TString(tableName) == "fstSensorOnWedge");

   if (isWedge)
      out << "// ROW ORDER MATTERS AND Id DOES NOT for this table. StFstDb reads\n"
          << "// wedgeOnHss[iw] by row position, and FstmGeoSM.xml uses\n"
          << "// row=\"iwedgem+12*idisk\", so row = 12*disk + wedge, disk 0-2,\n"
          << "// wedge 0-11. A permuted table is applied to the WRONG wedges with\n"
          << "// no warning anywhere.\n//\n";
   if (isSensor)
      out << "// Id MATTERS AND ROW ORDER DOES NOT for this table. StFstDb decodes\n"
          << "// Id = 1000 + 3*(wedge-1) + sensor, wedge 1-36, sensor 0-2.\n//\n";

   if (!sig)
      out << "// NOTE: no uncertainties were supplied, so sigmaRot*/sigmaTr* are all\n"
          << "// zero. Zero here means UNKNOWN, not perfectly known.\n//\n";

   out << "\n#include \"tables/St_Survey_Table.h\"\n\n"
       << "TDataSet *CreateTable() {\n"
       << "    if (!TClass::GetClass(\"St_Survey\")) return 0;\n"
       << "    Survey_st row;\n"
       << "    St_Survey *tableSet = new St_Survey(\"" << tableName << "\"," << nRows << ");\n\n";

   for (Int_t ir = 0; ir < nRows; ir++) {
      const Double_t *r = rot + 9 * ir;
      const Double_t du = tr[3 * ir], dv = tr[3 * ir + 1], dw = tr[3 * ir + 2];
      const Double_t r00 = r[0], r01 = r[1], r02 = r[2];
      const Double_t r10 = r[3], r11 = r[4], r12 = r[5];
      const Double_t r20 = r[6], r21 = r[7], r22 = r[8];

      Int_t id = 0;
      if (ids)            id = ids[ir];
      else if (isSensor)  id = 1000 + ir;          // 1000 + 3*(wedge-1) + sensor, in order
      else                id = ir + 1;

      // comment[32], NUL-terminated. The hand-written tables did
      //     memcpy(&row.comment,"Identity Matrix\0",1)
      // which copies ONE byte, so every one of them reads "I".
      TString cmt;
      if (isWedge)       cmt = TString::Format("disk%d wedge%d", ir / 12, ir % 12);
      else if (isSensor) cmt = TString::Format("w%d s%d", ir / 3 + 1, ir % 3);
      else               cmt = TString::Format("row%d", ir);
      if (cmt.Length() > 31) cmt.Resize(31);

      out << "    memset(&row,0,tableSet->GetRowSize());\n"
          << "        row.Id   = " << id << ";\n";
      out << TString::Format("        row.r00  = %+.12g;\n", r00);
      out << TString::Format("        row.r01  = %+.12g;\n", r01);
      out << TString::Format("        row.r02  = %+.12g;\n", r02);
      out << TString::Format("        row.r10  = %+.12g;\n", r10);
      out << TString::Format("        row.r11  = %+.12g;\n", r11);
      out << TString::Format("        row.r12  = %+.12g;\n", r12);
      out << TString::Format("        row.r20  = %+.12g;\n", r20);
      out << TString::Format("        row.r21  = %+.12g;\n", r21);
      out << TString::Format("        row.r22  = %+.12g;\n", r22);
      out << TString::Format("        row.t0   = %+.12g;   // du [cm]\n", du);
      out << TString::Format("        row.t1   = %+.12g;   // dv [cm]\n", dv);
      out << TString::Format("        row.t2   = %+.12g;   // dw [cm]\n", dw);
      const Double_t *q = sig ? (sig + 6 * ir) : 0;
      out << TString::Format("        row.sigmaTrX  = %+.12g;\n", q ? q[0] : 0.0);
      out << TString::Format("        row.sigmaTrY  = %+.12g;\n", q ? q[1] : 0.0);
      out << TString::Format("        row.sigmaTrZ  = %+.12g;\n", q ? q[2] : 0.0);
      out << TString::Format("        row.sigmaRotX = %+.12g;\n", q ? q[3] : 0.0);
      out << TString::Format("        row.sigmaRotY = %+.12g;\n", q ? q[4] : 0.0);
      out << TString::Format("        row.sigmaRotZ = %+.12g;\n", q ? q[5] : 0.0);
      // memcpy with an EXPLICIT literal length, not strncpy + sizeof(). The .C
      // is interpreted by CINT when the table is loaded, and there strncpy on a
      // struct char array silently copies nothing -- the round-trip came back
      // with comment=''. (The hand-written tables wrote memcpy(...,1), which is
      // the same wall hit and left at one byte, so they all read "I".) memset
      // above already zeroed the field, so the NUL terminator is there.
      out << "        memcpy(row.comment,\"" << cmt.Data() << "\"," << cmt.Length() << ");\n";
      if (parForComment)
         out << TString::Format("        // alpha %+.6g  beta %+.6g  gamma %+.6g  [rad]\n",
                                parForComment[6 * ir + 3], parForComment[6 * ir + 4],
                                parForComment[6 * ir + 5]);
      out << "    tableSet->AddAt(&row);\n\n";
   }

   out << "    return (TDataSet *)tableSet;\n}\n";
   out.close();

   LOG_INFO << "StFstDb::writeSurveyTableRT: wrote " << nRows << " rows to "
            << fileName << endm;
   return kTRUE;
}
