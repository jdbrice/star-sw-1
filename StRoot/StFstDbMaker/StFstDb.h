/* $Id: StFstDb.h */

#ifndef StFstDb_hh
#define StFstDb_hh

#include "StObject.h"
#include "THashList.h"
#include "TGeoMatrix.h"
#include "TVector3.h"
#include "StEvent/StFstConsts.h"

class Survey_st;
class fstPedNoise_st;
class fstControl_st;
class fstGain_st;
class fstMapping_st;
class fstChipConfig_st;


/**
 * FST calibration/geometry database access proxy.
 *
 * relation within STAR frame
 * FstOnGlobal = Tpc2Magnet * Fst2Tpc *    Hss2Fst     * Wedge2Hss * Sensor2Wedge * PS

 * Naming of roatation matrices in this maker :
 * positionGlobal  = tpc2Global * fst2Tpc * hss2Fst * wedge2Hss * sensor2Wedge * positionOnSensor

 * numbering
 * Id  = 1000 + (wedge-1)*3 + sensor
 * 1<= wedge <= 36
 * 0<= sensor <= 2
 *
 *
 * \author Shenghui Zhang
 * \date Oct 2021
 */
class StFstDb : public StObject
{

public:
   StFstDb();
   THashList *getRotations() const                                                {return mgRotList; }
   /// The TPC's own alignment. Kept for reference and NOT part of the composed
   /// sensor-on-global matrix: AGML misaligns FSTM in CAVE with Geometry/fst/*
   /// only, so applying it would move the hits out of the frame of the GenFit
   /// planes built from those same TGeo nodes. See setGeoHMatrices().
   const TGeoHMatrix *getGeoHMatrixTpcOnGlobal() const                            {return mGeoHMatrixTpcOnGlobal; }
   const TGeoHMatrix *getGeoHMatrixFstOnTpc() const                               {return &mGeoHMatrixFstOnTpc; }
   /// hssOnFst is per half (halfId(wedge)) and fstWedgeOnHss per wedge, so both
   /// take an index now; the old no-argument form silently returned row 0.
   const TGeoHMatrix *getGeoHMatrixHssOnFst(int half) const                     {return &mGeoHMatrixHssOnFst[half]; }
   const TGeoHMatrix *getGeoHMatrixWedgeOnHss(int wedge) const                   {return &mGeoHMatrixWedgeOnHss[wedge - 1]; }
   const TGeoHMatrix *getGeoHMatrixSensorOnWedge(int wedge, int sensor) const {return &mGeoHMatrixSensorOnWedge[wedge - 1][sensor]; }

   /// GEANT g2t volume_id -> reco numbering. One place, so simulation and
   /// reconstruction cannot drift. All three return -1 if the id is not FST.
   /// See StFstDb.cxx for the measured GEANT-wedge -> phi-sector map.
   int getModuleFromG2TVolumeId(int volumeId) const;   ///< module 1-12 within the disk
   int getWedgeFromG2TVolumeId(int volumeId) const;    ///< reco wedge 1-36
   int getSensorFromG2TVolumeId(int volumeId) const;   ///< 0 inner, 1/2 outer halves
   int getDiskFromG2TVolumeId(int volumeId) const;     ///< disk 1-3 (the id digit is 4-6)
   static const TGeoHMatrix *getHMatrixSensorOnGlobal(int wedge, int sensor);

   // ---- the flat sensor index, 0..kFstNumSensors-1 ---------------------------
   // One number per sensor, (wedge-1)*kFstNumSensorsPerWedge + sensor. It is
   // the same flattening sensorSurveyId() already uses, without the +1000 tag,
   // and it is what StMuFstHit carries as mHardwarePosition-1 and what the
   // forward tracker uses as its GenFit plane index. Keeping the pack/unpack
   // here means callers never re-derive it, which is where the disk-1-vs-0 and
   // wedge-1-36-vs-0-11 mix-ups come from.
   static int  sensorIndex(int wedge, int sensor);              ///< 0..107, -1 if out of range
   static bool decodeSensorIndex(int index, int &wedge, int &sensor);
   static int  sensorIndexWedge (int index);                    ///< 1..36, 0 if out of range
   static int  sensorIndexSensor(int index);                    ///< 0..2,  -1 if out of range
   static const TGeoHMatrix *getHMatrixSensorOnGlobal(int index);   ///< by flat index

   // ---- reading a placement matrix -------------------------------------------
   // TGeoHMatrix::GetTranslation() and GetRotationMatrix() hand back bare
   // double arrays, and the rotation one is ROW-major: a node's local axes
   // expressed in global coordinates are its COLUMNS, elements [0],[3],[6] for
   // local x and [1],[4],[7] for local y. Reading rows instead gives the
   // transpose, i.e. the inverse rotation, which is a mirrored plane and a bug
   // that is invisible on a sensor at phi = 0. These do it once, here.
   //
   // The matrix is taken by const reference (TGeoHMatrix is a TObject, too
   // heavy to copy) and the vector is returned BY VALUE -- returning TVector3&
   // would either dangle or need a static.
   static TVector3 matrixOrigin(const TGeoHMatrix &m);   ///< translation, cm
   static TVector3 matrixLocalX(const TGeoHMatrix &m);   ///< local x axis in global, unit
   static TVector3 matrixLocalY(const TGeoHMatrix &m);   ///< local y axis in global, unit
   static TVector3 matrixLocalZ(const TGeoHMatrix &m);   ///< local z axis in global, unit

   // ---- writing a Geometry/fst Survey table as a StarDb .C file -------------
   //
   // These exist so an alignment result can be turned into a loadable table
   // WITHOUT hand-editing a .C file, and without anyone having to rediscover
   // the three conventions that silently scramble a table if guessed wrong.
   // See StRoot/StFstDbMaker/macro/writeFstAlignment.C for a worked call and
   // macro/HOWTO_alignment.txt for the how-to handed to the person producing
   // the numbers.
   //
   // THE INPUT, per element, is the six small misalignment parameters in the
   // element's LOCAL frame -- the same (du, dv, dw, alpha, beta, gamma) that
   // Xihe Han's alignment fits (FST Zero Field Alignment QA, 2026-09-22):
   //
   //     delta_u = du - gamma*v + (du/dw)(dw + alpha*v - beta*u)
   //     delta_v = dv + gamma*u + (dv/dw)(dw + alpha*v - beta*u)
   //
   // so alpha and beta tilt the plane out of w and gamma rotates it in plane.
   // To first order that is exactly the Survey table's own convention,
   //
   //     R ~ (    1   -gamma   beta  )
   //         ( gamma      1   -alpha )
   //         ( -beta  alpha      1   )
   //
   // which is why the mapping is direct. writeSurveyTableC writes the EXACT
   // orthonormal Rz(gamma)Ry(beta)Rx(alpha) rather than that approximation;
   // the two agree to O(angle^2), i.e. ~1e-6 for the mrad-scale angles seen
   // here, and the exact form keeps TGeoHMatrix happy.
   //
   // UNITS: translations in CENTIMETRES, angles in RADIANS. Both are what the
   // Survey table stores; neither is checked anywhere downstream, so a table
   // in mm or mrad loads cleanly and is simply wrong by 10x or 1000x.
   //
   // ROW ORDER vs Id -- these two tables do NOT work the same way:
   //   fstWedgeOnHss     read by ROW POSITION, not by Id. StFstDb takes
   //                     wedgeOnHss[iw] for wedge iw, and FstmGeoSM.xml uses
   //                     row="iwedgem+12*idisk". So row = 12*disk + wedge,
   //                     disk 0-2, wedge 0-11, and Id is decorative. A table
   //                     in the wrong order is applied silently to the wrong
   //                     wedges.
   //   fstSensorOnWedge  read by Id, decoded as Id = 1000 + 3*(wedge-1) +
   //                     sensor, wedge 1-36, sensor 0-2. Order does not matter.

   /// Write one Geometry/fst Survey table as a StarDb .C file.
   /// par  : FLAT, 6*nRows doubles, row-major, each row
   ///        { du, dv, dw, alpha, beta, gamma } in { cm, cm, cm, rad, rad, rad }
   /// sig  : FLAT, 6*nRows in the SAME order, the 1-sigma uncertainties
   ///        { sigTrX, sigTrY, sigTrZ, sigRotX, sigRotY, sigRotZ }; 0 means
   ///        "not supplied", which writes zeros and says so in the file.
   /// ids  : nRows Survey Id values, or 0 to use this table's default rule.
   /// Returns false and writes nothing if the parameters fail checkSurveyPars.
   static Bool_t writeSurveyTableC(const Char_t *fileName,
                                   const Char_t *tableName,
                                   Int_t nRows,
                                   const Double_t *par,
                                   const Double_t *sig = 0,
                                   const Int_t *ids = 0,
                                   const Char_t *provenance = "");

   /// The same writer, entered with a ROTATION MATRIX instead of six
   /// parameters, for a table that is a COMPOSITION rather than a fresh fit.
   /// The entries in this lane are ABSOLUTE, not cumulative: StFstDb uses the
   /// table once, as the wedgeOnHss factor of
   ///     fstOnTpc * hssOnFst * wedgeOnHss * sensorOnWedge
   /// so iteration N's row REPLACES iteration N-1's outright. If a fit was
   /// made on geometry that already had iteration N-1 loaded, its result is a
   /// DELTA and the row to write is the composition, not the delta.
   /// rot : FLAT, 9*nRows, ROW-major per row (r00 r01 r02 r10 ... r22)
   /// tr  : FLAT, 3*nRows (t0 t1 t2) in CENTIMETRES
   /// parForComment : optional 6*nRows, only to print the angles in a trailing
   ///                 comment; pass 0 when the row did not come from angles.
   static Bool_t writeSurveyTableRT(const Char_t *fileName,
                                    const Char_t *tableName,
                                    Int_t nRows,
                                    const Double_t *rot,
                                    const Double_t *tr,
                                    const Double_t *sig = 0,
                                    const Int_t *ids = 0,
                                    const Char_t *provenance = "",
                                    const Double_t *parForComment = 0);

   /// StarDb file name: <dir>/<table>.<yyyymmdd>.<hhmmss>.C, where the stamp
   /// IS the table's beginTime. The DAY is the lane and the SECONDS field is
   /// the iteration number: <yyyy><mm>15 is the survey baseline, <yyyy><mm>16
   /// the alignment lane, so a first Run 22 alignment is 20211016 / 000001 and
   /// a second 000002. iteration <= 0 becomes 1, because the alignment day's
   /// 00:00:00 must stay empty. Warns if the day is outside 15-20.
   static TString surveyFileName(const Char_t *dir, const Char_t *tableName,
                                 Int_t beginDate, Int_t iteration = 1);

   /// Sanity-check parameters before writing: finite, angles small enough for
   /// the first-order picture to mean anything, translations not absurd.
   /// Prints every offending row. Returns false if any row fails.
   static Bool_t checkSurveyPars(const Char_t *tableName, Int_t nRows,
                                 const Double_t *par);

   // ---- nominal disk z, and where the silicon actually sits ------------------
   // A wedge is mounted on the FRONT or the BACK of its disk, alternating with
   // wedge parity, and the silicon is offset from the disk's nominal z by a
   // different amount for the inner and the outer sensors. FstmGeoSM.xml:
   //
   //   zdisk              = {151.750, 165.248, 178.781}
   //   innersilicon_z     = ibase2 + HybridThickness + 0.03/2        = 1.7419
   //   outersilicon_z     = sRingThickness - HybridThickness - 0.03/2 = 0.3469
   //   modulus2           = {0,1,0,1,0,1,0,1,0,1,0,1}
   //
   // and the back wedges (which also carry <Rotation alphax="180">) are the ones
   // with modulus2 == 0 on disks 1 and 3, but modulus2 == 1 on disk 2 -- the
   // parity is INVERTED on disk 2, which is why a single formula gets one disk
   // wrong. Measured per (disk, wedge, sensor) with script/zOffsetMap.C: inner
   // -+1.7419, outer -+0.3469, rms 0.003 cm, and the disk-2 flip confirmed on
   // all 12 wedges.
   //
   // StFstHitMaker used to assign the bare nominal disk z to every hit, i.e. the
   // front/back mean, leaving every hit 1.742 cm (inner) or 0.347 cm (outer) from
   // the silicon it was measured on. 0 of 6812 hits in a 2000-event closure run
   // landed within 1.5 mm of the right z.
   static double diskNominalZ(int disk);               ///< disk 1-3 -> cm, 0 if out of range
   /// +1 front (+z) / -1 back, from kFstzFilp and kFstzDirct; 0 if out of range.
   /// Which way round depends on fstmConfig(), below.
   static int    wedgeOrientation(int disk, int wedge);

   // ---- which way the wedges are mounted ----------------------------------
   // Same meaning and the same two values as FSTG_fstmconfig in FstmGeoM.xml /
   // FstmGeoSM.xml, so one word covers the XML and the reco:
   //
   //   kFstmAsInstalled (2)  DEFAULT. The mounting parity of the real detector,
   //                         seen on it and on the installation photographs;
   //                         Flemming's mirror of 2026-08-10, AGML wholewedge
   //                         version 2.0, modulus2 {1,0,1,0,...}. This is what
   //                         y2022c / ft2022c build, and what DATA needs.
   //   kFstmPreMirror   (1)  The parity every geometry carried before the
   //                         mirror: AGML wholewedge version 1.0, modulus2
   //                         {0,1,0,1,...}. Needed to reconstruct anything
   //                         generated on FSTMv1, FSTMv1s, FSTMv1m or FSTMv1sm,
   //                         i.e. on y2022..y2025, dev2021, dev2022, dev2022m,
   //                         dev2022sm or dev2026 -- every sample that existed
   //                         before 2026-10-25.
   //
   // The two differ by 2 x 1.7419 cm on an inner sensor and 2 x 0.3469 cm on an
   // outer one, at every one of the 36 wedges, and by nothing in x or y.
   // Reconstructing a sample with the wrong one puts the hit on the wrong face
   // of its disk. The default is deliberately the real detector and not the
   // old samples, exactly as Flemming set the module default in the XML.
   enum EFstmConfig { kFstmPreMirror = 1, kFstmAsInstalled = 2 };
   static void   setFstmConfig(int config);   ///< kFstmPreMirror or kFstmAsInstalled
   static int  fstmConfig();                  ///< default kFstmAsInstalled

   // ---- the flip changes z, and must NOT change phi ------------------------
   // Confirmed on the detector with Flemming, 2026-10-29: the mirrored mounting
   // is real, and so is the z change that comes with it. What does NOT change is
   // the strip-to-phi relation: a given phi strip sits at the same global azimuth
   // as it always did, which is why production's phi convention survives the
   // 117M-hit residuals (per-wedge corrections of 1-3 mrad, where a mirrored phi
   // would be 15 deg).
   //
   // AGML cannot express that split. It implements the flip as a 180 deg rotation
   // about the wedge's local x axis, which moves the silicon to the other face
   // (right) AND mirrors the sensor's local phi about the wedge bisector (wrong).
   // So a geometry-driven decode -- anything that turns a strip into a position
   // using the FTUS node matrix and shape, as the planar track fit does -- picks
   // up a phi mirror that the detector does not have, up to 15 deg for an outer
   // sensor and 30 deg across the inner one. Measured in the live chain: the
   // stored hit and the geometry decode disagree by up to 25 deg in phi while
   // agreeing in R to the micron.
   //
   // Hence the two senses of this one switch:
   //
   //   kFstmAsInstalled (2, DEFAULT)  z  = the installed face (wedgeOrientation)
   //                                  phi= FLIPPED BACK, i.e. the same phi as
   //                                       before the XML wedge flip
   //   kFstmPreMirror   (1)           z  and phi both as they were before the
   //                                       flip -- for reproducing samples built
   //                                       on the pre-mirror geometry
   //
   // stripPhi() below is deliberately INDEPENDENT of this setting: it already
   // produces the as-installed phi in both configurations, because the detector's
   // strip-to-phi relation never changed. The flip is only ever applied to phi
   // taken FROM THE GEOMETRY, through the two helpers here.
   static bool   mirrorAgmlLocalPhi();                  ///< true for kFstmAsInstalled
   /// Mirror a sensor-shape local azimuth about the WEDGE bisector (local 360 deg),
   /// which is what undoes AGML's 180 deg x-rotation. Mirroring about each sensor's
   /// own bisector would be wrong: the wedge mirror also exchanges the two outer
   /// halves, and this reproduces that. Returns phiLocalDeg unchanged when
   /// mirrorAgmlLocalPhi() is false, so a caller can apply it unconditionally.
   static double agmlLocalPhi(double phiLocalDeg);
   static double sensorZOffset(int disk, int wedge, int sensor); ///< signed cm from the disk nominal
   static double sensorZ(int disk, int wedge, int sensor);       ///< diskNominalZ + sensorZOffset

   // ---- strip -> position, the ONE implementation ---------------------------
   // Moved here verbatim from StFstHitMaker so that the producer, the slow
   // simulation and anything that has to rebuild a hit from its strips all read
   // the convention from one place. Before this, StFstHitMaker held it,
   // StFstSlowSimMaker held the same algebra inverted, and StFwdHitLoader
   // patched its output -- three copies of kFstzFilp x kFstzDirct and two of
   // kFstStripGapPhi, which is why a change to one of them could not be made
   // safely. TrackFitter.h keeps its own GEOMETRY-driven version on purpose
   // (the fit must work from the AGML shape, and that one follows the wedge
   // mirror automatically); script/checkStripMap.C is what keeps the two models
   // from drifting apart.
   //
   // phiStrip is a double on purpose: clustering makes it a charge-weighted
   // mean, and truncating it to int costs a third of a pitch.
   static double stripR  (int rStrip);                                    ///< cm, 0 out of range
   static double stripPhi(int disk, int wedge, int sensor,
                          int rStrip, double phiStrip);                   ///< rad, 0 out of range
   /// Nominal-frame CARTESIAN position of a strip, cm. Returns false (and leaves
   /// xyz untouched) if any index is out of range. z is sensorZ(), so it follows
   /// fstmConfig(); x,y are r and phi of the strip in the ideal detector, which
   /// is already a coordinate in the frame the survey matrices call "local".
   static bool   stripPosition(int disk, int wedge, int sensor,
                               int rStrip, double phiStrip, double xyz[3]);

   // ---- survey-table index convention ------------------------------------
   // fstSensorOnWedge rows are addressed by the Id COLUMN, not by their
   // position in the table: the reader below takes Id and derives (wedge,
   // sensor) from it, so row order is irrelevant and a row carrying the wrong
   // Id lands on the wrong sensor however it is ordered. (The FTT is the other
   // way round -- its rows are positional, see StFttDb::surveyRow.)
   //
   // Anyone WRITING a table needs sensorSurveyId(); the reverse is what the
   // reader uses, and what a check macro needs to say which sensor a row is.
   // wedge is 1..kFstNumWedges and sensor 0..kFstNumSensorsPerWedge-1, the
   // human-friendly numbering the rest of this class uses.
   static int  sensorSurveyId(int wedge, int sensor);
   static bool decodeSensorSurveyId(int id, int &wedge, int &sensor);

   /// The half of the support structure a wedge is mounted on: the row of
   /// Geometry/fst/hssOnFst that applies to it. 0 for the x>0 half, 1 for x<0;
   /// -1 if the wedge index is out of range. See StFstDb.cxx for why it is
   /// derived from the wedge azimuth rather than from a wedge-number cut.
   static int  halfId(int wedge);

   // ---- sensor-local <-> global ------------------------------------------
   // The same convenience StFttDb::localToGlobal()/globalToLocal() give for an
   // sTGC quadrant, so a caller does not have to fetch the matrix and remember
   // which of LocalToMaster/MasterToLocal it wanted. The matrix is the fully
   // composed tpc2Global * fst2Tpc * hss2Fst * wedge2Hss * sensor2Wedge, so
   // these move with the survey tables -- which is the point: a hit and the
   // GenFit plane it is fitted on have to come from the same place.
   //
   // wedge 1..36, sensor 0..2. Units are cm, as TGeo uses. False means the
   // index was out of range or the geometry has not been loaded.
   static bool sensorLocalToGlobal(int wedge, int sensor, const double l[3], double g[3]);
   static bool globalToSensorLocal(int wedge, int sensor, const double g[3], double l[3]);

   const fstPedNoise_st *getPedNoise() const 		{return mFstPedNoise;}
   const fstGain_st *getGain() const     		{return mFstGain;    }
   const fstMapping_st *getMapping() const  		{return mFstMapping; }
   const fstControl_st *getControl() const  		{return mFstControl; }
   const fstChipConfig_st *getChipStatus() const 	{return mFstChipStatus; }
      
   /// nRows, when given, is the row count of each of the four survey tables in
   /// the same order, so a short table is caught instead of read past the end.
   int setGeoHMatrices(Survey_st **tables, const int *nRows = 0);
   void setPedNoise(fstPedNoise_st *pedNoise) 	    { mFstPedNoise   = pedNoise;   }
   void setGain(fstGain_st *gain)		    { mFstGain       = gain;       }
   void setMapping(fstMapping_st *mapping)    	    { mFstMapping    = mapping;    }
   void setControl(fstControl_st *control)    	    { mFstControl    = control;    }
   void setChipStatus(fstChipConfig_st *chipStatus) { mFstChipStatus = chipStatus; }
   
   virtual void Print(Option_t *opt = "") const;

private:
   int moduleFromSector(int sector) const;  ///< phi/30deg sector -> module 1-12, from kFstphiStart/Stop

   enum { kFstNumHss = 2 };     ///< halves of the support structure = rows of hssOnFst

   static THashList 	*mgRotList; ///< A list of TGeoHMatrix transormations for each FST sensor
   static int          mgFstmConfig; ///< see setFstmConfig(); default kFstmAsInstalled
   TGeoHMatrix *mGeoHMatrixTpcOnGlobal;
   TGeoHMatrix mGeoHMatrixFstOnTpc;
   /// hssOnFst has one row per HALF and fstWedgeOnHss one row per WEDGE, so both
   /// are arrays. They used to be single matrices filled from row 0 and applied
   /// to all 36 wedges -- see the comment on halfId() in StFstDb.cxx.
   TGeoHMatrix mGeoHMatrixHssOnFst[kFstNumHss];
   TGeoHMatrix mGeoHMatrixWedgeOnHss[kFstNumWedges];
   TGeoHMatrix mGeoHMatrixSensorOnWedge[kFstNumWedges][kFstNumSensorsPerWedge];

   fstPedNoise_st 	*mFstPedNoise;
   fstGain_st 		*mFstGain;
   fstMapping_st 	*mFstMapping;
   fstControl_st 	*mFstControl;
   fstChipConfig_st 	*mFstChipStatus;
   
   ClassDef(StFstDb, 1)
};

#endif
