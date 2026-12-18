/***************************************************************************
 * StFttDb.h
 * jdb Feb, 2022
 ***************************************************************************
 *
 * Description: FTT DB Utility
 ***************************************************************************/

#ifndef STFTTDB_H
#define STFTTDB_H

#ifndef StMaker_H
#include "StMaker.h"
#endif
#include "StEvent/StEnumerations.h"
#include "TVector3.h"
#include <stdint.h>
#include <map>
#include <vector>
#include "StThreeVectorD.hh"


class StFttRawHit;
class StFttCluster;
class StFttPoint;

struct FttDataWindow {
    Short_t uuid;
    UChar_t mode;
    Short_t min;
    Short_t max;
    Short_t anchor;
};


class St_fttHardwareMap;
class St_fttDataWindowsB;

class St_Survey;

class StFttDb : public TDataSet {

public: 
  StFttDb(const char *name="fttDb");
  virtual       ~StFttDb();
  int  Init();
  int  InitRun(int runNumber);
 
  void SetDebug(int v=1) {mDebug=v;}  //! debug level
  void setDebug(int v=1) {mDebug=v;}  //! debug level
  void setDbAccess(int v=1);  //! enable(1) or disable(0) offline DB access
  void setRun(int run);       //! set run# 

  static size_t uuid( StFttRawHit * h, bool includeStrip = false ) ;
  static size_t uuid( StFttCluster * c ) ;
  static size_t vmmId( StFttRawHit * h ) ;

  // HARDWARE Mapping StFttRawHits
    uint16_t packKey( int feb, int vmm, int ch ) const;
    void unpackKey( int key, int &feb, int &vmm, int &ch ) const;
    uint16_t packVal( int row, int strip ) const;
    void unpackVal( int val, int &row, int &strip ) const;
    void loadHardwareMapFromFile( std::string fn );
    void loadHardwareMapFromDb( St_fttHardwareMap * );
    void loadDataWindowsFromFile( std::string fn );
    void loadDataWindowsFromDb( St_fttDataWindowsB * );

    // FTT was retired with fixed hardware geometry; strip center/edge/length
    // tables below are compiled-in constants populated by initStripGeometry().
    void initStripGeometry();


    UChar_t plane( StFttRawHit * hit );
    UChar_t quadrant( StFttRawHit * hit );
    UChar_t fob( StFttRawHit * hit );
    UChar_t rob( StFttRawHit * hit );
    UChar_t rob( StFttCluster * clu );

    static double stripPitch; // mm
    static double gapPitch; // mm
    static double stripWidth; // mm
    static double rowLength; // mm
    static double HVStripShift; // mm
    static double DiagStripShift; // mm
    static double lowerQuadOffsetX; //mm
    static double idealPlaneZLocations[4];

    static const size_t nPlane        = 4;
    static const size_t nQuadPerPlane = 4;
    static const size_t nFobPerQuad   = 6;
    static const size_t nVMMPerFob    = 4;
    static const size_t nChPerVMM     = 64;
    static const size_t nStripGroupEdge = 8;

    //name for the cluster direction
    static TString Direction_name[nQuadPerPlane+1];
    static double FirstStripEdge[2]; //mm

    //for idealPlaneZLocations_QuadX, now using the cm as unit because that in the old version this using the cm as unit
    static double LocalStripZLocations[nPlane];
    static double idealPlaneZLocations_QuadA[nPlane];//cm
    static double idealPlaneZLocations_QuadB[nPlane];
    static double idealPlaneZLocations_QuadC[nPlane];
    static double idealPlaneZLocations_QuadD[nPlane];
    static double X_shift_QuadA[nQuadPerPlane];//mm , x shift from pin hole to (0,0)
    static double X_shift_QuadB[nQuadPerPlane];//mm , x shift from pin hole to (0,0)
    static double X_shift_QuadC[nQuadPerPlane];//mm , x shift from pin hole to (0,0)
    static double X_shift_QuadD[nQuadPerPlane];//mm , x shift from pin hole to (0,0)
    static double Y_shift_QuadA[nQuadPerPlane];//mm , y shift from pin hole to (0,0)
    static double Y_shift_QuadB[nQuadPerPlane];//mm , y shift from pin hole to (0,0)
    static double Y_shift_QuadC[nQuadPerPlane];//mm , y shift from pin hole to (0,0)
    static double Y_shift_QuadD[nQuadPerPlane];//mm , y shift from pin hole to (0,0)
    static double YX_StripGroupEdge[nStripGroupEdge]; // mm , from left to right, reference : https://drupal.star.bnl.gov/STAR/system/files/StFttPointMaker_ZhenWang_20221013_fwdsoftmeeting.pdf Slide 14
    static double D_StripGroupEdge[nStripGroupEdge]; // mm , from left to right, reference : https://drupal.star.bnl.gov/STAR/system/files/StFttPointMaker_ZhenWang_20221013_fwdsoftmeeting.pdf Slide 14
    static double X_StripGroupEdge[nStripGroupEdge]; // mm , from left to right, reference : https://drupal.star.bnl.gov/STAR/system/files/
    static double Y_StripGroupEdge[nStripGroupEdge]; // mm , from left to right, reference : https://drupal.star.bnl.gov/STAR/system/files/StFttPointMaker_ZhenWang_20221013_fwdsoftmeeting.pdf Slide 14

    static const size_t nQuad = nQuadPerPlane * nPlane; // 4 * 4 = 16 Total number of Quadrants
    static const size_t nRob = nQuad;

    static const size_t nFobPerPlane = nFobPerQuad * nQuadPerPlane; // 4 * 6 = 24 Total number of FOB
    static const size_t nFob         = nFobPerPlane * nPlane; // 24 * 4 = 96 total FOB;

    static const size_t nVMMPerQuad  = nFobPerQuad * nVMMPerFob; // 6 * 4 = 24 VMM per Quad
    static const size_t nVMMPerPlane = nVMMPerQuad * nQuadPerPlane; // 24 * 4 = 96 VMM per Plane
    static const size_t nVMM         = nVMMPerPlane * nPlane; // 96 * 4 = 384 VMM total

    static const size_t nChPerFob    = nVMMPerFob * nChPerVMM; // 4 * 64 = 256 VMM per Plane
    static const size_t nChPerQuad   = nChPerFob * nFobPerQuad; // 256 * 6 = 1536 VMM per Plane
    static const size_t nChPerPlane  = nChPerQuad * nQuadPerPlane; // 1536 * 4 = 6144 Ch per Plane
    static const size_t nCh          = nChPerPlane * nPlane; // 6144 * 4 = 24576 Ch per Plane

    static const size_t maxADC       = 1024 + 1; // 10 bits;
    static const size_t maxBCID      = 4096 + 1; // 12 bits;
    static const int minTb           = -32768 - 1000; // get the under and overflow
    static const int maxTb           = 32768 + 1000;
    
    static const size_t nRowsPerQuad       = 5; // 0 - 2 (Horizontal or Vertical) + 3, 4 for Diagonal
    static const size_t nStripOrientations = 5; // real orientations (4) + 1 for unkown                       = 5 total
    static const size_t maxStripPerRow     = 166; // max number of strips in a row (only row 0 has this many)
    
    static vector<string> orientationLabels;



    UChar_t orientation( StFttRawHit * hit );
    UChar_t getOrientation( int rob, int feb, int vmm, int row ) const;
    bool hardwareMap( int rob, int feb, int vmm, int ch, int &row, int &strip, UChar_t &orientation ) const;
    // Fills the raw hit's mapping and, from the strip tables, its centre, edges
    // and length -- all in mm, for every orientation. The edges are the PAD
    // bounds, half a dead gap outside the copper, so neighbouring pads tile
    // without overlap: the diagonal rows take them from the measured table,
    // the horizontal and vertical rows from centre -+ stripPitch/2, which is
    // the same quantity (the two agree exactly on all 152 diagonal strips).
    // A value of -1 means the strip is not in the map at all.
    bool hardwareMap( StFttRawHit * rawHit ) const;

    // ---- the diagonal strip frame ----
    // Rows 3 and 4 carry strips at 45 degrees, so a diagonal cluster is measured
    // in a frame rotated by +45 degrees about the quadrant origin and offset to
    // the strip-group edge a = D_StripGroupEdge[0]:
    //
    //     x = a + (sqrt(2)/2)( xPrime - yPrime )   xPrime = measured coordinate
    //     y = a + (sqrt(2)/2)( xPrime + yPrime )   yPrime = band offset, +-L/2
    //
    // which inverts exactly to
    //
    //     xPrime = ( x + y - 2a ) / sqrt(2)
    //     yPrime = ( y - x ) / sqrt(2)
    //
    // mm, like the rest of the strip geometry.
    //
    // STATIC because the transform depends only on the static edge constant --
    // and because StFttSlowSimMaker::computeRowStrip(), one of the three callers,
    // is itself static and has no StFttDb instance to call through.
    //
    // void, not bool: a rotation has no failure mode, and a result that is
    // always true only invites the question why it is returned.
    //
    // The SIGN of yPrime is set by the row and is the CALLER's business, because
    // the two diagonal orientations use opposite conventions: kFttDiagonalV takes
    // yPrime > 0 on row 4, kFttDiagonalH on row 3. Verified against
    // StFttSlowSimMaker::computeRowStrip(), which inverts both the same way.
    static void diagonalToLocal( double xPrime, double yPrime, double &x, double &y );
    static void localToDiagonal( double x, double y, double &xPrime, double &yPrime );

    // ---- the g2t volume_id, decoded in one place ----
    //
    // A GEANT sTGC hit carries volume_id = 100*station + 10*pentagon + layer,
    // with station and pentagon 0-based and layer 1 or 2, built by
    // g2t_stg_volume_id() as station = (numbv(1)-1)/4, plane = MOD(numbv(1)-1,4).
    // Mind the names: what g2t calls a "plane" is the PENTAGON, and its "station"
    // is the hundreds digit -- StFttDb's "plane" is that station, not the pentagon.
    //
    // Each returns -1 for a volume_id that cannot be decoded, rather than a
    // plausible number, so a bad one is reported instead of silently naming a real
    // detector element. There is deliberately no -1 before the divides: for a real
    // volume_id 10*pentagon + layer never exceeds 32 and so cannot carry into the
    // hundreds, making the subtraction a no-op on good input while turning bad
    // input (400, station 4) into a value that passes the range check.
    //
    // static, like the diagonal transforms above and for the same reason, plus one
    // more: StFttFastSimMaker holds no StFttDb at all.
    static Int_t getStationFromG2TVolumeId( Int_t volumeId );      // 0..nPlane-1
    static Int_t getLayerFromG2TVolumeId( Int_t volumeId );        // 1 or 2
    static Int_t getOrientationFromG2TVolumeId( Int_t volumeId );  // kFttVertical / kFttHorizontal

    // The AGML pentagon -> StFttDb quadrant permutation is deliberately NOT here.
    // fwd-fttdb-tracker-geometry adds quadToPent()/pentToQuad() for it, and splits
    // the two directions on purpose rather than leaning on {0,3,2,1} being its own
    // inverse. getQuadFromG2TVolumeId() belongs on top of pentToQuad() once that
    // lands, so that there is one permutation and not a second spelling of it.

    // ---- geometry offsets: from the DB (default) or the original hardcoded numbers ----
    // The X_shift_Quad* / Y_shift_Quad* / idealPlaneZLocations_Quad* statics above are
    // the ORIGINAL hardcoded numbers. They stay as the placeholder, and are exactly what
    // setUseDbGeometry(false) restores, so the old behaviour is always one call away.
    //
    // With the DB on (the default) the hardcoded origins above are NOT used at all.
    // The effective offset is built from the AGML nominal instead:
    //     AGML placeholder + stgcOnTpc + stationOnStgc[station] + pentOnStation[4*station+pent]
    // The tables were written as (StFttDb origin - AGML placeholder) + alignment, so this
    // reproduces the true position exactly while being the SAME quantity AGML computes.
    // Geometry and hit positions then come from one source rather than two kept in step
    // by hand, and an alignment iteration only has to touch the table.
    // with pent = (4 - quad) % 4: AGML orders the four pentagons A,D,C,B by rotation
    // while StFttDb numbers its quadrants A,B,C,D. That map was measured from the built
    // geometry, see FwdGeomUtils::fttChamberIndex and script/fttQuadConvention.C.
    //
    // Units: Survey translations are cm. X/Y_shift are mm, so t0/t1 are scaled by 10;
    // t2 adds straight to the z locations, which are already cm.
    //
    // Rows are taken in table order, which is what AGML's <Misalign row="N"/> indexes.
    /// Choose where the per-quadrant offsets come from. Call before InitRun.
    /// \param v true (default) = AGML placeholder plus the Geometry/ftt survey
    ///          tables; false = the original hardcoded numbers.
    void setUseDbGeometry( bool v ) { mUseDbGeometry = v; }

    /// Which source was REQUESTED. \sa geometryFromDb for what actually happened.
    bool useDbGeometry() const      { return mUseDbGeometry; }

    /// True once survey tables have actually been applied. False means the
    /// hardcoded numbers are in use, either because setUseDbGeometry(false) was
    /// called or because the tables were missing.
    bool geometryFromDb() const     { return mGeoFromDb; }

    /// Put the hardcoded offsets back and clear geometryFromDb().
    void resetGeometryToHardcoded();

    /// Apply the three Geometry/ftt survey tables to the offsets returned by
    /// xShift(), yShift() and zLoc(). Called by StFttDbMaker::InitRun; there is no
    /// need to call it directly.
    /// \param stgcOnTpc      whole-detector placement, 1 row
    /// \param stationOnStgc  one row per station
    /// \param pentOnStation  one row per pentagon, indexed 4*station + pent
    /// \return the number of tables applied, 0 if none were usable
    int  loadGeometryFromDb( St_Survey *stgcOnTpc, St_Survey *stationOnStgc, St_Survey *pentOnStation );
    // The values getGloablOffset*() actually uses. Prefer these over the statics, which
    // are only the placeholder once the DB is in play.
    /// Effective x offset of a quadrant, in mm. \param quad 0..3 \param plane 0..3
    // ---- the quadrant <-> pentagon convention, and the one index built on it --
    //
    // AGML orders the four pentagons of a station A,D,C,B by rotation about z;
    // StFttDb numbers its quadrants A,B,C,D. The permutation was measured from
    // the built geometry (script/fttQuadConvention.C). It used to be written out
    // as a local array wherever it was needed; these four functions are now the
    // only way to reach it.
    //
    // surveyRow() is THREE things at once, and they are the same number:
    //   - the row AGML's <Misalign row="N"/> indexes, which loadGeometryFromDb reads
    //   - the AGML chamber number, STFM_<row+1>
    //   - FwdHit::_genfit_plane_index for an FTT hit, i.e. which of the
    //     tracker's 16 chamber planes the hit belongs to
    // Treating them as one index is what lets StFttDb own the chamber geometry.
    static int  quadToPent( int quad );                       // -> 0..3, or -1
    static int  pentToQuad( int pent );                       // -> 0..3, or -1
    static int  surveyRow( int station, int quad );            // -> 0..15, or -1
    static bool surveyRowToStationQuad( int row, int &station, int &quad );

    /// Centre of one sTGC CHAMBER in global cm, from the DB-driven geometry.
    ///
    /// The chamber planes are axis-aligned (normal along z), so the tracker
    /// needs only this origin and not a rotation. Returns false on a bad row.
    bool chamberCentre( int row, TVector3 &o ) const;

    // ---- WRITING an alignment table ---------------------------------------
    // The FST twin of these lives in StFstDb and is deliberately separate, not
    // shared: what differs between the two is not the arithmetic but the
    // CONVENTIONS, and those are exactly what must be stated per subsystem.
    // FTT rows are POSITIONAL (row = 4*station + pent, no Id column), there are
    // three tables with three different row counts, and the namespace is
    // Geometry/ftt, and the Id column is ONE-BASED and really is read -- see the
    // note on writeSurveyTableRT. StRoot/StFttDbMaker/macro/Geometry/writeFttAlignment.C is a
    // thin CINT front end over these -- so an alignment fitter can link this
    // library and emit the table directly, with no intermediate text file.

    /// Rows in one of the three sTGC survey tables: 1 for stgcOnTpc, 4 for
    /// stationOnStgc, 16 for pentOnStation. -1 for a name that is none of them.
    /// A writer that gets this wrong produces a table that LOADS and is applied
    /// to the wrong elements, so it is checked rather than passed in.
    static int     surveyTableRows( const char *tableName );

    /// Where an iteration of a table belongs on disk, in St_db_Maker's
    /// <table>.<yyyymmdd>.<hhmmss>.C naming. The DAY in beginDate is the lane
    /// and the SECONDS field is the iteration; see macro/Geometry/README.
    /// Iterations start at 1 because the alignment day's 00:00:00 is left
    /// deliberately EMPTY, so that an sdt naming just that date resolves to the
    /// baseline rather than to an alignment.
    static TString surveyFileName( const char *dir, const char *tableName,
                                   int beginDate, int iteration );

    /// Loose sanity check on six-parameter rows: catches a unit mistake (mm for
    /// cm, mrad or degrees for rad) and a non-finite value, not a real
    /// misalignment. Returns false if anything fails, and then nothing is
    /// written.
    ///
    /// UNITS, because this is the one that bites: the Survey translations are
    /// CENTIMETRES, like every other STAR Survey table. The millimetres in this
    /// class are on the other side of loadGeometryFromDb()'s scaling -- they are
    /// the LOCAL HIT coordinate, not the table. Nothing in this writer is in mm.
    static bool    checkSurveyPars( const char *tableName, int nRows,
                                    const double *par );

    /// Emit a loadable Survey table from six parameters per row:
    /// (du, dv, dw) in CENTIMETRES and (alpha, beta, gamma) in RADIANS, flat,
    /// 6*nRows, in ROW order -- which for these tables is POSITION order,
    /// row = 4*station + pent. Use surveyRow(station, quad) to build it.
    ///
    /// The emitted Id column is row + 1, because fttGeometry_db.C stores each
    /// row under its own Id as the elementID and Geometry_ftt's element lists
    /// are PentIDs 1-16 and StationIDs 1-4. Zero-basing it would store every
    /// row one off, with elementID 0 invisible to every read and the last
    /// element missing -- and we hold INSERT but not DELETE on that database,
    /// so it could not be undone. Every file already in macro/Geometry/ftt
    /// numbers from 1.
    /// sig is optional, flat 6*nRows; 0 writes zeros and says so in the file,
    /// and zero means UNKNOWN rather than perfectly known.
    static bool    writeSurveyTableC( const char *fileName, const char *tableName,
                                      int nRows, const double *par,
                                      const double *sig = 0,
                                      const char *provenance = "" );

    /// The same emitter entered with a ROTATION MATRIX instead of six
    /// parameters, for a table that is a COMPOSITION rather than a fresh fit.
    /// The entries in this lane are ABSOLUTE, not cumulative: loadGeometryFromDb()
    /// uses each table once, as one factor of
    ///     stgcOnTpc * stationOnStgc[station] * pentOnStation[4*station+pent]
    /// so iteration N's row REPLACES iteration N-1's outright. A fit made on a
    /// geometry that already had iteration N-1 loaded produces a DELTA, and the
    /// row to write is the composition, not the delta.
    /// rot : flat, 9*nRows, ROW-major per row (r00 r01 r02 r10 ... r22)
    /// tr  : flat, 3*nRows (t0 t1 t2), CENTIMETRES
    /// parForComment : optional 6*nRows, only to print the angles in a trailing
    ///                 comment; pass 0 when the row did not come from angles.
    static bool    writeSurveyTableRT( const char *fileName, const char *tableName,
                                       int nRows, const double *rot, const double *tr,
                                       const double *sig = 0,
                                       const char *provenance = "",
                                       const double *parForComment = 0 );

    double xShift( int quad, int plane ) const { return mXShift[quad][plane]; }
    /// Effective y offset of a quadrant, in mm. \param quad 0..3 \param plane 0..3
    double yShift( int quad, int plane ) const { return mYShift[quad][plane]; }
    /// Effective z position of a quadrant, in cm. \param quad 0..3 \param plane 0..3
    double zLoc  ( int quad, int plane ) const { return mZLoc  [quad][plane]; }

    // ---- which of the pentagon's two gas foils a measurement is on -----------
    // zLoc() above is the pentagon CENTRE. The sensitive volume is not there:
    // StgmGeo1.xml stacks each STFM pentagon as
    //     PCB - Gas - PCB - Honeycomb - PCB - Gas - PCB
    // and places the two STMG gas volumes at
    //     z = -+( PENT_hcdz/2 + PENT_dz + PENT_gdz/2 ) = -+0.5841 cm
    // (PENT_dz = 0.1593, PENT_gdz = 2*PENT_dz, PENT_hcdz = PENT_dz/0.3), so the
    // foils are 1.1682 cm apart and NEITHER is at the centre.
    //
    // A point built from a single cluster therefore has a definite z, and
    // orientation says which foil it is: the diagonal strips are a second strip
    // layer etched on the SAME foil as the primary ones of the same sense (see
    // StFttSlowSimMaker.cxx, "Vertical+DiagonalV ... Horizontal+DiagonalH"), so
    //     kFttVertical,   kFttDiagonalV -> +0.5841
    //     kFttHorizontal, kFttDiagonalH -> -0.5841
    // Measured against g2t over all 16 (station, quadrant) cells; see the commit
    // message for the closure numbers.
    static double foilZOffset;                               ///< cm, half the foil separation
    /// Signed z of the foil an orientation is read out on, in cm, relative to the
    /// pentagon centre. 0 for kFttUnknownOrientation or anything out of range, so
    /// a caller with no orientation to offer keeps the old centre-plane answer.
    static double orientationZOffset( UChar_t orientation );
    /// A foil, as a z offset from the pentagon centre. Takes StFttRawHit's
    /// kFoilFront/kFoilBack. This, not orientationZOffset(), is the correct source
    /// for a point's z: see the comment on the implementation.
    static double foilZOffsetFor( UChar_t foil );

    /// Which foil a raw hit is on, from the hit if it knows and from the cabling
    /// if it does not. FEB parity is the authority on real data, so this is what
    /// makes the foil work for hits that never went through hardwareMap() -- in
    /// particular every hit read back from a MuDst, where the DAQ decoder is not
    /// in the chain and mFoil arrives as kFoilUnknown (it did not exist at all
    /// before StFttRawHit ClassDef 6, so older files have nothing to carry).
    /// Returns kFoilUnknown only for a null hit.
    static UChar_t foilForHit( const StFttRawHit* hit );

    // ---- quadrant-local -> global: UNITS ARE MIXED, and deliberately so ------
    // Both functions return a translation (dx,dy,dz) and a reflection (sx,sy,sz),
    // with sx,sy,sz in {+1,-1}. The translation is NOT in one unit:
    //
    //     dx, dy : MILLIMETRES, from X_shift_Quad* / Y_shift_Quad*
    //     dz     : CENTIMETRES, from idealPlaneZLocations_Quad*
    //
    // That is not a choice we made here: every quadrant-local x/y in the FTT
    // chain is in mm (StFttDb's strip map, StFttCluster::x(), StFttPoint::x()/y())
    // while every z in STAR is in cm, so dx,dy match what they are added to and
    // dz matches what it is added to. The mix only becomes a trap at the point
    // where the three are packed into one global vector, because
    // StFttPoint::xyz() is documented as cm.
    //
    // A CALLER MUST THEREFORE SCALE x AND y, NOT z:
    //
    //     global.set( ((x*sx)+dx)/10.0, ((y*sy)+dy)/10.0, z+dz );   // cm
    //
    // and must scale any covariance built from mm lengths by 1/100, since
    // variance goes as length squared.
    void getGloablOffset( UChar_t plane, UChar_t quad, float &dx, float &sx, float &dy, float &sy, float &dz, float &sz );
    /// \param orientation which gas foil the measurement is on; defaults to
    /// kFttUnknownOrientation, which adds no foil offset, so a caller that wants
    /// only the x/y reflection (the slow sim, going global->local) is unaffected.
    /// \param foil StFttRawHit::kFoilFront/kFoilBack, from the cluster's raw hits.
    /// When it is not kFoilUnknown this is what fixes the z (see foilZOffset); the
    /// orientation argument then only matters to callers wanting the x/y reflection.
    void getGloablOffset_ClusterPoint( UChar_t plane, UChar_t quad, float &dx, float &sx, float &dy, float &sy, float &dz, float &sz,
                                       UChar_t orientation = kFttUnknownOrientation,
                                       UChar_t foil = 0 /*StFttRawHit::kFoilUnknown*/ );
    // ---- strip geometry: where a strip physically is, in quadrant-local mm ----
    // The four orientations are two strip layers on each of two foils, running at
    // 45 degrees to each other, so an X strip and a U strip either cross inside the
    // sensitive area or they cannot have come from the same particle. That makes a
    // geometric gate possible on any pairing of clusters, which is what
    // StFttClusterPointMaker has to decide and what a charge-correlation study has
    // to control for.
    //
    // stripSegment() returns the strip's two endpoints. The precision coordinate is
    // the measured strip centre, scMapXY/scMapDiag, which is what both
    // StFttClusterMaker and StFttSlowSimMaker::computeRowStrip() now use; the
    // along-strip extent comes from the Row*_StripLength tables already loaded here.
    // Rows 0-2 are Vertical/Horizontal, rows 3-4 Diagonal, in the rotated frame
    //     x' = (x + y - 2a)/sqrt2,  y' = (y - x)/sqrt2,  a = D_StripGroupEdge[0]
    // with the sign of y' set by row AND orientation -- kFttDiagonalV runs positive
    // on row 4, kFttDiagonalH on row 3 (see StFttClusterPointMaker::MakeLocalPoints).
    // The precision coordinate of one strip, in quadrant-local mm: the single
    // place that answers "where is strip N". Everything else asks here rather
    // than recompute, which is the whole point. The formula
    // (strip-0.5)*stripPitch that StFttClusterMaker and
    // StFttSlowSimMaker::computeRowStrip() used until 2026-10-24 is this value
    // minus a CONSTANT 17.5500 mm for XY strips and 26.7400 mm for diagonals
    // (measured over every strip, spread ~1e-13, so the maps carry no per-strip
    // information beyond the offset). Both now call this and stripFromLocal(),
    // which macro/fttStripRoundTrip.C checks are exact inverses over all 805
    // strips at three sub-strip probes each, re-deriving both offsets as it
    // goes -- the property that made it safe to change them, and that would
    // have broken had either side been changed alone.
    //
    // Which is right is settled empirically, not geometrically: assuming the
    // FST->sTGC fit absorbed 17.55*(sx,sy), the residual against
    // pentOnStation.20211015 is mean -0.07 mm, rms 1.97, over all 16
    // quadrant/stations. The offset is real and our "alignment" is largely it.
    // There is NO first-principles derivation of 17.55 in the repository; it
    // would need the chamber drawing.
    //
    // Note the two offsets DIFFER, so a single added constant cannot fix both
    // XY and diagonal strips -- which is why this is a lookup and not a number.
    bool stripCenter( int row, int strip, UChar_t orientation, double &center ) const;

    // Everything hardwareMap() puts on a raw hit about where its strip is, in
    // one call: centre, the two edges and the length, quadrant-local mm, for
    // every orientation. The edges are the PAD bounds -- half a dead gap
    // outside the copper, so neighbouring pads tile without overlap. The
    // diagonal rows have a measured edge table; the XY rows do not, and take
    // centre -+ stripPitch/2, which is the same quantity (the two agree exactly
    // on all 152 diagonal strips). -1 means the strip is not in the map.
    //
    // hardwareMap() itself now goes through this, so a maker that builds raw
    // hits outside the DAQ path -- StFttSlowSimMaker does -- can fill the same
    // fields the same way instead of leaving them unset. They are NOT
    // initialised by StFttRawHit's constructors, so "unset" means whatever was
    // on the stack.
    bool stripEdges( int row, int strip, UChar_t orientation,
                     float &center, float &leftEdge, float &rightEdge, float &length ) const;

    // The inverse: which strip does a quadrant-local precision coordinate fall
    // on? Uses the same maps, so it round trips with stripCenter() by
    // construction rather than by two formulas agreeing.
    bool stripFromLocal( int row, UChar_t orientation, double precisionCoord,
                         int &strip, double &offsetInStrip ) const;

    bool stripSegment( int row, int strip, UChar_t orientation,
                       double &x1, double &y1, double &x2, double &y2 ) const;

    // True if the two strips cross within both of their lengths. tolerance (mm)
    // widens each segment at both ends, for the strip width and for the fact that
    // a cluster's position is not exactly its max-ADC strip centre.
    // crossX/crossY get the crossing point when there is one.
    bool stripsCross( int rowA, int stripA, UChar_t orientA,
                      int rowB, int stripB, UChar_t orientB,
                      double &crossX, double &crossY, double tolerance = 0.0 ) const;

    /// Quadrant-local -> global STAR position, in cm: the whole transform, once.
    ///
    /// Prefer this to calling getGloablOffset() and doing the arithmetic. It is the
    /// same expression the comment above prescribes, in the one place that owns the
    /// geometry, so a caller cannot get the unit scaling or the order of the
    /// reflection wrong -- and the order matters: dx,dy are already expressed in the
    /// reflected (global) frame, so reflecting the SUM displaces the quadrant by
    /// 2*|d|, which is up to 21 cm.
    ///
    /// \param point a point carrying its own plane, quadrant and local x,y in mm
    /// \return global position in cm; (0,0,0) for a null point
    StThreeVectorD getGlobal( const StFttPoint *point );

    /// The same transform for a caller that has no StFttPoint.
    /// \param xLocal,yLocal quadrant-local, in MILLIMETRES
    /// \param zLocal in CENTIMETRES, normally 0 -- the global z comes from the geometry
    StThreeVectorD getGlobal( UChar_t plane, UChar_t quad, double xLocal, double yLocal, double zLocal = 0.0 );
    // The inverse of hardwareMap(): which channel reads a given strip. Note that
    // (row,strip) is AMBIGUOUS on its own -- the same pair exists once per
    // orientation in the real map (H and V, or DiagonalH and DiagonalV on rows
    // 3,4) -- so rob is needed to resolve it, and orientation is in/out: pre-set
    // it to pick a specific one, or leave it kFttUnknownOrientation to take
    // whichever comes first. A caller that gets this wrong puts charge on the
    // wrong strip, which is why there is no overload that drops rob.
    bool reverseHardwareMap(int &rob, int &feb, int &vmm, int &ch, int plane, int quad, int row, int strip, UChar_t &orientation) const;

    enum TimeCutMode {
      CalibratedBunchCrossingMode = 0,
      TimebinMode = 1
    };

    void setTimeCut(TimeCutMode mode, int low=-70, int high=30)
    {
        mUserDefinedTimeCut = true;
        mTimeCutMode=mode; 
        mTimeCutLow=low; 
        mTimeCutHigh=high;
    }

    void getTimeCut( StFttRawHit * hit, int &mode, int &l, int &h );

    // ---- per-run VMM time anchors (Calibrations/ftt/fttDataWindowsB) ------------
    // VMM dbcid anchors are reset at random at every run start, so an anchor is only
    // meaningful for the run it was measured in. STAR DB entries carry a begin time
    // only, so St_db_Maker hands a run with no entry of its own the PREVIOUS run's
    // entry. Hence the RUN STAMP written by script/fttDataWindow_db.C into the spare
    // slot 384 (uuid -1, min = run/10000, max = run%10000), and anchors are used only
    // when StFttDbMaker has confirmed stamp == run being reconstructed.
    /// Run number the loaded data-window entry was measured for, -1 if the entry
    /// carries no stamp (the legacy global entry).
    int  dataWindowStampRun() const            { return mDwStampRun; }

    /// Declare whether the loaded anchors may be used. Set by StFttDbMaker once it
    /// has compared dataWindowStampRun() with the run being reconstructed; do not
    /// call it from anywhere else.
    void setDataWindowAnchorsValid( bool v )   { mDwAnchorsValid = v; }

    /// True if getAnchor() can return a stored anchor for this run.
    bool dataWindowAnchorsValid() const        { return mDwAnchorsValid; }
    // true, with the anchor, only if anchors are validated for this run AND this VMM
    // has one (anchor -1 in the table = no usable calibration for that VMM)
    /// Stored dbcid anchor for a hit's VMM.
    /// \param hit     the raw hit, used only for its VMM id
    /// \param anchor  set to the stored anchor on success, untouched otherwise
    /// \return true only if the anchors are valid for this run AND this VMM has one;
    ///         false means the caller must derive the anchor itself.
    bool getAnchor( StFttRawHit * hit, Short_t &anchor );
    // Forget any previously loaded windows/anchors/stamp. Called before every load so a
    // run whose fetch fails cannot silently keep the previous run's entry.
    /// Forget the loaded windows, anchors and stamp. Called before every load so a
    /// failed one cannot leave the previous run's values in place.
    void clearDataWindows() { dwMap.clear(); mDwStampRun = -1; mDwAnchorsValid = false; mDwFallbackWarned = false; }

 private:
  bool   mUseDbGeometry = true;          //!< requested source, \sa setUseDbGeometry
  bool   mGeoFromDb     = false;         //!< true once survey tables were applied
  double mXShift[nQuadPerPlane][nPlane]; //!< effective x offset per [quad][plane], mm
  double mYShift[nQuadPerPlane][nPlane]; //!< effective y offset per [quad][plane], mm
  double mZLoc  [nQuadPerPlane][nPlane]; //!< effective z position per [quad][plane], cm

  int   mDbAccess=1;                     //! enable(1) or disabe(0) DB access
  int   mRun=0;                          //! run#
  // int   mDebug=1;                     //! >0 dump tables to text files    
  int   mDebug=0;                        //! >0 dump tables to text files    

  bool mUserDefinedTimeCut = false;
  // Returned by getTimeCut() for a VMM with no data-window entry. These used to have
  // no initializer, so such a VMM got an undefined mode and window -- and since
  // StFttClusterMaker defaults to kTimeCutModeDB, that reaches every chain that does
  // not call SetTimeCut() (BFC production, simulation). A VMM is "missing" when no
  // fttDataWindowsB entry was loaded at all (query time before 2021-10-01, no DB
  // access), when an entry's uuid column skips ids, or when the hit's vmmId is out of
  // range. Default = calibrated time, [-65, 100]: exactly the global DB entry in use
  // since 2021-10-01, so a missing entry behaves like the DB default.
  TimeCutMode mTimeCutMode = CalibratedBunchCrossingMode;
  int mTimeCutLow  = -65;
  int mTimeCutHigh = 100;
  bool mDwFallbackWarned = false;  //!< getTimeCut() has already warned about a missing entry

  std :: map< uint16_t , uint16_t > mMap;
  std :: map< uint16_t , std::vector<uint16_t> > rMap; // reverse map -- a given (row,strip) has one channel per orientation (H and V both exist at the same row/strip in the real hardware map, confirmed by scanning the forward map), so this must hold all of them, not just the last one loaded
  //  data windows map
  std :: map< uint16_t , FttDataWindow > dwMap;
  int  mDwStampRun = -1;          //!< run the loaded entry was measured for, -1 = unstamped
  bool mDwAnchorsValid = false;   //!< anchors may be used, \sa setDataWindowAnchorsValid
  std :: map< int , Float_t > scMapXY; // strip center map 
  std :: map< int , Float_t > scMapDiag; // strip center map 
  std :: map< int , Float_t > slMapRow1; // strip length map Row1
  std :: map< int , Float_t > slMapRow2; // strip length map Row2
  std :: map< int , Float_t > slMapRow3; // strip length map Row3
  std :: map< int , Float_t > slMapRow4; // strip length map Row4
  std :: map< int , Float_t > slMapRow5; // strip length map Row5
  std :: map< int , Float_t > seMapDiagLeft; // strip left edge map, just for the diagonal strips 
  std :: map< int , Float_t > seMapDiagRight; // strip right edge map, just for the diagonal strips

  ClassDef(StFttDb,1)   //StAF chain virtual base class for Makers        
};

#endif

