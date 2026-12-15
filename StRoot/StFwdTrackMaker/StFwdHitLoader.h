#ifndef ST_FWD_HIT_LOADER_H
#define ST_FWD_HIT_LOADER_H

#ifndef __CINT__
#include "StFwdTrackMaker/include/Tracker/FwdHit.h"
#include "StFwdTrackMaker/include/Tracker/FwdDataSource.h"
#include "StEvent/StFstConsts.h"   // kFstrStart[], kFstStripPitchR for rasterizer fix
#else
class FwdHit;
#endif

class StEvent;
class StMuDstMaker;
class St_g2t_fts_hit;
class StFcsDb;


class FstRasterizer {
  public:
    FstRasterizer( double r = 3.0, double phi = 0.0040906154 ) {
        mRasterR = r;
        mRasterPhi = phi;
    }
    void setRPhi( double r, double phi ) {
        mRasterR = r;
        mRasterPhi = phi;
    }
    ~FstRasterizer() {}

    TVector3 raster(TVector3 p0) {
        TVector3 p = p0;
        double r = p.Perp();
        double phi = p.Phi();
        const double minR = 5.0;
        //AAA NOTE: mRasterR=3.0 cm does NOT match kFstStripPitchR=2.875 cm, causing position
        //  biases of 0.06–0.94 cm per strip (growing outward).  Fixing rasterR to 2.875 cm
        //  and sigma to pitch/sqrt12 made things WORSE (hit-search windows too tight with
        //  GEANT path).  Root fix: enable RunFstChain=true and use StFstFastSimMaker STEVENT
        //  path which has correct strip centers (from RSegment[]) and positionError=dr/sqrt12.
        //  Leave rasterR=3.0 cm for now to keep GEANT path stable.
        p.SetPerp(minR + (std::floor((r - minR) / mRasterR) * mRasterR + mRasterR / 2.0));
        p.SetPhi(-TMath::Pi() + (std::floor((phi + TMath::Pi()) / mRasterPhi) * mRasterPhi + mRasterPhi / 2.0));
        return p;
    }
    double mRasterR, mRasterPhi;
};

class StFwdHitLoader {
 public:
    StFwdHitLoader() : 
    mFttDataSource(StFwdHitLoader::DataSource::STEVENT), 
    mFstDataSource(StFwdHitLoader::DataSource::STEVENT), 
    mEpdDataSource(StFwdHitLoader::DataSource::STEVENT) 
    {}
    ~StFwdHitLoader() {}
    void clear() {
      #if !defined (__CINT__)
        mFwdHitsFtt.clear();
        mFwdHitsFst.clear();
        mFwdHitsEpd.clear();
      #endif

        // clear vectors for visualization OBJ hits
        mSpacepointsFtt.clear();
        mSpacepointsFst.clear();
        mSpacepointsEpd.clear();
    }

  #if !defined(__CINT__) && !defined(__CLING__)
    /********************************/
    // Load hits from the FTT detector (location based on mFttDataSource)
    //  * @param mcTrackMap : map of mc tracks
    //  * @param hitMap : FTT hitmap to populate
    //  * @return number of hits loaded
    //  * @note: This function is called by StFwdTrackMaker::Make()
    int loadFttHits( FwdDataSource::McTrackMap_t &mcTrackMap, FwdDataSource::HitMap_t &hitMap );
    int loadFttPointsFromStEvent( FwdDataSource::McTrackMap_t &mcTrackMap, FwdDataSource::HitMap_t &hitMap );
    int loadFttPointsFromGEANT( FwdDataSource::McTrackMap_t &mcTrackMap, FwdDataSource::HitMap_t &hitMap );

    /********************************/
    // Load hits from the FST detector (location based on mFstDataSource)
    //  * @param mcTrackMap : map of mc tracks
    //  * @param hitMap : FST hitmap to populate
    //  * @return number of hits loaded
    //  * @note: This function is called by StFwdTrackMaker::Make()
    int loadFstHits( FwdDataSource::McTrackMap_t &mcTrackMap, FwdDataSource::HitMap_t &hitMap );
    int loadFstHitsFromStEvent( FwdDataSource::McTrackMap_t &mcTrackMap, FwdDataSource::HitMap_t &hitMap );
    int loadFstHitsFromMuDst( FwdDataSource::McTrackMap_t &mcTrackMap, FwdDataSource::HitMap_t &hitMap );
    int loadFstHitsFromGEANT( FwdDataSource::McTrackMap_t &mcTrackMap, FwdDataSource::HitMap_t &hitMap );

    /********************************/
    // Load hits from the EPD detector (location based on mEpdDataSource)
    //  * @param mcTrackMap : map of mc tracks
    //  * @param hitMap : EPD hitmap to populate
    //  * @return number of hits loaded
    //  * @note: This function is called by StFwdTrackMaker::Make()
    int loadEpdHits( FwdDataSource::McTrackMap_t &mcTrackMap, FwdDataSource::HitMap_t &hitMap, StFcsDb *fcsDb = nullptr );
    int loadEpdHitsFromStEvent( FwdDataSource::McTrackMap_t &mcTrackMap, FwdDataSource::HitMap_t &hitMap, StFcsDb *fcsDb = nullptr );
  #endif

    // all caps to avoid conflict with types themselves
    enum DataSource { GEANT=0, STEVENT, MUDST, IGNORE };
    /********************************/
    // Specify the data source for FTT, FST and EPD hits
    //  * @param ds : data source (GEANT, StEvent, MuDst)
    //  * @return None
    void setFttDataSource( DataSource ds ) { mFttDataSource = ds; }
    void setFstDataSource( DataSource ds ) { mFstDataSource = ds; }
    void setEpdDataSource( DataSource ds ) { mEpdDataSource = ds; }
    void setDataSource( DataSource ds ) { mFttDataSource = ds; mFstDataSource = ds; mEpdDataSource = ds; }

    void setStEvent( StEvent *stEvent ) { mStEvent = stEvent; }
    void setMuDstMaker( StMuDstMaker *muDstMaker ) { mMuDstMaker = muDstMaker; }
    void setTables( St_g2t_fts_hit *stg_hits, St_g2t_fts_hit *fst_hits, St_g2t_fts_hit *epd_hits ) {
        mGeantFtt = stg_hits;
        mGeantFst = fst_hits;
        mGeantEpd = epd_hits;
    }
    FstRasterizer mFstRasterizer;

    // Outer-sensor gap-offset sign fix, applied at MuDst-load time.
    //
    // StFstHitMaker.cxx:159,163 add the +-0.5*kFstStripGapPhi term with the
    // signs the wrong way round for the two outer sensors:
    //   sensor 1 gets -0.5*gap, sensor 2 gets +0.5*gap
    // but Calibrations/fst/fstMapping says sensor 1 carries wedge-level
    // phiStrip 0-63 and sensor 2 carries 64-127 (see script/dumpFstMapping.C),
    // and with that assignment the resulting strip positions are each 1.0 deg
    // (= one full kFstStripGapPhi) away from the AGML silicon, leaving the two
    // outer sensors OVERLAPPING by 0.77 deg across the wedge centreline where
    // the 1 deg gap should be -- see script/checkFstWedgeGeom.C and
    // script/checkFstStripPhi.C.
    //
    // Fixing StFstHitMaker itself does not help the afterburner, which reads
    // finished hits from the MuDst (setFstHitSource(MUDST)) and never runs that
    // maker. But the correction is a pure constant shift in phi -- the r and
    // strip terms are untouched -- so it can be applied here, on the stored
    // value, without recomputing anything:
    //   delta = -sgnAsIs * kFstzFilp[disk] * kFstzDirct[wedge] * kFstStripGapPhi
    // with sgnAsIs = -1 for sensor 1, +1 for sensor 2, and 0 for the inner
    // sensor, which carries no gap term at all.
    //
    // Off by default, and as of 2026-10-29 THE SOURCE IS FIXED: the sign in
    // StFstDb::stripPhi(), which StFstHitMaker now calls, was corrected, so
    // anything reconstructed from raw hits with current code already carries the
    // right gap. This switch is therefore only for EXISTING MuDst written by
    // older production, and it must NOT be combined with freshly made hits or
    // the 1 degree is applied twice.
    //
    // That fix was settled geometrically, not by fitting: AGML keeps the gap in
    // the outer sensor shapes (344.5-359.5 and 0.5-15.5 in the wedge frame, the
    // 1 degree between them being the gap), so the two strip models can be
    // compared strip by strip. On an ideal cache script/checkStripMap.C gives
    // 0.00000 cm over all 36864 strips with the corrected sign, and 0.38833 cm
    // -- exactly one gap width at r = 22.25 cm -- with the old one. GEANT truth
    // agrees: the MC closure's dphi rms improves 20.651 -> 18.074 mrad.
    void setApplyFstGapFix( bool apply ) { mApplyFstGapFix = apply; }
    bool mApplyFstGapFix = false;

    // DIAGNOSTIC, not a correction. Mirrors every FST hit about its own wedge
    // centreline: phi -> 2*phi_c - phi. This is the transformation Flemming's
    // front/back claim implies, if AGML's per-wedge orientation is backwards
    // and Calibrations/fst/fstMapping is NOT compensating for it.
    //
    // The point is that no FST-plus-vertex observable can see this: the wedge
    // centreline is radial, so the mirror maps a track through the origin to
    // another track through the origin, and three coherently mirrored hits
    // still look exactly like a track. Residual tests are blind to it, and
    // tests on reconstructed tracks are worse than blind -- seeding and the
    // Kalman filter only keep hits already close to a track, so surviving
    // tracks always look good and the ones the mirror would destroy are simply
    // absent from the sample.
    //
    // So apply the mirror deliberately and look at what tracking does:
    //   if the current geometry is right, this should DEGRADE everything
    //     (fewer tracks, fewer FTT hits picked up, worse chi2)
    //   if the detector really is staggered the other way, it should IMPROVE
    //     them -- in particular it should recover FTT-matching efficiency
    // Off by default; only ever set true for this test.
    void setApplyFstMirror( bool apply ) { mApplyFstMirror = apply; }
    bool mApplyFstMirror = false;
  protected:
    DataSource mFttDataSource;
    DataSource mFstDataSource;
    DataSource mEpdDataSource;
    float mEpdThreshold = 0.2;

    // Pointers to these are used by StFwdTrackMaker, clear the vectors after each event
    #if !defined (__CINT__)
    vector<FwdHit> mFwdHitsFtt;
    vector<FwdHit> mFwdHitsFst;
    vector<FwdHit> mFwdHitsEpd;

    // this disables logging at compile time
    constexpr static int kLogVerbose = 10;
    constexpr static int kLogInfo = 1;
    constexpr static int kLogSilent = 0;
    constexpr static int kLogLevel = kLogSilent;
    #endif

    vector<TVector3> mSpacepointsFtt;
    vector<TVector3> mSpacepointsFst;
    vector<TVector3> mSpacepointsEpd;

    /// Non-owning pointer: StEvent provided externally via `setStEvent`
    StEvent *mStEvent = nullptr; // pointer to StEvent
    /// Non-owning pointer: StMuDstMaker provided externally via `setMuDstMaker`
    StMuDstMaker *mMuDstMaker = nullptr; // pointer to StMuDstMaker

    /// Non-owning pointers to GEANT hits
    St_g2t_fts_hit *mGeantFtt = nullptr; // pointer to GEANT FTT hits
    St_g2t_fts_hit *mGeantFst = nullptr; // pointer to GEANT FST hits
    St_g2t_fts_hit *mGeantEpd = nullptr; // pointer to GEANT EPD hits

    

    bool verbosity = 0;
};


#endif // ST_FWD_HIT_LOADER_H
