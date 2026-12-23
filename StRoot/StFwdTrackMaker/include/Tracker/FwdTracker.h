#ifndef FWD_TRACKER_H
#define FWD_TRACKER_H

#include "Fit/Fitter.h"
#include "FitterUtils.h"
#include "TFile.h"
#include "TGraph2D.h"
#include "TH1.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TRandom3.h"
#include "TTree.h"
#include "TVector3.h"
#include "TLorentzVector.h"
#include "TDecompChol.h"

#include <algorithm>
#include <memory>
#include <string>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <numeric>
#include <cmath>

#include "StFwdTrackMaker/include/Tracker/FwdHit.h"
#include "StFttDbMaker/StFttDb.h" // per-quadrant offsets for the quadrant split and the X<->Y mirror test
#include "StFwdTrackMaker/include/Tracker/FwdDataSource.h"
#include "StFwdTrackMaker/include/Tracker/TrackFitter.h"

#include "Criteria/Criteria.h"
#include "Criteria/ICriterion.h"
#include "KiTrack/Automaton.h"
#include "KiTrack/SegmentBuilder.h"
#include "KiTrack/SubsetHopfieldNN.h"

#include "StFwdTrackMaker/include/Tracker/CriteriaKeeper.h"

#include "GenFit/FitStatus.h"
#include "GenFit/GFRaveVertexFactory.h"
#include "GenFit/GFRaveTrackParameters.h"
#include "GenFit/MeasuredStateOnPlane.h"

#include "StFwdTrackMaker/FwdTrackerConfig.h"
#include "StFwdTrackMaker/Common.h"

#include "StEvent/StFwdTrack.h"

#include "StFwdTrackMaker/include/Tracker/GenfitTrackResult.h"


// FST-blind diagnostic controls (config keys, set from fwd_afterburner_db.C):
//   TrackFitter:fttDiagType  -1 = fill for every track type (old behaviour), else only
//                            that StFwdTrack type (0 Global, 1 BLC, 2 Primary, 3 FwdVtx,
//                            4 BLCVtx). The diagnostic has no type of its own: refitTrack()
//                            runs once per type, so without this the same physical track
//                            enters up to five times with different constraints.
//   TrackFitter:fttNoAdd     true = search for sTGC hits and fill the diagnostic, but never
//                            put them on the track. addFttHits() normally APPENDS what it
//                            finds to the seed, and the types are refit in sequence, so only
//                            the first (Global) refit is genuinely FST-blind -- every later
//                            type is matched against hits already in its own fit.
//   TrackFitter:fstNoAdd     true = look for FST hits near the projected state as usual,
//                            but never put them on the track. The FST twin of fttNoAdd,
//                            and the only way to get a genuinely FST-blind projection:
//                            without it there is NO configuration in which an FST
//                            residual is unbiased, because fwd_afterburner_db.C seeds
//                            with FST (setSeedFindingWithFst), which puts FST hits in
//                            every seed by construction AND makes refitTrack skip the
//                            FST search entirely (mSeedSource == kFstSeed). Use it with
//                            FTT seeding so the track is determined by the four sTGC
//                            stations alone; then the FST projection is independent of
//                            any FST strip decode, which is what the two-convention
//                            question needs. Expect the track yield to drop -- that is
//                            the price of the measurement, not a bug.
//   TrackFitter:fttDiagMix   true = fill the diagnostic against the PREVIOUS event's sTGC
//                            hits (tracking still uses this event's). The null test: real
//                            per-particle correspondence must vanish, geometry survives.
inline bool& fwdDiagFill(){ static bool b = true; return b; }
inline std::vector<FwdHit>* fwdDiagPrevFtt(){ static std::vector<FwdHit> v[4]; return v; }
inline std::vector<FwdHit>* fwdDiagCurFtt(){ static std::vector<FwdHit> v[4]; return v; }
inline double& fwdDiagFttFingerprint(){ static double f = -1; return f; }

class ForwardTrackMaker {
  public:
    ForwardTrackMaker() : mConfigFile("config.xml"), mEventVertex(-999, -999, -999) {
        // noop
    }

    ~ForwardTrackMaker() {
        // raveFactory() news this on first use; one per job, but own it properly.
        delete mGFRVertexFactory;
        mGFRVertexFactory = 0;
    }

    const std::vector<GenfitTrackResult> &getTrackResults() const { return mTrackResults; }
    std::vector<GenfitTrackResult> &getTrackResults() { return mTrackResults; }
    const std::vector<Seed_t> &getTrackSeeds() const { return mTrackSeeds; }
    const std::vector<genfit::GFRaveVertex*> &getVertices() const { return mFwdVertices; }
    const EventStats &getEventStats() const { return mEventStats; }
    TVector3 getBLCVtxPos()     const { return mBLCVtxPos; }
    double   getBLCVtxSigmaZ()  const { return sqrt(std::max(0.0, (double)mBLCVtxHit._covmat(2,2))); }
    int      getBLCVtxNTracks() const { return mBLCVtxNTracks; }

    void Clear(){
        for ( auto &gtr : mTrackResults ){
            gtr.Clear();
        }
        mTrackResults.clear();
        if (mTrackFitter) {
            mTrackFitter->clear();
        }
    }

    /**
     * @brief Set the Config File object
     *
     * @param cf : config filename
     */
    void setConfigFile(std::string cf) {
        mConfigFile = cf;
    }

    /**
     * @brief Set the Save Criteria Values object
     *
     * @param save : true to save crit values
     */
    // The chain's StFttDb, so the quadrant split and the mirror test follow the
    // offsets the hits were actually built with (see fttXShift/fttYShift).
    void setFttDb( StFttDb *db ) { mFttDb = db; }

    /// Called from StFwdTrackMaker::InitRun(), i.e. AFTER StFttDbMaker has
    /// loaded this run's geometry.  Rebuilds the detector planes, which
    /// setup() could only fill with pre-run placeholders -- see
    /// TrackFitter::rebuildDetectorPlanes().  Re-entrant: a run change calls
    /// it again and the planes follow.
    void initializeRun() {
        if ( !mTrackFitter ) {
            LOG_ERROR << "ForwardTrackMaker::initializeRun() before initialize(); "
                      << "the detector planes are still the pre-run placeholders" << endm;
            return;
        }
        mTrackFitter->setFttDb( mFttDb );
        mTrackFitter->rebuildDetectorPlanes( true );
    }

    void setSaveCriteriaValues(bool save) {
        mSaveCriteriaValues = save;
    }

    // Adopt external configuration file
    void setConfig(FwdTrackerConfig cfg) { mConfig = cfg; }
    // Adopt external hit loader
    /// The four FTT station z the planes were actually built on; empty if the
    /// planes are not built yet. See TrackFitter::fttStationZ().
    std::vector<double> fttStationZ() const {
        return mTrackFitter ? mTrackFitter->fttStationZ() : std::vector<double>();
    }

    void setData(std::shared_ptr<FwdDataSource>data) { mDataSource = data; }

    /**
     * @brief Initialize FwdTracker
     *
     * @param geoCache : name of cached geometry file
     * @param genHistograms : generate histograms
     */
    virtual void initialize( TString geoCache, bool genHistograms) {
        mGeoCache = geoCache;
        mDoTrackFitting = mConfig.get<bool>("TrackFitter:active", true);

        mFttDiagType = mConfig.get<int>("TrackFitter:fttDiagType", -1);
        mFttNoAdd    = mConfig.get<bool>("TrackFitter:fttNoAdd",   false);
        mFstNoAdd    = mConfig.get<bool>("TrackFitter:fstNoAdd",   false);
        mFttDiagMix  = mConfig.get<bool>("TrackFitter:fttDiagMix", false);
        // See the addFttHits guard. fttSigUMax <= 0 keeps the historical pT
        // proxy; a positive value replaces it with a cut on the PROJECTED
        // STATE's positional sigma on the target plane, which is the quantity
        // Issue #2 was actually about.
        mFttGuardDiag = mConfig.get<bool>  ("TrackFitter:fttGuardDiag", false);
        mFttSigUMax   = mConfig.get<double>("TrackFitter:fttSigUMax",   -1.0);
        // See findFttStripsNearProjectedState. <= 0 keeps the fixed 7.5 cm windows.
        mFttWindowNSigma = mConfig.get<double>("TrackFitter:fttWindowNSigma", -1.0);
        if ( mFttWindowNSigma > 0 )
            LOG_WARN << "FTT search window is SIGMA-SCALED at " << mFttWindowNSigma
                     << " sigma, clamped at the fixed thresholds" << endm;
        if ( mFttGuardDiag || mFttSigUMax > 0 )
            LOG_WARN << "addFttHits guard: fttGuardDiag=" << mFttGuardDiag
                     << " fttSigUMax=" << mFttSigUMax
                     << ( mFttSigUMax > 0 ? " cm (sigma gate ACTIVE, pT proxy bypassed)"
                                          : " (pT proxy still in force)" ) << endm;
        if ( mFstNoAdd )
            LOG_INFO << "FST hits will be FOUND but NEVER ADDED to tracks (TrackFitter:fstNoAdd)" << endm;
        if ( mFttDiagType >= 0 || mFttNoAdd || mFttDiagMix )
            LOG_INFO << "FST-blind diagnostic: fttDiagType=" << mFttDiagType
                     << " fttNoAdd=" << mFttNoAdd << " fttDiagMix=" << mFttDiagMix << endm;

        // Beamline constraint point.  The transverse sigma is the whole value of
        // this point: it anchors the longest lever arm the fit has, so it sets a
        // floor on the sagitta measurement.  For reference, a 1 GeV/c track at
        // eta 3.3 bends by a sagitta of ~1.2 mm over the vertex-to-FTT span, so a
        // transverse sigma of 3.16 mm (the variance 0.1 cm^2 used here since the
        // beginning) is 2.7x the entire quantity being measured -- the constraint
        // is looser than the signal and contributes nothing but noise.  The real
        // RHIC transverse beam size is 100-200 um.  Left at the historical value
        // by default so this changes no result on its own; raise or lower it with
        // TrackFinder:beamlineSigmaXY [cm] to measure what it is worth.
        const double blSigXY = mConfig.get<double>( "TrackFinder:beamlineSigmaXY", sqrt(0.1) );
        mBeamlineHit.setXYZDetId( 0, 0, 0, kTpcId );
        mBeamlineHit._covmat(0,0) = blSigXY * blSigXY;
        mBeamlineHit._covmat(1,1) = blSigXY * blSigXY;
        mBeamlineHit._covmat(2,2) = 100*100;
        LOG_INFO << "Beamline constraint: sigma_xy = " << blSigXY << " cm" << endm;
    } //initialize

    // Set measured beamline from DB (call each event from StFwdTrackMaker::Make).
    // x0,y0 = beamline position at z=0 [cm]; dxdz,dydz = slopes.
    // Default (0,0,0,0) matches MC convention and leaves covariance unchanged.
    void setBeamline(double x0, double y0, double dxdz, double dydz) {
        mBeamlineHit.setXYZDetId( (float)x0, (float)y0, 0, kTpcId );
        mBeamlineDxDz = dxdz;
        mBeamlineDyDz = dydz;
    }

    /**
     * @brief Loads Criteria from XML configuration.
     * Utility function for loading criteria from XML config.
     * @param path : path in config to load
     * @return vector of ICriterion pointers
    */
    std::vector<KiTrack::ICriterion *> loadCriteria(string path) {
        LOG_DEBUG << "Loading Criteria from path: " << path << endm;
        std::vector<KiTrack::ICriterion *> crits;
        auto paths = mConfig.childrenOf(path);

        for (string p : paths) {
            string name = mConfig.get<string>(p + ":name", "");
            bool active = mConfig.get<bool>(p + ":active", true);

            if (false == active) {
                continue;
            }

            float vmin = mConfig.get<float>(p + ":min", 0);
            float vmax = mConfig.get<float>(p + ":max", 1);

            KiTrack::ICriterion * crit = nullptr;
            if ( name == "Crit2_BDT" ){
                // crit = new BDTCrit2( vmin, vmax );
                LOG_WARN << "BDT Criteria not implemented/out of date" << endm;
            } else {
                LOG_DEBUG << "Creating Criterion: " << name << ", min: " << vmin << ", max: " << vmax << endm;
                crit = KiTrack::Criteria::createCriterion(name, vmin, vmax);
            }

            crit->setSaveValues(mSaveCriteriaValues);

            if (mSaveCriteriaValues)
                crits.push_back(new CriteriaKeeper(crit)); // CriteriaKeeper intercepts values and saves them
            else
                crits.push_back(crit);

        }

        return crits;
    } // loadCriteria

    /**
     * @brief Clear the loaded criteria
     * @param crits : vector of ICriterion pointers to properly clear
     */
    void clearCriteria( std::vector<KiTrack::ICriterion *> &crits ){
        for ( size_t i = 0; i < crits.size(); i++ ){
            if ( crits[i] ){
                delete crits[i];
                crits[i] = nullptr;
            }
        }
        crits.clear();
    }

    /**
     * @brief Get the Criteria Values object
     *
     * @param crit_name : Criteria to get
     * @return std::vector<float> : list of values
     */
    std::vector<float> getCriteriaValues(std::string crit_name) {
        std::vector<float> em;
        if (mSaveCriteriaValues != true) {
            return em;
        }

        for (auto crit : mTwoHitCrit) {
            if (crit_name == crit->getName()) {
                auto critKeeper = static_cast<CriteriaKeeper *>(crit);
                return critKeeper->getValues();
            }
        }

        for (auto crit : mThreeHitCrit) {
            if (crit_name == crit->getName()) {
                auto critKeeper = static_cast<CriteriaKeeper *>(crit);
                return critKeeper->getValues();
            }
        }

        return em;
    } //getCriteriaValues

    /**
     * @brief Get the Criteria All Values object
     *
     * @param crit_name : Criteria values to get
     * @return std::vector<std::map < std::string , float >> : map of values
     */
    std::vector<std::map < std::string , float >> getCriteriaAllValues(std::string crit_name) {
        std::vector<std::map < std::string , float >> em;
        if (mSaveCriteriaValues != true) {
            return em;
        }

        for (auto crit : mTwoHitCrit) {
            if (crit_name == crit->getName()) {
                auto critKeeper = static_cast<CriteriaKeeper *>(crit);
                return critKeeper->getAllValues();
            }
        }

        for (auto crit : mThreeHitCrit) {
            if (crit_name == crit->getName()) {
                auto critKeeper = static_cast<CriteriaKeeper *>(crit);
                return critKeeper->getAllValues();
            }
        }

        return em;
    } // getCriteriaAllValues

    /**
     * @brief Get the Criteria Track Ids object
     *
     * @param crit_name : Name of criteria to get track ids for
     * @return std::vector<int> : list of track ids
     */
    std::vector<int> getCriteriaTrackIds(std::string crit_name) {
        std::vector<int> em;
        if (mSaveCriteriaValues != true) {
            return em;
        }

        for (auto crit : mTwoHitCrit) {
            if (crit_name == crit->getName()) {
                auto critKeeper = static_cast<CriteriaKeeper *>(crit);
                return critKeeper->getTrackIds();
            }
        }

        for (auto crit : mThreeHitCrit) {
            if (crit_name == crit->getName()) {
                auto critKeeper = static_cast<CriteriaKeeper *>(crit);
                return critKeeper->getTrackIds();
            }
        }

        return em;
    } //getCriteriaTrackIds

    /**
     * @brief Clear the saved values for two hit and three hit criteria
     *
     */
    void clearSavedCriteriaValues() {
        if (mSaveCriteriaValues != true) {
            return;
        }

        for (auto crit : mTwoHitCrit) {
            auto critKeeper = static_cast<CriteriaKeeper *>(crit);
            critKeeper->clear();
        }

        for (auto crit : mThreeHitCrit) {
            auto critKeeper = static_cast<CriteriaKeeper *>(crit);
            critKeeper->clear();
        }
    } // clearSavedCriteria

    /**
     * @brief Determine the total num of hits in the hitmap
     *
     * @param hitmap : hitmap to consider
     * @return size_t : total num of hits
     */
    size_t nHitsInHitMap(FwdDataSource::HitMap_t &hitmap) {
        size_t n = 0;
        for (auto kv : hitmap) {
            n += kv.second.size();
        }
        return n;
    }

    /**
     * @brief Remove used hits from the hit map
     *
     * @param hitmap : hitmap with hits used this round
     * @param tracks : tracks formed from hits
     */
    void removeHits(FwdDataSource::HitMap_t &hitmap, std::vector<Seed_t> &tracks) {

        for (auto track : tracks) {
            for (auto hit : track) {
                int sector = hit->getSector();

                auto hitit = std::find(hitmap[sector].begin(), hitmap[sector].end(), hit);

                if (hitit != hitmap[sector].end()) {
                    hitmap[sector].erase(hitit);
                    mTotalHitsRemoved++;
                }

            } // loop on hits in track
        }         // loop on track
    } // removeHits


    /** @brief merges the FST and FTT hitmaps into a single hitmap
     *  The FTT hits are shifted by the number of FST sectors
     *  @param hitmap1: FST hitmap
     *  @param hitmap2: FTT hitmap
     *  @return void
    */
    void mergeHitmaps( FwdDataSource::HitMap_t &hitmap1, FwdDataSource::HitMap_t &hitmap2 ){
        static const int numFstSectors = 3;
        for ( auto kv : hitmap2 ){
            for ( auto hit : kv.second ){
                dynamic_cast<FwdHit*>( hit )->setSector( hit->getSector() + numFstSectors );
                hitmap1[kv.first + numFstSectors].push_back( hit );
            }
        }
    } // mergeHitmaps

    /** @brief cleanup the event-wise data structures
     *
     */
    void cleanup() {
        /************** Cleanup ****************************************/
        // Moved cleanup to the start of doEvent, so that the fit results
        // persist after the call
        mTrackSeeds.clear();
        mTrackResults.clear();
        mEventStats.reset();
        mTotalHitsRemoved = 0;
        // GFRaveVertexFactory::findVertices allocates each GFRaveVertex with
        // new and hands ownership to us, so clear() alone leaks one vertex per
        // found vertex per event. Safe to delete here: cleanup() runs at the
        // START of doEvent, so these are the PREVIOUS event's vertices and
        // doSecondaryTrackFitting is long done with them.
        //
        // CORRECTION to cdc6dbd142's commit message, which called this a
        // pre-existing leak in the design: star-bnl/main HAS this delete and
        // always did. It was lost on THIS branch somewhere along the way, so
        // the line below restores upstream parity rather than adding anything.
        // Worth remembering that a merge here has dropped an upstream line
        // once already.
        for ( size_t iv = 0; iv < mFwdVertices.size(); iv++ ) delete mFwdVertices[iv];
        mFwdVertices.clear();
        mFwdVerticesAsHits.clear();
        /************** Cleanup **************************/
    }

    bool useMcTrackFinding(){
        /*************************************************************/
        // Determine if we should use MC seed finding
        /*************************************************************/
        bool mcTrackFinding = true;
        if (mConfig.exists("TrackFinder")){
            mcTrackFinding = false;
        }
        if (mConfig.exists("TrackFinder") && mConfig.get<bool>( "TrackFinder:mc", false ) == false ){
            mcTrackFinding = false;
        }
        if (mConfig.exists("TrackFinder") && mConfig.get<bool>( "TrackFinder:active", true ) == false){
            mcTrackFinding = true;
        }
        return mcTrackFinding;
    }

    /**
     * @brief Perform the track finding
     * Creates a list of track seeds from the hitmaps
     * Retrieve them using `getTrackSeeds()`
     */
    void findTrackSeeds() {
        cleanup();
        /*************************************************************/
        // Get the hitmaps
        /*************************************************************/
        long long itStart = FwdTrackerUtils::nowNanoSecond();
        FwdDataSource::HitMap_t &fttHitmap = mDataSource->getFttHits();
        FwdDataSource::HitMap_t &fstHitmap = mDataSource->getFstHits();

        /*************************************************************/
        // Determine seed finding mode
        /*************************************************************/
        string hitmapSource = mConfig.get<string>("TrackFinder:source", "fst");
        LOG_INFO << "Hitmap Source: " << hitmapSource << endm;
        // This is the value an unrecognised TrackFinder:source falls back to, so it
        // has to agree with the string default above and with what the warning below
        // prints.  It used to be kSeqSeed while the comment, the string default and
        // the warning all said "fst", so a typo in the option silently ran SEQUENTIAL
        // FST+FTT seeding and the log said otherwise.
        mSeedSource = kFstSeed;
        if (hitmapSource == "fst")
            mSeedSource = kFstSeed;
        else if (hitmapSource == "ftt")
            mSeedSource = kFttSeed;
        else if (hitmapSource == "seq")
            mSeedSource = kSeqSeed;
        else if (hitmapSource == "sim")
            mSeedSource = kSimSeed;
        else if (hitmapSource == "NONE"){
            LOG_INFO << "Seed finding has been disabled, source=NONE!" << endm;
            return;
        } else {
            LOG_WARN << "Unknown TrackFinder:source = " << hitmapSource << ", using default (fst)" << endm;
            hitmapSource = "fst";
            mSeedSource = kFstSeed;
        }
        LOG_INFO << "Performing Fwd Seed finding with mode: " << hitmapSource << " = " << endm;
        FwdDataSource::McTrackMap_t &mcTrackMap = mDataSource->getMcTracks();

        long long duration = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds

        if (kProfile) mEventStats.mStep1Duration.push_back( duration );

        /*************************************************************/
        // DO MC Track Finding (if set to do so)
        if (useMcTrackFinding()) {
            doMcTrackFinding(mcTrackMap, mSeedSource);
            if (kProfile) mEventStats.mNumSeeds = mTrackSeeds.size();
            long long duration2 = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
            if (kProfile) mEventStats.mSeedFindingDuration.push_back( duration2 );
            return;
        } else {
            LOG_DEBUG << "Performing Standard Track Finding" << endm;
        }
        /*************************************************************/

        /*************************************************************/
        // Standard Track Finding
        size_t nIterations = mConfig.get<size_t>("TrackFinder:nIterations", 0);
        for (size_t iIteration = 0; iIteration < nIterations; iIteration++) {
            if ( mSeedSource == kSimSeed){
                mergeHitmaps( fstHitmap, fttHitmap );
            } else {
                if ( mSeedSource == kFstSeed || mSeedSource == kSeqSeed ){
                    doSeedFindingIteration(iIteration, fstHitmap);
                }
                if ( mSeedSource == kFttSeed || mSeedSource == kSeqSeed){
                    doSeedFindingIteration(iIteration, fttHitmap);
                }
            }
        } // iIteration
        /*************************************************************/
        if (kProfile) mEventStats.mNumSeeds = mTrackSeeds.size();
        long long duration2 = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        if (kProfile) mEventStats.mSeedFindingDuration.push_back( duration2 );

        if (verbose) {
            LOG_INFO << "Found " << mTrackSeeds.size() << " seeds in " << nIterations << " iterations" << endm;
            LOG_INFO << "Total Hits removed: " << mTotalHitsRemoved << endm;

            int sCount = 0;
            for ( auto &seed : mTrackSeeds ) {
                string hitSummary = "";
                for ( auto &hit : seed ) {
                    auto fwdHit = dynamic_cast<FwdHit*>(hit);
                    if (fwdHit == nullptr) continue;
                    hitSummary += TString::Format( "id=%d@%d", fwdHit->_id, hit->getSector() ).Data();
                }
                LOG_INFO << "Seed [" << sCount << "] with " << seed.size() << " hits : " << hitSummary <<  endm;
                sCount++;
            } 

        }
    } // FindTrackSeeds


    /**
     * @brief The RAVE vertex factory, built on first use.
     *
     * Verbosity cannot be changed after construction, so the factory is made
     * here rather than as a member, and the level comes from the config. At 0
     * (the default) RAVE says nothing at all -- including nothing about why it
     * dropped every track it was given -- so raise it before concluding
     * anything from an empty vertex list.
     */
    genfit::GFRaveVertexFactory *raveFactory(){
        if ( !mGFRVertexFactory ){
            const int raveVerbosity = mConfig.get<int>( "TrackFitter:raveVerbosity", 0 );
            mGFRVertexFactory = new genfit::GFRaveVertexFactory( raveVerbosity );
            const std::string raveMethod = mConfig.get<std::string>( "TrackFitter:raveMethod", "" );
            if ( !raveMethod.empty() ){
                LOG_INFO << "FwdVertexFinding: RAVE method set to [" << raveMethod
                         << "], verbosity " << raveVerbosity << endm;
                mGFRVertexFactory->setMethod( raveMethod );
            } else {
                LOG_INFO << "FwdVertexFinding: RAVE method left at GenFit's default"
                         << ", verbosity " << raveVerbosity << endm;
            }
        }
        return mGFRVertexFactory;
    }

    std::vector< genfit::GFRaveVertex * > findFwdVertices( const vector<GenfitTrackResult> &globalTracks ){
        
        // The RAVE factory needs the (bare) track pointers for vertex finding.
        //
        // Only CONVERGED tracks are worth passing. GFRaveConverter drops a
        // track whose fit did not converge, and at RAVE verbosity 0 it does so
        // silently -- so a chain that hands over nothing but failed fits gets
        // zero vertices back and no explanation at all. Count both so the log
        // says which of the two is happening.
        //
        // A converged fit is NOT enough. RAVE wraps every number it is given in
        // CheckedFloat, which throws on anything non-finite, and one bad track
        // aborts the WHOLE fit -- all the good tracks with it:
        //   [rave::VertexFactory] when trying to fit:
        //   rave/CheckedFloat.h: The assigned floating point number cannot be used.
        // At RAVE verbosity 0 that message does not appear and findVertices
        // simply returns an empty list. So screen the 6D state and covariance
        // here, drop the offenders, and say which component was bad.
        vector<genfit::Track*> tracks;
        int nNoTrack = 0, nNotConverged = 0, nNonFinite = 0;
        TString firstBad;
        for ( auto gtr : globalTracks ){
            if ( !gtr.mTrack ){ nNoTrack++; continue; }
            genfit::FitStatus *fs = 0;
            try { fs = gtr.mTrack->getFitStatus(); } catch (...) { fs = 0; }
            if ( !fs || !fs->isFitConverged() ){ nNotConverged++; continue; }

            TString bad;
            try {
                genfit::MeasuredStateOnPlane st = gtr.mTrack->getFittedState();
                TVector3 pos, mom;
                TMatrixDSym cov( 6 );
                st.getPosMomCov( pos, mom, cov );
                for ( int ic = 0; ic < 3 && bad.Length() == 0; ic++ ){
                    if ( !TMath::Finite( pos[ic] ) ) bad = TString::Format( "pos[%d]", ic );
                    if ( !TMath::Finite( mom[ic] ) ) bad = TString::Format( "mom[%d]", ic );
                }
                for ( int ir = 0; ir < 6 && bad.Length() == 0; ir++ )
                    for ( int jc = 0; jc < 6 && bad.Length() == 0; jc++ )
                        if ( !TMath::Finite( cov(ir,jc) ) )
                            bad = TString::Format( "cov(%d,%d)", ir, jc );
            } catch ( genfit::Exception &e ) {
                bad = "getFittedState threw";
            } catch ( ... ) {
                bad = "getFittedState threw (unknown)";
            }
            if ( bad.Length() ){
                nNonFinite++;
                if ( firstBad.Length() == 0 ) firstBad = bad;
                continue;
            }

            tracks.push_back( gtr.mTrack.get() );
            LOG_DEBUG << "Adding track with track obj: " << gtr.mTrack.get() << endm;
        }
        LOG_DEBUG << "FwdTracker::findFwdVertices with " << tracks.size() << " tracks" << endm;
        if ( nNoTrack || nNotConverged || nNonFinite ){
            LOG_INFO << "FwdVertexFinding: dropped " << nNoTrack << " null + "
                     << nNotConverged << " unconverged + " << nNonFinite
                     << " non-finite of " << globalTracks.size()
                     << " global tracks before RAVE"
                     << ( nNonFinite ? TString::Format(" (first bad: %s)", firstBad.Data()).Data() : "" )
                     << endm;
        }

        //  we are not using this because secondary vertices should not neccessarily be at the beamline
        //
        // Now a config key instead of a hardcoded false, because it is the
        // first thing to try when RAVE returns no vertices: forward tracks sit
        // within ~10 degrees of the beam, so an unconstrained vertex fit is
        // very poorly conditioned along z, and the beamspot regularises it.
        // Default stays false -- a SECONDARY vertex genuinely need not be on
        // the beamline, so switching this on biases exactly what a Lambda
        // study is looking for. Use it as a diagnostic, not as a setting.
        //   fwdTrack->setConfigKeyValue("TrackFitter:fwdVertexBeamConstraint", true);
        bool useBeamConstraint = mConfig.get<bool>( "TrackFitter:fwdVertexBeamConstraint", false );
        if ( useBeamConstraint ){
            // TODO: load "official" beamline constraint parameters
            TMatrixDSym bscm(3);
            const double bssXY = 2.0;
            bscm(0, 0) = bssXY*bssXY;
            bscm(1, 1) = bssXY*bssXY;
            bscm(2, 2) = 50.5 * 50.5;
            raveFactory()->setBeamspot( TVector3( 0, 0, 0 ), bscm );
        }

        raveFactory()->findVertices( &mFwdVertices, tracks, useBeamConstraint );
        LOG_DEBUG << "mFwdVertices.size() = " << mFwdVertices.size() << endm;

        // One INFO line per event, always. Everything else about the RAVE
        // vertices is behind `verbose`, which is a compile-time 0, so without
        // this line the vertex count cannot be seen at all without editing and
        // rebuilding -- and it is the first number any vertex study needs.
        //
        // getId() is the id of the rave::Vertex this was built from, NOT an
        // index into mFwdVertices, and it is what ends up in
        // StFwdTrack::vertexIndex() through GenfitTrackResult::mVertexIndex.
        // That field holds 5 bits, so print the id and watch it: see the
        // vertex-index note in StFwdTrack.h.
        TString vtxSummary;
        for ( size_t iv = 0; iv < mFwdVertices.size() && iv < 8; iv++ ){
            genfit::GFRaveVertex *v = mFwdVertices[iv];
            vtxSummary += TString::Format( " [id=%d z=%.2f nTrk=%u]",
                                           v->getId(), v->getPos().Z(),
                                           (unsigned)v->getNTracks() );
        }
        if ( mFwdVertices.size() > 8 ) vtxSummary += " ...";
        LOG_INFO << "FwdVertexFinding: " << mFwdVertices.size()
                 << " RAVE vertices from " << tracks.size() << " global tracks"
                 << vtxSummary << endm;

        if (verbose){
            for ( auto vert : mFwdVertices ){
                LOG_DEBUG << TString::Format( "GFRaveVertex vertex @(%f, %f, %f)\n\n", vert->getPos().X(), vert->getPos().Y(), vert->getPos().Z() ) << endm;
                LOG_DEBUG << "GFRaveVertex" << endm;
                LOG_DEBUG << "Ndf: " << vert->getNdf() << ", Chi2: " << vert->getChi2() << ", Id: " << vert->getId() << endm;
                LOG_DEBUG << "Number of tracks: " << vert->getNTracks() << endm;
            }
        }

        return mFwdVertices;
    }

    /**
     * @brief Perform a single fit from seed points
     *
     * @param seed : seed points from either FTT or FST
     * @param includeVertex : include the primary vertex in the fit or not
     * @return GenfitTrackResult : result of the fit
     */
    GenfitTrackResult fitTrack(Seed_t &seed, TVector3 *momentumSeedState = nullptr, int chargeSeed = 0) {
        LOG_DEBUG << "FwdTracker::fitTrack->" << endm;
        if (kProfile) mEventStats.mAttemptedFits++;
        // We will build this up as we go
        GenfitTrackResult gtr;

        LOG_DEBUG << "--Setting seed on GenfitTrackResult, seed has " << seed.size() << " hits" << endm;
        // First, set the seed information
        gtr.setSeed( seed ); // TODO: ADD momentum and charge

        // If we are using a provided momentum state
        if ( momentumSeedState ){
            LOG_DEBUG << "--FitTrack with provided momentum seed state" << endm;
            mTrackFitter->fitTrack( seed, momentumSeedState, chargeSeed );
        } else {
            LOG_DEBUG << "--FitTrack without provided momentum seed state" << endm;
            mTrackFitter->fitTrack( seed );
        }

        /*******************************************************/
        // Get the track from the fitter
        // and set the track in the GenfitTrackResult
        // getFitStatus() can throw genfit::Exception when the fit failed and left no status
        // (e.g. matrix inversion failure in processTrack that was caught in performFit).
        // Wrap the whole status-check + set block to prevent an uncaught exception from
        // reaching std::terminate().
        bool fitConvergedPartially = false;
        try {
            auto t = mTrackFitter->getTrack();
            if (t != nullptr) {
                auto fs = t->getFitStatus();
                if (fs != nullptr)
                    fitConvergedPartially = fs->isFitConvergedPartially();
            }
        } catch (genfit::Exception &e) {
            LOG_ERROR << "FwdTracker::fitTrack - genfit exception checking fit status: " << e.what() << endm;
        } catch (std::exception &e) {
            LOG_ERROR << "FwdTracker::fitTrack - std exception checking fit status: " << e.what() << endm;
        }

        if (fitConvergedPartially) {
            LOG_DEBUG << "--FitTrack is valid, setting seed and track" << endm;
            gtr.set( seed, mTrackFitter->getTrack() );

            LOG_DEBUG << "--isFitConvergedPartially() = " << gtr.mIsFitConvergedPartially << endm;
            LOG_DEBUG << "--isFitConverged() = " << gtr.mIsFitConverged << endm;
            LOG_DEBUG << "--isFitConvergedFully() = " << gtr.mIsFitConvergedFully << endm;

            if (kProfile){
                if (gtr.mIsFitConvergedFully) {
                    mEventStats.mGoodFits++;
                } else {
                    mEventStats.mFailedFits++;
                }
            }
        } else { // set the track as a failed fit, but keep the seed info
            LOG_ERROR << "--FitTrack is nullptr or fit did not converge, setting seed only" << endm;
            gtr.setSeed( seed, mTrackFitter->getCurrentSeedMomentum(), mTrackFitter->getCurrentSeedCharge() ); // TODO: ADD momentum and charge
            if (kProfile) mEventStats.mFailedFits++;
        }
        LOG_DEBUG << "<-FwdTracker::fitTrack complete" << endm;
        return gtr;
    } // fitTrack

    // dcaTarget: vertex point/line-origin to compute the refit's DCA against. Must match
    // whatever the caller used for gtrGlobal's own (pre-refit) setDCA() call, since the
    // refit result is a freshly fitTrack()'d GenfitTrackResult that does NOT inherit
    // gtrGlobal.mTrackType (fitTrack() never sets it, defaults to kGlobal=0) -- fixed here by
    // propagating mTrackType before calling setDCA(), so the point-vs-line extrapolation
    // choice (see GenfitTrackResult::setDCA) matches the track's real type, not the default.
    GenfitTrackResult refitTrack( GenfitTrackResult gtrGlobal, TVector3 dcaTarget ) {
        LOG_DEBUG << "FwdTracker::refitTrack->" << endm;
        const bool doRefit = mConfig.get<bool>("TrackFitter:refit", false);
        if ( !doRefit ){
            LOG_DEBUG << "Refit is disabled, returning nill track result" << endm;
            GenfitTrackResult nil;
            return nil;
        }
        if ( !gtrGlobal.mIsFitConvergedFully ){
            LOG_DEBUG << "Cannot refit a track that did not converge, returning nill track result" << endm;
            GenfitTrackResult nil;
            return nil;
        }

        int numHitsFound = 0;
        if (mSeedSource != kFttSeed){ // Look for FTT hits if it was not the original seed source
            for ( int i = 0; i < FwdSystem::sNFttLayers; i++ ){
                numHitsFound += addFttHits( gtrGlobal, i );
            }
        }
        if (mSeedSource != kFstSeed ){ // Look for FST hits if it was not the original seed source
            for ( int i = 0; i < FwdSystem::sNFstLayers; i++ ){
                numHitsFound += addFstHits( gtrGlobal, i );
            }
        }

        int numEpdFound = addEpdHits( gtrGlobal );
        numHitsFound += numEpdFound;

        if (kProfile) {
            if ( gtrGlobal.mTrackType == StFwdTrack::kGlobal ){
                mEventStats.numGlobalFoundHits.push_back( numHitsFound );
                mEventStats.mGlobalNumEpdFoundHits.push_back(numEpdFound);
            } else if ( gtrGlobal.mTrackType == StFwdTrack::kBeamlineConstrained ){
                mEventStats.numBeamlineFoundHits.push_back( numHitsFound );
                mEventStats.mBeamlineNumEpdFoundHits.push_back(numEpdFound);
            } else if ( gtrGlobal.mTrackType == StFwdTrack::kPrimaryVertexConstrained ){
                mEventStats.numPrimaryFoundHits.push_back( numHitsFound );
                mEventStats.mPrimaryNumEpdFoundHits.push_back(numEpdFound);
            } else if ( gtrGlobal.mTrackType == StFwdTrack::kForwardVertexConstrained ){
                mEventStats.numSecondaryFoundHits.push_back( numHitsFound );
                mEventStats.mSecondaryNumEpdFoundHits.push_back(numEpdFound);
            }
        }

        // Normal FST+FTT refit with full phi sigma (stable convergence)
        auto gtrGlobalRefit = fitTrack( gtrGlobal.mSeed, &gtrGlobal.mMomentum );

        // Warm-sigma refinement: if refit converged, run a second pass with
        // tight FST r+phi sigma (pitch/sqrt12 for both).  warmFitFstTightSigma modifies
        // mFitTrack in-place; refreshFromTrack() picks up the updated momentum, charge,
        // covariance, and chi2 for all track types.
        // Switchable so the warm start can be A/B'd: todo.txt item 4 has asked
        // since June for "a controlled before/after comparison (warm start on
        // vs off) on the same sample", because FwdVtx entries dropped 57 -> 23
        // when this was added and nobody established whether that was losing
        // bad vertices or breaking good tracks. Default true = unchanged.
        if ( gtrGlobalRefit.mIsFitConvergedFully &&
             mConfig.get<bool>( "TrackFitter:warmFitFstTightSigma", true ) ){
            bool warmOk = mTrackFitter->warmFitFstTightSigma( gtrGlobal.mSeed );
            if ( warmOk )
                gtrGlobalRefit.refreshFromTrack(); // BBB: propagate tight-sigma state
        }

        gtrGlobalRefit.mTrackType = gtrGlobal.mTrackType;
        gtrGlobalRefit.setDCA( dcaTarget );
        return gtrGlobalRefit;
    }

    std::vector<GenfitTrackResult> doGlobalTrackFitting( const std::vector<Seed_t> &trackSeeds ){
        LOG_DEBUG << ">>doGlobalTrackFitting" << endm;
        long long itStart = FwdTrackerUtils::nowNanoSecond();

        std::vector<GenfitTrackResult> globalTracks;

        // Should we try to refit the track with aadditional points from other detectors?
        const bool doRefit = mConfig.get<bool>("TrackFitter:refit", false);
        LOG_INFO << "TrackFitter:refit = " << doRefit << endm;

        LOG_DEBUG << "Starting track fitting loop, mTrackResults.size() = " << mTrackResults.size() << endm;
        LOG_DEBUG << "Starting Track fitting loop on " << trackSeeds.size() << " track seeds" << endm;
        size_t index = 0;
        for (auto t : trackSeeds) {
            if (kProfile) mEventStats.mAttemptedGlobalFits++;
            // GenfitTrackResult gtrGlobalRefit; // will store refit if needed
            LOG_DEBUG << "\tTrack seed initial global fit #" << index << endm;
            /***********************************************************************************************************/
            // Tracking Step 1
            // Fit each accepted track seed

            // If we are using MC momentum get it from associated track
            
            int idt = 0;
            double qual = 0;
            //  Get the quality and MC truth id
            idt = MCTruthUtils::dominantContribution(t, qual);
            LOG_DEBUG << "\t\tMc Match idTruth=" << idt << ", quality = " << qual << endm;
            
            // Fit the track seed and get the GenfitTrackResult
            GenfitTrackResult gtrGlobal = fitTrack(t);
            gtrGlobal.setDCA( mEventVertex );
            gtrGlobal.mIndex = index;
            gtrGlobal.mTrackType = StFwdTrack::kGlobal;
            LOG_DEBUG << "\tGLOBAL Fit: Track seed with " << gtrGlobal.mSeed.size() << " hits" << endm;
            // End Step 1
            /*******************************************************/

            // if the first fit fails then we cannot proceed with the refit steps
            if (gtrGlobal.mIsFitConvergedFully == false) {
                LOG_WARN << "\tInitial global fitting failed for seed " << index << endm;
                LOG_DEBUG << "\tFitting failed for seed " << index << endm;
                LOG_DEBUG << "\tSkipping the refit steps but saving the seed and failed fit" << endm;
                globalTracks.push_back( gtrGlobal );
                if (kProfile) mEventStats.mFailedGlobalFits++;
                index++;
                continue;
                // BREAK OUT OF THE LOOP
            }
            if (kProfile) mEventStats.mGoodGlobalFits++;
            if (doRefit == false) {
                LOG_DEBUG << "\tRefit is disabled, saving the seed and initial fit" << endm;
                globalTracks.push_back( gtrGlobal );
                index++;
                continue;
                // BREAK OUT OF THE LOOP
            }

            /***********************************************************************************************************/
            // Tracking Step 2
            // Look for additional hits in the other tracking detector
            // and add the new hits to the track

            GenfitTrackResult gtrGlobalRefit = refitTrack( gtrGlobal, mEventVertex );
            gtrGlobalRefit.mIndex = index;
            gtrGlobalRefit.mTrackType = StFwdTrack::kGlobal;
            // End Step 2
            /***********************************************************************************************************/

            /***********************************************************************************************************/
            // Tracking Step 3: Save the best global track result
            if ( gtrGlobalRefit.mIsFitConvergedFully ){
                globalTracks.push_back( gtrGlobalRefit ); // save this global track result
                gtrGlobal.Clear(); // clear the original global track result since we will save the refit
                if (kProfile) mEventStats.mGoodGlobalRefits++;
            } else {
                globalTracks.push_back( gtrGlobal ); // save the original global track result
                gtrGlobalRefit.Clear(); // clear the refit since it failed
                if (kProfile) mEventStats.mFailedGlobalRefits++;
            }            
            // End Step 4
            /***********************************************************************************************************/
        } // loop on track seeds


        long long duration1 = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        if (kProfile) mEventStats.mGlobalFitDuration.push_back( duration1 );
        // SUMMARY OF STATUS
        if (verbose > 0 && kProfile) {
            float perGood = (float) mEventStats.mGoodGlobalFits / (float) mEventStats.mAttemptedGlobalFits;
            float perFailed = (float) mEventStats.mFailedGlobalFits / (float) mEventStats.mAttemptedGlobalFits;
            float perGoodRefit = (float) mEventStats.mGoodGlobalRefits / (float) mEventStats.mGoodGlobalFits;
            float perFailedRefit = (float) mEventStats.mFailedGlobalRefits / (float) mEventStats.mGoodGlobalFits;
            float sum = std::accumulate(mEventStats.numGlobalFoundHits.begin(), mEventStats.numGlobalFoundHits.end(), 0.0f);
            float avgAdded = sum / mEventStats.numGlobalFoundHits.size();
         
            LOG_INFO << "\tGlobal Track Fitting Results " << Form( "(took %lld ms):", duration1 ) <<
                    TString::Format(
                        "Attempts = %d, Good = %d (%f%%), Failed = %d (%f%%), <#hits> added = %f, Refit:Good = %d (%f%%), Failed = %d (%f%%)",
                        mEventStats.mAttemptedGlobalFits,
                        mEventStats.mGoodGlobalFits,
                        perGood,
                        mEventStats.mFailedGlobalFits,
                        perFailed,
                        avgAdded,
                        mEventStats.mGoodGlobalRefits,
                        perGoodRefit,
                        mEventStats.mFailedGlobalRefits,
                        perFailedRefit
                    ) << endm;
        }

        return globalTracks;
    }

    std::vector<GenfitTrackResult> doPrimaryTrackFitting( std::vector<GenfitTrackResult> globalTracks) {
        if (verbose){
            LOG_INFO << ">>doPrimaryTrackFitting" << Form("( #globals = %lu )", globalTracks.size()) << endm;
        }
        long long itStart = FwdTrackerUtils::nowNanoSecond();

        std::vector<GenfitTrackResult> primaryTracks;

        size_t index = 0;
        for (auto &gtr : globalTracks) {
            if (kProfile) mEventStats.mAttemptedPrimaryFits ++;
            if (verbose){
                LOG_DEBUG << "Refitting Track " << index << ", McId=" << gtr.mIdTruth << " with Primary Vertex, seed already has: " << gtr.mSeed.size() << " hits" << endm;
                LOG_DEBUG << "mEventVertexHit: " << mEventVertexHit.getX() << ", " << mEventVertexHit.getY() << ", " << mEventVertexHit.getZ() << endm;

                LOG_DEBUG << "This fit is for a global that converged? = " << gtr.mIsFitConvergedFully << endm;
            }
            // just use the global track to build the track that will use the PV also
            Seed_t seedWithPV = gtr.mSeed;
            seedWithPV.push_back( &mEventVertexHit );
            

            GenfitTrackResult gtrPV = fitTrack(seedWithPV, &gtr.mMomentum, gtr.mCharge); //AAA
            gtrPV.mTrackType = StFwdTrack::kPrimaryVertexConstrained;
            gtrPV.mGlobalTrackIndex = gtr.mIndex;
            gtrPV.mVertexIndex = 0;


            if ( gtrPV.mIsFitConvergedPartially ) {
                if (kProfile) mEventStats.mGoodPrimaryFits++;
            } else {
                if (kProfile) mEventStats.mFailedPrimaryFits++;

                gtrPV.mIndex = index; //AAA fix: set index before continue
                if (kSaveFailedFits) {
                    primaryTracks.push_back( gtrPV );
                } else {
                    gtrPV.Clear();
                }
                index++; //AAA fix: same missing index++ as beamline fitter
                continue;
            }
            // only do this for a track the converges -> that we can project
            gtrPV.setDCA( mEventVertex );

            LOG_DEBUG << "\tInitial fit complete, now refitting with additional points" << endm;
            // refit the track with additional points
            GenfitTrackResult gtrPVRefit = refitTrack( gtrPV, mEventVertex );
            gtrPVRefit.mIndex = index;
            gtrPVRefit.mTrackType = StFwdTrack::kPrimaryVertexConstrained;
            gtrPVRefit.mGlobalTrackIndex = gtr.mIndex;
            gtrPVRefit.mVertexIndex = 0;

            if ( gtrPVRefit.mIsFitConvergedPartially ){
                primaryTracks.push_back( gtrPVRefit );
                gtrPV.Clear(); // clear the original global track result since we will save the refit
                if (kProfile) mEventStats.mGoodPrimaryRefits++;
            } else {
                if (kProfile) mEventStats.mFailedPrimaryRefits++;
                gtrPVRefit.Clear(); // clear the refit since it failed
                primaryTracks.push_back( gtrPV );
                LOG_WARN << "\tFWD primary track refit failed (both initial + refit)" << endm;
            }
            
            index++;
        }

        long long duration1 = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        if (kProfile) mEventStats.mPrimaryFitDuration.push_back( duration1 );

        
        if (verbose > 0 && kProfile) { 
            // SUMMARY OF STATUS
            float perGoodPrim = (float) mEventStats.mGoodPrimaryFits / (float) mEventStats.mAttemptedPrimaryFits;
            float perFailedPrim = (float) mEventStats.mFailedPrimaryFits / (float) mEventStats.mAttemptedPrimaryFits;
            float perGoodRefit = (float) mEventStats.mGoodPrimaryRefits / (float) mEventStats.mGoodPrimaryFits;
            float perFailedRefit = (float) mEventStats.mFailedPrimaryRefits / (float) mEventStats.mGoodPrimaryFits;
            float sum = std::accumulate(mEventStats.numPrimaryFoundHits.begin(), mEventStats.numPrimaryFoundHits.end(), 0.0f);
            float avgAdded = sum / mEventStats.numPrimaryFoundHits.size();
            LOG_INFO << "\tPrimary Track Fitting Results " << Form( "(took %lld ms):", duration1 ) <<
                    TString::Format(
                        "Attempts = %d, Good = %d (%f%%), Failed = %d (%f%%), <#hits> added = %f, Refit:Good = %d (%f%%), Failed = %d (%f%%)",
                        mEventStats.mAttemptedPrimaryFits,
                        mEventStats.mGoodPrimaryFits,
                        perGoodPrim,
                        mEventStats.mFailedPrimaryFits,
                        perFailedPrim,
                        avgAdded,
                        mEventStats.mGoodPrimaryRefits,
                        perGoodRefit,
                        mEventStats.mFailedPrimaryRefits,
                        perFailedRefit
                    ) << endm;
        }

        return primaryTracks;
    }

    std::vector<GenfitTrackResult> doBeamlineTrackFitting( std::vector<GenfitTrackResult> globalTracks) {
        if (verbose){
            LOG_INFO << ">>doBeamlineTrackFitting" << Form("( #globals = %lu )", globalTracks.size()) << endm;
        }
        long long itStart = FwdTrackerUtils::nowNanoSecond();

        std::vector<GenfitTrackResult> beamlineTracks;

        size_t index = 0;
        for (auto &gtr : globalTracks) {
            if (kProfile) mEventStats.mAttemptedBeamlineFits ++;
            if (verbose){
                LOG_DEBUG << "doBeamlineTrackFitting>>" << index << " McId=" << gtr.mIdTruth << " with Beamline, seed already has: " << gtr.mSeed.size() << " hits" << endm;
                LOG_DEBUG << "mBeamlineHit: " << mBeamlineHit.getX() << ", " << mBeamlineHit.getY() << ", " << mBeamlineHit.getZ() << endm;

                LOG_DEBUG << "This fit is for a global that converged? = " << gtr.mIsFitConvergedFully << endm;
            }
            // just use the global track to build the track that will use the PV also
            Seed_t seedWithPV = gtr.mSeed;
            seedWithPV.push_back( &mBeamlineHit );

            GenfitTrackResult gtrPV;

            //AAA fix: use global momentum+charge when global fit converged.
            //if ( true || gtr.mIsFitConvergedFully == false ){
            if ( !gtr.mIsFitConvergedFully ) {
                gtrPV = fitTrack(seedWithPV);
            } else {
                gtrPV = fitTrack(seedWithPV, &gtr.mMomentum, gtr.mCharge);
            }

            gtrPV.mTrackType = StFwdTrack::kBeamlineConstrained;
            gtrPV.mGlobalTrackIndex = gtr.mIndex;
            gtrPV.mVertexIndex = 0;
            LOG_DEBUG << "SEED momentum:" << gtr.mMomentum.X() << ", " << gtr.mMomentum.Y() << ", " << gtr.mMomentum.Z() << endm;

            if ( gtrPV.mIsFitConvergedFully ) {
                if (kProfile) mEventStats.mGoodBeamlineFits++;
            } else {
                LOG_DEBUG << "\tInitial Beamline fitting failed for seed " << index << endm;
                if (kProfile) mEventStats.mFailedBeamlineFits++;

                gtrPV.mIndex = index; //AAA fix: set index before continue so failed tracks have correct mIndex
                if (kSaveFailedFits) {
                    beamlineTracks.push_back( gtrPV );
                } else {
                    gtrPV.Clear();
                }
                index++; //AAA fix: was missing — continue skipped index++ at bottom, giving wrong mIndex to subsequent tracks
                continue;
            }
            gtrPV.setDCA( mEventVertex );

            LOG_DEBUG << "\tInitial Beamline fit completed, now refitting with additional hits" << endm;
            // refit the track with additional points
            GenfitTrackResult gtrPVRefit = refitTrack( gtrPV, mEventVertex );
            gtrPVRefit.mIndex = index;
            gtrPVRefit.mTrackType = StFwdTrack::kBeamlineConstrained;
            gtrPVRefit.mGlobalTrackIndex = gtr.mIndex;
            gtrPVRefit.mVertexIndex = 0;


            if ( gtrPVRefit.mIsFitConvergedFully){
                beamlineTracks.push_back( gtrPVRefit );
                gtrPV.Clear(); // clear the original global track result since we will save the refit
                if (kProfile) mEventStats.mGoodBeamlineRefits++;
            } else {
                beamlineTracks.push_back( gtrPV );
                gtrPVRefit.Clear(); // clear the refit since it failed
                if (kProfile) mEventStats.mFailedBeamlineRefits++;
                LOG_DEBUG << "\tBeamline track refit failed" << endm;
            }
            index++;
        }

        long long duration1 = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        if (kProfile) mEventStats.mBeamlineFitDuration.push_back( duration1 );

        // SUMMARY OF STATUS
        if (verbose > 0 && kProfile) {
            float perGoodPrim = (float) mEventStats.mGoodBeamlineFits / (float) mEventStats.mAttemptedBeamlineFits;
            float perFailedPrim = (float) mEventStats.mFailedBeamlineFits / (float) mEventStats.mAttemptedBeamlineFits;
            float perGoodRefit = (float) mEventStats.mGoodBeamlineRefits / (float) mEventStats.mGoodBeamlineFits;
            float perFailedRefit = (float) mEventStats.mFailedBeamlineRefits / (float) mEventStats.mGoodBeamlineFits;
            float sum = std::accumulate(mEventStats.numBeamlineFoundHits.begin(), mEventStats.numBeamlineFoundHits.end(), 0.0f);
            float avgAdded = sum / mEventStats.numBeamlineFoundHits.size();
         
            LOG_INFO << "\tBeamline Track Fitting Results " << Form( "(took %lld ms):", duration1 ) <<
                    TString::Format(
                        "Attempts = %d, Good = %d (%f%%), Failed = %d (%f%%), <#hits> added = %f, Refit:Good = %d (%f%%), Failed = %d (%f%%)",
                        mEventStats.mAttemptedBeamlineFits,
                        mEventStats.mGoodBeamlineFits,
                        perGoodPrim,
                        mEventStats.mFailedBeamlineFits,
                        perFailedPrim,
                        avgAdded,
                        mEventStats.mGoodBeamlineRefits,
                        perGoodRefit,
                        mEventStats.mFailedBeamlineRefits,
                        perFailedRefit
                    ) << endm;
        }

        return beamlineTracks;
    }

    // BBB: Fit BLC-derived forward vertex and refit BLC tracks constrained to that vertex point.
    //
    // Algorithm:
    //   1. Select good BLC tracks; extract DCA-z (mDCA.Z()) as z-estimate.
    //   2. Weighted mean z_vtx with w_i = nFitPoints; scatter-based sigma_vtx.
    //   3. Iterative outlier rejection: remove |z_i - z_vtx| > N*sigma.
    //   4. Build FwdHit at (x_BL, y_BL, z_vtx) with sigma_xy from beam spot,
    //      sigma_z from vertex fit scatter.
    //   5. Refit each BLC track with that hit appended to its seed.
    std::vector<GenfitTrackResult> doBLCVertexFitting( std::vector<GenfitTrackResult> &beamlineTracks ) {
        if (verbose) LOG_INFO << ">>doBLCVertexFitting( #blc = " << beamlineTracks.size() << " )" << endm;
        long long itStart = FwdTrackerUtils::nowNanoSecond();
        mBLCVtxNTracks = 0; // reset per-event

        std::vector<GenfitTrackResult> blcVtxTracks;

        // --- Config ---
        const int    minNFit    = mConfig.get<int>   ("TrackFitter:blcVtxMinNFitHits",  4);
        const double maxChi2Ndf = mConfig.get<double>("TrackFitter:blcVtxMaxChi2Ndf",  10.0);
        const double looseDcaZ  = mConfig.get<double>("TrackFitter:blcVtxLooseDcaZ",  150.0);
        const double maxDcaXY   = mConfig.get<double>("TrackFitter:blcVtxMaxDcaXY",    10.0); // BBB: rejects sentinel (99,99,99) from failed extrapolateToLine; valid BLC tracks have DCA-XY~0
        const double outlierN   = mConfig.get<double>("TrackFitter:blcVtxOutlierNSigma", 3.0);
        const double sigmaXY    = mConfig.get<double>("TrackFitter:blcVtxSigmaXY",       0.1);
        const double sigmaZsingle = mConfig.get<double>("TrackFitter:blcVtxSigmaZSingle", 30.0); // BBB: loose z when only 1 track

        // --- Step 1: collect good BLC tracks for vertex input ---
        struct TrkZ { double z; double w; };
        std::vector<TrkZ> trkZs;
        for (auto &gtr : beamlineTracks) {
            if (!gtr.mIsFitConvergedFully) continue;
            if (gtr.mNumFitPoints < minNFit) continue;
            if (gtr.mNdf > 0 && gtr.mChi2 / gtr.mNdf > maxChi2Ndf) continue;
            double dcaXY = sqrt(gtr.mDCA.X()*gtr.mDCA.X() + gtr.mDCA.Y()*gtr.mDCA.Y());
            if (dcaXY > maxDcaXY) continue; // BBB: rejects sentinel (99,99,99); valid BLC tracks have DCA-XY~0
            double zi = gtr.mDCA.Z();
            if (fabs(zi) > looseDcaZ) continue;
            trkZs.push_back({zi, (double)gtr.mNumFitPoints}); // BBB: weight = nFitPoints
        }

        // --- Steps 2-3: weighted mean + outlier rejection ---
        double z_vtx    = mBeamlineHit.getZ(); // fallback = beam hit z (0)
        double sigma_vtx = sigmaZsingle;        // fallback for single-track or 0-track events

        if (!trkZs.empty()) {
            for (int iter = 0; iter < 3; iter++) {
                double sumW = 0, sumWZ = 0;
                for (auto &tz : trkZs) { sumW += tz.w; sumWZ += tz.w * tz.z; }
                if (sumW <= 0) break;
                z_vtx = sumWZ / sumW;

                if (trkZs.size() >= 2) {
                    double sumWdz2 = 0;
                    for (auto &tz : trkZs) sumWdz2 += tz.w * (tz.z - z_vtx) * (tz.z - z_vtx);
                    // BBB: weighted RMS; floor at 1 cm to avoid over-constraint
                    sigma_vtx = std::max(1.0, sqrt(sumWdz2 / (((double)trkZs.size()-1.0) * sumW / trkZs.size())));
                }

                bool removed = false;
                for (auto it = trkZs.begin(); it != trkZs.end(); ) {
                    if (fabs(it->z - z_vtx) > outlierN * sigma_vtx) {
                        it = trkZs.erase(it); removed = true;
                    } else { ++it; }
                }
                if (!removed) break;
            }
        }

        if (verbose || kProfile)
            LOG_INFO << "BBB BLCVertex: z_vtx=" << z_vtx << " cm  sigma_vtx=" << sigma_vtx
                     << " cm  nTrkUsed=" << trkZs.size() << "/" << beamlineTracks.size() << endm;

        // --- Step 4: build the vertex hit ---
        // Apply slope correction: beamline position at the fitted vertex z
        double x_BL = mBeamlineHit.getX() + mBeamlineDxDz * z_vtx;
        double y_BL = mBeamlineHit.getY() + mBeamlineDyDz * z_vtx;
        mBLCVtxPos.SetXYZ(x_BL, y_BL, z_vtx);
        mBLCVtxHit.setXYZDetId(x_BL, y_BL, z_vtx, kTpcId);
        mBLCVtxHit._covmat.Zero();
        mBLCVtxHit._covmat(0, 0) = sigmaXY * sigmaXY;
        mBLCVtxHit._covmat(1, 1) = sigmaXY * sigmaXY;
        mBLCVtxHit._covmat(2, 2) = sigma_vtx * sigma_vtx; // BBB
        mBLCVtxNTracks = (int)trkZs.size();

        // --- Step 5: refit each BLC track with the vertex hit ---
        size_t index = 0;
        for (auto &gtr : beamlineTracks) {
            if (kProfile) mEventStats.mAttemptedBLCVtxFits++;

            Seed_t seedWithVtx = gtr.mSeed;
            seedWithVtx.push_back(&mBLCVtxHit);

            GenfitTrackResult gtrV;
            if (!gtr.mIsFitConvergedFully) {
                gtrV = fitTrack(seedWithVtx);
            } else {
                gtrV = fitTrack(seedWithVtx, &gtr.mMomentum, gtr.mCharge);
            }
            gtrV.mTrackType        = StFwdTrack::kBLCVertexConstrained; // BBB
            gtrV.mGlobalTrackIndex = gtr.mGlobalTrackIndex;
            gtrV.mVertexIndex      = 0;

            if (!gtrV.mIsFitConvergedFully) {
                if (kProfile) mEventStats.mFailedBLCVtxFits++;
                gtrV.mIndex = index;
                if (kSaveFailedFits) blcVtxTracks.push_back(gtrV);
                else gtrV.Clear();
                index++;
                continue;
            }
            if (kProfile) mEventStats.mGoodBLCVtxFits++;
            gtrV.setDCA(mBLCVtxPos); // BBB: extrapolates to vertex point (see GenfitTrackResult::setDCA)

            // refit with additional hits
            GenfitTrackResult gtrVRefit = refitTrack(gtrV, mBLCVtxPos);
            gtrVRefit.mIndex           = index;
            gtrVRefit.mTrackType       = StFwdTrack::kBLCVertexConstrained; // BBB
            gtrVRefit.mGlobalTrackIndex = gtr.mGlobalTrackIndex;
            gtrVRefit.mVertexIndex      = 0;

            if (gtrVRefit.mIsFitConvergedFully) {
                blcVtxTracks.push_back(gtrVRefit);
                gtrV.Clear();
                if (kProfile) mEventStats.mGoodBLCVtxRefits++;
            } else {
                blcVtxTracks.push_back(gtrV);
                gtrVRefit.Clear();
                if (kProfile) mEventStats.mFailedBLCVtxRefits++;
            }
            index++;
        }

        long long duration = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6;
        if (kProfile) mEventStats.mBLCVtxFitDuration.push_back((float)duration);

        if (verbose > 0 && kProfile) {
            LOG_INFO << "\tBLCVertex Track Fitting Results"
                     << Form(" (took %lld ms): Attempts=%d Good=%d Failed=%d GoodRefit=%d FailedRefit=%d",
                             duration,
                             mEventStats.mAttemptedBLCVtxFits,
                             mEventStats.mGoodBLCVtxFits,
                             mEventStats.mFailedBLCVtxFits,
                             mEventStats.mGoodBLCVtxRefits,
                             mEventStats.mFailedBLCVtxRefits) << endm;
        }

        return blcVtxTracks;
    } // doBLCVertexFitting BBB

    // FCS ECAL cluster data for FCSTRK fitting (set per event from StFwdTrackMaker)
    struct FcsCluster { double x, y, z, e; int det; };
    std::vector<FcsCluster> mFcsClusters;
    std::vector<FwdHit>     mFcsHits; // per-track FCS hits, kept alive until FillEvent

    void setFcsClusters(const std::vector<FcsCluster>& clusters) { mFcsClusters = clusters; }

    // Step 3.6: refit each BLCVtx track with the matched FCS ECAL cluster (trkType=5)
    std::vector<GenfitTrackResult> doFCSConstrainedFitting(std::vector<GenfitTrackResult>& blcVtxTracks) {
        if (verbose) LOG_INFO << ">>doFCSConstrainedFitting( #blcVtx=" << blcVtxTracks.size() << " )" << endm;

        std::vector<GenfitTrackResult> fcsTracks;
        if (mFcsClusters.empty()) {
            LOG_INFO << "FCSTRK: no ECAL clusters this event, skipping" << endm;
            return fcsTracks;
        }

        const double matchDr  = mConfig.get<double>("TrackFitter:fcsMatchDr",   5.0);
        const double matchEoP = mConfig.get<double>("TrackFitter:fcsMatchEoP",  0.0); // 0=off; >0 require |E/p-1|<matchEoP
        const double sigmaPos = mConfig.get<double>("TrackFitter:fcsSigmaPos",  1.2 );
        const double sigmaZ   = mConfig.get<double>("TrackFitter:fcsSigmaZ",   10.0 );
        const double zPlane   = mConfig.get<double>("TrackFitter:fcsZPlane",  725.0 );

        auto fcsPlane = std::make_shared<genfit::DetPlane>(
            TVector3(0, 0, zPlane), TVector3(0, 0, 1) );
        // Intermediate plane at z=500 cm: past the solenoid return yoke (~z=350 cm),
        // fringe field is ~10-20% of peak. Used as fallback when full extrapolation fails.
        const double zMid = mConfig.get<double>("TrackFitter:fcsZMid", 500.0);
        auto fcsMidPlane = std::make_shared<genfit::DetPlane>(
            TVector3(0, 0, zMid), TVector3(0, 0, 1) );

        mFcsHits.clear();
        mFcsHits.reserve(blcVtxTracks.size());

        int nLooper = 0, nFallback = 0, nNoCluster = 0;

        size_t index = 0;
        for (auto& gtrBLC : blcVtxTracks) {
            if (!gtrBLC.mIsFitConvergedFully) { index++; continue; }

            // Project BLCVtx track to ECAL shower-max plane.
            // Low-pT tracks loop in the STAR field and fail projectToPlane with a genfit::Exception.
            // Fallback: project to z=500 cm (fringe field region), then straight-line to z=725 cm.
            TVector3 posAtFCS;
            double dynMatchDr = matchDr;
            try {
                auto msp = mTrackFitter->projectToPlane(fcsPlane, gtrBLC.mTrack);
                posAtFCS = msp.getPos();
                // Dynamic matching window from Genfit covariance propagated to FCS plane.
                // State: (q/p, u', v', u, v) — cov(3,3)=σ_u², cov(4,4)=σ_v² (position on plane, cm²).
                const auto& cov = msp.getCov();
                double sigSq = std::max(0.0, (double)cov(3,3))
                             + std::max(0.0, (double)cov(4,4))
                             + sigmaPos * sigmaPos;
                dynMatchDr = 4.0 * sqrt(sigSq);
                dynMatchDr = std::max(dynMatchDr,  5.0);
                dynMatchDr = std::min(dynMatchDr, 50.0);
            } catch (genfit::Exception&) {
                nLooper++;
                // Fallback: project to z=500 cm, then straight-line to z=725 cm.
                // Tracks that fail at z=725 cm but succeed at z=500 cm are borderline loopers
                // that exit the solenoid region; the remaining ~225 cm has weak fringe field.
                try {
                    auto msp5 = mTrackFitter->projectToPlane(fcsMidPlane, gtrBLC.mTrack);
                    TVector3 pos5 = msp5.getPos();
                    TVector3 mom5 = msp5.getMom();
                    // The straight line below divides by mom5.Z() and steps FORWARD to
                    // zPlane, so pz must be finite and positive: pz < 0 projects the
                    // track backwards and still yields a plausible-looking (x,y).
                    if (!std::isfinite(mom5.Z()) || mom5.Z() < 1e-6) { index++; continue; }
                    double dz = zPlane - pos5.Z();
                    posAtFCS.SetXYZ(pos5.X() + mom5.X() * dz / mom5.Z(),
                                    pos5.Y() + mom5.Y() * dz / mom5.Z(),
                                    zPlane);
                    // Straight-line ignores fringe field over ~225 cm → larger window than RK gives.
                    dynMatchDr = 20.0;
                    nFallback++;
                } catch (genfit::Exception&) {
                    index++; continue;  // true looper, can't reach z=500 cm either
                }
            }

            // Both the RK extrapolation and the straight-line fallback can hand back a
            // non-finite position; everything downstream compares against it.
            if (!std::isfinite(posAtFCS.X()) || !std::isfinite(posAtFCS.Y())) { index++; continue; }

            // Find closest ECAL cluster on same side passing dr and optional E/p cuts
            double pMag = gtrBLC.mMomentum.Mag();
            double bestDr = dynMatchDr;
            int bestIc = -1;
            for (int ic = 0; ic < (int)mFcsClusters.size(); ic++) {
                const auto& cl = mFcsClusters[ic];
                // A non-finite cluster passes every comparison below -- NaN >= bestDr is
                // false, so it is not skipped, and it then becomes bestDr, after which
                // dr >= NaN is false for every later candidate and the window stops
                // rejecting anything.  Reject it before it can latch.
                if (!std::isfinite(cl.x) || !std::isfinite(cl.y) || !std::isfinite(cl.e)) continue;
                if (posAtFCS.X() * cl.x <= 0) continue;  // same North/South side
                double dx = posAtFCS.X() - cl.x, dy = posAtFCS.Y() - cl.y;
                double dr = sqrt(dx*dx + dy*dy);
                if (dr >= bestDr) continue;
                if (matchEoP > 0 && pMag > 0 && fabs(cl.e/pMag - 1.0) > matchEoP) continue;
                bestDr = dr; bestIc = ic;
            }

            if (bestIc < 0) { nNoCluster++; index++; continue; }
            const auto& cl = mFcsClusters[bestIc];
            LOG_DEBUG << "FCSTRK: trk " << index << " matched ECAL cluster at ("
                      << cl.x << "," << cl.y << "," << cl.z << ") E=" << cl.e
                      << " dr=" << bestDr << " E/p=" << (pMag>0?cl.e/pMag:0) << endm;

            // Build FwdHit for ECAL cluster (kTpcId → 3D spacepoint, like vertex hits)
            mFcsHits.push_back(FwdHit());
            FwdHit& fcsHit = mFcsHits.back();
            fcsHit.setXYZDetId(cl.x, cl.y, cl.z, kTpcId);
            fcsHit._covmat.Zero();
            fcsHit._covmat(0, 0) = sigmaPos * sigmaPos;
            fcsHit._covmat(1, 1) = sigmaPos * sigmaPos;
            fcsHit._covmat(2, 2) = sigmaZ   * sigmaZ;

            Seed_t seedWithFCS = gtrBLC.mSeed;
            seedWithFCS.push_back(&fcsHit);

            GenfitTrackResult gtrFCS;
            if (gtrBLC.mIsFitConvergedFully)
                gtrFCS = fitTrack(seedWithFCS, &gtrBLC.mMomentum, gtrBLC.mCharge);
            else
                gtrFCS = fitTrack(seedWithFCS);

            gtrFCS.mTrackType        = StFwdTrack::kFCSConstrained;
            gtrFCS.mGlobalTrackIndex = gtrBLC.mGlobalTrackIndex;
            gtrFCS.mVertexIndex      = 0;
            gtrFCS.mIndex            = index;

            if (gtrFCS.mIsFitConvergedFully) {
                gtrFCS.setDCA(mBLCVtxPos);
                fcsTracks.push_back(std::move(gtrFCS));
            } else {
                gtrFCS.Clear();
            }
            index++;
        }

        LOG_INFO << "FCSTRK: " << fcsTracks.size() << " FCS-constrained tracks from "
                 << blcVtxTracks.size() << " BLCVtx tracks"
                 << " | looper(to725)=" << nLooper
                 << " fallback(via500)=" << nFallback
                 << " no_cluster=" << nNoCluster << endm;
        return fcsTracks;
    } // doFCSConstrainedFitting

    std::vector<GenfitTrackResult> doSecondaryTrackFitting( std::vector<GenfitTrackResult> globalTracks) {
        mFwdVerticesAsHits.clear();
        if (verbose){
            LOG_INFO << ">>doSecondaryTrackFitting" << Form("( #globals = %lu )", globalTracks.size()) << endm;
        }
        long long itStart = FwdTrackerUtils::nowNanoSecond();

        std::vector<GenfitTrackResult> secondaryTracks;

        size_t index = 0;
        for (auto vtx : mFwdVertices){
            LOG_DEBUG << "FwdVertex: " << vtx->getId() << ", " << vtx->getPos().X() << ", " << vtx->getPos().Y() << ", " << vtx->getPos().Z() << endm;
            LOG_DEBUG << "\tnTracks: " << vtx->getNTracks() << endm;
            LOG_DEBUG << "\tChi2: " << vtx->getChi2() << endm;
            LOG_DEBUG << "\tNdf: " << vtx->getNdf() << endm;

            TDecompChol decomp( vtx->getCov() );
            if ( !decomp.Decompose() ){
                LOG_WARN << "FwdVertex: " << vtx->getId() << ", covariance matrix is not valid" << endm;
                continue;
            }
            
            FwdHit vtxHit;
            vtxHit.setXYZDetId( vtx->getPos().X(), vtx->getPos().Y(), vtx->getPos().Z(), kTpcId );
            vtxHit._covmat = vtx->getCov();
            mFwdVerticesAsHits.push_back( vtxHit );

            // loop on the tracks in the vertex to find the correct global track
            for ( size_t iVtxTrack = 0; iVtxTrack < vtx->getNTracks(); iVtxTrack++ ){
                genfit::GFRaveTrackParameters* par = vtx->getParameters(iVtxTrack);
                if ( par == nullptr ){
                    LOG_WARN << "FwdVertex: " << vtx->getId() << ", iVtxTrack = " << iVtxTrack << ", par == nullptr" << endm;
                    continue;
                }
                auto vtxTrack = par->getTrack();
                if ( vtxTrack == nullptr ){
                    LOG_WARN << "FwdVertex: " << vtx->getId() << ", iVtxTrack = " << iVtxTrack << ", vtxTrack == nullptr" << endm;
                    continue;
                }
                auto gtr = std::find_if( globalTracks.begin(), globalTracks.end(), [&]( GenfitTrackResult &gtr ) {
                    return gtr.mTrack.get() == vtxTrack;
                });
                if ( gtr == globalTracks.end() ){
                    LOG_WARN << "FwdVertex: " << vtx->getId() << ", iVtxTrack = " << iVtxTrack << ", gtr == globalTracks.end()" << endm;
                    continue;
                }
                LOG_DEBUG << "FOUND global track for vertex " << vtx->getId() << ", iVtxTrack = " << iVtxTrack << endm;
                
                Seed_t seedWithVtx = gtr->mSeed;
                seedWithVtx.push_back( &mFwdVerticesAsHits.back() );
                GenfitTrackResult gtrPV = fitTrack(seedWithVtx, &gtr->mMomentum, gtr->mCharge); //AAA
                if ( gtrPV.mIsFitConvergedFully ) {
                    if (kProfile) mEventStats.mGoodSecondaryFits++;
                } else {
                    if (kProfile) mEventStats.mFailedSecondaryFits++;
                    gtrPV.mIndex = index; //AAA fix: set index before continue
                    gtrPV.Clear();
                    index++; //AAA fix: same missing index++ as beamline/primary fitters
                    continue;
                }
                TVector3 fwdVtxPos( vtx->getPos().X(), vtx->getPos().Y(), vtx->getPos().Z() );
                gtrPV.mTrackType = StFwdTrack::kForwardVertexConstrained; // BBB fix: set type before setDCA so it picks extrapolateToPoint, not the kGlobal default
                gtrPV.setDCA( fwdVtxPos );
                gtrPV.mGlobalTrackIndex = gtr->mIndex;
                gtrPV.mVertexIndex = vtx->getId();

                LOG_DEBUG << "\tInitial fit complete, now refitting with additional points" << endm;
                // refit the track with additional points
                GenfitTrackResult gtrPVRefit = refitTrack( gtrPV, fwdVtxPos );
                gtrPVRefit.mIndex = index;
                gtrPVRefit.mTrackType = StFwdTrack::kForwardVertexConstrained;
                gtrPVRefit.mGlobalTrackIndex = gtr->mIndex;
                gtrPVRefit.mVertexIndex = vtx->getId();
                if ( gtrPVRefit.mIsFitConvergedPartially ){
                    secondaryTracks.push_back( gtrPVRefit );
                    gtrPV.Clear(); // clear the original global track result since we will save the refit
                    if (kProfile) mEventStats.mGoodSecondaryRefits++;
                } else {
                    secondaryTracks.push_back( gtrPV );
                    gtrPVRefit.Clear(); // clear the refit since it failed
                    if (kProfile) mEventStats.mFailedSecondaryRefits++;
                    LOG_WARN << "\tFWD secondary track refit failed" << endm;
                }
                index++;
            } // loop on tracks in vertex
        } // loop on vertices

        long long duration1 = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        if (kProfile) mEventStats.mSecondaryFitDuration.push_back( duration1 );

        // SUMMARY OF STATUS
        if (verbose > 0 && kProfile) {
            float perGoodPrim = (float) mEventStats.mGoodSecondaryFits / (float) mEventStats.mAttemptedSecondaryFits;
            float perFailedPrim = (float) mEventStats.mFailedSecondaryFits / (float) mEventStats.mAttemptedSecondaryFits;
            float perGoodRefit = (float) mEventStats.mGoodSecondaryRefits / (float) mEventStats.mGoodSecondaryFits;
            float perFailedRefit = (float) mEventStats.mFailedSecondaryRefits / (float) mEventStats.mGoodSecondaryFits;
            float sum = std::accumulate(mEventStats.numSecondaryFoundHits.begin(), mEventStats.numSecondaryFoundHits.end(), 0.0f);
            float avgAdded = sum / mEventStats.numSecondaryFoundHits.size();
         
            LOG_INFO << "\tSecondary Track Fitting Results " << Form( "(took %lld ms):", duration1 ) <<
                    TString::Format(
                        "Attempts = %d, Good = %d (%f%%), Failed = %d (%f%%), <#hits> added = %f, Refit:Good = %d (%f%%), Failed = %d (%f%%)",
                        mEventStats.mAttemptedSecondaryFits,
                        mEventStats.mGoodSecondaryFits,
                        perGoodPrim,
                        mEventStats.mFailedSecondaryFits,
                        perFailedPrim,
                        avgAdded,
                        mEventStats.mGoodSecondaryRefits,
                        perGoodRefit,
                        mEventStats.mFailedSecondaryRefits,
                        perFailedRefit
                    ) << endm;
        }
        return secondaryTracks;
    }


    /**
     * @brief Loop on track seeds and fit each one
     *
     * Track fitting proceeds in 3 possible iterations
     * 1. Fit seed points (without PV)
     * 2. Look for additional hits in the other tracking detector
     * 3. Refit the track with the additional hits
     * 4. Refit the track with the primary vertex
     * 5. look again and refit any additional hits
     *
     * @param trackSeeds : Track seeds
     */
    void doTrackFitting( const std::vector<Seed_t> &trackSeeds) {
        LOG_DEBUG << ">>doTrackFitting" << endm;
        
        long long itStart = FwdTrackerUtils::nowNanoSecond();

        std::vector<GenfitTrackResult> globalTracks;
        std::vector<GenfitTrackResult> primaryTracks;
        std::vector<GenfitTrackResult> beamlineTracks;
        std::vector<GenfitTrackResult> blcVtxTracks; // BBB
        std::vector<GenfitTrackResult> fcsConstrainedTracks; // FCSTRK trkType=5
        std::vector<GenfitTrackResult> secondaryTracks;

        // Should we try to refit the track with aadditional points from other detectors?
        const bool doRefit = mConfig.get<bool>("TrackFitter:refit", false);
        LOG_INFO << "TrackFitter:refit = " << doRefit << endm;
        LOG_INFO << "Starting Track fitting loop with " << trackSeeds.size() << " track seeds" << endm;

        const bool do_global_fitting = mConfig.get<bool>("TrackFitter:doGlobalTrackFitting", true);
        if ( !do_global_fitting || !mDoTrackFitting ){
            LOG_WARN << "Event configuration is skipping global track fitting" << endm;
            LOG_WARN << "No Fwd track fitting will be done" << endm;
            // create a dummy track result to keep the seeds
            for ( auto seed : trackSeeds ){
                GenfitTrackResult gtr;
                GenericFitSeeder gfs;
                gfs.setFieldPolarity( GenericFitSeeder::fieldPolarity(
                                          mConfig.get<bool>("TrackFitter:zeroB", false) ) );
                gfs.setMinSeedPt( mConfig.get<double>( "TrackFitter:minSeedPt",
                                                       GenericFitSeeder::kMinSeedPt ) );
                TVector3 pos = TVector3( 0, 0, 0);
                TVector3 mom = TVector3( 0, 0, 0 ); // default momentum
                int q = 0; // default charge
                gfs.makeSeed( seed, pos, mom, q);
                gtr.setSeed( seed, mom, q ); // this saves the seed info as if it is track info
                gtr.mTrackType = StFwdTrack::kGlobal;
                gtr.mVertexIndex = 0;
                globalTracks.push_back( gtr );
                LOG_DEBUG << "Adding dummy global track with seed: " << seed.size() << " hits" << endm;
            }
            mTrackResults.insert( mTrackResults.end(), globalTracks.begin(), globalTracks.end() );
            return;
        }

        /***********************************************************************************************************/
        // Step 1: Global Tracking
        globalTracks = doGlobalTrackFitting( trackSeeds );
        if (verbose > 0){
            LOG_INFO << "Global track fitting completed, found " << globalTracks.size() << " global tracks from " << trackSeeds.size() << " track seed candidates" << endm;
        }
        // End Step 1
        /***********************************************************************************************************/
        
        /***********************************************************************************************************/
        // Step 2: Find the FWD Vertices
        const bool do_fwd_vertex_finding = mConfig.get<bool>("TrackFitter:findFwdVertices", true);
        if (do_fwd_vertex_finding){
            LOG_DEBUG << "\tPerforming FWD Vertex Finding" << endm;
            auto fwdVertices = findFwdVertices( globalTracks );
            // Store the count unconditionally: it is one int, and behind
            // kProfile (a compile-time false) it was never filled, so
            // StFwdFitQAMaker's mNumFwdVertices histogram was always empty.
            mEventStats.mNumFwdVertices = fwdVertices.size();
        } else {
            LOG_WARN << "Event configuration is skipping FWD vertex finding" << endm;
            LOG_WARN << "Secondary track fitting will also be skipped" << endm;
        }
        // End Step 2
        /***********************************************************************************************************/

        const bool do_beamline_fitting = mConfig.get<bool>("TrackFitter:doBeamlineTrackFitting", true);
        /***********************************************************************************************************/
        // Step 3: Refit the track with the beamline
        if (do_beamline_fitting){
            beamlineTracks = doBeamlineTrackFitting( globalTracks );
        } else {
            // these are warnings because they should be done in normal productions
            LOG_WARN << "Event configuration is skipping beamline track fitting" << endm;
        }
        // End Step 3
        /***********************************************************************************************************/


        /***********************************************************************************************************/
        // BBB Step 3.5: BLC-Vertex fitting — fit z_vtx from BLC DCA-z, refit tracks to that point
        const bool do_blcvtx_fitting = mConfig.get<bool>("TrackFitter:doBLCVertexFitting", true);
        if (do_blcvtx_fitting && do_beamline_fitting) {
            blcVtxTracks = doBLCVertexFitting(beamlineTracks);
        } else {
            LOG_INFO << "Event configuration is skipping BLC vertex fitting" << endm;
        }
        // End BBB Step 3.5
        /***********************************************************************************************************/

        /***********************************************************************************************************/
        // Step 3.6: FCS-Constrained fitting — refit BLCVtx tracks with matched ECAL cluster (trkType=5)
        const bool do_fcs_fitting = mConfig.get<bool>("TrackFitter:doFCSConstrainedFitting", true);
        if (do_fcs_fitting && do_blcvtx_fitting && !mFcsClusters.empty()) {
            fcsConstrainedTracks = doFCSConstrainedFitting(blcVtxTracks);
        } else {
            LOG_INFO << "Event configuration is skipping FCS-constrained fitting" << endm;
        }
        // End Step 3.6
        /***********************************************************************************************************/

        const bool do_fwd_primary_fitting = mConfig.get<bool>("TrackFitter:doPrimaryTrackFitting", true);;
        /***********************************************************************************************************/
        // Step 4: Refit the track with the primary vertex
        if (do_fwd_primary_fitting){
            primaryTracks = doPrimaryTrackFitting( globalTracks );
        } else {
            LOG_WARN << "Event configuration is skipping primary track fitting" << endm;
        }
        // End Step 4
        /***********************************************************************************************************/

        /***********************************************************************************************************/
        // Step 5: Refit the track with the primary vertex
        const bool do_fwd_secondary_fitting = mConfig.get<bool>("TrackFitter:doSecondaryTrackFitting", true);;
        if (do_fwd_secondary_fitting){
            secondaryTracks = doSecondaryTrackFitting( globalTracks );
        } else {
            LOG_INFO << "Event configuration is skipping secondary track fitting" << endm;
        }
        // End Step 5
        /***********************************************************************************************************/

        // Add the global and primary tracks to the results
        LOG_DEBUG << "Ending track fitting loop, mTrackResults.size() = " << mTrackResults.size() << endm;
        mTrackResults.insert( mTrackResults.end(), globalTracks.begin(), globalTracks.end() );
        mTrackResults.insert( mTrackResults.end(), primaryTracks.begin(), primaryTracks.end() );
        mTrackResults.insert( mTrackResults.end(), beamlineTracks.begin(), beamlineTracks.end() );
        mTrackResults.insert( mTrackResults.end(), blcVtxTracks.begin(), blcVtxTracks.end() ); // BBB
        mTrackResults.insert( mTrackResults.end(), fcsConstrainedTracks.begin(), fcsConstrainedTracks.end() ); // FCSTRK
        mTrackResults.insert( mTrackResults.end(), secondaryTracks.begin(), secondaryTracks.end() );
        LOG_DEBUG << "Copied globals, beamline, primary, and secondary. Now mTrackResults.size() = " << mTrackResults.size() << endm;

        long long duration2 = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        LOG_DEBUG << "Track fitting took " << duration2 << "ms" << endm;
        LOG_DEBUG << "We fit: " 
            << globalTracks.size() << " global tracks, " 
            << primaryTracks.size() << " primary tracks, " 
            << beamlineTracks.size() << " beamline tracks, "
            << secondaryTracks.size() << " secondary tracks. "
            << " Total track fits = " << mTrackResults.size() << endm;
    } // doTrackFitting

    /**
     * @brief MC track finding builds track seeds from available hits using MC association
     *
     * @param mcTrackMap : Mc tracks
     * @param useFttAsSource : Use FTT for seeds or (false) use Fst
     */
    void doMcTrackFinding(FwdDataSource::McTrackMap_t &mcTrackMap, int seedSource) {
        LOG_INFO << "Running MC Seed Finding, mode: " << seedSource << endm;

        // If we want sequential MC track finding then do them each individually
        if ( seedSource == kSeqSeed ){
            doMcTrackFinding( mcTrackMap, kFstSeed );
            doMcTrackFinding( mcTrackMap, kFttSeed );
            return;
        }

        mTrackSeedsThisIteration.clear();
        // we will build reco tracks from each McTrack
        for (auto kv : mcTrackMap) {

            auto mc_track = kv.second;
            LOG_DEBUG << "McTrack[ " << kv.first << " ]: nFtt=" << mc_track->mFttHits.size() << ", nFst=" << mc_track->mFstHits.size() << endm;

            if (seedSource == kFttSeed && mc_track->mFttHits.size() < 2){ // require min 4 FTT hits on track
                continue;
            }

            if (seedSource == kFstSeed && mc_track->mFstHits.size() < 2 ) { // require min 3 FST hits on track
                LOG_DEBUG << "Skipping McSeedFinding bc FST hits < 2" << endm;
                continue;
            }

            if ( seedSource == kSimSeed && mc_track->mFstHits.size() < 2 && mc_track->mFttHits.size() < 2 ){
                continue;
            }

            std::set<size_t> uvid;
            Seed_t track;

            if ( seedSource != kFstSeed ){ // FTT is used unless we are ONLY considering FST
                for (auto h : mc_track->mFttHits) {
                    track.push_back(h);
                    uvid.insert(static_cast<FwdHit *>(h)->_vid);
                }
            }
            if (seedSource != kFttSeed ) { // FST
                for (auto h : mc_track->mFstHits) {
                    track.push_back(h);
                    uvid.insert(static_cast<FwdHit *>(h)->_vid);
                }
            }

            if (uvid.size() == track.size()) { // only add tracks that have one hit per volume
                mTrackSeedsThisIteration.push_back(track);
            } else {
                //Skipping track that doesnt have hits on all layers
            }
        }

        LOG_DEBUG << "McTrackFinding Found: " << mTrackSeedsThisIteration.size() << " tracks" << endm;
        // doTrackFitting(mTrackSeedsThisIteration);

        // Now save to the main reco track list
        mTrackSeeds.insert( mTrackSeeds.end(), mTrackSeedsThisIteration.begin(), mTrackSeedsThisIteration.end() );
    } //doMcTrackFinding

    /** sliceHitMapInPhi
    * @brief Slices a hitmap into a phi section
    *
    * @param inputMap INPUT hitmap to process
    * @param outputMap OUTPUT hitmap, will be cleared and filled with only the hits from inputMap that are within phi region
    * @param phi_min The minimum phi to accept
    * @param phi_max The maximum Phi to accept
    *
    * @returns The number of hits in the outputMap
    */
    size_t sliceHitMapInPhi( FwdDataSource::HitMap_t &inputMap, FwdDataSource::HitMap_t &outputMap, float phi_min, float phi_max ){
        size_t n_hits_kept = 0;

        outputMap.clear(); // child STL containers will get cleared too
        for ( auto kv : inputMap ){
            for ( KiTrack::IHit* hit : kv.second ){
                TVector3 vec(hit->getX(), hit->getY(), hit->getZ() );
                if ( vec.Phi() < phi_min || vec.Phi() > phi_max ) continue;

                // now add the hits to the sliced map
                outputMap[kv.first].push_back( hit );
                n_hits_kept ++;
            } // loop on hits
        } // loop on map
        return n_hits_kept;
    } // sliceHitMapInPhi

    /** doSeedFindingOnHitmapSubset
     * @brief Does track finding steps on a subset of hits (phi slice)
     * @param iIteration: tracking iteration (for determining params)
     * @param hitmap: the hitmap to use, should already be subset of original
     * @returns a list of track seeds
     */
    vector<Seed_t> doSeedFindingOnHitmapSubset( size_t iIteration, FwdDataSource::HitMap_t &hitmap  ) {
        long long itStart = FwdTrackerUtils::nowNanoSecond();

        std::vector<Seed_t> acceptedTrackSeeds;
        /*************************************************************/
        // Step 2
        // build 2-hit segments (setup parent child relationships)
        /*************************************************************/
        // Initialize the segment builder with sorted hits
        KiTrack::SegmentBuilder builder(hitmap);

        // Load the criteria used for 2-hit segments
        // This loads from XML config if available
        std::string criteriaPath = "TrackFinder.Iteration[" + std::to_string(iIteration) + "].SegmentBuilder";

        if (false == mConfig.exists(criteriaPath)) {
            // Use the default for all iterations if it is given.
            // If not then no criteria will be applied
            criteriaPath = "TrackFinder.SegmentBuilder";
        }

        clearCriteria( mTwoHitCrit );
        mTwoHitCrit = loadCriteria(criteriaPath);
        builder.addCriteria(mTwoHitCrit);

        // Setup the connector (this tells it how to connect hits together into segments)
        std::string connPath = "TrackFinder.Iteration[" + std::to_string(iIteration) + "].Connector";

        if (false == mConfig.exists(connPath))
            connPath = "TrackFinder.Connector";

        unsigned int distance = mConfig.get<unsigned int>(connPath + ":distance", 1);
        if (mSeedSource == kFttSeed){
            distance = 2; // set distance to 2 for FTT
        }

        FwdConnector connector(distance);
        builder.addSectorConnector(&connector);
        LOG_DEBUG << "Connector added: " << endm;
        // Get the segments and return an automaton object for further work

        KiTrack::Automaton automaton = builder.get1SegAutomaton();
        LOG_DEBUG << TString::Format( "nSegments=%lu", automaton.getSegments().size() ).Data() << endm;
        LOG_DEBUG << TString::Format( "nConnections=%u", automaton.getNumberOfConnections() ).Data() << endm;

        if (automaton.getNumberOfConnections() > 9000 ){
            LOG_ERROR << "Got too many connections, bailing out of tracking" << endm;
            return acceptedTrackSeeds;
        }

        // at any point we can get a list of tracks out like this:
        // std::vector < std::vector< KiTrack::IHit* > > tracks = automaton.getTracks();
        // we can apply an optional parameter <nHits> to only get tracks with >=nHits in them

        long long duration = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        if (kProfile) mEventStats.mStep2Duration.push_back(duration);
        itStart = FwdTrackerUtils::nowNanoSecond();

        /*************************************************************/
        // Step 3
        // build 3-hit segments from the 2-hit segments
        /*************************************************************/
        automaton.clearCriteria();
        automaton.resetStates();
        criteriaPath = "TrackFinder.Iteration[" + std::to_string(iIteration) + "].ThreeHitSegments";

        if (false == mConfig.exists(criteriaPath))
            criteriaPath = "TrackFinder.ThreeHitSegments";

        clearCriteria( mThreeHitCrit );
        mThreeHitCrit = loadCriteria(criteriaPath);
        automaton.addCriteria(mThreeHitCrit);

        duration = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        if (kProfile) mEventStats.mStep3Duration.push_back( duration );
        if (duration > 2000 || automaton.getNumberOfConnections() > 9000){
            LOG_WARN << "The Three Hit Criteria took more than 200ms to process, duration: " << duration << " ms" << endm;
            LOG_WARN << "bailing out (skipping subset HNN)" << endm;

            std::string subsetPath = "TrackFinder.Iteration[" + std::to_string(iIteration) + "].SubsetNN";
            size_t minHitsOnTrack = mConfig.get<size_t>(subsetPath + ":min-hits-on-track", FwdSystem::sNFstLayers);
            acceptedTrackSeeds = automaton.getTracks(minHitsOnTrack);
            return acceptedTrackSeeds;
        }
        itStart = FwdTrackerUtils::nowNanoSecond();

        LOG_DEBUG << TString::Format( "nSegments=%lu", automaton.getSegments().size() ).Data() << endm;
        LOG_DEBUG << TString::Format( "nConnections=%u", automaton.getNumberOfConnections() ).Data() << endm;

        /*************************************************************/
        // Step 4
        // Get the tracks from the possible tracks that are the best subset
        /*************************************************************/
        std::string subsetPath = "TrackFinder.Iteration[" + std::to_string(iIteration) + "].SubsetNN";

        if (false == mConfig.exists(subsetPath))
            subsetPath = "TrackFinder.SubsetNN";

        //  only for debug really
        bool findSubsets = mConfig.get<bool>(subsetPath + ":active", true);

        if (findSubsets) {
            size_t minHitsOnTrack = mConfig.get<size_t>(subsetPath + ":min-hits-on-track", FwdSystem::sNFstLayers);
            // Getting all tracks with at least minHitsOnTrack hits on them
            std::vector<Seed_t> tracks = automaton.getTracks(minHitsOnTrack);

            float omega = mConfig.get<float>(subsetPath + ".Omega", 0.75);
            float stableThreshold = mConfig.get<float>(subsetPath + ".StableThreshold", 0.1);
            float Ti = mConfig.get<float>(subsetPath + ".InitialTemp", 2.1);
            float Tf = mConfig.get<float>(subsetPath + ".InfTemp", 0.1);

            KiTrack::SubsetHopfieldNN<Seed_t> subset;
            subset.add(tracks);
            subset.setOmega(omega);
            subset.setLimitForStable(stableThreshold);
            subset.setTStart(Ti);
            subset.setTInf(Tf);

            SeedCompatible comparer;
            SeedQual quality;

            subset.calculateBestSet(comparer, quality);

            acceptedTrackSeeds = subset.getAccepted();

            // this call takes a long time due to possible huge combinatorics.
            // rejectedTracks = subset.getRejected();
            // LOG_DEBUG << "We had " << tracks.size() << " tracks. Accepted = " << acceptedTrackSeeds.size() << ", Rejected = " << rejectedTracks.size() << endm;

        } else { // the subset and hit removal
            size_t minHitsOnTrack = mConfig.get<size_t>(subsetPath + ":min-hits-on-track", FwdSystem::sNFttLayers);
            acceptedTrackSeeds = automaton.getTracks(minHitsOnTrack);
        }// subset off

        duration = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        if (kProfile) mEventStats.mStep4Duration.push_back( duration );
        if (duration > 500){
            LOG_WARN << "The took more than 500ms to process, duration: " << duration << " ms" << endm;
            LOG_WARN << "We got " << acceptedTrackSeeds.size() << " tracks this round" << endm;
        }
        LOG_DEBUG << "We got " << acceptedTrackSeeds.size() << " tracks this round" << endm;
        return acceptedTrackSeeds;
    } // doSeedFindingOnHitmapSubset

    /**
     * @brief Main tracking procedure
     *
     * @param iIteration : The track iteration
     * @param hitmap : the hitmap of available hits per plane
     */
    void doSeedFindingIteration(size_t iIteration, FwdDataSource::HitMap_t &hitmap) {

        // empty the list of reco tracks for the iteration
        mTrackSeedsThisIteration.clear();

        // check to see if we have hits!
        size_t nHitsThisIteration = nHitsInHitMap(hitmap);

        const int minHitsToConsider = 3;
        if (nHitsThisIteration < minHitsToConsider) {
            // No hits left in the hitmap! Skipping this iteration
            LOG_INFO << "No hits to consider in this iteration, skipping" << endm;
            return;
        }

        std::string pslPath = "TrackFinder.Iteration["+ std::to_string(iIteration) + "]:nPhiSlices";
        if ( false == mConfig.exists( pslPath ) ) pslPath = "TrackFinder:nPhiSlices";
        size_t phi_slice_count = mConfig.get<size_t>( pslPath, 1 );

        if ( phi_slice_count <= 1 || phi_slice_count > 100 ) { // no phi slicing!
            LOG_DEBUG << "Tracking without phi slices" << endm;
            /*************************************************************/
            // Steps 2 - 4 here
            /*************************************************************/
            auto acceptedTracks = doSeedFindingOnHitmapSubset( iIteration, hitmap );
            mTrackSeedsThisIteration.insert( mTrackSeedsThisIteration.end(), acceptedTracks.begin(), acceptedTracks.end() );
        } else {

            FwdDataSource::HitMap_t slicedHitMap;

            if ( phi_slice_count == 0 || phi_slice_count > 100 ){
                LOG_WARN << "Invalid phi_slice_count = " << phi_slice_count << ", resetting to 1" << endm;
                phi_slice_count= 1;
            }
            float phi_slice = 2 * TMath::Pi() / (float) phi_slice_count;
            for ( size_t phi_slice_index = 0; phi_slice_index < phi_slice_count; phi_slice_index++ ){

                float phi_min = phi_slice_index * phi_slice - TMath::Pi();
                float phi_max = (phi_slice_index + 1) * phi_slice - TMath::Pi();
                LOG_INFO << TString::Format( "phi slice = (%f, %f)", phi_min, phi_max ) << endm;

                /*************************************************************/
                // Step 1
                // Slice the hitmap into a phi section if needed
                // If we do that, check again that we arent wasting time on empty sections
                /*************************************************************/
                size_t nHitsThisSlice = 0;
                if ( phi_slice_count > 1 ){
                    nHitsThisSlice = sliceHitMapInPhi( hitmap, slicedHitMap, phi_min, phi_max );
                    if ( nHitsThisSlice < minHitsToConsider ) {
                        continue;
                    }
                } else { // no need to slice
                    // I think this incurs a copy, maybe we can find a way to avoid.
                    slicedHitMap = hitmap;
                }

                /*************************************************************/
                // Steps 2 - 4 here
                /*************************************************************/
                auto acceptedTracks = doSeedFindingOnHitmapSubset( iIteration, slicedHitMap );
                mTrackSeedsThisIteration.insert( mTrackSeedsThisIteration.end(), acceptedTracks.begin(), acceptedTracks.end() );
            } //loop on phi slices
        }// if loop on phi slices

        /*************************************************************/
        // Step 5
        // Remove the hits from any track that was found
        /*************************************************************/
        std::string hrmPath = "TrackFinder.Iteration["+ std::to_string(iIteration) + "].HitRemover";
        if ( false == mConfig.exists( hrmPath ) ) hrmPath = "TrackFinder.HitRemover";

        if ( true == mConfig.get<bool>( hrmPath + ":active", true ) ){
            removeHits( hitmap, mTrackSeedsThisIteration );
        }

        LOG_DEBUG << " Found " << mTrackSeedsThisIteration.size() << " seed tracks this iteration" << endm;
        // Add the set of all accepted tracks (this iteration) to our collection of found tracks from all iterations
        mTrackSeeds.insert( mTrackSeeds.end(), mTrackSeedsThisIteration.begin(), mTrackSeedsThisIteration.end() );
    } // doSeedFindingIteration

    /**
     * @brief Adds compatible FST hits to tracks seeded with FTT
     *
     */
    void addFstHitsMc( GenfitTrackResult &gtr ) {
        FwdDataSource::HitMap_t hitmap = mDataSource->getFstHits();
        if ( gtr.mIsFitConverged == false || gtr.mMomentum.Perp() < 1e-3) {
            LOG_DEBUG << "Skipping addFstHitsMc, fit failed" << endm;
            return;
        }
        Seed_t fstHitsThisTrack;

        for (size_t j = 0; j < 3; j++) {
            for (auto h0 : hitmap[j]) {
                if (dynamic_cast<FwdHit *>(h0)->_tid == gtr.mIdTruth) {
                    fstHitsThisTrack.push_back(h0);
                    break;
                }
            } // loop on hits in this layer of hitmap
        }     // loop on hitmap layers

        LOG_DEBUG << "Found " << gtr.mSeed.size() << " existing seed points" << endm;
        LOG_DEBUG << "Adding " << fstHitsThisTrack.size() << " new FST seed points" << endm;

        if (fstHitsThisTrack.size() >= 1) {
            gtr.mSeed.insert( gtr.mSeed.end(), fstHitsThisTrack.begin(), fstHitsThisTrack.end() );
        } // we have 3 Si hits to refit with
    } // addFstHitsMc

    /**
     * @brief Adds compatible FTT hits to tracks seeded with FST
     *
     * @param gtr : The GenfitTrackResult to add FTT hits to
     * @param disk : The FTT disk number
     * @return Seed_t : The combined seed points
     */
    int addFttHits( GenfitTrackResult &gtr, size_t disk ) {
        fwdDiagFill() = ( mFttDiagType < 0 ) ? true : ( gtr.mTrackType == mFttDiagType );

        // WEDGE-PHASE bin for this track (2026-09-22): mean angular distance of
        // the track's own FST hits from their wedge centreline. FST wedge centres
        // sit at 15 + 30k degrees, so delta = phi mod 30, folded into [-15,+15].
        // A global wedge-orientation phase error mirrors each hit about that
        // centreline, i.e. displaces it by 2*|delta| -- nothing at the centre,
        // 30 deg at the edge. Selected on FST hits only, by z (FST 140-190 cm,
        // sTGC 270-320 cm), so it is unaffected by whatever is on the seed.
        {
            double sumAbsDelta = 0.0; int nFstOnSeed = 0;
            for ( auto hseed : gtr.mSeed ) {
                if ( !hseed ) continue;
                const double zh = hseed->getZ();
                if ( zh < 140.0 || zh > 190.0 ) continue;       // not an FST hit
                double ph = TMath::ATan2( hseed->getY(), hseed->getX() ) * 180.0 / TMath::Pi();
                if ( ph < 0 ) ph += 360.0;
                double delta = fmod( ph, 30.0 ) - 15.0;          // wedge centres at 15+30k
                sumAbsDelta += fabs( delta );
                nFstOnSeed++;
            }
            mWedgePhaseBin = -1;
            if ( nFstOnSeed > 0 ) {
                const double meanAbsDelta = sumAbsDelta / nFstOnSeed;
                if      ( meanAbsDelta <  4.0 ) mWedgePhaseBin = 0;
                else if ( meanAbsDelta <  8.0 ) mWedgePhaseBin = 1;
                else if ( meanAbsDelta < 12.0 ) mWedgePhaseBin = 2;
                else                            mWedgePhaseBin = 3;
            }
        }

        const FwdDataSource::HitMap_t &hitmap = mDataSource->getFttHits();
        if ( disk > 3 ) {
            LOG_WARN << "Invalid FTT disk number: " << disk << ", cannot add Ftt points to track" << endm;
            return 0;
        }
        if (gtr.mIsFitConverged != true)
            return 0;

        // Guard: skip blown-up Kalman states. A degenerate zero-curvature fit can
        // report sigU up to O(1e4) cm, which produces ghost hit associations far
        // (up to ~16 cm) from the real track (Issue #2).
        //
        // THE pT PROXY IS WRONG, measured 2026-12-21. An FST-only seed is three
        // hits over 27 cm, where a 1 GeV sagitta is ~81x below sigma_rphi, so the
        // first fit ALWAYS reports pT ~ 0.006 and this returns before the
        // projection below is even attempted: 3688 firings in 100 J/psi events,
        // the largest at pT = 0.049912. The FTT is then never reached, the track
        // stays FST-only, and the momentum can never recover -- the only tracks
        // that pass are the ones that did not need the FTT. Issue #2 was about a
        // blown-up COVARIANCE, not a small pT, so gate on that instead: project
        // first, read sigma_u/sigma_v off the state (same convention as the FCS
        // dynamic window above, state = (q/p, u', v', u, v)), and cut there.
        double probeSigU = -1.0, probeSigV = -1.0;
        if ( mFttGuardDiag || mFttSigUMax > 0 ) {
            try {
                auto pmsp = mTrackFitter->projectToFtt( disk * 4, gtr.mTrack );
                const auto &pcov = pmsp.getCov();
                probeSigU = sqrt( std::max( 0.0, (double)pcov(3,3) ) );
                probeSigV = sqrt( std::max( 0.0, (double)pcov(4,4) ) );
            } catch ( genfit::Exception &e ) {
                probeSigU = -2.0;   // extrapolation itself failed
                probeSigV = -2.0;
            }
            if ( mFttGuardDiag )
                LOG_WARN << "fttGuardDiag disk=" << disk
                         << " pT=" << gtr.mMomentum.Perp()
                         << " sigU=" << probeSigU
                         << " sigV=" << probeSigV
                         << " nFttOnDisk=" << ( hitmap.count(disk) ? (int)hitmap.at(disk).size() : -1 )
                         << endm;
        }

        if ( mFttSigUMax > 0 ) {
            // Sigma gate: a failed extrapolation (-2) is always rejected; an
            // over-smeared state is rejected on either in-plane coordinate.
            if ( probeSigU < 0.0 || probeSigU > mFttSigUMax || probeSigV > mFttSigUMax ) {
                LOG_WARN << "addFttHits: skipping smeared state sigU=" << probeSigU
                         << " sigV=" << probeSigV << " (max " << mFttSigUMax
                         << " cm), pT=" << gtr.mMomentum.Perp() << endm;
                return 0;
            }
        }
        else if (gtr.mMomentum.Perp() < 0.05) {
            LOG_WARN << "addFttHits: skipping blown-up state pT=" << gtr.mMomentum.Perp() << endm;
            return 0;
        }

        if ( hitmap.find(disk) == hitmap.end() )
            return 0;

        Seed_t hits_near_plane;
        try {
            // Fix (Issue #1): project to disk's first front-quadrant plane, not
            // projectToFtt(disk). That helper aliases the 0-3 disk index directly
            // into mFttPlanes, a 32-entry per-quadrant array (see
            // TrackFitter::createAllFttPlanes: 16 quadrants x front/back, quadrants
            // 1-4=disk0, 5-8=disk1, 9-12=disk2, 13-16=disk3) -- indices 0-3 are
            // actually disk-0's 4 front quadrants (all z=312.34 cm), not one entry
            // per disk, so disks 1-3 all projected to disk 0's z. mFttPlanes[disk*4]
            // is disk's first front quadrant -- same geometry source the real hits
            // use (via _genfit_plane_index), just picked as a representative z for
            // the initial projection/search.
            auto msp = mTrackFitter->projectToFtt(disk * 4, gtr.mTrack);

            // now look for Ftt hits near the specified state
            // hits_near_plane = findFttHitsNearProjectedState(hitmap.at(disk), msp);
            LOG_DEBUG << "Looking for FTT strips near projected state on disk " << disk << endm;
            LOG_DEBUG << "There are " << hitmap.at(disk).size() << " available FTT strips on this disk" << endm;
            if ( mFttDiagMix ) {
                double fp = 0;                       // cheap "is this a new event" fingerprint
                for ( int dd = 0; dd < 4; dd++ ){
                    if ( hitmap.find(dd) == hitmap.end() || hitmap.at(dd).empty() ) continue;
                    fp += 1000.0 * hitmap.at(dd).size() + hitmap.at(dd)[0]->getX();
                }
                if ( fp != fwdDiagFttFingerprint() ){
                    for ( int dd = 0; dd < 4; dd++ ){
                        fwdDiagPrevFtt()[dd] = fwdDiagCurFtt()[dd];
                        fwdDiagCurFtt()[dd].clear();
                        if ( hitmap.find(dd) == hitmap.end() ) continue;
                        fwdDiagCurFtt()[dd].reserve( hitmap.at(dd).size() );
                        for ( auto hs : hitmap.at(dd) ){
                            FwdHit* fs = dynamic_cast<FwdHit*>(hs);
                            if ( fs ) fwdDiagCurFtt()[dd].push_back( *fs );
                        }
                    }
                    fwdDiagFttFingerprint() = fp;
                }
                const bool fillOK = fwdDiagFill();
                fwdDiagFill() = false;                                    // real search: no fills
                hits_near_plane = findFttStripsNearProjectedState(hitmap.at(disk), disk, msp);
                if ( fillOK && !fwdDiagPrevFtt()[disk].empty() ){         // mixed search: fills only
                    Seed_t mixed;
                    mixed.reserve( fwdDiagPrevFtt()[disk].size() );
                    for ( size_t im = 0; im < fwdDiagPrevFtt()[disk].size(); im++ )
                        mixed.push_back( &fwdDiagPrevFtt()[disk][im] );
                    fwdDiagFill() = true;
                    findFttStripsNearProjectedState(mixed, disk, msp);
                    fwdDiagFill() = false;
                }
            } else {
                hits_near_plane = findFttStripsNearProjectedState(hitmap.at(disk), disk, msp);
            }
            LOG_DEBUG << " Found #FTT strips on plane #" << disk << TString::Format( " = [%ld]", hits_near_plane.size() ) << endm;
        } catch (genfit::Exception &e) {
            // Failed to project
            LOG_WARN << "Unable to get Ftt projections: " << e.what() << endm;
        }

        // PURITY DIAGNOSTIC (TrackFitter:fttGuardDiag). chi2 shows contamination
        // only indirectly; FwdHit::_tid carries the MC track id, so on simulation
        // the question can be asked outright -- is the sTGC hit we just matched
        // actually THIS track's?  Compare each accepted hit against the dominant
        // _tid of the FST seed that made the track.
        if ( mFttGuardDiag && !hits_near_plane.empty() ) {
            std::map<int,int> seedTidCount;
            for ( auto sh : gtr.mSeed ) {
                FwdHit *fsd = dynamic_cast<FwdHit*>( sh );
                if ( fsd ) seedTidCount[ fsd->_tid ]++;
            }
            int seedTid = -1, bestN = 0;
            for ( auto kv : seedTidCount )
                if ( kv.second > bestN ) { bestN = kv.second; seedTid = kv.first; }
            for ( auto mh : hits_near_plane ) {
                FwdHit *fmh = dynamic_cast<FwdHit*>( mh );
                // Position as well as id: StFttPointMaker never fills
                // StFttPoint::idTruth, so _tid is 0 on the StEvent path and the
                // id comparison is vacuous. The position lets the purity be
                // settled geometrically instead, against the g2t crossings
                // StFwdTrackMaker dumps per event (fttTruthHit).
                LOG_WARN << "fttPurity disk=" << disk
                         << " seedTid=" << seedTid
                         << " hitTid=" << ( fmh ? fmh->_tid : -999 )
                         << " match=" << ( ( fmh && fmh->_tid == seedTid ) ? 1 : 0 )
                         << " x=" << ( fmh ? fmh->getX() : -999 )
                         << " y=" << ( fmh ? fmh->getY() : -999 )
                         << " z=" << ( fmh ? fmh->getZ() : -999 )
                         // sigma per coordinate identifies the measured axis: an
                         // FTT strip measures ONE of x/y and carries the band
                         // centre in the other, so only the measured coordinate
                         // may be compared against truth.  sx == sy is a space
                         // point and measures both.
                         << " sx=" << ( fmh ? sqrt(fmh->_covmat(0,0)) : -999 )
                         << " sy=" << ( fmh ? sqrt(fmh->_covmat(1,1)) : -999 ) << endm;
            }
        }

        if ( mFttNoAdd ) return 0;   // diagnostic-only: never put sTGC hits on the track

        LOG_DEBUG << "Found " << gtr.mSeed.size() << " existing seed points" << endm;

        if ( hits_near_plane.size() > 0 ){
            LOG_DEBUG << "Adding " << hits_near_plane.size() << " new FTT seed points" << endm;
            // check to make sure we dont add duplicates
            std::set<KiTrack::IHit *> hitSet( gtr.mSeed.begin(), gtr.mSeed.end() );
            for ( auto h : hits_near_plane ){
                if ( hitSet.find( h ) != hitSet.end() ){
                    LOG_DEBUG << "Hit already in seed, skipping" << endm;
                    continue;
                } else {
                    gtr.mSeed.push_back( h );
                }
            }            
            return hits_near_plane.size();
        }
        return 0;
    } // addFttHits

    /**
     * @brief Adds compatible FTT hits using MC info
     *
     */
    void addFttHitsMc( GenfitTrackResult &gtr ) {
        LOG_DEBUG << "Looking for FTT hits on this track (MC lookup)" << endm;
        LOG_DEBUG << "Track TruthId = " << gtr.mIdTruth << " vs. " << gtr.mTrack->getMcTrackId() << endm;
        FwdDataSource::HitMap_t hitmap = mDataSource->getFttHits();
        if ( gtr.mIsFitConverged == false || gtr.mMomentum.Perp() < 1e-6) {
            LOG_DEBUG << "Skipping addFttHitsMc on this track, fit failed" << endm;
            return;
        }
        Seed_t fttHitsForThisTrack;

        for (size_t j = 0; j < 4; j++) {
            for (auto h0 : hitmap[j]) {
                if (dynamic_cast<FwdHit *>(h0)->_tid == gtr.mIdTruth) {
                    fttHitsForThisTrack.push_back( h0 );
                    break;
                }
            } // loop on hits in this layer of hitmap
        } // loop on hitmap layers

        LOG_DEBUG << "Found " << fttHitsForThisTrack.size() << " FTT Hits on this track (MC lookup)" << endm;

        if (fttHitsForThisTrack.size() >= 1) {
            gtr.mSeed.insert( gtr.mSeed.end(), fttHitsForThisTrack.begin(), fttHitsForThisTrack.end() );
        } // we have at least one Fst hit to refit with
    } // add Ftt hits via MC associations

    /**
     * @brief Adds compatible FST hits to a track
     *
     * @param gtr : The GenfitTrackResult to add FST hits to
     * @param disk : The FST disk number
     */
    int addFstHits( GenfitTrackResult &gtr, size_t disk ) {
        const FwdDataSource::HitMap_t &hitmap = mDataSource->getFstHits();
        if (gtr.mIsFitConverged == false) {
            // Original Track fit did not converge, skipping
            return 0;
        }
        if ( disk > 2 ){
            LOG_ERROR << "Invalid FST disk number: " << disk << endm;
            return 0;
        }

        // Guard: skip blown-up Kalman states (Issue #2, same rationale as addFttHits).
        if (gtr.mMomentum.Perp() < 0.05) {
            LOG_WARN << "addFstHits: skipping blown-up state pT=" << gtr.mMomentum.Perp() << endm;
            return 0;
        }

        if ( hitmap.find(disk) == hitmap.end() )
            return 0;

        Seed_t nearby_hits;
        try {
            // The DISK, not sensor number `disk` -- see projectToFstDisk(), which
            // owns the 108-plane layout. projectToFst(disk) indexes that array
            // per SENSOR, so disks 1 and 2 both projected to disk 0's z.
            auto msp = mTrackFitter->projectToFstDisk(disk, gtr.mTrack);
            // now look for Si hits near this state
            nearby_hits = findFstHitsNearProjectedState(hitmap.at(disk), msp);

            // Blind record, fstNoAdd only. Deliberately a WIDER window than the
            // tracking search: the two candidate strip-to-phi decodes differ by up
            // to 25 deg (section 24 of proposal-PR.txt, measured in the live
            // chain), while the search above accepts 0.004*20.5 rad = 4.7 deg and
            // compares the STORED hit position. Recording only what that window
            // accepts would therefore pre-select production's decode and the
            // comparison would be circular. 0.7 rad = 40 deg comfortably contains
            // both hypotheses; the offline pass decides which one the blind
            // projection actually sits on.
            if ( mFstNoAdd ) {
                Seed_t wide = findFstHitsNearProjectedState( hitmap.at(disk), msp,
                                                             kFstBlindDphi, kFstBlindDr );
                fillFstBlindRecord( disk, msp.getPos(), wide,
                                    (int)gtr.mTrackType, (int)gtr.mSeed.size(),
                                    gtr.mMomentum.Perp() );
            }
        } catch (genfit::Exception &e) {
            LOG_WARN << "Unable to get projections: " << e.what() << endm;
        }
        if ( mFstNoAdd ) {
            // diagnostic-only: the hits were found (and anything watching the search
            // has seen them), but they never go on the track. Same placement as
            // fttNoAdd's return in addFttHits: after the search, before the append.
            LOG_DEBUG << "fstNoAdd: found " << nearby_hits.size()
                      << " FST hits near disk " << disk << ", adding none" << endm;
            return 0;
        }

        LOG_DEBUG << "Track already has " << gtr.mSeed.size() << " existing seed points" << endm;

        if ( nearby_hits.size() > 0 ){
            LOG_DEBUG << "Adding " << nearby_hits.size() << " new FST seed points from disk " << disk << endm;
            // check to make sure we dont add duplicates (hits already on seed from a prior refit step)
            std::set<KiTrack::IHit *> hitSet( gtr.mSeed.begin(), gtr.mSeed.end() );
            int added = 0;
            for ( auto h : nearby_hits ){
                if ( hitSet.find( h ) != hitSet.end() ){
                    LOG_DEBUG << "FST hit already in seed, skipping" << endm;
                    continue;
                } else {
                    gtr.mSeed.push_back( h );
                    added++;
                }
            }
            return added;
        }
        return 0;
    } // addFstHits

    /**
     * @brief Finds FST hits near projected state
     *
     * @param available_hits : FST hits to consider
     * @param msp : measured state on plabe from existing track projection
     * @param dphi : search distance in phi
     * @param dr : search distance in r
     * @return Seed_t : compatible FST hits
     */
    Seed_t findFstHitsNearProjectedState(const Seed_t &available_hits, genfit::MeasuredStateOnPlane &msp, double dphi = 0.004 * 20.5, double dr = 2.75 * 2) {
        double probe_phi = TMath::ATan2(msp.getPos().Y(), msp.getPos().X());
        double probe_r = sqrt(pow(msp.getPos().X(), 2) + pow(msp.getPos().Y(), 2));

        Seed_t found_hits;

        for (auto h : available_hits) {
            double h_phi = TMath::ATan2(h->getY(), h->getX());
            double h_r = sqrt(pow(h->getX(), 2) + pow(h->getY(), 2));
            double mdphi = fabs(h_phi - probe_phi);
            // Fix (Issue #9): wrapping was broken. The original check (> 2pi) never
            // fires because fabs(atan2 diff) is already in [0, 2pi] with equality
            // only at +-pi vs -+pi. Correct fold: if diff > pi, the short way around
            // is 2pi - diff.
            if (mdphi > TMath::Pi())
                mdphi = TMath::TwoPi() - mdphi;

            if ( mdphi < dphi && fabs( h_r - probe_r ) < dr) { // handle 2pi edge
                found_hits.push_back(h);
            }
        }

        return found_hits;
    } // findFstHitsNearProjectedState

    /**
     * @brief Finds FTT hits near projected state
     *
     * @param available_hits : FTT hits to consider
     * @param msp : measured state on plane from existing track fit projection
     * @param dx : search distance in x
     * @param dy : search distance in y
     *
     * @return compatible FTT hits
    */
    Seed_t findFttHitsNearProjectedState(Seed_t &available_hits, genfit::MeasuredStateOnPlane &msp, double dx = 1.5, double dy = 1.5) {

        Seed_t found_hits;
        TLorentzVector lv1, lv2;
        lv1.SetPxPyPzE( msp.getPos().X(), msp.getPos().Y(), 0, 1 );

        if (verbose){
            printf( "findFttHitsNearProjectedState, msp = (%f, %f)\n", msp.getPos().X(), msp.getPos().Y() );
        }

        double mindx = 99;
        double mindy = 99;
        double mindr = 99;
        double mindp = 99;
        KiTrack::IHit *closest = nullptr;

        for (auto h : available_hits) {

            lv2.SetPxPyPzE( h->getX(), h->getY(), 0, 1 );
            double sr = fabs(lv1.Pt() - lv2.Pt());
            double sp = fabs(lv1.DeltaPhi( lv2 ));
            double sx = fabs(h->getX() - msp.getPos().X());
            double sy = fabs(h->getY() - msp.getPos().Y());

            if (verbose){
                double hsx = dynamic_cast<FwdHit*>(h)->_covmat(0, 0);
                double hsy = dynamic_cast<FwdHit*>(h)->_covmat(1, 1);
                int tid = dynamic_cast<FwdHit*>(h)->_tid;
                printf( "\t vs. hit@(%f+/-%f, %f+/-%f) => dx=%f, dy=%f, dR=%f, dPhi=%f (tid=%d)\n", h->getX(), hsx, h->getY(), hsy, sx, sy, sr, sp, tid );
            }
    
            if ( sp < mindp ){
                mindp = sp;
                closest = h;
                mindx = sx;
                mindy = sy;
                mindr = sr;
            }
            // if ( fabs(sx) < fabs(mindx) )
                
            // if ( fabs(sy) < fabs(mindy) )
            //     mindy = sy;

        } // loop h

        if (  fabs(mindp) < 0.04*5 && fabs(mindr) < 30 && (mindx < 7.5 || mindy < 7.5) ) {
            found_hits.push_back(closest);
        }
        

        LOG_DEBUG << "Closest FTT hit to FST state: " << Form( "dR=%f, dPhi=%f, dx=%f, dy=%f (tid=%d) ", mindr, mindp, mindx, mindy, dynamic_cast<FwdHit*>(closest)->_tid ) << endm;;

        return found_hits;
    } // findFttHitsNearProjectedState


    /**
     * @brief Finds FTT strips near projected state, first for horizontal and then for vertical strips
     *
     * @param available_hits : FTT hits to consider
     * @param msp : measured state on plane from existing track fit projection
     * @param dx : search distance in x
     * @param dy : search distance in y
     *
     * @return compatible FTT hits
    */
    Seed_t findFttStripsNearProjectedState(const Seed_t &available_hits, size_t disk, genfit::MeasuredStateOnPlane &msp, double thresholdPhi = 0.004 * 30 , double thresholdR = 30, double thresholdX = 7.5, double thresholdY = 7.5, double thresholdPointX = 1.5, double thresholdPointY = 1.5) {

        Seed_t found_hits;
        if (available_hits.size() == 0) {
            LOG_WARN << "No FTT hits available to search for near projected state" << endm;
            return found_hits;
        }

        initBlindDiagHistograms();
        // Moved up from just above the accept-gate below (2026-07-19) so the
        // "All candidates, cross-conditioned" debug histograms can use the same
        // value during the loop over available_hits.
        const double kOffAxisNSigma = 3.0;

        // SIGMA-SCALED MEASURED-COORDINATE WINDOW (TrackFitter:fttWindowNSigma).
        // thresholdX/Y are fixed at 7.5 cm whatever the projection is worth, so a
        // precise state (sigma_u ~ 1 cm, which is what most ACCEPTED states are --
        // median 0.98 cm, measured 2026-12-21) searches 7.5 cm of sTGC for its
        // nearest neighbour and will happily take a hit 7 sigma away. The off-axis
        // coordinate already gets this treatment via kOffAxisNSigma * the hit's own
        // sigma; this does the same for the MEASURED coordinate, using the track's
        // uncertainty combined with the hit's.
        //
        // The plane normal is (0,0,1) (createAllFttPlanes), so genfit's U/V are
        // global x/y and cov(3,3)/cov(4,4) are sigma_x^2/sigma_y^2 of the state.
        //
        // CLAMPED AT THE EXISTING THRESHOLD, never above it: this may only ever
        // TIGHTEN the window relative to today, so a state that is already too
        // smeared to localise does not get a wider net to catch ghosts with.
        // nSigma <= 0 keeps the fixed windows exactly.
        double wSigX = thresholdX, wSigY = thresholdY;
        double wSigPX = thresholdPointX, wSigPY = thresholdPointY;
        if ( mFttWindowNSigma > 0 ) {
            double tsx = 0.0, tsy = 0.0;
            try {
                const auto &tcov = msp.getCov();
                tsx = sqrt( std::max( 0.0, (double)tcov(3,3) ) );
                tsy = sqrt( std::max( 0.0, (double)tcov(4,4) ) );
            } catch ( ... ) { tsx = tsy = 0.0; }
            // Floor so the window never collapses below the sTGC's own scale.
            const double kWinFloor = 0.5;   // cm
            wSigX  = std::min( thresholdX,      std::max( kWinFloor, mFttWindowNSigma * tsx ) );
            wSigY  = std::min( thresholdY,      std::max( kWinFloor, mFttWindowNSigma * tsy ) );
            wSigPX = std::min( thresholdPointX, std::max( kWinFloor, mFttWindowNSigma * tsx ) );
            wSigPY = std::min( thresholdPointY, std::max( kWinFloor, mFttWindowNSigma * tsy ) );
        }

        // we will find the closest horizontal and vertical strip hits
        // and add them to the found_hits if they pass the threshold
        TLorentzVector lv1, lv2;
        lv1.SetPxPyPzE( msp.getPos().X(), msp.getPos().Y(), 0, 1 );

        if (verbose){
            printf( "findFttHitsNearProjectedState, msp = (%f, %f)\n", msp.getPos().X(), msp.getPos().Y() );
        }

        double horizontalMin_dx = 99;
        double horizontalMin_dy = 99;
        double horizontalMin_dr = 99;
        double horizontalMin_dp = 99;
        double horizontalMin_dxs = 0, horizontalMin_dys = 0; // signed, for diagnostic histos
        KiTrack::IHit *horizontalClosest = nullptr;

        double verticalMin_dx = 99;
        double verticalMin_dy = 99;
        double verticalMin_dr = 99;
        double verticalMin_dp = 99;
        double verticalMin_dxs = 0, verticalMin_dys = 0; // signed, for diagnostic histos
        KiTrack::IHit *verticalClosest = nullptr;

        // An FTT SPACE POINT: sigma_x == sigma_y, so it carries no strip
        // orientation and neither branch above can classify it. It measures BOTH
        // coordinates, which is more information than either strip, and it used to
        // be dropped on the floor by the LOG_WARN below.
        double pointMin_dx = 99;
        double pointMin_dy = 99;
        double pointMin_dr = 99;
        double pointMin_dp = 99;
        double pointMin_sd = 99;   // 2D distance, the single quantity the ranking uses
        int nEqualCov = 0;
        KiTrack::IHit *pointClosest = nullptr;

        for (auto h : available_hits) {

            double hsx = sqrt(dynamic_cast<FwdHit*>(h)->_covmat(0, 0));
            double hsy = sqrt(dynamic_cast<FwdHit*>(h)->_covmat(1, 1));

            lv2.SetPxPyPzE( h->getX(), h->getY(), 0, 1 );
            double sr = fabs(lv1.Pt() - lv2.Pt());
            double sp = fabs(lv1.DeltaPhi( lv2 ));
            double sx = fabs(h->getX() - msp.getPos().X());
            double sy = fabs(h->getY() - msp.getPos().Y());
            double sxs = h->getX() - msp.getPos().X(); // signed
            double sys = h->getY() - msp.getPos().Y(); // signed

            // Debug diagnostic (2D): every candidate on this disk, regardless of
            // whether it ends up matched -- shows the full occupancy/background
            // landscape around the FTT-blind (FST-only) projection, unconditioned.
            //
            // Debug diagnostic (1D, cross-conditioned -- 2026-07-19): the 1D
            // Dx/Dy "all candidates" histograms are DIFFERENT from the 2D ones and
            // from a plain per-coordinate projection of them: each is filled only
            // for candidates that already pass the gate on the OTHER coordinate,
            // then plotted with NO cut on the coordinate actually shown. This
            // removes the wrong-quadrant/wrong-row combinatoric background that
            // dominates the fully-unconditioned landscape (visible as the "X" in
            // the 2D plots) while staying genuinely unbiased on the coordinate
            // being histogrammed -- neither "All" (no cuts, mostly background) nor
            // "Matched" (both cuts already applied, can't see what's just outside
            // the cut) answers "what does this coordinate's natural spread look
            // like among plausible same-row/strip candidates".
            // Bug fix (2026-07-20): this block's V/H labeling was backwards relative
            // to the "closest"-selection block below (and the verbose debug print
            // right after it) -- hsx>hsy means the hit's X-uncertainty is LARGER
            // than its Y-uncertainty, i.e. Y is the precisely-measured coordinate,
            // which is a HORIZONTAL strip, not vertical. The "All" histograms were
            // being filled with the wrong orientation's candidates relative to the
            // "Matched" histograms (which use the correct convention via
            // horizontalMin_*/verticalMin_*), breaking the expected Matched-is-a-
            // subset-of-All relationship per bin.
            // Quadrant index for the quadrant-split check. A=0 B=1 C=2 D=3, matching
            // StFttDb::getGloablOffset's quad==0 A convention.
            //
            // NOT from the sign of x,y (2026-09-25 fix). The four sTGC quadrants do
            // NOT meet at the origin: every local origin sits ~8.4-9.5 cm ABOVE the
            // beampipe, and B/C are pulled ~11 cm sideways, so they cluster above it
            // (see ftt_sim_hit_maker/index.html). Taking the top/bottom split at y=0
            // mislabels every hit with 0 < y < ~9 cm, which smeared the dy quadrant
            // split. The dx split was unaffected because A/D really do divide near
            // x=0. Use the real footprints from StFttDb instead: each quadrant owns
            // the corner beyond its own origin, in the direction its sign flips send
            // it (A +x+y, B +x-y, C -x-y, D -x+y). Hits in the band between them are
            // left unassigned rather than forced into a neighbour.
            int qidx = -1;
            {
                const int    pl = (int)disk;                      // sTGC plane 0-3
                const double xh = h->getX(), yh = h->getY();      // cm
                const double xA = fttXShift(0,pl)*0.1, yA = fttYShift(0,pl)*0.1;
                const double xB = fttXShift(1,pl)*0.1, yB = fttYShift(1,pl)*0.1;
                const double xC = fttXShift(2,pl)*0.1, yC = fttYShift(2,pl)*0.1;
                const double xD = fttXShift(3,pl)*0.1, yD = fttYShift(3,pl)*0.1;
                if      ( xh > xA && yh > yA ) qidx = 0;   // A upper right
                else if ( xh > xB && yh < yB ) qidx = 1;   // B lower right
                else if ( xh < xC && yh < yC ) qidx = 2;   // C lower left
                else if ( xh < xD && yh > yD ) qidx = 3;   // D upper left
            }

            if ( hsx > hsy ) { // H strip: y precise, x off-axis
                if ( fwdDiagFill() && sy < thresholdY )           hBlindDxAll_H[disk]->Fill(sxs); // dx, dy-conditioned
                if ( fwdDiagFill() && sx < kOffAxisNSigma * hsx ) hBlindDyAll_H[disk]->Fill(sys); // dy, dx-conditioned
                if ( fwdDiagFill() && sx < kOffAxisNSigma * hsx && qidx >= 0 ) hBlindDyAll_H_q[disk][qidx]->Fill(sys);
                // same gate as the quadrant split, so the two are directly comparable
                if ( fwdDiagFill() && sx < kOffAxisNSigma * hsx )
                    hBlindDyVsR_H[disk]->Fill( sqrt(h->getX()*h->getX() + h->getY()*h->getY()), sys );
                if ( fwdDiagFill() && sx < kOffAxisNSigma * hsx && mWedgePhaseBin >= 0 ) hBlindDyAll_H_wp[disk][mWedgePhaseBin]->Fill(sys);
                if (fwdDiagFill()) hBlindXYAll_H[disk]->Fill(sxs, sys);
            } else if ( hsy > hsx ) { // V strip: x precise, y off-axis
                if ( fwdDiagFill() && sy < kOffAxisNSigma * hsy ) hBlindDxAll_V[disk]->Fill(sxs); // dx, dy-conditioned
                if ( fwdDiagFill() && sy < kOffAxisNSigma * hsy && qidx >= 0 ) hBlindDxAll_V_q[disk][qidx]->Fill(sxs);
                if ( fwdDiagFill() && sy < kOffAxisNSigma * hsy )
                    hBlindDxVsR_V[disk]->Fill( sqrt(h->getX()*h->getX() + h->getY()*h->getY()), sxs );
                if ( fwdDiagFill() && sy < kOffAxisNSigma * hsy && mWedgePhaseBin >= 0 ) hBlindDxAll_V_wp[disk][mWedgePhaseBin]->Fill(sxs);
                if ( fwdDiagFill() && sx < thresholdX )           hBlindDyAll_V[disk]->Fill(sys); // dy, dx-conditioned
                if (fwdDiagFill()) hBlindXYAll_V[disk]->Fill(sxs, sys);
            }

            // X<->Y MIRROR test (2026-07-22) -- purely additive, does not touch
            // found_hits/matching. Cannot just swap the already-transformed
            // global (h->getX(),h->getY()): the quadrant offset/sign transform
            // (StFttDb::getGloablOffset_ClusterPoint) is asymmetric between X
            // and Y (different dx/dy shift tables, different sx/sy sign rules
            // per quadrant) -- swapping global values directly would compare
            // each axis against the WRONG quadrant calibration, testing a
            // physically incoherent quantity, not "is the axis mislabeled"
            // (caught before being built, akio 2026-07-22). Instead: invert
            // the known global transform back to LOCAL (mm) coordinates, swap
            // those, then RE-APPLY the correct (asymmetric, per-axis)
            // transform to the swapped local values -- this is what a genuine
            // local x<->y mislabeling downstream of clustering would actually
            // produce. qidx (already computed above from the hit's own
            // global-position sign) selects the same quadrant table
            // getGloablOffset_ClusterPoint would have used; disk (function
            // parameter) is the plane index into the same per-disk arrays.
            if ( qidx >= 0 ) {
                double dxQ = 0, dyQ = 6.0, sxQ = 1, syQ = 1; // StFttDb defaults
                dxQ = fttXShift(qidx,disk); dyQ = fttYShift(qidx,disk);
                if      ( qidx == 0 ) { sxQ =  1; syQ =  1; }
                else if ( qidx == 1 ) { sxQ =  1; syQ = -1; }
                else if ( qidx == 2 ) { sxQ = -1; syQ = -1; }
                else if ( qidx == 3 ) { sxQ = -1; syQ =  1; }

                // invert: global_cm = ((local_mm*s)+d)/10  =>  local_mm = (global_cm*10 - d) / s
                double xLocal = (h->getX() * 10.0 - dxQ) / sxQ;
                double yLocal = (h->getY() * 10.0 - dyQ) / syQ;
                // swap local, then re-apply the SAME (asymmetric) per-axis transform
                double xMirror = ((yLocal * sxQ) + dxQ) / 10.0;
                double yMirror = ((xLocal * syQ) + dyQ) / 10.0;

                double sxM  = fabs(xMirror - msp.getPos().X());
                double syM  = fabs(yMirror - msp.getPos().Y());
                double sxsM = xMirror - msp.getPos().X();
                double sysM = yMirror - msp.getPos().Y();
                // covariance role swap: if local axes are mislabeled, the
                // precision (small-sigma) axis mislabeling goes with it
                double hsxM = hsy;
                double hsyM = hsx;

                if ( hsxM > hsyM ) { // mirror-H: y precise, x off-axis
                    if ( fwdDiagFill() && sxM < kOffAxisNSigma * hsxM ) hBlindDyAll_H_mirror[disk]->Fill(sysM); // dy, dx-conditioned
                } else if ( hsyM > hsxM ) { // mirror-V: x precise, y off-axis
                    if ( fwdDiagFill() && syM < kOffAxisNSigma * hsyM ) hBlindDxAll_V_mirror[disk]->Fill(sxsM); // dx, dy-conditioned
                }
            }

            // Show the comparison of the projected state to the hit position, including the hit covariances, for debugging
            // if the hit is within 5x the thresholds in both phi and R, print out the details for debugging
            if (verbose && sp < thresholdPhi && sr < thresholdR){
                int tid = dynamic_cast<FwdHit*>(h)->_tid;
                printf( "\t vs. hit@(%f+/-%f, %f+/-%f) => dx=%f, dy=%f, dR=%f, dPhi=%f (tid=%d), strip=", h->getX(), hsx, h->getY(), hsy, sx, sy, sr, sp, tid );
                if ( hsx > hsy ){
                    printf( "horizontal\n" );
                } else if ( hsy > hsx ){
                    printf( "vertical\n" );
                } else {
                    printf( "unknown orientation\n" );
                }
            }
    
            // Fix (Issue #3/4/7): select by minimum |dy|/|dx| (the strip's precision
            // coordinate), not minimum dPhi. H strips measure y precisely
            // (sigma_y~0.01 cm); their phi-center can be displaced from the track by
            // up to ~0.18 rad since the strip spans ~4 cm in x, so gating on dPhi
            // systematically rejected good H-strip hits (and vice versa for V/dx).
            if ( hsx > hsy ){ // horizontal strip
                // Every acceptance cut is applied to THIS candidate before it is
                // allowed to win. Testing them after the loop let the best-on-dy hit
                // win and then fail dR or the off-axis cut, discarding a slightly
                // worse hit that would have passed both.
                if ( sy < wSigY && fabs(sr) < thresholdR
                     && fabs(sxs) < kOffAxisNSigma * hsx
                     && sy < horizontalMin_dy ){
                    horizontalMin_dp = sp;
                    horizontalClosest = h;
                    horizontalMin_dx = sx;
                    horizontalMin_dy = sy;
                    horizontalMin_dr = sr;
                    horizontalMin_dxs = sxs;
                    horizontalMin_dys = sys;
                }
            } else if ( hsy > hsx ){ // vertical strip
                // Same as the horizontal branch: gate this candidate, then rank.
                if ( sx < wSigX && fabs(sr) < thresholdR
                     && fabs(sys) < kOffAxisNSigma * hsy
                     && sx < verticalMin_dx ){
                    verticalMin_dp = sp;
                    verticalClosest = h;
                    verticalMin_dx = sx;
                    verticalMin_dy = sy;
                    verticalMin_dr = sr;
                    verticalMin_dxs = sxs;
                    verticalMin_dys = sys;
                }
            } else {
                // Space point. Ranking on "sx < min_dx AND sy < min_dy" was
                // order-dependent: a candidate at (0.1, 2.0) latches both minima and
                // then blocks a later (0.2, 0.2) that passes both windows, because
                // 0.2 < 0.1 is false. Gate each candidate on the windows first, then
                // rank the survivors on ONE scalar -- the 2D distance -- so the
                // outcome no longer depends on the order the hits arrive in.
                nEqualCov++;
                if ( sx < wSigPX && sy < wSigPY ) {
                    double sd = sqrt( sx*sx + sy*sy );
                    if ( sd < pointMin_sd ) {
                        pointMin_sd = sd;
                        pointMin_dp = sp;
                        pointClosest = h;
                        pointMin_dx = sx;
                        pointMin_dy = sy;
                        pointMin_dr = sr;
                    }
                }
            }

        } // loop h

        // Empirical off-axis width measurement (2026-07-18): using ONLY the
        // sensitive-coordinate cut (not the off-axis acceptance gate itself, to
        // avoid measuring a distribution that's already been shaped by the cut
        // we're trying to validate). horizontalClosest/verticalClosest are the
        // nearest-by-sensitive-coordinate candidates found in the loop above,
        // independent of whether they'd pass the full acceptance gate below.
        if ( horizontalClosest && horizontalMin_dy < kTightSensitiveCut ) {
            hTightOffAxisX[disk]->Fill(horizontalMin_dxs);
        }
        if ( verticalClosest && verticalMin_dx < kTightSensitiveCut ) {
            hTightOffAxisY[disk]->Fill(verticalMin_dys);
        }

        // check threshold and add the closest horizontal strip hit
        // Fix (Issue #3/4/7, 2026-07-10): gate on the precision coordinate (|dy|)
        // instead of dPhi, and use && instead of || so a hit isn't accepted just
        // because one coordinate happened to pass while the other was far off.
        //
        // Fix (2026-07-18): that 2026-07-10 fix removed the dPhi gate (it was too
        // tight for wide strips) but never replaced it with anything constraining
        // the off-axis coordinate (dx for H strips, dy for V strips) -- it was left
        // completely free, gated only by thresholdR, which is a difference of
        // R=sqrt(x^2+y^2) from the beamline, not a 2D distance, and is blind to
        // azimuthal (phi) separation entirely. Verified via the FTT-blind matching
        // diagnostic (fwd_blind_diag.root, see jpsi/ftt_search_window.html) that
        // ~40% of "matched" hits were tens of cm off in the unconstrained
        // coordinate, picked up via same-radius-different-phi coincidence. Gate the
        // off-axis coordinate against that specific hit's OWN reported along-strip
        // uncertainty (hsx/hsy, already computed above for orientation
        // classification, just never used for gating) instead -- a hit's own sigma
        // is the physically correct scale for "how far off-axis is still plausible
        // for this strip", unlike a fixed global angular or radial constant.
        if ( horizontalClosest ) {
            found_hits.push_back(horizontalClosest);
            LOG_DEBUG << "Adding horizontal strip hit with dPhi = " << horizontalMin_dp << ", dR = " << horizontalMin_dr << ", dx = " << horizontalMin_dx << ", dy = " << horizontalMin_dy << endm;
            if (fwdDiagFill()) hBlindDxMatched_H[disk]->Fill(horizontalMin_dxs);
            if (fwdDiagFill()) hBlindDyMatched_H[disk]->Fill(horizontalMin_dys);
            if (fwdDiagFill() && mWedgePhaseBin >= 0) hBlindDyMatched_H_wp[disk][mWedgePhaseBin]->Fill(horizontalMin_dys);
            if (fwdDiagFill()) hBlindXYMatched_H[disk]->Fill(horizontalMin_dxs, horizontalMin_dys);
        }

        // check threshold and add the closest vertical strip hit
        if ( verticalClosest ) {
            found_hits.push_back(verticalClosest);
            LOG_DEBUG << "Adding vertical strip hit with dPhi = " << verticalMin_dp << ", dR = " << verticalMin_dr << ", dx = " << verticalMin_dx << ", dy = " << verticalMin_dy << endm;
            if (fwdDiagFill()) hBlindDxMatched_V[disk]->Fill(verticalMin_dxs);
            if (fwdDiagFill() && mWedgePhaseBin >= 0) hBlindDxMatched_V_wp[disk][mWedgePhaseBin]->Fill(verticalMin_dxs);
            if (fwdDiagFill()) hBlindDyMatched_V[disk]->Fill(verticalMin_dys);
            if (fwdDiagFill()) hBlindXYMatched_V[disk]->Fill(verticalMin_dxs, verticalMin_dys);
        }

        // A space point has no unconstrained direction, so it is gated on both
        // coordinates with a tighter window than either strip gets -- applied in the
        // loop above, so reaching here already means it passed.
        if ( pointClosest ) {
            found_hits.push_back(pointClosest);
            LOG_DEBUG << "Adding FTT space point with dPhi = " << pointMin_dp << ", dR = " << pointMin_dr
                      << ", dx = " << pointMin_dx << ", dy = " << pointMin_dy << endm;
        }
        if ( nEqualCov > 0 ) {
            LOG_DEBUG << "FTT disk " << disk << ": " << nEqualCov << " of " << available_hits.size()
                      << " available hits were space points (no strip orientation)" << endm;
        }


        if ( horizontalClosest )
            LOG_DEBUG << "Closest horizontal FTT strip to FST state: " << Form( "dR=%f, dPhi=%f, dx=%f, dy=%f (tid=%d) ", horizontalMin_dr, horizontalMin_dp, horizontalMin_dx, horizontalMin_dy, dynamic_cast<FwdHit*>(horizontalClosest)->_tid ) << endm;
        else
            LOG_DEBUG << "No horizontal FTT strip found near projected state" << endm;
        if ( verticalClosest )
            LOG_DEBUG << "Closest vertical FTT strip to FST state: " << Form( "dR=%f, dPhi=%f, dx=%f, dy=%f (tid=%d) ", verticalMin_dr, verticalMin_dp, verticalMin_dx, verticalMin_dy, dynamic_cast<FwdHit*>(verticalClosest)->_tid ) << endm;
        else
            LOG_DEBUG << "No vertical FTT strip found near projected state" << endm;

        return found_hits;
    } // findFttStripsNearProjectedState

    /**
     * @brief Adds compatible EPD hits to tracks seeded with FST
     *
     * @param gtr : The GenfitTrackResult to add EPD hits to
     * @return Seed_t : The combined seed points
     */
     int addEpdHits( GenfitTrackResult &gtr ) {
        FwdDataSource::HitMap_t hitmap = mDataSource->getEpdHits();
        if (gtr.mIsFitConverged != true)
            return 0;

        //AAA guard: skip blown-up states
        if (gtr.mMomentum.Perp() < 0.05) {
            LOG_WARN << "addEpdHits: skipping blown-up state pT=" << gtr.mMomentum.Perp() << endm;
            return 0;
        }

        Seed_t hits_near_plane;
        try {
            auto msp = mTrackFitter->projectToEpd(gtr.mTrack);

            // now look for Ftt hits near the specified state
            const int plane = 7; // EPD plane number
            hits_near_plane = findEpdHitsNearProjectedState(hitmap[plane], msp);
            LOG_DEBUG << " Found #EPD hits on plane " << TString::Format( " = [%ld]", hits_near_plane.size() ) << endm;
        } catch (genfit::Exception &e) {
            // Failed to project
            LOG_WARN << "Unable to get EPD projections: " << e.what() << endm;
        }

        LOG_DEBUG << "Found " << gtr.mSeed.size() << " existing seed points" << endm;

        if ( hits_near_plane.size() > 0 ){
            LOG_DEBUG << "Adding " << hits_near_plane.size() << " new EPD seed points" << endm;
            // check to make sure we dont add duplicates
            std::set<KiTrack::IHit *> hitSet( gtr.mSeed.begin(), gtr.mSeed.end() );
            for ( auto h : hits_near_plane ){
                if ( hitSet.find( h ) != hitSet.end() ){
                    LOG_DEBUG << "Hit already in seed, skipping" << endm;
                    continue;
                } else {
                    gtr.mSeed.push_back( h );
                    if (kProfile) mEventStats.mNumEpdHits++;
                }
            }            
            return hits_near_plane.size();
        }
        return 0;
    } // addFttHits

    /**
     * @brief Finds FTT hits near projected state
     *
     * @param available_hits : FTT hits to consider
     * @param msp : measured state on plane from existing track fit projection
     * @param dx : search distance in x
     * @param dy : search distance in y
     *
     * @return compatible FTT hits
    */
    Seed_t findEpdHitsNearProjectedState(const Seed_t &available_hits,
            genfit::MeasuredStateOnPlane &msp,
            // Fix (Issue #11): EPD tile uncertainty is sigma_xy~4 cm, so the
            // threshold must be >=2sigma~8cm to find real hits; widened from 1.5 cm.
            double dx = 10.0, double dy = 10.0,
            double dr = 99, double dphi = 0.2
        ) {

        Seed_t found_hits;
        TLorentzVector lv1, lv2;
        lv1.SetPxPyPzE( msp.getPos().X(), msp.getPos().Y(), 0, 1 );

        double mindx = 999;
        double mindy = 999;
        double mindr = 999;
        double mindp = 999;
        KiTrack::IHit *closest = nullptr;

        for (auto h : available_hits) {

            lv2.SetPxPyPzE( h->getX(), h->getY(), 0, 1 );
            double sr = lv1.Pt() - lv2.Pt();
            double sp =  lv1.DeltaPhi( lv2 );
            double sx = h->getX() - msp.getPos().X();
            double sy = h->getY() - msp.getPos().Y();

            // Fix (Issue #10/12): update all 4 metrics together from the same
            // minimum-dPhi hit. Previously each metric tracked its own independent
            // minimum over all hits, so acceptance could mix metrics from different
            // hits (e.g. mindx from hit A, closest=hit B) and accept the wrong hit.
            if ( fabs(sp) < fabs(mindp) ){
                mindp = sp;
                mindx = sx;
                mindy = sy;
                mindr = sr;
                closest = h;
            }

        } // loop h

        LOG_DEBUG << "Closest EPD hit to state: " << Form( "dR=%f, dPhi=%f, dx=%f, dy=%f", mindr, mindp, mindx, mindy ) << endm;;
        // add the hit if it is close enough
        if (  fabs(mindp) < dphi && fabs(mindr) < dr && fabs(mindx) < dx && fabs(mindy) < dy ) {
            LOG_DEBUG << "Adding EPD hit to track" << endm;
            found_hits.push_back(closest);
        }
        return found_hits;
    } // findEpdHitsNearProjectedState

    bool getSaveCriteriaValues() { return mSaveCriteriaValues; }
    std::vector<KiTrack::ICriterion *> getTwoHitCriteria() { return mTwoHitCrit; }
    std::vector<KiTrack::ICriterion *> getThreeHitCriteria() { return mThreeHitCrit; }

    TrackFitter *getTrackFitter() { return mTrackFitter; }
    void setEventVertex( TVector3 v, TMatrixDSym cov ){
        mEventVertex = v;
        // this is the FwdHit we will use in seeds
        mEventVertexHit.setXYZDetId( v.X(), v.Y(), v.Z(), kTpcId );
        for (size_t i=0; i < 3; i++){
            for (size_t j=0; j < 3; j++){
                mEventVertexHit._covmat(i,j) = cov(i,j);
            }
        }
    }
    TVector3 getEventVertex() { return mEventVertex; }

  protected:
    static constexpr bool kSaveFailedFits = true; // max number of track seeds to keep in memory
    static constexpr bool kProfile = false; // set to true to profile the tracking steps
    static constexpr int verbose = 0; // was 1 -- extra logging at INFO level, contributed to MC log bloat
    unsigned long long int nEvents;

    bool mDoTrackFitting = true;
    bool mSaveCriteriaValues = false;
    enum SeedSource { kFstSeed = 0, kFttSeed, kSimSeed, kSeqSeed };
    // Always overwritten in doTrackFinding() from TrackFinder:source, whose default
    // is "fst".  The initialiser used to be 1 (= kFttSeed), i.e. the opposite of the
    // real default, which is misleading to anyone reading this for the default.
    int mSeedSource = kFstSeed;

    // Debug diagnostic (2026-07-17): FTT-blind residual histograms. "Blind proj" is
    // the msp used by findFttStripsNearProjectedState -- i.e. the FST+vertex-only
    // fit's projection to the FTT plane, computed BEFORE any FTT hit has ever been
    // added to this track's seed. "All" histograms fill every candidate hit on the
    // disk (occupancy/background landscape); "Matched" histograms fill only the hit
    // that was actually accepted into the track. Purpose: distinguish "the fix
    // recovered real matches" from "we were already matching coincidental/background
    // hits before the fix, and still are." Written out in finish(); not part of any
    // production output (own file, no StEvent/StFwdTrack schema change).
    // Split by orientation (V = vertical strip = measures X precisely, "x plane";
    // H = horizontal strip = measures Y precisely, "y plane") -- 2026-07-18 fix.
    // The original single hBlindDxAll/hBlindDxMatched etc. mixed both orientations
    // into one histogram: for V-strip hits dx is the tight/precise coordinate and
    // dy is off-axis, for H-strip hits it's the other way around, so overlaying
    // them made both the 1D and 2D plots look like a confusing blend (a "cross" in
    // 2D) instead of two separately-interpretable distributions.
    // ---- per-quadrant sTGC offsets -------------------------------------------
    // Set by StFwdTrackMaker from the chain's StFttDb. These MUST come from the
    // instance, not from the StFttDb::X_shift_Quad* statics: with the DB geometry
    // enabled (the default) the statics are only the hardcoded placeholder, while
    // the hits are built from the AGML nominal plus the survey tables. Reading the
    // statics would leave the quadrant boundaries 1-2 cm away from the hits and
    // silently mislabel everything near a quadrant edge.
    // Falls back to the statics when no instance is available, which is also
    // exactly what StFttDb itself uses in non-DB mode, so the fallback is correct
    // rather than merely safe.
    StFttDb *mFttDb = nullptr;
    double fttXShift( int quad, int plane ) const {     // mm
        if ( mFttDb ) return mFttDb->xShift( quad, plane );
        const double *s[4] = { StFttDb::X_shift_QuadA, StFttDb::X_shift_QuadB,
                               StFttDb::X_shift_QuadC, StFttDb::X_shift_QuadD };
        return s[quad][plane];
    }
    double fttYShift( int quad, int plane ) const {     // mm
        if ( mFttDb ) return mFttDb->yShift( quad, plane );
        const double *s[4] = { StFttDb::Y_shift_QuadA, StFttDb::Y_shift_QuadB,
                               StFttDb::Y_shift_QuadC, StFttDb::Y_shift_QuadD };
        return s[quad][plane];
    }

    int  mFttDiagType = -1;   // see fwdDiagFill() above
    bool   mFttGuardDiag = false;  // log pT/sigU/sigV at the addFttHits guard
    double mFttSigUMax   = -1.0;   // cm; >0 replaces the pT proxy with a sigma gate
    double mFttWindowNSigma = -1.0; // >0 scales the FTT measured-coordinate window
    bool mFttNoAdd    = false;
    bool mFstNoAdd    = false;   // see the fstNoAdd note at the top of this file
    static constexpr double kFstBlindDphi = 0.7;   // rad, 40 deg: wider than the
    static constexpr double kFstBlindDr   = 8.0;   // cm, both decodes must fit in
    TTree *mFstBlindTree = nullptr;
    int   bFstDisk = 0, bFstPlane = 0;
    float bFstLocR = 0, bFstLocP = 0;
    float bFstHitX = 0, bFstHitY = 0, bFstHitZ = 0;
    float bFstPrjX = 0, bFstPrjY = 0, bFstPrjZ = 0;
    int   bFstType = -1, bFstNSeed = 0;
    float bFstPt = 0;
    bool mFttDiagMix  = false;
    TFile *mBlindDiagFile = nullptr;
    TH1F  *hBlindDxAll_V[4]     = {nullptr,nullptr,nullptr,nullptr};
    TH1F  *hBlindDyAll_V[4]     = {nullptr,nullptr,nullptr,nullptr};
    TH1F  *hBlindDxAll_H[4]     = {nullptr,nullptr,nullptr,nullptr};
    TH1F  *hBlindDyAll_H[4]     = {nullptr,nullptr,nullptr,nullptr};
    // Quadrant-split versions of the two "All" precise-coordinate histograms
    // above (2026-07-21) -- for the online-QA-vs-offline-map H/V-swap check
    // (disk1/quadA specifically): [disk][quad], quad index 0=A(x>0,y>0)
    // 1=B(x>0,y<0) 2=C(x<0,y<0) 3=D(x<0,y>0), matching StFttDb::getGloablOffset's
    // quad==0 A convention. Quadrant determined directly from the candidate
    // hit's own (x,y) sign -- simple and reliable since quadrants are large,
    // well-separated regions.
    // Residual vs HIT RADIUS, the test that separates a genuine per-quadrant offset from
    // a radial scale. The measured pattern points inward in all four quadrants, which 16
    // translations can absorb without describing: a translation gives a residual flat in
    // r, a scale gives one proportional to r. 2D rather than fixed r-bins so the slices
    // can be chosen afterwards.
    TH2F  *hBlindDxVsR_V[4] = {nullptr};
    TH2F  *hBlindDyVsR_H[4] = {nullptr};
    TH1F  *hBlindDxAll_V_q[4][4] = {{nullptr}};
    TH1F  *hBlindDyAll_H_q[4][4] = {{nullptr}};
    // WEDGE-PHASE split (2026-09-22) -- decides whether the FST wedge
    // orientation convention (kFstzFilp x kFstzDirct, which reproduces AGML's
    // front/back phase exactly) matches the real detector. A global phase
    // error mirrors every hit about its wedge centreline, displacing it by
    // 2*delta where delta is its angular distance from that centreline. Hits
    // AT the centreline are unmoved, hits at the wedge edge move by 30 deg.
    // So if the convention is wrong, the FST->sTGC correspondence survives
    // only at small |delta| and dies towards the wedge edges; if it is right,
    // the correspondence is flat in |delta|. Binned on the mean |delta| of the
    // track's own FST hits: [0,4) [4,8) [8,12) [12,15] degrees.
    TH1F  *hBlindDxAll_V_wp[4][4]     = {{nullptr}};
    TH1F  *hBlindDyAll_H_wp[4][4]     = {{nullptr}};
    TH1F  *hBlindDxMatched_V_wp[4][4] = {{nullptr}};
    TH1F  *hBlindDyMatched_H_wp[4][4] = {{nullptr}};
    int    mWedgePhaseBin = -1;   // set per track in addFttHits, read in findFttStripsNearProjectedState
    // Post-hoc X<->Y MIRROR test (2026-07-22) -- purely additive, does NOT
    // touch found_hits/production matching at all. An earlier test tried
    // swapping the kFttHorizontal<->kFttVertical LABEL in
    // StFttDb::getOrientation() and found it did NOT cleanly relocate signal
    // between the diagnostic's V/H populations (traced the full chain --
    // clustering is symmetric between streams, MakeLocalPoints assigns the
    // same orientation-agnostic clu->x() to whichever axis the label picks
    // -- a clean label swap SHOULD have caused a clean population trade, and
    // didn't). This tests a DIFFERENT, more surgical hypothesis: what if the
    // ALREADY-COMPUTED, ALREADY-CORRECT-PER-CURRENT-CODE global X/Y of a hit
    // are simply mirrored relative to reality (e.g. a coordinate-convention
    // mismatch downstream of all the clustering/orientation machinery)? Swap
    // (h->getX(),h->getY()) <-> (h->getY(),h->getX()) when comparing against
    // msp, and swap hsx<->hsy for classification, filling PARALLEL
    // histograms in the same event loop as the unmirrored ones -- a single
    // run gives both views, no separate production/condor batch needed.
    TH1F  *hBlindDxAll_V_mirror[4] = {nullptr,nullptr,nullptr,nullptr};
    TH1F  *hBlindDyAll_H_mirror[4] = {nullptr,nullptr,nullptr,nullptr};
    TH1F  *hBlindDxMatched_V[4] = {nullptr,nullptr,nullptr,nullptr};
    TH1F  *hBlindDyMatched_V[4] = {nullptr,nullptr,nullptr,nullptr};
    TH1F  *hBlindDxMatched_H[4] = {nullptr,nullptr,nullptr,nullptr};
    TH1F  *hBlindDyMatched_H[4] = {nullptr,nullptr,nullptr,nullptr};
    TH2F  *hBlindXYAll_V[4]     = {nullptr,nullptr,nullptr,nullptr};
    TH2F  *hBlindXYAll_H[4]     = {nullptr,nullptr,nullptr,nullptr};
    TH2F  *hBlindXYMatched_V[4] = {nullptr,nullptr,nullptr,nullptr};
    TH2F  *hBlindXYMatched_H[4] = {nullptr,nullptr,nullptr,nullptr};

    // Added 2026-07-18, alongside the MakeGlobalPoints() mm->cm covariance fix:
    // isolate HIGH-CONFIDENCE real matches via a tight cut on the sensitive
    // coordinate ONLY (independent of the actual off-axis acceptance gate, so
    // this measurement isn't circular), then histogram the OFF-AXIS coordinate
    // for those. kTightSensitiveCut=1cm is ~100x the strip's own sigma_y~0.01cm
    // (see the Issue #3/4/7 fix comment above), so a hit passing this is about
    // as sure a real match as this data can give without MC truth. Purpose:
    // measure the TRUE off-axis width empirically, to check whether
    // stripLength/sqrt(12) (the uniform-distribution assumption used for
    // kOffAxisNSigma in the acceptance gate) is actually the right scale, or
    // whether real clusters are more (or less) precise than that in the
    // direction they don't measure well.
    static constexpr double kTightSensitiveCut = 1.0; // cm
    TH1F *hTightOffAxisX[4] = {nullptr,nullptr,nullptr,nullptr}; // H strips: dx, given |dy|<kTightSensitiveCut
    TH1F *hTightOffAxisY[4] = {nullptr,nullptr,nullptr,nullptr}; // V strips: dy, given |dx|<kTightSensitiveCut

    void initBlindDiagHistograms() {
        if (mBlindDiagFile) return;
        mBlindDiagFile = new TFile("fwd_blind_diag.root", "RECREATE");
        // range +/-100cm: pre-fix row0 shifts measured up to ~58cm, leave headroom
        for (int d = 0; d < 4; d++) {
            // 2026-07-19: these "All" 1D histograms are now cross-conditioned (see
            // fill-site comment) -- dy-conditioned dx range +/-15cm (precise
            // coordinate, tight), dx-conditioned dy range +/-35cm (off-axis
            // coordinate, wider -- widened from +/-26cm 2026-07-20) -- and
            // mirrored for H strips.
            hBlindDxAll_V[d]     = new TH1F(Form("hBlindDxAll_V_disk%d", d),
                Form("disk%d: V-strip, x_{hit}-x_{blind proj} (precise), |dy|-conditioned;dx [cm];strips", d), 150, -15, 15);
            hBlindDyAll_V[d]     = new TH1F(Form("hBlindDyAll_V_disk%d", d),
                Form("disk%d: V-strip, y_{hit}-y_{blind proj} (off-axis), |dx|-conditioned;dy [cm];strips", d), 350, -35, 35);
            hBlindDxAll_H[d]     = new TH1F(Form("hBlindDxAll_H_disk%d", d),
                Form("disk%d: H-strip, x_{hit}-x_{blind proj} (off-axis), |dy|-conditioned;dx [cm];strips", d), 350, -35, 35);
            hBlindDyAll_H[d]     = new TH1F(Form("hBlindDyAll_H_disk%d", d),
                Form("disk%d: H-strip, y_{hit}-y_{blind proj} (precise), |dx|-conditioned;dy [cm];strips", d), 150, -15, 15);
            hBlindDxVsR_V[d] = new TH2F(Form("hBlindDxVsR_V_disk%d", d),
                Form("disk%d: V-strip, dx vs hit radius;r_{hit} [cm];dx [cm]", d),
                30, 0, 75, 150, -15, 15);
            hBlindDyVsR_H[d] = new TH2F(Form("hBlindDyVsR_H_disk%d", d),
                Form("disk%d: H-strip, dy vs hit radius;r_{hit} [cm];dy [cm]", d),
                30, 0, 75, 150, -15, 15);
            {
                const char* qName[4] = {"A", "B", "C", "D"};
                for (int q = 0; q < 4; q++) {
                    hBlindDxAll_V_q[d][q] = new TH1F(Form("hBlindDxAll_V_disk%d_quad%s", d, qName[q]),
                        Form("disk%d quad%s: V-strip, x_{hit}-x_{blind proj} (precise), |dy|-conditioned;dx [cm];strips", d, qName[q]), 150, -15, 15);
                    hBlindDyAll_H_q[d][q] = new TH1F(Form("hBlindDyAll_H_disk%d_quad%s", d, qName[q]),
                        Form("disk%d quad%s: H-strip, y_{hit}-y_{blind proj} (precise), |dx|-conditioned;dy [cm];strips", d, qName[q]), 150, -15, 15);
                }
            }
            {
                const char* wpName[4] = {"0to4", "4to8", "8to12", "12to15"};
                for (int w = 0; w < 4; w++) {
                    hBlindDxAll_V_wp[d][w] = new TH1F(Form("hBlindDxAll_V_disk%d_wp%s", d, wpName[w]),
                        Form("disk%d |#delta_{wedge}|=%s deg: V-strip, x_{hit}-x_{blind proj};dx [cm];strips", d, wpName[w]), 150, -15, 15);
                    hBlindDyAll_H_wp[d][w] = new TH1F(Form("hBlindDyAll_H_disk%d_wp%s", d, wpName[w]),
                        Form("disk%d |#delta_{wedge}|=%s deg: H-strip, y_{hit}-y_{blind proj};dy [cm];strips", d, wpName[w]), 150, -15, 15);
                    hBlindDxMatched_V_wp[d][w] = new TH1F(Form("hBlindDxMatched_V_disk%d_wp%s", d, wpName[w]),
                        Form("disk%d |#delta_{wedge}|=%s deg: MATCHED V-strip, dx;dx [cm];tracks", d, wpName[w]), 150, -15, 15);
                    hBlindDyMatched_H_wp[d][w] = new TH1F(Form("hBlindDyMatched_H_disk%d_wp%s", d, wpName[w]),
                        Form("disk%d |#delta_{wedge}|=%s deg: MATCHED H-strip, dy;dy [cm];tracks", d, wpName[w]), 150, -15, 15);
                }
            }
            hBlindDxAll_V_mirror[d] = new TH1F(Form("hBlindDxAll_V_mirror_disk%d", d),
                Form("disk%d: MIRROR V-strip, y_{hit}-x_{blind proj} (precise), |dx|-conditioned;dx_mirror [cm];strips", d), 150, -15, 15);
            hBlindDyAll_H_mirror[d] = new TH1F(Form("hBlindDyAll_H_mirror_disk%d", d),
                Form("disk%d: MIRROR H-strip, x_{hit}-y_{blind proj} (precise), |dy|-conditioned;dy_mirror [cm];strips", d), 150, -15, 15);
            // 2026-07-20: bin width matched to the corresponding "All" histogram
            // (same range too) -- overlaying histograms with different bin widths
            // made "Matched" bars look taller than "All" bars at the same
            // underlying point density purely because each Matched bar spanned a
            // wider dx/dy slice (was 400 bins/-100..100 = 0.5cm/bin vs All's
            // 0.2cm/bin), which looked like Matched exceeding All -- a plotting
            // artifact, not Matched actually containing more entries than All in
            // the same physical interval (verified: it never did).
            hBlindDxMatched_V[d] = new TH1F(Form("hBlindDxMatched_V_disk%d", d),
                Form("disk%d: MATCHED V-strip, x_{hit}-x_{blind proj} (precise);dx [cm];tracks", d), 150, -15, 15);
            hBlindDyMatched_V[d] = new TH1F(Form("hBlindDyMatched_V_disk%d", d),
                Form("disk%d: MATCHED V-strip, y_{hit}-y_{blind proj} (off-axis);dy [cm];tracks", d), 350, -35, 35);
            hBlindDxMatched_H[d] = new TH1F(Form("hBlindDxMatched_H_disk%d", d),
                Form("disk%d: MATCHED H-strip, x_{hit}-x_{blind proj} (off-axis);dx [cm];tracks", d), 350, -35, 35);
            hBlindDyMatched_H[d] = new TH1F(Form("hBlindDyMatched_H_disk%d", d),
                Form("disk%d: MATCHED H-strip, y_{hit}-y_{blind proj} (precise);dy [cm];tracks", d), 150, -15, 15);
            hBlindXYAll_V[d]     = new TH2F(Form("hBlindXYAll_V_disk%d", d),
                Form("disk%d: V-strip candidates, hit-blind proj;dx [cm];dy [cm]", d), 200, -100, 100, 200, -100, 100);
            hBlindXYAll_H[d]     = new TH2F(Form("hBlindXYAll_H_disk%d", d),
                Form("disk%d: H-strip candidates, hit-blind proj;dx [cm];dy [cm]", d), 200, -100, 100, 200, -100, 100);
            hBlindXYMatched_V[d] = new TH2F(Form("hBlindXYMatched_V_disk%d", d),
                Form("disk%d: MATCHED V-strip, hit-blind proj;dx [cm];dy [cm]", d), 200, -100, 100, 200, -100, 100);
            hBlindXYMatched_H[d] = new TH2F(Form("hBlindXYMatched_H_disk%d", d),
                Form("disk%d: MATCHED H-strip, hit-blind proj;dx [cm];dy [cm]", d), 200, -100, 100, 200, -100, 100);
            hTightOffAxisX[d]  = new TH1F(Form("hTightOffAxisX_disk%d", d),
                Form("disk%d: H strips, |dy|<%.1fcm, off-axis dx;dx [cm];strips", d, kTightSensitiveCut), 240, -30, 30);
            hTightOffAxisY[d]  = new TH1F(Form("hTightOffAxisY_disk%d", d),
                Form("disk%d: V strips, |dx|<%.1fcm, off-axis dy;dy [cm];strips", d, kTightSensitiveCut), 240, -30, 30);
        }
    }

    // Per-hit FST blind record. The FTT fills HISTOGRAMS during its search; the FST
    // question (which of two strip-to-phi conventions is right) needs the raw pairs
    // instead, so this is a TTree: one row per candidate hit near a blind track
    // state, carrying what offline needs to rebuild BOTH candidate positions --
    // production's stored one and the AGML decode from the same strips -- and
    // compare them to a projection that never saw the silicon.
    void initFstBlindTree() {
        initBlindDiagHistograms();          // owns the file, keeps one guard
        if (mFstBlindTree || !mBlindDiagFile) return;
        mBlindDiagFile->cd();
        mFstBlindTree = new TTree("fstBlind", "FST candidates vs blind track state");
        mFstBlindTree->Branch("disk",     &bFstDisk,  "disk/I");
        mFstBlindTree->Branch("planeIdx", &bFstPlane, "planeIdx/I");   // disk*36+wedge*3+sensor
        mFstBlindTree->Branch("locR",     &bFstLocR,  "locR/F");       // _localPosition[0], cm
        mFstBlindTree->Branch("locPhi",   &bFstLocP,  "locPhi/F");     // _localPosition[1], rad
        mFstBlindTree->Branch("hitX",     &bFstHitX,  "hitX/F");       // production's decode
        mFstBlindTree->Branch("hitY",     &bFstHitY,  "hitY/F");
        mFstBlindTree->Branch("hitZ",     &bFstHitZ,  "hitZ/F");
        mFstBlindTree->Branch("projX",    &bFstPrjX,  "projX/F");      // blind track state
        mFstBlindTree->Branch("projY",    &bFstPrjY,  "projY/F");
        mFstBlindTree->Branch("projZ",    &bFstPrjZ,  "projZ/F");
        // the track the projection came from. Needed because refitTrack() runs
        // once per type, so the SAME physical track is recorded up to five times
        // with different constraints -- and they are not equally useful here:
        //   0 Global  FTT only: the FST is EXTRAPOLATED back from z=280-365, so
        //             the projection is centimetres (the FTT along-strip
        //             coordinate is still a placeholder).
        //   2 Primary / 4 BLCVtx  FTT + the TPC vertex: the FST at z=151-179 is
        //             then INTERPOLATED between z~0 and the sTGC, which is a far
        //             tighter constraint. With fstNoAdd these stay FST-blind --
        //             the vertex comes from the TPC, not from silicon.
        mFstBlindTree->Branch("trackType", &bFstType, "trackType/I");
        mFstBlindTree->Branch("nSeed",     &bFstNSeed,"nSeed/I");
        mFstBlindTree->Branch("pt",        &bFstPt,   "pt/F");
        LOG_INFO << "FST blind record: filling tree 'fstBlind' in fwd_blind_diag.root" << endm;
    }

    void fillFstBlindRecord( int disk, const TVector3 &proj, const Seed_t &candidates,
                             int trackType, int nSeed, double pt ) {
        initFstBlindTree();
        if (!mFstBlindTree) return;
        bFstType = trackType; bFstNSeed = nSeed; bFstPt = pt;
        for ( auto h : candidates ) {
            FwdHit *fh = dynamic_cast<FwdHit*>( h );
            if ( !fh ) continue;
            bFstDisk  = disk;
            bFstPlane = fh->_genfit_plane_index;
            bFstLocR  = fh->_localPosition[0];
            bFstLocP  = fh->_localPosition[1];
            bFstHitX  = fh->getX();  bFstHitY = fh->getY();  bFstHitZ = fh->getZ();
            bFstPrjX  = proj.X();    bFstPrjY = proj.Y();    bFstPrjZ = proj.Z();
            mFstBlindTree->Fill();
        }
    }

    void writeBlindDiagHistograms() {
        if (!mBlindDiagFile) return;
        mBlindDiagFile->cd();
        mBlindDiagFile->Write();
        mBlindDiagFile->Close();
        mBlindDiagFile = nullptr;
    }

    FwdTrackerConfig mConfig;
    std::string mConfigFile;
    size_t mTotalHitsRemoved;

    std::vector<GenfitTrackResult> mTrackResults;
    std::vector<genfit::GFRaveVertex*> mFwdVertices;

    std::vector<Seed_t> mTrackSeeds; // the tracks recod from all iterations
    std::vector<Seed_t> mTrackSeedsThisIteration;

    // Metrics about the event
    EventStats mEventStats;

    // Set to the Primary vertex for the event
    TVector3 mEventVertex;
    FwdHit mEventVertexHit;
    FwdHit mBeamlineHit;
    double mBeamlineDxDz = 0.0; // dx/dz slope from DB (0 = MC default)
    double mBeamlineDyDz = 0.0; // dy/dz slope from DB (0 = MC default)
    // BBB: BLCVertex — hit and position for the beam-line-constrained vertex fit
    FwdHit  mBLCVtxHit;
    TVector3 mBLCVtxPos;
    int      mBLCVtxNTracks = 0;
    vector<FwdHit> mFwdVerticesAsHits;
    // Built lazily by raveFactory(), not constructed with the tracker, because
    // RAVE's verbosity is a CONSTRUCTOR argument and is the only way to find
    // out why findVertices returned nothing. Config keys:
    //   TrackFitter:raveVerbosity  int, 0 (default) .. 3+
    //   TrackFitter:raveMethod     string, e.g. "avr", "kalman", "mvf";
    //                              empty (default) leaves GenFit's own choice
    genfit::GFRaveVertexFactory *mGFRVertexFactory = 0;

    std::shared_ptr<FwdDataSource> mDataSource;

    TrackFitter *mTrackFitter = nullptr;

    std::vector<KiTrack::ICriterion *> mTwoHitCrit;
    std::vector<KiTrack::ICriterion *> mThreeHitCrit;

    // histograms of the raw input data
    TString mGeoCache;
};

#endif
