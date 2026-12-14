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

#include "StFwdTrackMaker/include/Tracker/FwdHit.h"
#include "StFttDbMaker/StFttDb.h"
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

#include "StFwdTrackMaker/FwdTrackerConfig.h"
#include "StFwdTrackMaker/Common.h"

#include "StEvent/StFwdTrack.h"

#include "StFwdTrackMaker/include/Tracker/GenfitTrackResult.h"


class ForwardTrackMaker {
  public:
    ForwardTrackMaker() : mConfigFile("config.xml"), mEventVertex(-999, -999, -999) {
        // noop
    }

    const std::vector<GenfitTrackResult> &getTrackResults() const { return mTrackResults; }
    const std::vector<Seed_t> &getTrackSeeds() const { return mTrackSeeds; }
    const std::vector<genfit::GFRaveVertex*> &getVertices() const { return mFwdVertices; }
    const EventStats &getEventStats() const { return mEventStats; }

    // The beam-line-constrained vertex this event was fitted against, for
    // StFwdTrackMaker to publish into StEvent. nTracks is 0 when no BLC vertex
    // was found, which is the test for whether the other two mean anything.
    TVector3 getBLCVtxPos()     const { return mBLCVtxPos; }
    double   getBLCVtxSigmaZ()  const { return sqrt( std::max( 0.0, (double)mBLCVtxHit._covmat(2, 2) ) ); }
    int      getBLCVtxNTracks() const { return mBLCVtxNTracks; }

    void Clear(){
        for ( auto gtr : mTrackResults ){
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
    void setSaveCriteriaValues(bool save) {
        mSaveCriteriaValues = save;
    }

    // Adopt external configuration file
    void setConfig(FwdTrackerConfig cfg) { mConfig = cfg; }
    /// The chain's StFttDb -- owner of the FTT chamber geometry. Set before
    /// initialize(), because setup() builds the chamber planes from it.
    void setFttDb( StFttDb *db ) { mFttDb = db; }

    /// Called from StFwdTrackMaker::InitRun(), i.e. AFTER StFttDbMaker and
    /// StFstDbMaker have loaded this run's geometry. Rebuilds the detector
    /// planes, which setup() could only fill with pre-run placeholders --
    /// see TrackFitter::rebuildDetectorPlanes(). Re-entrant: a run change
    /// calls it again and the planes follow.
    void initializeRun() {
        if ( !mTrackFitter ) {
            LOG_ERROR << "ForwardTrackMaker::initializeRun() before initialize(); "
                      << "the detector planes are still the pre-run placeholders" << endm;
            return;
        }
        mTrackFitter->setFttDb( mFttDb );
        mTrackFitter->rebuildDetectorPlanes( true );
    }

    /// The four FTT station z the planes were actually built on; empty if the
    /// planes are not built yet. See TrackFitter::fttStationZ().
    std::vector<double> fttStationZ() const {
        return mTrackFitter ? mTrackFitter->fttStationZ() : std::vector<double>();
    }
    // Adopt external hit loader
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

        // ---- which track types may APPEND the hits found for a detector -------
        //
        // refitTrack() searches FTT, FST and EPD and appends what it finds to the
        // seed, and it is called ONCE PER TRACK TYPE on a seed that carries the
        // hits the previous types appended. So a hit picked up during the Global
        // refit is inherited by the Beamline, Primary and vertex-constrained fits,
        // whether or not it would have been found from their own trajectory.
        // Which types may append is therefore a real degree of freedom, and until
        // now there was none: the only control was the seed source.
        //
        // One mask per detector supplies it. Bit i corresponds to StFwdTrack track
        // type i, so the mask is written in binary and reads off directly:
        //
        //     bit        5    4       3       2        1    0
        //                FCS  BLCVtx  FwdVtx  Primary  BLC  Global
        //     0b111111   every type appends -- the default, today's behaviour
        //     0b111100   not Global, not BLC: fit the vertex first, THEN pick up
        //     0b111110   not Global: the Global track stays blind to the detector
        //     0b000000   found, reported, never fitted (the NoAdd keys below)
        //
        // The search, and anything watching it, is unaffected -- only the append.
        // Nothing changes unless a job asks. Two uses:
        //   * diagnostics: with no type allowed to append, a residual against the
        //     found hits is independent of the track it is measured on, which the
        //     current one is not;
        //   * ordering: allowing a detector only for the vertex-constrained types
        //     fits the vertex first and picks hits up along the better-constrained
        //     trajectory, instead of during the Global refit as now.
        mFttAddTypes = mConfig.get<int>( "TrackFitter:fttAddTypes", kAddForAllTypes );
        mFstAddTypes = mConfig.get<int>( "TrackFitter:fstAddTypes", kAddForAllTypes );
        mEpdAddTypes = mConfig.get<int>( "TrackFitter:epdAddTypes", kAddForAllTypes );
        // Convenience spellings for "no type at all", which is the common case.
        if ( mConfig.get<bool>( "TrackFitter:fttNoAdd", false ) ) mFttAddTypes = 0;
        if ( mConfig.get<bool>( "TrackFitter:fstNoAdd", false ) ) mFstAddTypes = 0;
        if ( mConfig.get<bool>( "TrackFitter:epdNoAdd", false ) ) mEpdAddTypes = 0;
        if ( mFttAddTypes != kAddForAllTypes || mFstAddTypes != kAddForAllTypes
             || mEpdAddTypes != kAddForAllTypes ){
            LOG_INFO << "Hit-append masks (bit i = StFwdTrack track type i, hits still searched for): "
                     << " ftt=" << addMaskAsBits( mFttAddTypes )
                     << " fst=" << addMaskAsBits( mFstAddTypes )
                     << " epd=" << addMaskAsBits( mEpdAddTypes ) << endm;
        }

        mBeamlineHit.setXYZDetId( 0, 0, 0, kTpcId );
        mBeamlineHit._covmat(0,0) = 0.1;
        mBeamlineHit._covmat(1,1) = 0.1;
        mBeamlineHit._covmat(2,2) = 100*100;
    } //initialize

    /// Set the measured beamline, from Calibrations/rhic/vertexSeed via StFcsDb.
    /// Call it per run from StFwdTrackMaker::InitRun().
    /// \param x0,y0 beamline position at z = 0, cm
    /// \param dxdz,dydz beamline slopes
    /// The default (0,0,0,0) is the nominal beam along z, which is what the MC
    /// convention assumes and what this class used before the DB was consulted.
    void setBeamline( double x0, double y0, double dxdz, double dydz ) {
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
        for ( auto vtx : mFwdVertices ) { delete vtx; }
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
        mSeedSource = kSeqSeed; // default to FST
        if (hitmapSource == "fst")
            mSeedSource = kFstSeed;
        else if (hitmapSource == "ftt")
            mSeedSource = kFttSeed;
        else if (hitmapSource == "seq")
            mSeedSource = kSeqSeed;
        else if (hitmapSource == "sim")
            mSeedSource = kSimSeed;
        else if (hitmapSource == "NONE"){
            LOG_INFO << "Seed finding has been disabled, source=NONE!" << endl;
            return;
        } else {
            LOG_WARN << "Unknown TrackFinder:source = " << hitmapSource << ", using defalt (fst)" << endl;
            hitmapSource = "fst";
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


    std::vector< genfit::GFRaveVertex * > findFwdVertices( const vector<GenfitTrackResult> &globalTracks ){
        
        // The RAVE factory needs the (bare) track pointers for vertex finding
        vector<genfit::Track*> tracks;
        for ( auto gtr : globalTracks ){
            if ( gtr.mTrack ){
                tracks.push_back( gtr.mTrack.get() );
                LOG_DEBUG << "Adding track with track obj: " << gtr.mTrack.get() << endm;
            }
        }
        LOG_DEBUG << "FwdTracker::findFwdVertices with " << tracks.size() << " tracks" << endm;

        //  we are not using this because secondary vertices should not neccessarily be at the beamline
        bool useBeamConstraint = false;
        if ( useBeamConstraint ){
            // TODO: load "official" beamline constraint parameters
            TMatrixDSym bscm(3);
            const double bssXY = 2.0;
            bscm(0, 0) = bssXY*bssXY;
            bscm(1, 1) = bssXY*bssXY;
            bscm(2, 2) = 50.5 * 50.5;
            mGFRVertexFactory.setBeamspot( TVector3( 0, 0, 0 ), bscm );
        }

        mGFRVertexFactory.findVertices( &mFwdVertices, tracks, useBeamConstraint );
        LOG_DEBUG << "mFwdVertices.size() = " << mFwdVertices.size() << endm;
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
    /// \param chargeSeed if non-zero, use this seed charge rather than the one derived
    /// from the seed's own curvature. See TrackFitter::setupTrack().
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
            mTrackFitter->fitTrack( seed, nullptr, chargeSeed );
        }

        /*******************************************************/
        // Get the track from the fitter
        // and set the track in the GenfitTrackResult
        // getFitStatus() and getCardinalRep() are both std::*::at underneath, so a
        // track left without a rep, or without a status for it, throws here rather
        // than returning null. hasFitStatus() is genfit's own test for the second.
        bool fitConvergedPartially = false;
        try {
            auto fitted = mTrackFitter->getTrack();
            if ( fitted != nullptr && fitted->hasFitStatus() ) {
                auto fitStatus = fitted->getFitStatus();
                if ( fitStatus != nullptr )
                    fitConvergedPartially = fitStatus->isFitConvergedPartially();
            }
        } catch ( genfit::Exception &e ) {
            LOG_ERROR << "fitTrack: genfit exception reading the fit status: " << e.what() << endm;
        } catch ( std::exception &e ) {
            LOG_ERROR << "fitTrack: exception reading the fit status: " << e.what() << endm;
        }

        if (fitConvergedPartially) {
            LOG_DEBUG << "--FitTrack is valid, setting seed and track" << endm;
            gtr.set( seed, mTrackFitter->getTrack() );

            LOG_INFO << "--isFitConvergedPartially() = " << gtr.mIsFitConvergedPartially << endm;
            LOG_INFO << "--isFitConverged() = " << gtr.mIsFitConverged << endm;
            LOG_INFO << "--isFitConvergedFully() = " << gtr.mIsFitConvergedFully << endm;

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

    // dcaTarget: the vertex to compute the refit track's DCA against. It must be the
    // same point the caller used for gtrGlobal's own pre-refit setDCA(), because the
    // refit result is a FRESH GenfitTrackResult from fitTrack(), which does not set
    // mTrackType at all (it defaults to kGlobal). Without this argument the refit
    // silently used mEventVertex no matter what the caller was fitting to, and
    // without the mTrackType line below it also silently used the kGlobal branch of
    // GenfitTrackResult::setDCA(), i.e. the wrong extrapolation method.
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

        auto gtrGlobalRefit = fitTrack( gtrGlobal.mSeed, &gtrGlobal.mMomentum );
        // Carry the caller's track type onto the refit result BEFORE setDCA(), so
        // setDCA picks the point-vs-line extrapolation for the track's real type.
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
            LOG_INFO << "\t\tMc Match idTruth=" << idt << ", quality = " << qual << endm;
            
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
                LOG_INFO << "\tRefit is disabled, saving the seed and initial fit" << endm;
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

    std::vector<GenfitTrackResult> doPrimaryTrackFitting( const std::vector<GenfitTrackResult> &globalTracks) {
        if (verbose){
            LOG_INFO << ">>doPrimaryTrackFitting" << Form("( #globals = %lu )", globalTracks.size()) << endm;
        }
        long long itStart = FwdTrackerUtils::nowNanoSecond();

        std::vector<GenfitTrackResult> primaryTracks;

        size_t index = 0;
        for (const auto &gtr : globalTracks) {
            if (kProfile) mEventStats.mAttemptedPrimaryFits ++;
            if (verbose){
                LOG_INFO << "Refitting Track " << index << ", McId=" << gtr.mIdTruth << " with Primary Vertex, seed already has: " << gtr.mSeed.size() << " hits" << endm;
                LOG_INFO << "mEventVertexHit: " << mEventVertexHit.getX() << ", " << mEventVertexHit.getY() << ", " << mEventVertexHit.getZ() << endm;

                LOG_INFO << "This fit is for a global that converged? = " << gtr.mIsFitConvergedFully << endm;
            }
            // just use the global track to build the track that will use the PV also
            Seed_t seedWithPV = gtr.mSeed;
            seedWithPV.push_back( &mEventVertexHit );

            // Only a CONVERGED global has a momentum and charge worth reusing; for a
            // failed one gtr.mMomentum is its seed estimate, so let the seeder run.
            GenfitTrackResult gtrPV;
            if ( gtr.mIsFitConvergedFully ){
                TVector3 seedMomPV = gtr.mMomentum;
                gtrPV = fitTrack(seedWithPV, &seedMomPV, gtr.mCharge);
            } else {
                gtrPV = fitTrack(seedWithPV);
            }
            gtrPV.mTrackType = StFwdTrack::kPrimaryVertexConstrained;
            gtrPV.mGlobalTrackIndex = gtr.mIndex;
            gtrPV.mVertexIndex = 0;


            if ( gtrPV.mIsFitConvergedPartially ) {
                if (kProfile) mEventStats.mGoodPrimaryFits++;
            } else {
                if (kProfile) mEventStats.mFailedPrimaryFits++;

                if (kSaveFailedFits) {
                    primaryTracks.push_back( gtrPV );
                } else {
                    gtrPV.Clear();
                }
                continue;
            }
            // only do this for a track the converges -> that we can project
            gtrPV.setDCA( mEventVertex );
            
            LOG_INFO << "\tInitial fit complete, now refitting with additional points" << endm;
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

    std::vector<GenfitTrackResult> doBeamlineTrackFitting( const std::vector<GenfitTrackResult> &globalTracks) {
        if (verbose){
            LOG_INFO << ">>doBeamlineTrackFitting" << Form("( #globals = %lu )", globalTracks.size()) << endm;
        }
        long long itStart = FwdTrackerUtils::nowNanoSecond();

        std::vector<GenfitTrackResult> beamlineTracks;

        size_t index = 0;
        for (const auto &gtr : globalTracks) {
            if (kProfile) mEventStats.mAttemptedBeamlineFits ++;
            if (verbose){
                LOG_INFO << "doBeamlineTrackFitting>>" << index << " McId=" << gtr.mIdTruth << " with Beamline, seed already has: " << gtr.mSeed.size() << " hits" << endm;
                LOG_INFO << "mBeamlineHit: " << mBeamlineHit.getX() << ", " << mBeamlineHit.getY() << ", " << mBeamlineHit.getZ() << endm;

                LOG_INFO << "This fit is for a global that converged? = " << gtr.mIsFitConvergedFully << endm;
            }
            // just use the global track to build the track that will use the PV also
            Seed_t seedWithPV = gtr.mSeed;
            seedWithPV.push_back( &mBeamlineHit );

            GenfitTrackResult gtrPV; 
            
            if ( gtr.mIsFitConvergedFully == false ){
                // if we do not provide a momentum seed state then the setup will compute one using the selected scheme
                gtrPV = fitTrack(seedWithPV);
            } else {
                // Only use the momentum AND CHARGE of the global track if it converged.
                // The "true ||" that used to stand here made this branch dead code, so
                // the beamline fit always re-seeded from scratch over a seed that now
                // contains the beamline hit -- see setupTrack()'s externalCharge.
                TVector3 seedMomBL = gtr.mMomentum;
                gtrPV = fitTrack(seedWithPV, &seedMomBL, gtr.mCharge);
            }

            gtrPV.mTrackType = StFwdTrack::kBeamlineConstrained;
            gtrPV.mGlobalTrackIndex = gtr.mIndex;
            gtrPV.mVertexIndex = 0;
            LOG_INFO << "SEED momentum:" << gtr.mMomentum.X() << ", " << gtr.mMomentum.Y() << ", " << gtr.mMomentum.Z() << endm;

            if ( gtrPV.mIsFitConvergedFully ) {
                if (kProfile) mEventStats.mGoodBeamlineFits++;
            } else {
                LOG_DEBUG << "\tInitial Beamline fitting failed for seed " << index << endm;
                if (kProfile) mEventStats.mFailedBeamlineFits++;

                if (kSaveFailedFits) {
                    beamlineTracks.push_back( gtrPV );
                } else {
                    gtrPV.Clear();
                }
                continue;
            }
            gtrPV.setDCA( mEventVertex );
            

            LOG_INFO << "\tInitial Beamline fit completed, now refitting with additional hits" << endm;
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

    /**
     * @brief Fit a vertex to the beamline-constrained tracks, then refit them to it.
     *
     * The beamline constrains a track in x and y but says nothing about z: a BLC
     * track's DCA z is a free parameter, so the z of the collision is still
     * unmeasured by the forward system alone. This takes the BLC tracks' DCA z
     * values as independent estimates of one number, forms a weighted mean with
     * outlier rejection, and refits every BLC track against the resulting point.
     *
     * The result is track type kBLCVertexConstrained (4). It is NOT the primary
     * vertex: no TPC vertex is involved, and on a forward-only event there is
     * often no TPC vertex to have. It is also not the RAVE forward vertex, which
     * is reconstructed from the tracks' crossing point rather than along a
     * measured beamline.
     *
     * @param beamlineTracks output of doBeamlineTrackFitting()
     * @return the refitted tracks, type kBLCVertexConstrained
     */
    std::vector<GenfitTrackResult> doBLCVertexFitting( std::vector<GenfitTrackResult> &beamlineTracks ) {
        if (verbose) { LOG_INFO << ">>doBLCVertexFitting( #blc = " << beamlineTracks.size() << " )" << endm; }
        long long itStart = FwdTrackerUtils::nowNanoSecond();
        mBLCVtxNTracks = 0; // reset per-event

        std::vector<GenfitTrackResult> blcVtxTracks;

        const int    minNFit      = mConfig.get<int>   ("TrackFitter:blcVtxMinNFitHits",    4);
        const double maxChi2Ndf   = mConfig.get<double>("TrackFitter:blcVtxMaxChi2Ndf",    10.0);
        const double looseDcaZ    = mConfig.get<double>("TrackFitter:blcVtxLooseDcaZ",    150.0);
        // Rejects the (99,99,99) sentinel a failed extrapolateToLine leaves in mDCA;
        // a valid beamline-constrained track has DCA-XY of order zero by construction.
        const double maxDcaXY     = mConfig.get<double>("TrackFitter:blcVtxMaxDcaXY",      10.0);
        const double outlierN     = mConfig.get<double>("TrackFitter:blcVtxOutlierNSigma",  3.0);
        const double sigmaXY      = mConfig.get<double>("TrackFitter:blcVtxSigmaXY",        0.1);
        const double sigmaZsingle = mConfig.get<double>("TrackFitter:blcVtxSigmaZSingle",  30.0);

        // --- which BLC tracks may vote on the vertex z ---
        struct TrkZ { double z; double w; };
        std::vector<TrkZ> trkZs;
        for (auto &gtr : beamlineTracks) {
            if (!gtr.mIsFitConvergedFully) continue;
            if (gtr.mNumFitPoints < minNFit) continue;
            if (gtr.mNdf > 0 && gtr.mChi2 / gtr.mNdf > maxChi2Ndf) continue;
            double dcaXY = sqrt(gtr.mDCA.X()*gtr.mDCA.X() + gtr.mDCA.Y()*gtr.mDCA.Y());
            if (dcaXY > maxDcaXY) continue;
            double zi = gtr.mDCA.Z();
            if (fabs(zi) > looseDcaZ) continue;
            trkZs.push_back({zi, (double)gtr.mNumFitPoints}); // weight = hits on the fit
        }

        // --- weighted mean with outlier rejection, at most three passes ---
        double z_vtx     = mBeamlineHit.getZ(); // no voters: fall back to the beam hit z
        double sigma_vtx = sigmaZsingle;        // and to a deliberately loose sigma

        if (!trkZs.empty()) {
            for (int iter = 0; iter < 3; iter++) {
                double sumW = 0, sumWZ = 0;
                for (auto &tz : trkZs) { sumW += tz.w; sumWZ += tz.w * tz.z; }
                if (sumW <= 0) break;
                z_vtx = sumWZ / sumW;

                if (trkZs.size() >= 2) {
                    double sumWdz2 = 0;
                    for (auto &tz : trkZs) sumWdz2 += tz.w * (tz.z - z_vtx) * (tz.z - z_vtx);
                    // Weighted RMS, floored at 1 cm so a chance agreement between two
                    // tracks cannot over-constrain the refit below.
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

        if (verbose || kProfile) {
            LOG_INFO << "BLCVertex: z_vtx=" << z_vtx << " cm  sigma_vtx=" << sigma_vtx
                     << " cm  nTrkUsed=" << trkZs.size() << "/" << beamlineTracks.size() << endm;
        }

        // --- the vertex as a hit the fitter can take ---
        // x,y come from the measured beamline AT the fitted z, which is why the
        // slopes are needed: over a 100 cm z range a 1 mrad slope is 1 mm in x.
        double x_BL = mBeamlineHit.getX() + mBeamlineDxDz * z_vtx;
        double y_BL = mBeamlineHit.getY() + mBeamlineDyDz * z_vtx;
        mBLCVtxPos.SetXYZ(x_BL, y_BL, z_vtx);
        mBLCVtxHit.setXYZDetId(x_BL, y_BL, z_vtx, kTpcId);
        mBLCVtxHit._covmat.Zero();
        mBLCVtxHit._covmat(0, 0) = sigmaXY * sigmaXY;
        mBLCVtxHit._covmat(1, 1) = sigmaXY * sigmaXY;
        mBLCVtxHit._covmat(2, 2) = sigma_vtx * sigma_vtx; // the z we just measured
        mBLCVtxNTracks = (int)trkZs.size();

        // --- refit every BLC track against it ---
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
            gtrV.mTrackType        = StFwdTrack::kBLCVertexConstrained;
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
            // Type is set before setDCA on purpose: setDCA extrapolates to a POINT
            // for this type and to the beam line for the others.
            gtrV.setDCA(mBLCVtxPos);

            GenfitTrackResult gtrVRefit  = refitTrack(gtrV, mBLCVtxPos);
            gtrVRefit.mIndex             = index;
            gtrVRefit.mTrackType         = StFwdTrack::kBLCVertexConstrained;
            gtrVRefit.mGlobalTrackIndex  = gtr.mGlobalTrackIndex;
            gtrVRefit.mVertexIndex       = 0;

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
    } // doBLCVertexFitting

    /// One ECAL cluster, in STAR coordinates, as the tracker needs it. Filled by
    /// StFwdTrackMaker from StFcsCollection; see setFcsClusters().
    struct FcsCluster { double x, y, z, e; int det; };
    std::vector<FcsCluster> mFcsClusters;
    /// Per-track ECAL hits, kept alive until the tracks are written out.
    std::vector<FwdHit>     mFcsHits;

    /// Hand this event's ECAL clusters to the tracker. Empty means "no FCS this
    /// event", and doFCSConstrainedFitting() then does nothing.
    void setFcsClusters(const std::vector<FcsCluster>& clusters) { mFcsClusters = clusters; }

    /**
     * @brief Refit each BLC-vertex-constrained track with its matched ECAL cluster.
     *
     * The FCS measures a shower position ~725 cm downstream, far past the last
     * tracking plane, so an ECAL cluster is the longest lever arm available to a
     * forward track. Matching one to a track and refitting with it as a point
     * measurement gives track type kFCSConstrained (5).
     *
     * This is a STUDY path, not a production one: the achievable gain is limited
     * by how well the ECAL position is known for a single shower, which is
     * currently several cm. It is switched off by default for that reason.
     *
     * @param blcVtxTracks output of doBLCVertexFitting()
     * @return the refitted tracks, type kFCSConstrained
     */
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
                    if (fabs(mom5.Z()) < 1e-6) { index++; continue; }  // sanity: backward-going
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

            // Find closest ECAL cluster on same side passing dr and optional E/p cuts
            double pMag = gtrBLC.mMomentum.Mag();
            double bestDr = dynMatchDr;
            int bestIc = -1;
            for (int ic = 0; ic < (int)mFcsClusters.size(); ic++) {
                const auto& cl = mFcsClusters[ic];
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

    std::vector<GenfitTrackResult> doSecondaryTrackFitting( const std::vector<GenfitTrackResult> &globalTracks) {
        mFwdVerticesAsHits.clear();
        if (verbose){
            LOG_INFO << ">>doSecondaryTrackFitting" << Form("( #globals = %lu )", globalTracks.size()) << endm;
        }
        long long itStart = FwdTrackerUtils::nowNanoSecond();

        std::vector<GenfitTrackResult> secondaryTracks;

        size_t index = 0;
        // iVtx is the position in mFwdVertices, which is the order
        // StFwdTrackMaker::FillEvent() appends these vertices to StEvent -- so it,
        // and not getId(), is what a track's vertex index has to be built from.
        // Counted over every element because the covariance check below can skip
        // one, while FillEvent() appends all of them.
        for ( size_t iVtx = 0; iVtx < mFwdVertices.size(); iVtx++ ){
            auto vtx = mFwdVertices[iVtx];
            LOG_INFO << "FwdVertex: " << vtx->getId() << ", " << vtx->getPos().X() << ", " << vtx->getPos().Y() << ", " << vtx->getPos().Z() << endm;
            LOG_INFO << "\tnTracks: " << vtx->getNTracks() << endm;
            LOG_INFO << "\tChi2: " << vtx->getChi2() << endm;
            LOG_INFO << "\tNdf: " << vtx->getNdf() << endm;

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
                auto gtr = std::find_if( globalTracks.begin(), globalTracks.end(), [&]( const GenfitTrackResult &gtr ) {
                    return gtr.mTrack.get() == vtxTrack;
                });
                if ( gtr == globalTracks.end() ){
                    LOG_WARN << "FwdVertex: " << vtx->getId() << ", iVtxTrack = " << iVtxTrack << ", gtr == globalTracks.end()" << endm;
                    continue;
                }
                LOG_INFO << "FOUND global track for vertex " << vtx->getId() << ", iVtxTrack = " << iVtxTrack << endm;
                
                Seed_t seedWithVtx = gtr->mSeed;
                seedWithVtx.push_back( &mFwdVerticesAsHits.back() );
                TVector3 seedMom = gtr->mMomentum;
                GenfitTrackResult gtrPV = fitTrack(seedWithVtx, &seedMom);
                if ( gtrPV.mIsFitConvergedFully ) {
                    if (kProfile) mEventStats.mGoodSecondaryFits++;
                } else {
                    if (kProfile) mEventStats.mFailedSecondaryFits++;
                    gtrPV.Clear();
                    continue;
                }
                // Two things used to go wrong on this path, and they stack.
                // First, mTrackType was assigned AFTER setDCA(), so even the
                // pre-refit DCA was computed down the kGlobal branch -- to a line
                // rather than to the point this track was actually fitted through.
                // Set the type first.
                // Second, the found forward vertex has to be kept and handed to
                // refitTrack(), which otherwise substituted mEventVertex and so
                // moved the DCA target to a DIFFERENT vertex once the refit
                // succeeded.
                TVector3 fwdVtxPos( vtx->getPos().X(), vtx->getPos().Y(), vtx->getPos().Z() );
                gtrPV.mTrackType = StFwdTrack::kForwardVertexConstrained;
                gtrPV.setDCA( fwdVtxPos );
                gtrPV.mGlobalTrackIndex = gtr->mIndex;
                gtrPV.mVertexIndex = iVtx;

                LOG_INFO << "\tInitial fit complete, now refitting with additional points" << endm;
                // refit the track with additional points
                GenfitTrackResult gtrPVRefit = refitTrack( gtrPV, fwdVtxPos );
                gtrPVRefit.mIndex = index;
                gtrPVRefit.mTrackType = StFwdTrack::kForwardVertexConstrained;
                gtrPVRefit.mGlobalTrackIndex = gtr->mIndex;
                gtrPVRefit.mVertexIndex = iVtx;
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
            if (kProfile) mEventStats.mNumFwdVertices = fwdVertices.size();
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
        // Step 3.5: fit a vertex to the beamline tracks and refit them against it
        std::vector<GenfitTrackResult> blcVtxTracks;
        const bool do_blcvtx_fitting = mConfig.get<bool>("TrackFitter:doBLCVertexFitting", true);
        if (do_beamline_fitting && do_blcvtx_fitting){
            blcVtxTracks = doBLCVertexFitting( beamlineTracks );
        } else if (do_blcvtx_fitting) {
            LOG_WARN << "BLC-vertex fitting needs beamline tracks; skipping it too" << endm;
        }
        // End Step 3.5
        /***********************************************************************************************************/

        /***********************************************************************************************************/
        // Step 3.6: refit the BLC-vertex tracks with a matched ECAL cluster.
        // OFF by default: it is a study path, see doFCSConstrainedFitting().
        std::vector<GenfitTrackResult> fcsTracks;
        const bool do_fcs_fitting = mConfig.get<bool>("TrackFitter:doFCSConstrainedFitting", false);
        if (do_fcs_fitting && !blcVtxTracks.empty()){
            fcsTracks = doFCSConstrainedFitting( blcVtxTracks );
        } else if (do_fcs_fitting) {
            LOG_WARN << "FCS-constrained fitting needs BLC-vertex tracks; none this event" << endm;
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
        mTrackResults.insert( mTrackResults.end(), blcVtxTracks.begin(), blcVtxTracks.end() );
        mTrackResults.insert( mTrackResults.end(), fcsTracks.begin(), fcsTracks.end() );
        mTrackResults.insert( mTrackResults.end(), secondaryTracks.begin(), secondaryTracks.end() );
        LOG_DEBUG << "Copied globals, beamline, BLC-vertex, primary, and secondary. Now mTrackResults.size() = " << mTrackResults.size() << endm;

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
        const FwdDataSource::HitMap_t &hitmap = mDataSource->getFstHits();
        if ( gtr.mIsFitConverged == false || gtr.mMomentum.Perp() < 1e-3) {
            LOG_DEBUG << "Skipping addFstHitsMc, fit failed" << endm;
            return;
        }
        Seed_t fstHitsThisTrack;

        for (size_t j = 0; j < 3; j++) {
            auto it = hitmap.find(j);
            if ( it == hitmap.end() ) continue;
            for (auto h0 : it->second) {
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
    /// A mask as the six bits it is, most significant (FCS) first, for the log.
    static TString addMaskAsBits( int mask ){
        TString b = "0b";
        for ( int ib = 5; ib >= 0; ib-- ) b += ( ( mask >> ib ) & 1 ) ? '1' : '0';
        return b;
    }

    /// May the hits just found be appended to this track?
    /// \param addTypes one of the masks read in initialize()
    /// \param trackType the StFwdTrack track type of the track being refitted
    bool appendAllowed( int addTypes, int trackType ) const {
        if ( trackType < 0 || trackType > 31 ) return true; // unknown type: behave as before
        return ( addTypes & ( 1 << trackType ) ) != 0;
    }

    int addFttHits( GenfitTrackResult &gtr, size_t disk ) {
        const FwdDataSource::HitMap_t &hitmap = mDataSource->getFttHits();
        if ( disk > 3 ) {
            LOG_WARN << "Invalid FTT disk number: " << disk << ", cannot add Ftt points to track" << endm;
            return 0;
        }
        if (gtr.mIsFitConverged != true)
            return 0;
        if ( hitmap.find(disk) == hitmap.end() )
            return 0;

        Seed_t hits_near_plane;
        try {
            auto msp = mTrackFitter->projectToFtt(disk, gtr.mTrack);

            // now look for Ftt hits near the specified state
            // hits_near_plane = findFttHitsNearProjectedState(hitmap.at(disk), msp);
            hits_near_plane = findFttStripsNearProjectedState(hitmap.at(disk), msp);
            LOG_DEBUG << " Found #FTT strips on plane #" << disk << TString::Format( " = [%ld]", hits_near_plane.size() ) << endm;
        } catch (genfit::Exception &e) {
            // Failed to project
            LOG_WARN << "Unable to get Ftt projections: " << e.what() << endm;
        }

        LOG_DEBUG << "Found " << gtr.mSeed.size() << " existing seed points" << endm;

        // After the search, before the append: the hits were found and reported,
        // they are simply not fitted on a track of this type.
        if ( !appendAllowed( mFttAddTypes, gtr.mTrackType ) ){
            LOG_DEBUG << "fttAddTypes: found " << hits_near_plane.size() << " FTT strips near disk "
                      << disk << " for track type " << gtr.mTrackType << ", appending none" << endm;
            return 0;
        }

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
        const FwdDataSource::HitMap_t &hitmap = mDataSource->getFttHits();
        if ( gtr.mIsFitConverged == false || gtr.mMomentum.Perp() < 1e-6) {
            LOG_DEBUG << "Skipping addFttHitsMc on this track, fit failed" << endm;
            return;
        }
        Seed_t fttHitsForThisTrack;

        for (size_t j = 0; j < 4; j++) {
            auto it = hitmap.find(j);
            if ( it == hitmap.end() ) continue;
            for (auto h0 : it->second) {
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
        if ( hitmap.find(disk) == hitmap.end() )
            return 0;

        Seed_t nearby_hits;
        try {
            // get measured state on plane at specified disk
            auto msp = mTrackFitter->projectToFst(disk, gtr.mTrack);
            // now look for Si hits near this state
            nearby_hits = findFstHitsNearProjectedState(hitmap.at(disk), msp);
        } catch (genfit::Exception &e) {
            LOG_WARN << "Unable to get projections: " << e.what() << endm;
        }
        LOG_DEBUG << "Track already has " << gtr.mSeed.size() << " existing seed points" << endm;

        // After the search, before the append. Reachable only when FST is not the
        // seed source (TrackFinder:source = ftt or seq), since addFstHits() is
        // skipped entirely otherwise -- but live and useful there, e.g.
        // fstAddTypes = 0b111110 keeps the Global track blind to the FST while the
        // vertex-constrained types still fit its hits.
        if ( !appendAllowed( mFstAddTypes, gtr.mTrackType ) ){
            LOG_DEBUG << "fstAddTypes: found " << nearby_hits.size() << " FST hits near disk "
                      << disk << " for track type " << gtr.mTrackType << ", appending none" << endm;
            return 0;
        }

        if ( nearby_hits.size() > 0 ){
            LOG_DEBUG << "Adding " << nearby_hits.size() << " new FST seed points from disk " << disk << endm;
            gtr.mSeed.insert( gtr.mSeed.end(), nearby_hits.begin(), nearby_hits.end() );
            return nearby_hits.size();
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
    /**
     * @brief Find FST hits near a projected track state.
     *
     * \param dphi half-width of the azimuthal window, rad
     * \param dr half-width of the radial window, cm. Defaults to two r-strip
     *        pitches, taken from kFstStripPitchR rather than written out: the
     *        2.75 that used to stand here is not the pitch, which is 2.875 cm
     *        ((28 - 16.5)/4, see StFstConsts.h), so the window was 4% narrow and
     *        would not follow a change in the segmentation.
     */
    Seed_t findFstHitsNearProjectedState(const Seed_t &available_hits, genfit::MeasuredStateOnPlane &msp, double dphi = 0.004 * 20.5, double dr = 2.0 * kFstStripPitchR) {
        double probe_phi = TMath::ATan2(msp.getPos().Y(), msp.getPos().X());
        double probe_r = sqrt(pow(msp.getPos().X(), 2) + pow(msp.getPos().Y(), 2));

        Seed_t found_hits;

        for (auto h : available_hits) {
            double h_phi = TMath::ATan2(h->getY(), h->getX());
            double h_r = sqrt(pow(h->getX(), 2) + pow(h->getY(), 2));
            // Fold the azimuthal difference into [0, pi]. The test used to be
            // "> 2*pi", which fabs() of a difference of two atan2 results can
            // never satisfy, so the fold never fired and a hit on the far side of
            // phi = 0 from the projection was never matched: |dphi| came out near
            // 2*pi and failed the window below.
            double mdphi = fabs(h_phi - probe_phi);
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
        // Commented out, not deleted: the second-closest hit is only ever
        // assigned, never read -- its one use is the commented-out push_back
        // further down -- so -Werror (which CI uses and a local cons does not)
        // rejects it as set-but-not-used. The idea is kept visible here and
        // there for whoever picks it up.
        // KiTrack::IHit *sec_closest = nullptr;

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
                // sec_closest = closest;   // see the declaration above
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
            // if ( sec_closest ) {
            //     found_hits.push_back(sec_closest);
            // }
        }
        

        LOG_INFO << "Closest FTT hit to FST state: " << Form( "dR=%f, dPhi=%f, dx=%f, dy=%f (tid=%d) ", mindr, mindp, mindx, mindy, dynamic_cast<FwdHit*>(closest)->_tid ) << endm;;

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
    static constexpr double kOffAxisNSigma = 3.0;   // debug#3,4,7
    Seed_t findFttStripsNearProjectedState(const Seed_t &available_hits, genfit::MeasuredStateOnPlane &msp, double thresholdPhi = 0.004 * 30 , double thresholdR = 30, double thresholdX = 7.5, double thresholdY = 7.5, double thresholdPointX = 1.5, double thresholdPointY = 1.5) {

        Seed_t found_hits;
        if (available_hits.size() == 0) {
            LOG_WARN << "No FTT hits available to search for near projected state" << endm;
            return found_hits;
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
        double horizontalMin_hsx = 0;   // chosen H strip's own x (off-axis) sigma
        KiTrack::IHit *horizontalClosest = nullptr;

        double verticalMin_dx = 99;
        double verticalMin_dy = 99;
        double verticalMin_dr = 99;
        double verticalMin_dp = 99;
        double verticalMin_hsy = 0;     // chosen V strip's own y (off-axis) sigma
        KiTrack::IHit *verticalClosest = nullptr;

        double pointMin_dx = 99;
        double pointMin_dy = 99;
        double pointMin_dr = 99;
        double pointMin_dp = 99;
        KiTrack::IHit *pointClosest = nullptr;
        int nEqualCov = 0;

        for (auto h : available_hits) {
            
            // debug#3,4,7: _covmat holds VARIANCES and the off-axis gate below is
            // in sigma. sqrt is monotonic, so the hsx>hsy / hsy>hsx / equal split
            // that classifies strip orientation vs space point is unchanged.
            double hsx = sqrt( fabs( dynamic_cast<FwdHit*>(h)->_covmat(0, 0) ) );
            double hsy = sqrt( fabs( dynamic_cast<FwdHit*>(h)->_covmat(1, 1) ) );

            lv2.SetPxPyPzE( h->getX(), h->getY(), 0, 1 );
            double sr = fabs(lv1.Pt() - lv2.Pt());
            double sp = fabs(lv1.DeltaPhi( lv2 ));
            double sx = fabs(h->getX() - msp.getPos().X());
            double sy = fabs(h->getY() - msp.getPos().Y());

            if (verbose){
                int tid = dynamic_cast<FwdHit*>(h)->_tid;
                printf( "\t vs. hit@(%f+/-%f, %f+/-%f) => dx=%f, dy=%f, dR=%f, dPhi=%f (tid=%d)\n", h->getX(), hsx, h->getY(), hsy, sx, sy, sr, sp, tid );
            }
    
            if ( hsx > hsy ){ // horizontal strip: y precise, x off-axis
                if ( sy < horizontalMin_dy ){
                    horizontalMin_hsx = hsx;
                    horizontalMin_dp = sp;
                    horizontalClosest = h;
                    horizontalMin_dx = sx;
                    horizontalMin_dy = sy;
                    horizontalMin_dr = sr;
                }
            } else if ( hsy > hsx ){ // vertical strip: x precise, y off-axis
                if ( sx < verticalMin_dx ){
                    verticalMin_hsy = hsy;
                    verticalMin_dp = sp;
                    verticalClosest = h;
                    verticalMin_dx = sx;
                    verticalMin_dy = sy;
                    verticalMin_dr = sr;
                }
            } else {
                // sigma_x == sigma_y carries no strip orientation, so neither
                // branch above can classify the hit: treat it as a space point
                // and keep the closest one in BOTH coordinates.
                nEqualCov++;
                if ( sx < pointMin_dx && sy < pointMin_dy ){
                    pointMin_dp = sp;
                    pointClosest = h;
                    pointMin_dx = sx;
                    pointMin_dy = sy;
                    pointMin_dr = sr;
                }
            }

        } // loop h

        // debug#3,4,7: gate the PRECISION coordinate, and the off-axis one against
        // this hit's OWN along-strip sigma. Was dPhi plus an OR, which accepted a
        // strip far off in its unconstrained coordinate on the strength of the other.
        if ( horizontalClosest
             && horizontalMin_dy < thresholdY
             && fabs(horizontalMin_dr) < thresholdR
             && horizontalMin_dx < kOffAxisNSigma * horizontalMin_hsx ) {
            found_hits.push_back(horizontalClosest);
        }
        
        if ( verticalClosest
             && verticalMin_dx < thresholdX
             && fabs(verticalMin_dr) < thresholdR
             && verticalMin_dy < kOffAxisNSigma * verticalMin_hsy ) {
            found_hits.push_back(verticalClosest);
        }
        

        // check threshold and add the closest space-point hit
        if ( pointClosest && pointMin_dx < thresholdPointX && pointMin_dy < thresholdPointY ) {
            found_hits.push_back(pointClosest);
        }

        LOG_INFO << "FTT search on this disk: " << available_hits.size() << " available, "
                 << nEqualCov << " space points (no strip orientation), "
                 << found_hits.size() << " attached" << endm;
        if ( verticalClosest ) {
            LOG_INFO << "Closest vertical FTT strip to FST state: " << Form( "dR=%f, dPhi=%f, dx=%f, dy=%f (tid=%d) ", verticalMin_dr, verticalMin_dp, verticalMin_dx, verticalMin_dy, dynamic_cast<FwdHit*>(verticalClosest)->_tid ) << endm;
        }
        if ( horizontalClosest ) {
            LOG_INFO << "Closest horizontal FTT strip to FST state: " << Form( "dR=%f, dPhi=%f, dx=%f, dy=%f (tid=%d) ", horizontalMin_dr, horizontalMin_dp, horizontalMin_dx, horizontalMin_dy, dynamic_cast<FwdHit*>(horizontalClosest)->_tid ) << endm;
        }
        if ( pointClosest ) {
            LOG_INFO << "Closest FTT space point to FST state: " << Form( "dR=%f, dPhi=%f, dx=%f, dy=%f (tid=%d) ", pointMin_dr, pointMin_dp, pointMin_dx, pointMin_dy, dynamic_cast<FwdHit*>(pointClosest)->_tid ) << endm;
        }

        return found_hits;
    } // findFttStripsNearProjectedState

    /**
     * @brief Adds compatible EPD hits to tracks seeded with FST
     *
     * @param gtr : The GenfitTrackResult to add EPD hits to
     * @return Seed_t : The combined seed points
     */
     int addEpdHits( GenfitTrackResult &gtr ) {
        const FwdDataSource::HitMap_t &hitmap = mDataSource->getEpdHits();
        if (gtr.mIsFitConverged != true)
            return 0;

        Seed_t hits_near_plane;
        try {
            auto msp = mTrackFitter->projectToEpd(gtr.mTrack);

            // now look for Ftt hits near the specified state
            const int plane = 7; // EPD plane number
            auto it = hitmap.find(plane);
            if ( it != hitmap.end() )
                hits_near_plane = findEpdHitsNearProjectedState(it->second, msp);
            LOG_DEBUG << " Found #EPD hits on plane " << TString::Format( " = [%ld]", hits_near_plane.size() ) << endm;
        } catch (genfit::Exception &e) {
            // Failed to project
            LOG_WARN << "Unable to get EPD projections: " << e.what() << endm;
        }

        LOG_DEBUG << "Found " << gtr.mSeed.size() << " existing seed points" << endm;

        if ( !appendAllowed( mEpdAddTypes, gtr.mTrackType ) ){
            LOG_DEBUG << "epdAddTypes: found " << hits_near_plane.size() << " EPD hits for track type "
                      << gtr.mTrackType << ", appending none" << endm;
            return 0;
        }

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
    /**
     * @brief Find the EPD hit, if any, compatible with a projected track state.
     *
     * ONE hit has to satisfy all four cuts. This used to track the four minima
     * independently -- the smallest |dx| over the hit list, the smallest |dy|,
     * the smallest |dr|, the smallest |dphi| -- and then test the four against
     * their windows together, so four DIFFERENT hits could each supply one
     * passing quantity and the hit actually appended was a fifth choice: the
     * one with the smallest |dphi|. Now each hit is tested on its own, and the
     * best of those that pass is returned.
     *
     * \param dx,dy half-widths of the position window, cm. Scaled up from 1.5 cm
     *        because 1.5 cm was inconsistent with this detector's own hit
     *        covariance: a tile is several cm across and StFwdHitLoader now
     *        derives sigma from the tile corners, so a window tighter than that
     *        sigma rejects hits the fitter would have accepted. The default is
     *        expressed as a multiple of the hit's own sigma where it is known,
     *        and the 6 cm fallback is about 2 sigma of the largest tiles.
     */
    Seed_t findEpdHitsNearProjectedState(const Seed_t &available_hits,
            genfit::MeasuredStateOnPlane &msp,
            double dx = 6.0, double dy = 6.0,
            double dr = 99, double dphi = 0.2
        ) {

        Seed_t found_hits;
        TLorentzVector lv1, lv2;
        lv1.SetPxPyPzE( msp.getPos().X(), msp.getPos().Y(), 0, 1 );

        KiTrack::IHit *best = nullptr;
        double bestdp = 999, bestdr = 999, bestdx = 999, bestdy = 999;

        for (auto h : available_hits) {

            lv2.SetPxPyPzE( h->getX(), h->getY(), 0, 1 );
            double sr = lv1.Pt() - lv2.Pt();
            double sp = lv1.DeltaPhi( lv2 );
            double sx = h->getX() - msp.getPos().X();
            double sy = h->getY() - msp.getPos().Y();

            // Window the hit's own position error where the loader supplied one,
            // so a big tile is allowed its size and a small one is not.
            double hdx = dx, hdy = dy;
            FwdHit *fh = dynamic_cast<FwdHit*>( h );
            if ( fh ){
                double hsx = sqrt( fabs( fh->_covmat(0,0) ) );
                double hsy = sqrt( fabs( fh->_covmat(1,1) ) );
                if ( hsx > 0 ) hdx = std::max( dx, 2.0 * hsx );
                if ( hsy > 0 ) hdy = std::max( dy, 2.0 * hsy );
            }

            // All four cuts, on THIS hit.
            if ( fabs(sp) >= dphi || fabs(sr) >= dr || fabs(sx) >= hdx || fabs(sy) >= hdy )
                continue;

            if ( fabs(sp) < fabs(bestdp) ){
                bestdp = sp; bestdr = sr; bestdx = sx; bestdy = sy;
                best = h;
            }
        } // loop h

        if ( best ){
            LOG_DEBUG << "Adding EPD hit to track: "
                      << Form( "dx=%f, dy=%f, dR=%f, dPhi=%f", bestdx, bestdy, bestdr, bestdp ) << endm;
            found_hits.push_back(best);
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
    static constexpr int verbose = 0; // Extra logging at INFO level
    unsigned long long int nEvents;

    bool mDoTrackFitting = true;

    /// Every one of the six StFwdTrack track types may append found hits: the
    /// behaviour before the masks existed, and the default for all three of them.
    /// One bit per type, so it is written in binary and read off directly:
    ///   bit  5    4       3       2        1    0
    ///        FCS  BLCVtx  FwdVtx  Primary  BLC  Global
    static constexpr int kAddForAllTypes = 0b111111;
    /// Track types allowed to append FTT hits found in refitTrack(). See initialize().
    int mFttAddTypes = kAddForAllTypes;
    /// Track types allowed to append FST hits found in refitTrack(). See initialize().
    int mFstAddTypes = kAddForAllTypes;
    /// Track types allowed to append EPD hits found in refitTrack(). See initialize().
    int mEpdAddTypes = kAddForAllTypes;

    /// Measured beamline slopes, from Calibrations/rhic/vertexSeed. See setBeamline().
    double mBeamlineDxDz = 0.0;
    double mBeamlineDyDz = 0.0;

    /// The beamline-constrained vertex of the current event, as a position and as a
    /// hit the fitter can take, plus how many tracks voted for its z.
    TVector3 mBLCVtxPos;
    FwdHit   mBLCVtxHit;
    int      mBLCVtxNTracks = 0;
    bool mSaveCriteriaValues = false;
    enum SeedSource { kFstSeed = 0, kFttSeed, kSimSeed, kSeqSeed };
    int mSeedSource = 1; // 0 = FST, 1 = FTT, 2 = FST+FTT simultaneous, 3 = FST+FTT sequential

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
    vector<FwdHit> mFwdVerticesAsHits;
    genfit::GFRaveVertexFactory mGFRVertexFactory;

    std::shared_ptr<FwdDataSource> mDataSource;

    StFttDb *mFttDb = nullptr;   ///< not owned here

    TrackFitter *mTrackFitter = nullptr;

    std::vector<KiTrack::ICriterion *> mTwoHitCrit;
    std::vector<KiTrack::ICriterion *> mThreeHitCrit;

    // histograms of the raw input data
    TString mGeoCache;
};

#endif
