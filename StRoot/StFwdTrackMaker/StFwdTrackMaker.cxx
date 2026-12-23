
#include "KiTrack/IHit.h"
#include "GenFit/Track.h"

#include "TMath.h"
#include "StBFChain/StBFChain.h"

#include "StEvent/StEvent.h"
#include "StEvent/StGlobalTrack.h"
#include "StEvent/StHelixModel.h"
#include "StEvent/StPrimaryTrack.h"
#include "StEvent/StRnDHit.h"
#include "StEvent/StRnDHitCollection.h"
#include "StEvent/StTrack.h"
#include "StEvent/StBTofCollection.h"
#include "StEvent/StBTofHeader.h"
#include "StEvent/StTrackGeometry.h"
#include "StEvent/StTrackNode.h"
#include "StEvent/StPrimaryVertex.h"
#include "StEvent/StEnumerations.h"
#include "StEvent/StTrackDetectorInfo.h"
#include "StEvent/StFttPoint.h"
#include "StEvent/StFcsHit.h"
#include "StEvent/StFcsCluster.h"
#include "StEvent/StFttCollection.h"
#include "StEvent/StFcsCollection.h"
#include "StEvent/StTriggerData.h"
#include "StEvent/StFstHitCollection.h"
#include "StEvent/StFstHit.h"
#include "StEvent/StFwdTrackCollection.h"
#include "StChain/StChainOpt.h"

#include "StEventUtilities/StEventHelper.h"

#include "StMcEvent/StMcEvent.hh"
#include "StMcEvent/StMcVertex.hh"


#include "tables/St_g2t_fts_hit_Table.h"
#include "tables/St_g2t_track_Table.h"
#include "tables/St_g2t_vertex_Table.h"
#include "tables/St_g2t_event_Table.h"

#include "StarMagField/StarMagField.h"

#include "St_base/StMessMgr.h"
#include "StarClassLibrary/StPhysicalHelix.hh"
#include "StarClassLibrary/SystemOfUnits.h"

#include <SystemOfUnits.h>

#include "TROOT.h"
#include "TLorentzVector.h"

#include "StRoot/StEpdUtil/StEpdGeom.h"
#include "StFcsDbMaker/StFcsDb.h"
#include "StFstDbMaker/StFstDb.h"
#include "StFstUtil/StFstCollection.h"

#include "StEvent/StFwdTrack.h"
#include "GenFit/AbsMeasurement.h"

#include "StMuDSTMaker/COMMON/StMuDstMaker.h"
#include "StMuDSTMaker/COMMON/StMuDst.h"
#include "StMuDSTMaker/COMMON/StMuFstCollection.h"
#include "StMuDSTMaker/COMMON/StMuFstHit.h"
#include "StMuDSTMaker/COMMON/StMuPrimaryVertex.h"

#include <cstdlib>

#include "StFwdTrackMaker/StFwdTrackMaker.h"
#include "StFttDbMaker/StFttDb.h"

bool StFwdTrackMaker::mDebug = false; // initialize static member variable
// Per-file gating of STAR logging macros via mDebug. Bypasses a leak in the
// log4cxx pipeline (~312 B per LOG_INFO call). When mDebug==false the entire
// LOG expression is skipped at the AST level — no allocation, no leak.
// Affects only this translation unit. The `if (!mDebug) {} else` form guards
// against dangling-else attaching to a caller's `if`. LOG_WARN is left
// ungated so warnings are always emitted.
#undef  LOG_INFO
#undef  LOG_DEBUG
#define LOG_INFO  if (!StFwdTrackMaker::mDebug) {} else LOGGERMESSAGE(Info)
#define LOG_DEBUG if (!StFwdTrackMaker::mDebug) {} else LOGGERMESSAGE(Debug)

#include "StFwdTrackMaker/include/Tracker/FwdHit.h"
#include "StFwdTrackMaker/include/Tracker/FwdTracker.h"
#include "StFwdTrackMaker/include/Tracker/TrackFitter.h"
#include "StFwdTrackMaker/include/Tracker/FwdGeomUtils.h"
#include "StFttDbMaker/StFttDb.h"
#include "StFwdTrackMaker/include/Tracker/ObjExporter.h"

FwdSystem* FwdSystem::sInstance = nullptr;


//_______________________________________________________________________________________
class GenfitUtils{
    public:

    // For now, accept anything we are passed, no matter what it is or how bad it is
    template<typename T> static bool accept( T ) { return true; }
}; // GenfitUtils

// Basic sanity cuts on genfit tracks
template<> bool GenfitUtils::accept( genfit::Track *track )
{
    // This also gets rid of failed fits (but may need to explicitly
    // for fit failure...)
    if (track->getNumPoints() <= 0 ) return false; // fit may have failed

    auto cardinal = track->getCardinalRep();

    // Check that the track fit converged
    auto status = track->getFitStatus( cardinal );
    if ( !status->isFitConverged() ) {
    return false;
    }


    // Next, check that all points on the track have fitter info
    // (may be another indication of a failed fit?)
    for ( auto point : track->getPoints() ) {
    if ( !point->hasFitterInfo(cardinal) ) {
    return false;
    }
    }

    // Following line fails with an exception, because some tracks lack
    //   forward update, or prediction in fitter info at the first point
    //
    // genfit::KalmanFitterInfo::getFittedState(bool) const of
    //                         GenFit/fitters/src/KalmanFitterInfo.cc:250

    // Fitted state at the first point
    // const auto &atFirstPoint = track->getFittedState();

    // Getting the fitted state from a track occasionally fails, because
    // the first point on the fit doesn't have forward/backward fit
    // information.  So we want the first point with fit info...

    genfit::TrackPoint* first = nullptr;
    unsigned int ipoint = 0;
    for ( ipoint = 0; ipoint < track->getNumPoints(); ipoint++ ) {
    first = track->getPointWithFitterInfo( ipoint );
    if ( first ) break;
    }

    // No points on the track have fit information
    if ( !first ) {
        LOG_WARN << "No fit information on fwd genfit track" << endm;
        return false;
    }

    auto& fittedState= track->getFittedState(ipoint);

    TVector3 momentum = fittedState.getMom();
    double   pt       = momentum.Perp();

    if (pt < 0.10 ) return false; // below this

    return true;

};

//______________________________________________________________________________________

//  Wrapper class around the forward tracker
class ForwardTracker : public ForwardTrackMaker {
  public:
    // Replaces original initialization.  Config file and hitloader
    // will be provided by the maker.
    void initialize( TString geoCache, bool genHistograms ) {
        nEvents = 1; // only process single event

        // Create the forward system, cleaning up any previous instance
        if (FwdSystem::sInstance) {
            delete FwdSystem::sInstance;
        }
        FwdSystem::sInstance = new FwdSystem();

        // initialize the track fitter, cleaning up any previous instance
        if (mTrackFitter) {
            delete mTrackFitter;
        }
        mTrackFitter = new TrackFitter(mConfig, geoCache);
        // Before setup(): setup() builds the FTT chamber planes and takes their
        // origins from StFttDb.
        mTrackFitter->setFttDb( mFttDb );
        mTrackFitter->setup();

        ForwardTrackMaker::initialize( geoCache, genHistograms );
    }

    void finish() {

        writeBlindDiagHistograms();

        if (FwdSystem::sInstance){
            delete FwdSystem::sInstance;
            FwdSystem::sInstance = 0;
        }
        if (mTrackFitter){
            delete mTrackFitter;
            mTrackFitter= 0;
        }
    }
};

//________________________________________________________________________
StFwdTrackMaker::StFwdTrackMaker() : StMaker("fwdTrack"), mEventVertex(0,0,0), mForwardTracker(nullptr), mForwardData(nullptr), mGeoCache(""){
    LOG_DEBUG << "StFwdTrackMaker::StFwdTrackMaker()" << endm;
    mEventVertexCov.ResizeTo(3, 3);
    mEventVertexCov.Zero();
    
    SetAttr("useFtt",1);                 // Default Ftt on
    SetAttr("useFst",1);                 // Default Fst on
    SetAttr("useEpd",1);                 // Default Epd on
    SetAttr("config", "config.xml");     // Default configuration file (user may override before Init())
    SetAttr("fillEvent",1); // fill StEvent

    // Load the default configuration
    configLoaded = false;
    LoadConfiguration();

    // set additional default configuration values
    setOutputFilename( "stfwdtrackmaker_data.root" );
    LOG_DEBUG << "Done with StFwdTrackMaker::StFwdTrackMaker()" << endm;  
};

// Projection bookkeeping (makeStFwdTrack): attempts and failures (sentinel -990 / NaN) per z-plane slot
static const int kNProjSlots = 16;
static long   sProjTried[kNProjSlots]  = {0};
static long   sProjFailed[kNProjSlots] = {0};
static int    sProjDet[kNProjSlots]    = {0};
static float  sProjZ[kNProjSlots]      = {0};

int StFwdTrackMaker::Finish() {
    LOG_INFO << "StFwdTrackMaker projection summary (slot det z : tried failed fraction):" << endm;
    for ( int is = 0; is < kNProjSlots; is++ ) {
        if ( sProjTried[is] == 0 ) continue;
        LOG_INFO << TString::Format( "  PROJ slot %2d det %2d z %6.1f : %7ld %7ld %.4f", is, sProjDet[is], sProjZ[is],
                                     sProjTried[is], sProjFailed[is], (double)sProjFailed[is] / sProjTried[is] ) << endm;
    }
    if ( mSaveCriteriaValues && !mCritHists.empty() ){
        TFile *fcrit = new TFile( "fwdCriteriaValues.root", "recreate" );
        // NOT LOG_INFO: the #define at the top of this file gates that on mDebug,
        // so the dump this mode exists to produce would be invisible by default.
        std::cout << "StFwdTrackMaker criteria-value distributions:" << std::endl;
        for ( std::map<std::string,TH1F*>::iterator it = mCritHists.begin();
              it != mCritHists.end(); ++it ){
            TH1F *h = it->second;
            if ( !h || h->GetEntries() == 0 ) continue;
            // Quantiles of |value|, which is what a one-sided max cut needs.
            double probs[4] = { 0.50, 0.95, 0.99, 0.9999 };
            double qs[4]    = { 0, 0, 0, 0 };
            h->GetQuantiles( 4, qs, probs );
            std::cout << TString::Format(
                "  %-26s n=%9.0f  mean %8.4f  median %8.4f  q95 %8.4f  q99 %8.4f  q99.99 %8.4f  max %8.4f",
                it->first.c_str(), h->GetEntries(), h->GetMean(),
                qs[0], qs[1], qs[2], qs[3],
                h->GetBinLowEdge( h->FindLastBinAbove(0.0) + 1 ) ).Data() << std::endl;
            h->Write();
        }
        fcrit->Close();
        std::cout << "  written to fwdCriteriaValues.root" << std::endl;
    }
    mForwardTracker->finish();
    return kStOk;
}

void StFwdTrackMaker::LoadConfiguration() {
    if (mConfigFile.length() < 5){
        // no config file specified, use default
        // 5 characters is the minimum length for a valid filename since we must have at least .xml
        mFwdConfig.load( defaultConfig, true );
        LOG_DEBUG << "Forward Tracker is using the default config" <<  mConfigFile << endm;
    } else {
        LOG_DEBUG << "Forward Tracker is using config from file : " <<  mConfigFile << endm;
        mFwdConfig.load( mConfigFile );
    }
    configLoaded = true;
}

//________________________________________________________________________
int StFwdTrackMaker::Init() {
    if ( mGeoCache == "" ){
        /// Instantiate and cache the geometry
        GetDataBase("VmcGeometry");

        mGeoCache = GetChainOpt()->GetFileOut();
        if ( mGeoCache=="" )
            mGeoCache = GetChainOpt()->GetFileIn();

        // Strip out @ symbol
        mGeoCache = mGeoCache.ReplaceAll("@","");
        // Strip off the last extention in the mGeoCache
        mGeoCache = mGeoCache( 0, mGeoCache.Last('.') );
        // Append geom.root to the extentionless mGeoCache
        mGeoCache+=".geom.root";
    } else {
        LOG_INFO << "Using cached geometry file: " << mGeoCache << endm;
    }
    
    mForwardTracker = std::shared_ptr<ForwardTracker>(new ForwardTracker( ));
    mForwardTracker->setConfig(mFwdConfig);
    // The chain's StFttDb, registered by StFttDbMaker as AddData(mFttDb,".const").
    // It owns the FTT chamber geometry the tracker builds its planes from; without
    // it the plane build falls back to the TGeo cache and says so.
    //
    // dynamic_cast, not static_cast: the name is a string and a wrong one would
    // otherwise be a silent bad pointer. Same reasoning as
    // StFttClusterPointMaker::Make().
    //
    // The OBJECT exists this early -- StFttDbMaker's constructor does
    // AddData(new StFttDb("fttDb")) -- but its GEOMETRY does not. That arrives in
    // StFttDbMaker::InitRun(), which is why InitRun() below exists.
    StFttDb *fttDb = dynamic_cast<StFttDb*>( GetDataSet("fttDb") );
    if ( !fttDb ) LOG_WARN << "StFwdTrackMaker: no fttDb dataset; the FTT chamber "
                           << "planes will come from the TGeo cache" << endm;
    mForwardTracker->setFttDb( fttDb );

    // Off in production; setSaveCriteriaValues(true) turns it on for tuning.
    // See the setter's comment in the header for why this has to be reachable.
    mForwardTracker->setSaveCriteriaValues(mSaveCriteriaValues);
    if ( mSaveCriteriaValues )
        LOG_WARN << "StFwdTrackMaker: criteria-value saving is ON. This is a tuning "
                 << "mode and costs O(nHits^2) floats per event; do not use it in production." << endm;

    mForwardData = std::shared_ptr<FwdDataSource>(new FwdDataSource());
    mForwardTracker->setData(mForwardData);
    mForwardTracker->initialize( mGeoCache, false );
    // Setup the mFwdHitLoader


    // FST disk z from StFstDb, which owns it. No geometry navigation and no
    // fallback array: diskNominalZ is a constant of the detector, the same three
    // numbers FstmGeoSM.xml carries, and it does not depend on which FST
    // geometry variant happens to be loaded. The per-SENSOR z that a
    // measurement needs is in the GenFit planes, from the survey matrices; this
    // list is the per-disk one the seeding and projection use.
    mFstZ.clear();
    for ( int disk = 1; disk <= kFstNumDisk; disk++ )
        mFstZ.push_back( StFstDb::diskNominalZ( disk ) );

    // geometry should be available from here (mForwardTracker will initialize cache if needed)
    if (gGeoManager) {
        FwdGeomUtils fwdGeoUtils( gGeoManager );
        // PRE-RUN PLACEHOLDER ONLY. StFttDbMaker::InitRun() has not run yet,
        // so the DB geometry is not available here and the best we can do is
        // the TGeo cache, or these literals if even that is missing. InitRun()
        // below replaces both with the z the planes were actually built on.
        //
        // The literals are legacy nominal and are ~16-31 cm from where the
        // chambers really are, so taking them silently is worth a line in the
        // log: without a cache this is what the projections would have used
        // for the whole job before InitRun() existed.
        auto fttZ = fwdGeoUtils.fttZ( {280.904999, 303.704987, 326.605011, 349.404999} );
        mFttZFromGeom.assign( fttZ.begin(), fttZ.end() );
        if ( fwdGeoUtils.fttZ(0) <= 1.0 )
            LOG_WARN << "StFwdTrackMaker::Init: the geometry has no sTGC chambers, so the "
                     << "FTT projection z fall back to the hardcoded nominal "
                     << "(280.9/303.7/326.6/349.4). InitRun() will replace them from the "
                     << "DB-built planes; if you see projections at those values later, "
                     << "InitRun did not run." << endm;
    }
    return kStOK;
};

/**
 * Rebuild the detector planes now that this run's DB geometry is loaded.
 *
 * Init() above runs at chain init, and StMaker calls EVERY maker's Init()
 * before ANY maker's InitRun(). So when TrackFitter::setup() built the planes:
 *
 *   StFstDb's survey matrices did not exist -- mgRotList is created by
 *   StFstDbMaker::InitRun() -> StFstDb::setGeoHMatrices() -- so all 108 FST
 *   sensor planes were built at the origin.
 *
 *   StFttDb still held resetGeometryToHardcoded()'s legacy constants, replaced
 *   only by StFttDbMaker::InitRun() -> loadGeometryFromDb(), so the 16 FTT
 *   chamber planes were pinned to those and the TGeo cross-check compared the
 *   hardcoded table against a cache built from the same nominal numbers --
 *   agreement by construction, and worthless.
 *
 * Rebuilding here fixes both, and because InitRun() is called again on a run
 * change, the planes follow the DB instead of freezing on the first run.
 *
 * This REQUIRES StFttDbMaker and StFstDbMaker to sit ahead of StFwdTrackMaker
 * in the chain, which is how bfc builds it. If they do not, the plane build
 * says so rather than going quiet.
 */
int StFwdTrackMaker::InitRun( int runNumber ) {
    if ( !mForwardTracker ) {
        LOG_ERROR << "StFwdTrackMaker::InitRun: no tracker; Init() did not run" << endm;
        return kStErr;
    }

    // Re-fetch rather than trusting the Init() pointer: the dataset is owned by
    // StFttDbMaker, and re-asking is free.
    StFttDb *fttDb = dynamic_cast<StFttDb*>( GetDataSet("fttDb") );
    if ( !fttDb )
        LOG_WARN << "StFwdTrackMaker::InitRun: no fttDb dataset; the FTT chamber "
                 << "planes come from the TGeo cache for run " << runNumber << endm;
    mForwardTracker->setFttDb( fttDb );

    LOG_INFO << "StFwdTrackMaker::InitRun - run = " << runNumber
             << ", rebuilding the detector planes from the DB geometry" << endm;
    mForwardTracker->initializeRun();

    if ( mUseBeamlineFromDB ) {
        StFcsDb *fcsDb = dynamic_cast<StFcsDb*>(GetDataSet("fcsDb"));
        if ( fcsDb ) {
            mForwardTracker->setBeamline( fcsDb->getBeamlineX(),    fcsDb->getBeamlineY(),
                                          fcsDb->getBeamlineDxDz(), fcsDb->getBeamlineDyDz() );
            LOG_INFO << "DB beamline for run " << runNumber
                     << ": x0=" << fcsDb->getBeamlineX()
                     << " y0=" << fcsDb->getBeamlineY()
                     << " dxdz=" << fcsDb->getBeamlineDxDz()
                     << " dydz=" << fcsDb->getBeamlineDyDz() << endm;
        } else {
            LOG_WARN << "setUseBeamlineFromDB requested but StFcsDb not available in InitRun" << endm;
        }
    }
    // THE PROJECTION SLOTS MUST USE THE PLANES' OWN z. makeStFwdTrack()
    // projects each track to mFttZFromGeom, and Init() could only fill that
    // from the TGeo cache or a hardcoded literal, because StFttDbMaker's
    // InitRun() had not run yet. The planes have just been rebuilt from the
    // database, so anything else here is a second opinion about the same
    // chambers -- and a wrong one: with no cache the literals sit 31.4, 26.2,
    // 21.0 and 16.0 cm from the DB z, with nothing in the log to say so.
    // Taking them from the planes makes the two agree by construction rather
    // than by coincidence.
    const std::vector<double> zFttPlanes = mForwardTracker->fttStationZ();
    if ( zFttPlanes.size() == 4 ) {
        bool zMoved = ( mFttZFromGeom.size() != 4 );
        for ( size_t iZ = 0; !zMoved && iZ < 4; iZ++ )
            if ( fabs( mFttZFromGeom[iZ] - zFttPlanes[iZ] ) > 1e-4 ) zMoved = true;
        if ( zMoved ) {
            LOG_INFO << "StFwdTrackMaker::InitRun: FTT projection z now follow the planes:";
            for ( size_t iZ = 0; iZ < 4; iZ++ )
                LOG_INFO << " station " << iZ << " "
                         << ( mFttZFromGeom.size() == 4 ? mFttZFromGeom[iZ] : 0.0 )
                         << " -> " << zFttPlanes[iZ];
            LOG_INFO << endm;
        }
        mFttZFromGeom.assign( zFttPlanes.begin(), zFttPlanes.end() );
    } else {
        LOG_WARN << "StFwdTrackMaker::InitRun: the FTT planes are not built (expected 4 "
                 << "stations, got " << zFttPlanes.size() << "), so the projection z stay "
                 << "as Init() left them and may not match the planes the fit uses" << endm;
    }

    return StMaker::InitRun( runNumber );
}

EventStats StFwdTrackMaker::GetEventStats() { 
    return mForwardTracker->getEventStats(); 
}

/**
 * Loads the Monte Carlo (MC) tracks from the GEANT simulation data.
 *
 * @param mcTrackMap A reference to the MC track map.
 *
 * @return The number of forward tracks.
 *
 * @throws None.
 */
size_t StFwdTrackMaker::loadMcTracks( FwdDataSource::McTrackMap_t &mcTrackMap ){

    LOG_DEBUG << "Looking for GEANT sim vertex info" << endm;
    St_g2t_vertex *g2t_vertex = (St_g2t_vertex *)GetDataSet("geant/g2t_vertex");

    if ( g2t_vertex != nullptr ) {
        // Set the MC Vertex for track fitting
        g2t_vertex_st *vert = (g2t_vertex_st*)g2t_vertex->At(0);
        TMatrixDSym cov;
        cov.ResizeTo(3, 3);
        cov(0, 0) = 0.001;
        cov(1, 1) = 0.001;
        cov(2, 2) = 0.001;
        mForwardTracker->setEventVertex( TVector3( vert->ge_x[0], vert->ge_x[1], vert->ge_x[2] ), cov );
    }
    // Get geant tracks
    St_g2t_track *g2t_track = (St_g2t_track *)GetDataSet("geant/g2t_track");

    if (!g2t_track)
        return 0;

    LOG_DEBUG << g2t_track->GetNRows() << " mc tracks in geant/g2t_track " << endm;

    for (int irow = 0; irow < g2t_track->GetNRows(); irow++) {
        g2t_track_st *track = (g2t_track_st *)g2t_track->At(irow);

        if (0 == track)
            continue;

        int track_id = track->id;
        TVector3 pp( track->p[0], track->p[1], track->p[2] );
        int q = track->charge;
        // sometimes the track->eta is wrong, pt, phi
        if (!mcTrackMap[track_id] )
            mcTrackMap[track_id] = shared_ptr<McTrack>(new McTrack(pp.Pt(), pp.Eta(), pp.Phi(), q, track->start_vertex_p));

    } // loop on track (irow)

    // now check the Mc tracks against the McEvent filter
    size_t nForwardTracks = 0;
    size_t nForwardTracksNoThreshold = 0;
    for (auto mctm : mcTrackMap ){
        if ( mctm.second == nullptr ) continue;
        if ( mctm.second->mEta > 2.5 && mctm.second->mEta < 4.0 ){
            nForwardTracksNoThreshold++;
            if ( mctm.second->mPt > 0.05  )
                nForwardTracks++;
        }
    } // loop on mcTrackMap
    return nForwardTracks;
} // loadMcTracks

TVector3 StFwdTrackMaker::GetEventPrimaryVertex(){
    if ( mFwdVertexSource != kFwdVertexSourceUnknown ){
        // This includes the case where we have already searched and found nothing
        return mEventVertex;
    }

    mEventVertexCov.ResizeTo(3, 3);
    mEventVertexCov.Zero();
    double sig2 = 1;// default resolution, overwritten if valid vtx found
    mEventVertexCov(0, 0) = sig2; 
    mEventVertexCov(1, 1) = sig2;
    mEventVertexCov(2, 2) = sig2;
    // if something is found it will overwrite this, if not
    // it will indicate that we have searched and found nothing
    mFwdVertexSource = kFwdVertexSourceNone;

    /*****************************************************
     * Add Primary Vertex to the track
     */
    St_g2t_vertex *g2t_vertex = (St_g2t_vertex *)GetDataSet("geant/g2t_vertex");
    LOG_DEBUG << "Searching for Event Vertex from geant/g2t_vertex: " << g2t_vertex << endm;
    if ( g2t_vertex != nullptr ) {
        // Set the MC Vertex for track fitting
        g2t_vertex_st *vert = (g2t_vertex_st*)g2t_vertex->At(0);
        LOG_INFO << "Setting Event Vertex from geant/g2t_vertex[0]: " << vert << endm;
        if ( vert ){
            mEventVertexCov.ResizeTo(3, 3);
            const double sigXY = 0.1; // TODO: read from MC vertex info?
            const double sigZ = 0.1;
            mEventVertexCov(0, 0) = pow(sigXY,2);
            mEventVertexCov(1, 1) = pow(sigXY,2);
            mEventVertexCov(2, 2) = pow(sigZ, 2);
            auto rhc = TVectorD( 3 );
            rhc[0] = vert->ge_x[0];
            rhc[1] = vert->ge_x[1];
            rhc[2] = vert->ge_x[2];
            mEventVertex.SetXYZ( vert->ge_x[0], vert->ge_x[1], vert->ge_x[2] );
            mFwdVertexSource = kFwdVertexSourceMc;
            return mEventVertex;
        }
    }

    // or try the McEvent
    StMcEvent *stMcEvent = static_cast<StMcEvent *>(GetInputDS("StMcEvent"));
    LOG_DEBUG << "Searching for Event Vertex from StMcEvent: " << stMcEvent << endm;
    if (stMcEvent && stMcEvent->primaryVertex() ) {
        StThreeVectorF vertex = stMcEvent->primaryVertex()->position();
        mEventVertex.SetXYZ( vertex.x(), vertex.y(), vertex.z() );
        mFwdVertexSource = kFwdVertexSourceMc;
        LOG_INFO << "FWD Tracking on event with MC Primary Vertex: " << mEventVertex.X() << ", " << mEventVertex.Y() << ", " << mEventVertex.Z() << endm;

        const double sigXY = 0.1; // TODO: read from MC vertex info?
        const double sigZ = 0.1;
        mEventVertexCov(0, 0) = pow(sigXY,2);
        mEventVertexCov(1, 1) = pow(sigXY,2);
        mEventVertexCov(2, 2) = pow(sigZ, 2);
        return mEventVertex;
    }

    StMuDstMaker *mMuDstMaker = (StMuDstMaker *)GetMaker("MuDst");
    if(mMuDstMaker && mMuDstMaker->muDst() && mMuDstMaker->muDst()->numberOfPrimaryVertices() > 0 && mMuDstMaker->muDst()->primaryVertex() ) {
        mEventVertex.SetX(mMuDstMaker->muDst()->primaryVertex()->position().x());
        mEventVertex.SetY(mMuDstMaker->muDst()->primaryVertex()->position().y());
        mEventVertex.SetZ(mMuDstMaker->muDst()->primaryVertex()->position().z());
        mFwdVertexSource = kFwdVertexSourceTpc;
        return mEventVertex;
    } 
    
    
    LOG_DEBUG << "FWD Tracking on event without available Mu Primary Vertex" << endm;
    StEvent *stEvent = static_cast<StEvent *>(GetInputDS("StEvent"));
    if (!stEvent) return mEventVertex; // if we get here and there is no StEvent, we are done
    
    StBTofCollection *btofC = stEvent->btofCollection();
    if (!btofC) {
        LOG_WARN << "Cannot get BTOF collections, Cannot use VPD vertex" << endm;
        return mEventVertex;
    }

    StBTofHeader * btofHeader = btofC->tofHeader();
    if (!btofHeader){
        LOG_WARN << "Cannot get BTOF Header, Cannot use VPD vertex" << endm;
        return mEventVertex;
    }

    if ( btofHeader->vpdVz() && fabs(btofHeader->vpdVz()) < 100 ){
        // default event vertex
        LOG_DEBUG << "FWD Tracking on event using VPD z vertex: (, 0, 0, " << btofHeader->vpdVz() << " )" << endm;
        mFwdVertexSource = kFwdVertexSourceVpd;
        const double sigXY = 1;
        const double sigZ = 6; // approximate resolution of VPD in p+p collisions
        mEventVertexCov(0, 0) = pow(sigXY,2);
        mEventVertexCov(1, 1) = pow(sigXY,2);
        mEventVertexCov(2, 2) = pow(sigZ, 2);
        mEventVertex.SetXYZ( 0, 0, btofHeader->vpdVz() );
        return mEventVertex;
    }
    
    // if we get here we failed to find a valid vtx
    return mEventVertex;
}

//________________________________________________________________________
int StFwdTrackMaker::Make() {
    // return kStOk;
    // START time for measuring tracking
    long long itStart = FwdTrackerUtils::nowNanoSecond();

    StEvent *stEvent = static_cast<StEvent *>(GetInputDS("StEvent"));
    if (!stEvent) return kStOk;

    // TRUTH DUMP for the FTT purity study (TrackFitter:fttGuardDiag).
    // StFttPointMaker never calls StFttPoint::setIdTruth, so FwdHit::_tid is 0
    // for every FTT hit on the StEvent path and an id-based purity measurement
    // is vacuous. Dump the geant crossings instead and settle it by distance:
    // one line per g2t sTGC hit, paired with the fttPurity lines that follow by
    // log order. Costs nothing unless the knob is on.
    static int fwdDiagEvent = 0;
    ++fwdDiagEvent;
    if ( mFwdConfig.get<bool>( "TrackFitter:fttGuardDiag", false ) ) {
        St_g2t_fts_hit *g2tFtt = (St_g2t_fts_hit *)GetDataSet("geant/g2t_stg_hit");
        const int nTruth = g2tFtt ? g2tFtt->GetNRows() : 0;
        LOG_WARN << "fttTruth ev=" << fwdDiagEvent << " n=" << nTruth << endm;
        for ( int i = 0; i < nTruth; i++ ) {
            g2t_fts_hit_st *git = (g2t_fts_hit_st *)g2tFtt->At(i);
            if ( !git ) continue;
            LOG_WARN << "fttTruthHit ev=" << fwdDiagEvent
                     << " tid=" << git->track_p
                     << " vol=" << git->volume_id
                     << " x=" << git->x[0]
                     << " y=" << git->x[1]
                     << " z=" << git->x[2] << endm;
        }
    }

    

    /**********************************************************************/
    // Access forward track and hit maps
    FwdDataSource::McTrackMap_t &mcTrackMap = mForwardData->getMcTracks();
    FwdDataSource::HitMap_t &hitMap         = mForwardData->getFttHits();
    FwdDataSource::HitMap_t &fsiHitMap      = mForwardData->getFstHits();
    FwdDataSource::HitMap_t &epdHitMap      = mForwardData->getEpdHits();

    mFwdHitLoader.setStEvent( stEvent );
    mFwdHitLoader.setMuDstMaker( (StMuDstMaker *)GetMaker("MuDst") );
    mFwdHitLoader.setTables(
        (St_g2t_fts_hit *)GetDataSet("geant/g2t_stg_hit"),
        (St_g2t_fts_hit *)GetDataSet("geant/g2t_fsi_hit"),
        nullptr
    );
    mFcsDb = dynamic_cast<StFcsDb*>(GetDataSet("fcsDb"));
    if ( !mFcsDb ) {
        LOG_WARN << "No FCS DB found, cannot load FCS hits" << endm;
    }

    // The measured beamline, for the beamline constraint and the BLC vertex.
    // StFcsDb reads Calibrations/rhic/vertexSeed; without it the tracker keeps its
    // nominal (0,0) line along z, which is also the MC convention. Set per event
    // because that is where the DB pointer is available; the value changes per run.
    if ( mFcsDb && mUseBeamlineFromDB ) {
        mForwardTracker->setBeamline( mFcsDb->getBeamlineX(),    mFcsDb->getBeamlineY(),
                                      mFcsDb->getBeamlineDxDz(), mFcsDb->getBeamlineDyDz() );
        LOG_DEBUG << "DB beamline: x0=" << mFcsDb->getBeamlineX()
                  << " y0=" << mFcsDb->getBeamlineY()
                  << " dxdz=" << mFcsDb->getBeamlineDxDz()
                  << " dydz=" << mFcsDb->getBeamlineDyDz() << endm;
    }

    /**********************************************************************/
    // get the primary vertex for use with FWD tracking
    mFwdVertexSource = StFwdTrackMaker::kFwdVertexSourceUnknown;
    GetEventPrimaryVertex();
    LOG_DEBUG << "FWD Vertex Source: " << mFwdVertexSource << endm;
    LOG_DEBUG << "Setting FWD event vertex to: " << TString::Format("mEventVertex=(%0.3f+/-%0.3f, %0.3f+/-%0.3f, %0.3f+/-%0.3f)", mEventVertex.X(), sqrt(mEventVertexCov(0, 0)), mEventVertex.Y(), sqrt(mEventVertexCov(1, 1)), mEventVertex.Z(), sqrt(mEventVertexCov(2, 2)) ) << endm;
    mForwardTracker->setEventVertex( mEventVertex, mEventVertexCov );

    
    /**********************************************************************/
    // Load MC tracks
    size_t nForwardTracks = loadMcTracks( mcTrackMap );
    size_t maxForwardTracks = mFwdConfig.get<size_t>( "McEvent.Mult:max", 10000 );
    if ( nForwardTracks > maxForwardTracks ){
        LOG_WARN << "Skipping event with more than " << maxForwardTracks << " forward tracks" << endm;
        return kStOk;
    }
    LOG_DEBUG << "We have " << nForwardTracks << " forward MC tracks" << endm;

    /**********************************************************************/
    // Load sTGC
    LOG_DEBUG << ">>StFwdTrackMaker::loadFttHits" << endm;
    if ( IAttr("useFtt") ) {
        mFwdHitLoader.loadFttHits( mcTrackMap, hitMap );
    }

    /**********************************************************************/
    // Load FST
    if ( IAttr("useFst") ) {
        LOG_DEBUG << ">>StFwdTrackMaker::loadFstHits" << endm;
        int fstCount = mFwdHitLoader.loadFstHits( mcTrackMap, fsiHitMap );
        LOG_DEBUG << "Loaded " << fstCount << " FST hits" << endm;
    }

    /**********************************************************************/
    // Load EPD.  There is no FCS load here and no useFcs attribute: this maker
    // never loads FCS hits -- FCS cluster matching lives in its own maker -- and
    // the attribute had no IAttr() reader anywhere in the tree, so setting it did
    // nothing while reading like a working switch.
    if ( IAttr("useEpd") ) {
        LOG_DEBUG << ">>StFwdTrackMaker::loadEpdHits" << endm;
        int epdCount = mFwdHitLoader.loadEpdHits( mcTrackMap, epdHitMap, mFcsDb );
        LOG_DEBUG << "Loaded " << epdCount << " Epd hits" << endm;
    }

    /**********************************************************************/
    // Print out the MC tracks and their hit counts
    map<int, int> nFstMcTracks;
    map<int, int> nFttMcTracks;
    for ( auto kv : mcTrackMap ){
        if ( kv.second == nullptr ) continue;
        LOG_DEBUG << "MC Track: id=" << kv.first << ", nFTT=" << kv.second->mFttHits.size() << ", nFST=" << kv.second->mFstHits.size() << endm;
        nFstMcTracks[ kv.second->mFstHits.size() ]++;
        nFttMcTracks[ kv.second->mFttHits.size() ]++;
    }
    int idealNumberOfSeeds = (nFstMcTracks[3]);
    if (!mcTrackMap.empty()) {
        // Only print this if we have MC tracks
        LOG_INFO << "There are: " << Form( "%d with 0 FST, %d with 1 FST, %d with 2 FST, %d with 3 FST", nFstMcTracks[0], nFstMcTracks[1], nFstMcTracks[2], nFstMcTracks[3] ) << endm;
        LOG_INFO << "There are: " << Form( "%d with 0 FTT, %d with 1 FTT, %d with 2 FTT, %d with 3 FTT, %d with 4 FTT, %d with 5 FTT, %d with 6 FTT, %d with 7 FTT, %d with 8 FTT", nFttMcTracks[0], nFttMcTracks[1], nFttMcTracks[2], nFttMcTracks[3], nFttMcTracks[4], nFttMcTracks[5], nFttMcTracks[6], nFttMcTracks[7], nFttMcTracks[8] ) << endm;
        LOG_INFO << "There are " << Form( "%d McTracks with > 2 FST hits (#of possible seeds)", idealNumberOfSeeds  ) << endm;
    }

    /**********************************************************************/
    // Run Track finding + fitting
    LOG_DEBUG << ">>START Event Forward Tracking" << endm;
    LOG_INFO << "\tFinding FWD Track Seeds" << endm;
    mForwardTracker->findTrackSeeds();

    // Harvest criteria values HERE: CriteriaKeeper is reloaded per iteration and
    // the next event's cleanup() drops them, so this is the only point they exist.
    if ( mSaveCriteriaValues ){
        static const char *critNames[] = { "Crit2_DeltaPhi", "Crit2_DeltaRho",
                                           "Crit2_RZRatio", "Crit2_StraightTrackRatio",
                                           "Crit3_3DAngle", "Crit3_2DAngle",
                                           "Crit3_ChangeRZRatio", "Crit3_PT" };
        for ( unsigned int ic = 0; ic < sizeof(critNames)/sizeof(critNames[0]); ic++ ){
            std::string cn = critNames[ic];
            std::vector<float> vals = mForwardTracker->getCriteriaValues( cn );
            if ( vals.empty() ) continue;   // criterion not active in this config
            // CriteriaKeeper tags each tested pair with the MC track id when BOTH
            // hits carry the same non-zero idTruth, and -1 otherwise.  That split
            // is the whole measurement: a max cut has to keep the "true" curve and
            // is only useful insofar as it rejects the "all" one.
            std::vector<int> tids = mForwardTracker->getCriteriaTrackIds( cn );
            for ( int pass = 0; pass < 2; pass++ ){
                std::string key = cn + ( pass == 0 ? "_all" : "_true" );
                if ( mCritHists.find(key) == mCritHists.end() ){
                    // Wide and fine: the point is to see where the tail really
                    // ends, so do not pre-judge the range with the current cut.
                    mCritHists[key] = new TH1F( ("hCrit_"+key).c_str(),
                                                (key+";value;pairs tested").c_str(),
                                                4000, -200, 200 );
                    mCritHists[key]->SetDirectory(0);
                }
                for ( size_t iv = 0; iv < vals.size(); iv++ ){
                    if ( pass == 1 ){
                        if ( iv >= tids.size() || tids[iv] <= 0 ) continue;
                    }
                    mCritHists[key]->Fill( vals[iv] );
                }
            }
        }
    }

    
    // Report the results of the seed finding, in the future we could provide more info about #hits etc.
    LOG_INFO << "<<Fwd Tracking Found : " << mForwardTracker -> getTrackSeeds().size() << " Track Seeds from " << fsiHitMap.size() << " FST hits and " << hitMap.size() << " sTGC hits"  << endm;
    if ( idealNumberOfSeeds > 0 ){
        float seedFindingEff = ( mForwardTracker -> getTrackSeeds().size() + 1e-5 ) / ( idealNumberOfSeeds + 1e-5 );
        LOG_INFO << "    (vs. " << idealNumberOfSeeds << " McTracks with FST>2, eff = " << seedFindingEff << ")" << endm;
    } 
    /**********************************************************************/
    
    /**********************************************************************/
    // ECAL clusters for the FCS-constrained track type, which is off by default.
    // Positions come from StFcsDb so that the tracker never sees column/row.
    {
        std::vector<ForwardTrackMaker::FcsCluster> fcsClusters;
        StFcsCollection* fcsColl = stEvent->fcsCollection();
        if (fcsColl && mFcsDb) {
            for (int det = 0; det <= 1; det++) {  // ECAL north = 0, south = 1
                StSPtrVecFcsCluster& cls = fcsColl->clusters(det);
                for (size_t ic = 0; ic < cls.size(); ic++) {
                    StFcsCluster* clu = cls[ic];
                    if (!clu || clu->energy() <= 0) continue;
                    StThreeVectorD xyz = mFcsDb->getStarXYZfromColumnRow(det, clu->x(), clu->y());
                    ForwardTrackMaker::FcsCluster fc;
                    fc.x = xyz.x(); fc.y = xyz.y(); fc.z = xyz.z();
                    fc.e = clu->energy(); fc.det = det;
                    fcsClusters.push_back(fc);
                }
            }
        }
        LOG_DEBUG << "Loaded " << fcsClusters.size() << " ECAL clusters for FCS-constrained fitting" << endm;
        mForwardTracker->setFcsClusters(fcsClusters);
    }
    /**********************************************************************/

    /**********************************************************************/
    // Run Track fitting on the seeds we found
    LOG_INFO << "\tFitting FWD Track Seeds" << endm;
    mForwardTracker->doTrackFitting( mForwardTracker->getTrackSeeds() );
    LOG_INFO << "<<Fwd Tracking Fit :" << mForwardTracker -> getTrackResults().size() << " GenFit Tracks" << endm;
    LOG_DEBUG << "<<FINISH Event Forward Tracking" << endm;
    /**********************************************************************/


    LOG_DEBUG << "Forward tracking on this event took " << (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6 << " ms" << endm;
    if ( IAttr("fillEvent") ) {
        if (!stEvent) {
            LOG_WARN << "No StEvent found. Forward tracks will not be saved" << endm;
            return kStWarn;
        }
        FillEvent();
    } // IAttr FillEvent

    return kStOK;
} // Make

/**
 * Creates a StFwdTrack object from a GenfitTrackResult.
 *
 * @param gtr The GenfitTrackResult object containing the track information.
 * @param indexTrack The index of the track.
 *
 * @return A pointer to the created StFwdTrack object, or nullptr if the GenfitTrackResult is nullptr.
 *
 * @throws None.
 */
StFwdTrack * StFwdTrackMaker::makeStFwdTrack( GenfitTrackResult &gtr, size_t indexTrack ){
    LOG_DEBUG << "StFwdTrackMaker::makeStFwdTrack()" << endm;
    StFwdTrack *fwdTrack = new StFwdTrack( );
    TVector3 p = gtr.mMomentum;

    /*******************************************************************************/
    // store the seed points for the track
    int nSeedPoints = 0;
    float cov[9]; // reused covariance matrix for seed points
    for ( auto s : gtr.mSeed ){
        FwdHit * fh = static_cast<FwdHit*>( s );
        if (!fh) continue;
        cov[0] = fh->_covmat(0,0); cov[3] = fh->_covmat(1,0); cov[6] = fh->_covmat(2,0);
        cov[1] = fh->_covmat(0,1); cov[4] = fh->_covmat(1,1); cov[7] = fh->_covmat(2,1);
        cov[2] = fh->_covmat(0,2); cov[5] = fh->_covmat(1,2); cov[8] = fh->_covmat(2,2);

        StFwdTrackSeedPoint p(
            StThreeVectorD( fh->getX(), fh->getY(), fh->getZ() ),
            fh->_detid * 10 + fh->getSector(), // 10 * detid + sector
            fh->getTrackId(),
            cov
        );
        if ( fh->isFst() )
            fwdTrack->mFSTPoints.push_back( p );
        else if ( fh->isFtt() )
            fwdTrack->mFTTPoints.push_back( p );

        nSeedPoints++;
    }

    // set total number of seed points
    fwdTrack->setNumberOfSeedPoints( nSeedPoints ); 
    int idt = 0;
    double qual = 0;
    idt = MCTruthUtils::dominantContribution(gtr.mSeed, qual);
    fwdTrack->setMc( idt, qual*100 ); // QAtruth stored as UChar_t
    LOG_DEBUG << "Dominant contribution: " << idt << " with quality " << qual << endm;


    // for seed only, we save the seed charge and momentum computed from the seed points
    fwdTrack->setCharge( gtr.mCharge );
    fwdTrack->setPrimaryMomentum( StThreeVectorD( gtr.mMomentum.X(), gtr.mMomentum.Y(), gtr.mMomentum.Z() ) );
    fwdTrack->setVtxIndexAndTrackType( gtr.mVertexIndex, gtr.mTrackType ); // BBB: replaced setVtxIndex(0/UCHAR_MAX); now stores trackType (incl. kBLCVertexConstrained=4) via pack5and3
    fwdTrack->setGlobalTrackIndex( gtr.mGlobalTrackIndex);

    // Fit failed beyond use
    if ( !gtr.mIsFitConvergedPartially|| gtr.mNumFitPoints == 0 ){
        // if num points == 0 then calling PVal seg faults :/
        fwdTrack->setDidFitConverge( false );
        fwdTrack->setDidFitConvergeFully( false );
        fwdTrack->setNumberOfFailedPoints( 99 );
        fwdTrack->setNumberOfFitPoints( 0 );
        fwdTrack->setChi2( 0 );
        fwdTrack->setNDF( 0 );
        fwdTrack->setPval( 0 );

        fwdTrack->setNumberOfFitPoints( 1 ); // setting this to 1 so that the charge is still saved as charge * n
        
        gtr.Clear();
        return fwdTrack;
    }
    // Fill fit quality info
    fwdTrack->setDidFitConverge( gtr.mIsFitConverged );
    fwdTrack->setDidFitConvergeFully( gtr.mIsFitConvergedFully );
    fwdTrack->setNumberOfFailedPoints( gtr.mNFailedPoints );

    fwdTrack->setNumberOfFitPoints( gtr.mNumFitPoints );
    fwdTrack->setChi2( gtr.mChi2 );
    fwdTrack->setNDF( gtr.mNdf );
    fwdTrack->setPval( gtr.mPval );

    // DCA and fitted momentum
    fwdTrack->setDCA( gtr.mDCA.X(), gtr.mDCA.Y(), gtr.mDCA.Z() );
    fwdTrack->setPrimaryMomentum( StThreeVectorD( gtr.mMomentum.X(), gtr.mMomentum.Y(), gtr.mMomentum.Z() ) );

    /*******************************************************************************/
    // if the track did not converged, do not try to project it
    if ( !gtr.mIsFitConvergedFully ){
        gtr.Clear();
        LOG_DEBUG << "Genfit track did not converge fully, skipping projections" << endm;

        return fwdTrack;
    }

    /*******************************************************************************/
    // compute projections to z-planes of various detectors
    // TODO: update FCS to use correct z + angle
    // A VECTOR, NOT A MAP. This was a std::map<int,float> keyed on the
    // detector id, and the FST and FTT each want SEVERAL z under one id -- so
    // brace-initialising it silently discarded all but the first of each.
    // Measured: 11 entries written, 6 survive, keeping FST disk 1 and FTT
    // station 1 and dropping the other two disks and three stations. Nothing
    // reported it; the projections simply were not there.
    std::vector< std::pair<int, float> > detectorZPlanes;
    detectorZPlanes.push_back( std::make_pair( kTpcId, 0.0f ) );
    for ( size_t iFstZ = 0; iFstZ < mFstZ.size() && iFstZ < 3; iFstZ++ )
        detectorZPlanes.push_back( std::make_pair( kFstId, (float)mFstZ[iFstZ] ) );
    for ( size_t iFttZ = 0; iFttZ < mFttZFromGeom.size() && iFttZ < 4; iFttZ++ )
        detectorZPlanes.push_back( std::make_pair( kFttId, (float)mFttZFromGeom[iFttZ] ) );
    detectorZPlanes.push_back( std::make_pair( kFcsPresId, 375.0f ) );
    detectorZPlanes.push_back( std::make_pair( kFcsWcalId, 715.0f ) );
    detectorZPlanes.push_back( std::make_pair( kFcsHcalId, 807.0f ) );

    size_t zIndex = 0;
    TVector3 mom(0, 0, 0);
    TVector3 tv3(0, 0, 0);
    for ( auto zp : detectorZPlanes ){
        int detIndex = zp.first;
        float z = zp.second;
        tv3.SetXYZ(0, 0, 0);
        std::fill(std::begin(cov), std::end(cov), 0.0f);
        LOG_DEBUG << "Projecting to: " << detIndex << " at z=" << z << endm;
        if ( detIndex != kFcsHcalId && detIndex != kFcsWcalId ){
            float detpos[3] = {0,0,z};
            float detnorm[3] = {0,0,1};
            tv3 = ObjExporter::trackPosition( gtr.mTrack.get(), detpos, detnorm, cov, mom );
        } else {
            // use a straight line projection to HCAL since GenFit cannot handle long projections
            int det=0;
            if( detIndex==kFcsWcalId ){
                det = 0;   // North side for negative px
                // South side for positive px, since px==0 does not hit detector choose south side for that case
                if( p[2]>=0 && p[0]>=0 ){ det=1; }
                if( p[2]<0  && p[0]<0  ){ det=1; }
            }
            //Since detIndex cannot be both don't need "else if"
            if( detIndex==kFcsHcalId ){
                det = 2;  // North side for negative px
                // South side for positive px, since px==0 does not hit detector choose south side for that case
                if( p[2]>=0 && p[0]>=0 ){ det=3; }
                if( p[2]<0  && p[0]<0  ){ det=3; }
            }
            if (!mFcsDb) {
                LOG_ERROR << "FCS database not initialized, cannot project to FCS" << endm;
                continue;
            }
            // Project to SHOWER MAX, not to the front face.  An FCS cluster's
            // position is reported at shower max -- getStarXYZfromColumnRow()
            // defaults to FcsZ = getShowerMaxZ() -- so comparing it against a
            // track projected to the front face compares two different planes,
            // ~15 cm apart in z.  That z mismatch shows up as a slope in
            // (FcsX, dx = FcsX - trkX) rather than as a constant offset, because
            // the lever arm grows with |x|.
            //
            // getDetectorOffset() applies the depth along the detector normal
            // itself, including the North/South angle sign, so the tilt is
            // handled in the one place that owns the FCS geometry constants.
            float shwDepth = mFcsDb->getShowerMaxZ(det);
            StThreeVectorD xyzoff = mFcsDb->getDetectorOffset(det, shwDepth);
            StThreeVectorD planenormal = mFcsDb->getNormal(det);
            // DB position table not populated (e.g. in simulation) — fall back to hardcoded geometry
            if ( std::abs(xyzoff.z()) < 1.0 ) {
                //AAA: hardcoded fallback also needs showermax offset
                double shwZ_cos = shwDepth * cos(mFcsDb->getDetectorAngle(det)*M_PI/180.0);
                double shwZ_sin = shwDepth * sin(mFcsDb->getDetectorAngle(det)*M_PI/180.0);
                static const double ecalX[2] = { -17.399, 17.399 }; // North, South
                static const double hcalX[2] = { -21.285, 21.285 };
                int side = det % 2;
                double signAngle = (det%2==0) ? -1.0 : 1.0; // North negative, South positive
                if ( detIndex == kFcsWcalId )
                    xyzoff = StThreeVectorD( ecalX[side] + signAngle*shwZ_sin, -5.26, 710.16 + shwZ_cos );
                else
                    xyzoff = StThreeVectorD( hcalX[side] + signAngle*shwZ_sin,  1.80, 782.63 + shwZ_cos );
                LOG_WARN << "FCS getDetectorOffset returned near-zero for det=" << det
                         << ", using hardcoded geometry+showermax: " << xyzoff << endm;
            }
            float xyz0[3] = { 0, 0, 575.0 };
            float xyz1[3] = { 0, 0, 625.0 };
            float xyzdet[3] = { (float)xyzoff.x(), (float)xyzoff.y(), (float)xyzoff.z() };
            float detnorm[3] = { (float)planenormal.x(), (float)planenormal.y(), (float)planenormal.z() };
            LOG_DEBUG << "Projecting to: " << detIndex << endm;
            tv3 = ObjExporter::projectAsStraightLine( gtr.mTrack.get(), xyz0, xyz1, xyzdet, detnorm, cov, mom );
        }
        if ( zIndex < (size_t)kNProjSlots ) {
            sProjTried[zIndex]++;
            if ( !(tv3.Z() > -900.) ) sProjFailed[zIndex]++;   // sentinel or NaN
            sProjDet[zIndex] = detIndex; sProjZ[zIndex] = z;
        }
        fwdTrack->mProjections.push_back( StFwdTrackProjection( detIndex, StThreeVectorF( tv3.X(), tv3.Y(), tv3.Z() ), StThreeVectorF( mom.X(), mom.Y(), mom.Z() ), cov) );
        // LOG_INFO << "Projection added for " << detIndex << " at z=" << z << endm;
        zIndex++;
    }
    /*******************************************************************************/

    /*******************************************************************************/
    // clear the GenfitTrackResult
    gtr.Clear();

    // return the StFwdTrack we made
    return fwdTrack;
}

void StFwdTrackMaker::FillEvent() {
    StEvent *stEvent = static_cast<StEvent *>(GetInputDS("StEvent"));
    if (!stEvent)
        return;
    StFwdTrackCollection * ftc = stEvent->fwdTrackCollection();
    if ( !ftc ){
        LOG_INFO << "Creating the StFwdTrackCollection" << endm;
        ftc = new StFwdTrackCollection();
        stEvent->setFwdTrackCollection( ftc );
    } else {
        ftc->Clear();
    }

    // A track's vertex index points into StEvent's primary vertex collection, and
    // the forward vertices below are APPENDED to whatever that collection already
    // holds -- the TPC vertices, in an afterburner chain. The tracker cannot know
    // that offset, so it stores a position within its own vertex list and the
    // translation happens here. Three types carry a real index: the two
    // vertex-constrained ones, plus kFCSConstrained, which is built from a
    // kBLCVertexConstrained track and has its DCA taken against that same BLC
    // vertex -- so it must point at the same StEvent vertex, not at index 0.
    // kGlobal, kBeamlineConstrained and kPrimaryVertexConstrained use 0 by
    // convention and must not be shifted.
    const size_t nFwdVertices   = mForwardTracker->getVertices().size();
    const size_t vtxIndexOffset = stEvent->numberOfPrimaryVertices();
    const size_t blcVtxIndex    = vtxIndexOffset + nFwdVertices;

    size_t indexTrack = 0;
    for ( auto gtr : mForwardTracker->getTrackResults() ) {
            LOG_DEBUG << "Processing GenfitTrackResult(type=" << gtr.mTrackType << "): " << indexTrack << " mIsFitConverged=" << gtr.mIsFitConverged << ", mIsFitConvergedPartially=" << gtr.mIsFitConvergedPartially << ", mNumFitPoints=" << gtr.mNumFitPoints << endm;
            StFwdTrack* fwdTrack = makeStFwdTrack( gtr, indexTrack );
            indexTrack++;
            if (nullptr == fwdTrack)
                continue;

            // StFwdTrack packs the vertex index into 5 bits and masks silently, so
            // anything past 31 would come back as a different, valid-looking vertex.
            size_t stEventVtxIndex = fwdTrack->vertexIndex();
            if ( gtr.mTrackType == StFwdTrack::kForwardVertexConstrained )
                stEventVtxIndex = vtxIndexOffset + gtr.mVertexIndex;
            else if ( gtr.mTrackType == StFwdTrack::kBLCVertexConstrained ||
                      gtr.mTrackType == StFwdTrack::kFCSConstrained )
                stEventVtxIndex = blcVtxIndex;

            if ( stEventVtxIndex > 31 ) {
                LOG_WARN << "FillEvent: vertex index " << stEventVtxIndex
                         << " does not fit the 5-bit field on StFwdTrack (track type "
                         << (int)gtr.mTrackType << "), storing 31" << endm;
                stEventVtxIndex = 31;
            }
            fwdTrack->setVtxIndex( (UChar_t)stEventVtxIndex );

            ftc->addTrack( fwdTrack );
    }

    LOG_INFO << "StFwdTrackCollection has " << ftc->numberOfTracks() << " tracks now" << endm;


    // get the vertices from the forward tracker
    // and add them to the StEvent as Primary vertices
    auto fwdVertices = mForwardTracker->getVertices();
    for ( auto vert : fwdVertices ){
        StPrimaryVertex *pv = new StPrimaryVertex();
        pv->setPosition( StThreeVectorF( vert->getPos().X(), vert->getPos().Y(), vert->getPos().Z() ) );
        // StVertex wants six packed as (xx, xy, yy, xz, yz, zz); GetMatrixArray()
        // on a 3x3 hands over nine in row-major order, whose first six are
        // (xx, xy, xz, yx, yy, yz) -- a different packing.
        const TMatrixDSym &vertCov = vert->getCov();
        const double pvCov[6] = { vertCov(0,0), vertCov(0,1), vertCov(1,1),
                                  vertCov(0,2), vertCov(1,2), vertCov(2,2) };
        pv->setCovariantMatrix( pvCov );
        pv->setChiSquared( vert->getChi2() );
        pv->setNumTracksUsedInFinder( vert->getNTracks() );
        pv->setFwdVertex();
        stEvent->addPrimaryVertex( pv );
    }

    // The beam-line-constrained vertex, appended after the forward ones so that it
    // lands on blcVtxIndex, which the kBLCVertexConstrained tracks above point at.
    // Without this, StPicoDstMaker's isBLCVertex() loop never matches and the
    // picoDst BLC vertex fields stay empty however well the vertex was measured.
    if ( mForwardTracker->getBLCVtxNTracks() > 0 ) {
        StPrimaryVertex *blcPv = new StPrimaryVertex();
        const TVector3 blcPos = mForwardTracker->getBLCVtxPos();
        blcPv->setPosition( StThreeVectorF( blcPos.X(), blcPos.Y(), blcPos.Z() ) );
        // Only sigma_z is measured; x and y come from the beamline, so the
        // transverse terms carry the beamline width rather than a fitted error.
        // StVertex packs its six as (xx, xy, yy, xz, yz, zz) -- see
        // StVertex::covariantMatrix(), and positionError() reads [0], [2], [5].
        const double blcSigmaZ  = mForwardTracker->getBLCVtxSigmaZ();
        const double blcSigmaXY = 0.1;   // cm
        const double blcCov[6]  = { blcSigmaXY * blcSigmaXY, 0.0,
                                    blcSigmaXY * blcSigmaXY, 0.0, 0.0,
                                    blcSigmaZ * blcSigmaZ };
        blcPv->setCovariantMatrix( blcCov );
        blcPv->setNumTracksUsedInFinder( mForwardTracker->getBLCVtxNTracks() );
        blcPv->setBLCVertex();
        stEvent->addPrimaryVertex( blcPv );
        LOG_INFO << "Added BLC vertex at z=" << blcPos.Z() << " sigmaZ=" << blcSigmaZ
                 << " nTracks=" << mForwardTracker->getBLCVtxNTracks()
                 << " as StEvent primary vertex " << blcVtxIndex << endm;
    }


    // Pico Dst requires a primary vertex,
    // if we have a PicoDst maker in the chain, we need to add a primary vertex
    // when one does not exist to get a "FWD" picoDst
    // auto mk = GetMaker("PicoDst");
    // LOG_INFO << "stEvent->numberOfPrimaryVertices() = " << stEvent->numberOfPrimaryVertices() << endm;
    // if ( mk && stEvent->numberOfPrimaryVertices() == 0 ){
    //     LOG_INFO << "Adding a primary vertex to StEvent since PicoDst maker was found in chain, but no vertices found" << endm;
    //     stEvent->addPrimaryVertex( new StPrimaryVertex() );
    //     LOG_INFO << "StPrimaryVertex::numberOfPrimaryVertices = " << stEvent->numberOfPrimaryVertices() << endm;
    // }



    LOG_INFO << "StFwdTrackCollection has " << ftc->numberOfTracks() << " tracks now" << endm;
}




//________________________________________________________________________
void StFwdTrackMaker::Clear(const Option_t *opts) {
    LOG_DEBUG << "StFwdTrackMaker::Clear" << endm;
    mForwardData->clear();
    mFwdHitLoader.clear();
    mForwardTracker->Clear();
}


std::string StFwdTrackMaker::defaultConfig = R"(
<?xml version="1.0" encoding="UTF-8"?>
<config>
    <TrackFinder nIterations="1">
        <Iteration nPhiSlices="1" > <!-- Options for first iteration -->
            <SegmentBuilder>
                <!-- <Criteria name="Crit2_RZRatio" min="0" max="1.20" /> -->
                <!-- <Criteria name="Crit2_DeltaRho" min="-50" max="50.9"/> -->
                <!-- Fix (Issue #22): require adjacent-disk r-strip change to be physical.
                     deltaRho = rhoParent - rhoChild (parent=outer disk, child=inner).
                     Same strip (s,s): deltaRho~0; adjacent strip (s,s+1): deltaRho~2.875 cm.
                     Rejects looping/backward hits (deltaRho < -0.3) and multi-strip jumps
                     (deltaRho > 3.1). 0.3 cm buffer for floating-point + disk misalignment.
                     Recommended by Barak Schmookler 2026-06-22. -->
                <Criteria name="Crit2_DeltaRho" min="-0.3" max="3.1" />
                <Criteria name="Crit2_DeltaPhi" min="0" max="2.0" />
                <!-- <Criteria name="Crit2_StraightTrackRatio" min="0.01" max="5.85"/> -->
            </SegmentBuilder>

            <ThreeHitSegments>
                <!-- Fix (Issue #22): Crit3_3DAngle/Crit3_2DAngle parameters are in
                     DEGREES, not radians. max="1" means 1 degree, not 1 radian. For a
                     seed with r-segments (s,s,s+1) -- one r-strip change between
                     adjacent disks, geometrically expected at eta~2.5-3 -- the 3D kink
                     angle is ~21 deg and the 2D angle is ~90 deg, both far above the 1
                     deg cut, so every valid seed with any r-strip change was rejected.
                     Removed both; replaced by Crit2_DeltaRho above.
                     [Barak Schmookler 2026-06-22] -->
                <!-- <Criteria name="Crit3_3DAngle" min="0" max="1" /> -->
                <!-- <Criteria name="Crit3_PT" min="0" max="100" /> -->
				<!-- <Criteria name="Crit3_ChangeRZRatio" min="0.8" max="1.21" /> -->
                <!-- <Criteria name="Crit3_2DAngle" min="0" max="1" /> -->
            </ThreeHitSegments>

        </Iteration>

        <Connector distance="1"/>

        <SubsetNN active="true" min-hits-on-track="3" >
            <!-- <InitialTemp>2.1</InitialTemp> -->
            <!-- <InfTemp>0.1</InfTemp> -->
            <Omega>0.99</Omega>
            <StableThreshold>0.001</StableThreshold>
        </SubsetNN>

        <HitRemover active="false" />
    </TrackFinder>
</config>
)";


const std::vector<Seed_t> &StFwdTrackMaker::getTrackSeeds() const{
    return mForwardTracker->getTrackSeeds();
}

const std::vector<GenfitTrackResult> &StFwdTrackMaker::getFitResults()const{
    return mForwardTracker->getTrackResults();
}

std::shared_ptr<ForwardTrackMaker> StFwdTrackMaker::GetForwardTrackerBase(){
    return mForwardTracker; // implicit upcast: ForwardTracker publicly extends ForwardTrackMaker
}
