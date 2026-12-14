#ifndef TRACK_FITTER_H
#define TRACK_FITTER_H

#include "GenFit/ConstField.h"
#include "GenFit/EventDisplay.h"
#include "GenFit/Exception.h"
#include "GenFit/FieldManager.h"
#include "GenFit/KalmanFitStatus.h"
#include "GenFit/GblFitter.h"
#include "GenFit/ProlateSpacepointMeasurement.h"

#include "TDatabasePDG.h"
#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMedium.h"
#include "TGeoVolume.h"
#include "TMath.h"
#include "TRandom.h"
#include "TRandom3.h"
#include "TVector3.h"

#include <vector>
#include <memory>
#include <cmath>
#include "malloc.h"

#include "StFwdTrackMaker/Common.h"

#include "StFwdTrackMaker/include/Tracker/FwdHit.h"
#include "StFwdTrackMaker/include/Tracker/STARField.h"
#include "StFwdTrackMaker/include/Tracker/FwdGeomUtils.h"
#include "StFttDbMaker/StFttDb.h"   // FTT chamber planes come from the DB, not the geometry
#include "StFstDbMaker/StFstDb.h"   // FST sensor planes come from the DB, not the geometry

#include "StarGenerator/UTIL/StarRandom.h"
#include "FitterUtils.h"

#include "StMemStat.h"

/* Class for interfacing with GenFit for fitting tracks 
 *
 */
class TrackFitter {
// Accessors and options
  public:
    std::shared_ptr<genfit::Track> getTrack() { return mFitTrack; }
    int getCurrentSeedCharge() const { return mCurrentSeedCharge; }
    TVector3 getCurrentSeedMomentum() const { return mCurrentSeedMomentum; }
    TVector3 getCurrentSeedPosition() const { return mCurrentSeedPosition; }

    // this is used rarely for debugging purposes, especially to check/compare plane misalignment
    // Was "static constexpr bool kUseSpacePoints = true". Made runtime so the
    // space-point and planar arms can be compared from ONE build, which is the
    // only way an A/B is honest. Default unchanged (true = space points).
    //   fwdTrack->setConfigKeyValue("TrackFitter:useSpacePoints", 0);
    //
    // SETTING IT TO 0 IS NOT USEFUL YET, and that is a property of the FTT
    // planes rather than of this flag. createAllFttPlanes() builds 32 planes
    // from the two gas layers of each pentagon, and nothing sets
    // FwdHit::_genfit_plane_index on an FTT hit, so in planar mode every FTT
    // hit takes mFttPlanes[0] -- station 1, quadrant A, up to 52 cm away in z.
    // A PlanarMeasurement keeps only the in-plane components, so it cannot
    // notice: the hit moves instead of the fit failing. One plane per CHAMBER,
    // indexed by StFttDb::surveyRow(), is what makes planar mode mean anything,
    // and it arrives with the StFttDb chamber geometry. Until then this flag is
    // for reading the planar path, not for measuring with it.
    bool mUseSpacePoints = true;
    static constexpr int kVerbose = 0; // verbosity level for debugging

    void clear(){
        LOG_DEBUG << "TrackFitter::clear() called" << endm;
        mFitTrack.reset();
        for (auto &track : mFitTracks) {
            if (track) {
                track->Clear();
                track.reset();
            }
        }
        mFitTracks.clear();
    }

  public:

    /**
     * @brief Construct a new Track Fitter object
     *
     * @param _mConfig : Config object
     * @param geoCache : Geometry cache filename
     */
    TrackFitter(FwdTrackerConfig _mConfig, TString geoCache) : mConfig(_mConfig), mGeoCache(geoCache), mFitTrack(nullptr) {}

    /**
     * @brief Setup the tracker object
     * Load geometry
     * Setup Material Effects
     * Setup the magnetic field
     * Setup the fitter
     * Setup the fit planes
     */
    void setup() {

        // Setup the Geometry used by GENFIT
        mUseSpacePoints = mConfig.get<bool>( "TrackFitter:useSpacePoints", true );
        LOG_INFO << "TrackFitter measurement mode: "
                 << ( mUseSpacePoints ? "SPACE POINTS" : "PLANAR" )
                 << " (TrackFitter:useSpacePoints)" << endm;

        setupGeometry();
        // Set up the material interface and set material effects on/off from the config
        genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());

        // Set Material Stepper debug level
        genfit::MaterialEffects::getInstance()->setDebugLvl( mConfig.get<int>("TrackFitter.MaterialEffects:DebugLvl", 0) );

        genfit::MaterialEffects::getInstance()->setEnergyLossBetheBloch( mConfig.get<int>("TrackFitter.MaterialEffects.EnergyLossBetheBloch", true) );
        genfit::MaterialEffects::getInstance()->setNoiseBetheBloch( mConfig.get<int>("TrackFitter.MaterialEffects.NoiseBetheBloch", true) );
        genfit::MaterialEffects::getInstance()->setNoiseCoulomb( mConfig.get<int>("TrackFitter.MaterialEffects.NoiseCoulomb", true) );
        genfit::MaterialEffects::getInstance()->setEnergyLossBrems( mConfig.get<int>("TrackFitter.MaterialEffects.EnergyLossBrems", true) );
        genfit::MaterialEffects::getInstance()->setNoiseBrems( mConfig.get<int>("TrackFitter.MaterialEffects.NoiseBrems", true) );
        genfit::MaterialEffects::getInstance()->ignoreBoundariesBetweenEqualMaterials( mConfig.get<int>("TrackFitter.MaterialEffects.ignoreBoundariesBetweenEqualMaterials", true) );

        // do this last to override
        genfit::MaterialEffects::getInstance()->setNoEffects( !mConfig.get<bool>("TrackFitter:MaterialEffects", false)); // negated, true means defaul is all effects on (noEffects off)
        if (!mConfig.get<bool>("TrackFitter:MaterialEffects", false)){
            LOG_INFO << "Turning OFF GenFit Material Effects in stepper" << endm;
        }

        // Determine which Magnetic field to use
        // Either constant field or real field from StarFieldAdaptor
        if (mConfig.get<bool>("TrackFitter:constB", false)) {
            mBField = std::unique_ptr<genfit::AbsBField>(new genfit::ConstField(0., 0., 5.0)); // 0.5 T Bz
            LOG_INFO << "StFwdTrackMaker: Tracking with constant magnetic field" << endm;
        } else if (mConfig.get<bool>("TrackFitter:zeroB", false)) {
            mBField = std::unique_ptr<genfit::AbsBField>(new genfit::ConstField(0., 0., 0.)); // ZERO FIELD
            LOG_INFO << "StFwdTrackMaker: Tracking with ZERO magnetic field" << endm;
        } else {
            // The FST-box shortcut and the far-z cutoff are both options now; see
            // STARField.h. Defaults keep the previous behaviour apart from the sign.
            const bool   fstConstBz = mConfig.get<bool>("TrackFitter:fieldFstConstBz", true);
            const double zMaxField  = mConfig.get<double>("TrackFitter:fieldZMax", 450.);
            mBField = std::unique_ptr<genfit::AbsBField>(new StarFieldAdaptor(fstConstBz, zMaxField));
            LOG_INFO << "StFwdTrackMaker: Tracking with StarFieldAdapter" << endm;
        }
        // we must have one of the two available fields at this point
        // note, the pointer is still bound to the lifetime of the TackFitter
        genfit::FieldManager::getInstance()->init(mBField.get());

        setupGenfitKalmanFitter();

        // The detector planes.  setup() runs from StFwdTrackMaker::Init(), which
        // is BEFORE any maker's InitRun(), so the two DBs the planes come from
        // still hold their pre-run defaults here -- see rebuildDetectorPlanes().
        // These are placeholders; StFwdTrackMaker::InitRun() rebuilds them once
        // StFttDbMaker and StFstDbMaker have loaded the run's geometry.
        rebuildDetectorPlanes( false );
        // create the EPD plane at z=375
        mEpdPlane = genfit::SharedPlanePtr(
            new genfit::DetPlane( TVector3(0, 0, 375), TVector3(0, 0, 1) )
        );
        LOG_DEBUG << "Created all FST and FTT planes" << endm;

        if (kVerbose > 0) {
            // report all fitter options
            LOG_INFO << "Fitter options: " << endm;
            LOG_INFO << "\tMaxFailedHits: " << mFitter->getMaxFailedHits() << endm;
            LOG_INFO << "\tMaxIterations: " << mFitter->getMaxIterations() << endm;
            LOG_INFO << "\tMinIterations: " << mFitter->getMinIterations() << endm;
            LOG_INFO << "\tRelChi2Change: " << mFitter->getRelChi2Change() << endm;
            // LOG_INFO << "\tAbsChi2Change: " << mFitter->getAbsChi2Change() << endm;
            LOG_INFO << "\tDeltaPval: " << mFitter->getDeltaPval() << endm;
            LOG_INFO << "\tBlowUpFactor: " << mFitter->getBlowUpFactor() << endm;
            LOG_INFO << "\tBlowUpMaxVal: " << mFitter->getBlowUpMaxVal() << endm;
        }
        
    }

    /**
     * @brief Setup the fitter
     *
     * This is called in the setup() method but could be called again to remake the fitter
     */
    void setupGenfitKalmanFitter(){
        // initialize the main mFitter using a KalmanFitter with reference tracks
        mFitter = std::unique_ptr<genfit::AbsKalmanFitter>(new genfit::KalmanFitterRefTrack(
            4, 1e-3, 1e3, true /*sqrt Formalism, must be set in ctor*/
        ));
        // Note: sqrt formalism is very helpful/necessary in fwd region, to keep cov pos def. 
        // We also benefit from the ref track implementation since FST seeds can be consistent with zero pT

        // Here we load several options from the config,
        // to customize the mFitter behavior
        mFitter->setMaxFailedHits(mConfig.get<int>("TrackFitter.KalmanFitterRefTrack:MaxFailedHits", -1)); // default -1, no limit
        mFitter->setDebugLvl(mConfig.get<int>("TrackFitter.KalmanFitterRefTrack:DebugLvl", 0)); // default 0, no output
        mFitter->setMaxIterations(mConfig.get<int>("TrackFitter.KalmanFitterRefTrack:MaxIterations", 100)); // default 4 iterations
        mFitter->setMinIterations(mConfig.get<int>("TrackFitter.KalmanFitterRefTrack:MinIterations", 10)); // default 0 iterations

        // Set the fit convergence paramters
        mFitter->setRelChi2Change( mConfig.get<double>("TrackFitter.KalmanFitterRefTrack:RelChi2Change", 1e-1) );
        mFitter->setDeltaPval( mConfig.get<double>("TrackFitter.KalmanFitterRefTrack:DeltaPval", 1e-1) );
        mFitter->setBlowUpMaxVal( 1e9 );
        mFitter->setBlowUpFactor( mConfig.get<double>("TrackFitter.KalmanFitterRefTrack:BlowUpFactor", 1e9) );

        double deltaChi2Ref = mConfig.get<double>("TrackFitter.KalmanFitterRefTrack:DeltaChi2Ref", 1e-1);
        if ( static_cast<genfit::KalmanFitterRefTrack*>(mFitter.get()) != nullptr ) {
            LOG_INFO << "Setting the KalmanFitterRefTrack to update ref track Chi2Ref" << endm;
            static_cast<genfit::KalmanFitterRefTrack*>(mFitter.get())->setDeltaChi2Ref( 
                deltaChi2Ref 
            );
        }

        // Report all the parameters
        if (kVerbose > 0) {
            LOG_INFO << "TrackFitter::setupGenfitKalmanFitter() called" << endm;
            LOG_INFO << "\tMaxFailedHits: " << mFitter->getMaxFailedHits() << endm;
            LOG_INFO << "\tMaxIterations: " << mFitter->getMaxIterations() << endm;
            LOG_INFO << "\tMinIterations: " << mFitter->getMinIterations() << endm;
            LOG_INFO << "\tRelChi2Change: " << mFitter->getRelChi2Change() << endm;
            LOG_INFO << "\tDeltaPval: " << mFitter->getDeltaPval() << endm;
            LOG_INFO << "\tBlowUpFactor: " << mFitter->getBlowUpFactor() << endm;
            LOG_INFO << "\tBlowUpMaxVal: " << mFitter->getBlowUpMaxVal() << endm;
            if ( static_cast<genfit::KalmanFitterRefTrack*>(mFitter.get()) != nullptr ) {
                LOG_INFO << "Using **KalmanFitterRefTrack** with Chi2Ref update @ " << deltaChi2Ref << endm;
            }
        }


    } // setupGenfitKalmanFitter

    /**
     * @brief Convert the 3x3 covmat to 2x2 by dropping z
     *
     * @param h : hit with cov matrix
     * @return TMatrixDSym : cov matrix 2x2
     */
    TMatrixDSym CovMatPlane(KiTrack::IHit *h){
        TMatrixDSym cm(2);
        cm(0, 0) = static_cast<FwdHit*>(h)->_covmat(0, 0);
        cm(1, 1) = static_cast<FwdHit*>(h)->_covmat(1, 1);
        cm(0, 1) = static_cast<FwdHit*>(h)->_covmat(0, 1);
        return cm;
    }

    /**
     * @brief Get projection to a given plane
     *
     * @param fstPlane : plane index
     * @param fitTrack : track to project
     * @return genfit::MeasuredStateOnPlane
     */
    genfit::MeasuredStateOnPlane projectToPlane(genfit::SharedPlanePtr plane, std::shared_ptr<genfit::Track> fitTrack, int iState = 0) {
        genfit::MeasuredStateOnPlane nil;
        if (plane == nullptr) {
            LOG_ERROR << "Plane is null, cannot project" << endm;
            return nil;
        }
        if (fitTrack == nullptr) {
            LOG_ERROR << "Track is null, cannot project" << endm;
            return nil;
        }

        genfit::MeasuredStateOnPlane tst = fitTrack->getFittedState(iState);
        fitTrack->getCardinalRep()->extrapolateToPlane(tst, plane);
        return tst;   
    }

    /**
     * @brief Get projection to the EPD
     *
     * @param fitTrack : track to project
     * @return genfit::MeasuredStateOnPlane
     */
    genfit::MeasuredStateOnPlane projectToEpd(std::shared_ptr<genfit::Track> fitTrack) {
        return projectToPlane(mEpdPlane, fitTrack);
    }

    /**
     * @brief (Re)build the FST sensor and FTT chamber planes from the DBs.
     *
     * WHY THIS IS NOT DONE ONCE.  Both plane sets are derived from per-run
     * database geometry, and neither DB has it when setup() runs:
     *
     *   StFstDb::getHMatrixSensorOnGlobal() reads the static mgRotList, which
     *   is created only by StFstDb::setGeoHMatrices() <- StFstDbMaker::InitRun.
     *   Before that it returns 0 for all 108 sensors, so every FST plane would
     *   be built at the origin.
     *
     *   StFttDb::chamberCentre() reads mXShift/mYShift/mZLoc, which the
     *   constructor fills from resetGeometryToHardcoded() and only
     *   StFttDb::loadGeometryFromDb() <- StFttDbMaker::InitRun replaces. Before
     *   that it hands back the legacy hardcoded constants, so the chamber
     *   planes would be pinned to those and would never follow an alignment
     *   iteration or a run change.
     *
     * StMaker calls every maker's Init() before any maker's InitRun(), so
     * setup() cannot see either. The planes are therefore built twice: once in
     * setup() as placeholders, and again from StFwdTrackMaker::InitRun() with
     * atRunInit = true, which is the set that gets used and the only one that
     * reports diagnostics. A later run change re-enters InitRun and rebuilds,
     * so the planes track the DB instead of freezing on run 1.
     *
     * Rebuilding is safe mid-job: the vectors hold SharedPlanePtr, so planes
     * still referenced by an existing genfit::Track stay alive, and hits carry
     * an INDEX rather than a pointer.
     *
     * @param atRunInit true when called after the DB makers' InitRun()
     */
    void rebuildDetectorPlanes( bool atRunInit ) {
        mFstSensorPlanes.clear();
        mFttPlanes.clear();

        // FwdGeomUtils looks into the loaded geometry and gets detector z locations if present
        FwdGeomUtils fwdGeoUtils( gGeoManager );

        // The FST sensor planes come from StFstDb, not the geometry;
        // fwdGeoUtils is still the FTT's cross-check.
        createAllFstPlanes( atRunInit );
        createAllFttPlanes( fwdGeoUtils, atRunInit );
    }

    /**
     * @brief Get projection to given FST plane
     *
     * @param fstPlane : plane index
     * @param fitTrack : track to project
     * @return genfit::MeasuredStateOnPlane
     */
    genfit::MeasuredStateOnPlane projectToFst(size_t fstSensorPlaneIndex, std::shared_ptr<genfit::Track> fitTrack) {
        if (fstSensorPlaneIndex >= mFstSensorPlanes.size()) {   // >=, not >
            genfit::MeasuredStateOnPlane nil;
            LOG_ERROR << "FST plane index out of range: " << fstSensorPlaneIndex << endm;
            return nil;
        }
        return projectToPlane(mFstSensorPlanes[fstSensorPlaneIndex], fitTrack);
    }

    /**
     * @brief Get projection to given FTT plane
     *
     * @param iFttPlane : plane index
     * @param fitTrack : track to project
     * @return genfit::MeasuredStateOnPlane
     */
    genfit::MeasuredStateOnPlane projectToFtt(size_t iFttPlane, std::shared_ptr<genfit::Track> fitTrack) {
        if (iFttPlane >= mFttPlanes.size()) {   // >=, not >
            LOG_ERROR << "FTT plane index out of range: " << iFttPlane << endm;
            genfit::MeasuredStateOnPlane nil;
            return nil;
        }
        return projectToPlane(mFttPlanes[iFttPlane], fitTrack);
    }

    /**
     * @brief The four FTT station z actually used by the planes.
     *
     * Handed out so that a caller projecting to "the FTT" cannot pick a
     * different z from the one the fit was done on. The planes are the only
     * authority: they come from StFttDb::chamberCentre() once
     * rebuildDetectorPlanes() has run, and quadrants of one station share a
     * z, so plane 4*station is representative.
     *
     * Empty if the planes are not the expected 16, so a caller can tell
     * "not built yet" from a real answer rather than reading a zero.
     */
    std::vector<double> fttStationZ() const {
        std::vector<double> zSt;
        if ( mFttPlanes.size() != 16 ) return zSt;
        for ( int iSt = 0; iSt < 4; iSt++ )
            zSt.push_back( mFttPlanes[4 * iSt]->getO().Z() );
        return zSt;
    }

    vector<genfit::Track*> pTracks;
    vector<FwdHit> stressHits;
    void stressTest(){
        pTracks.reserve(10000); // reserve space for 1000 tracks

        double memStart = StMemStat::Used();
        double memEndInside = 0;
        StMemStat::PrintMem("TrackFitter::stressTest START");
        LOG_INFO << "TrackFitter::stressTest" << endm;
        
        { // scope the stack variables
            
            // generate some random hits
            if (stressHits.size() > 0) {
                LOG_INFO << "Stress hits already generated, skipping generation" << endm;
            } else {
                LOG_INFO << "Generating stress hits" << endm;
                for ( size_t i = 0; i < 1000; i++ ) {
                    FwdHit hit;
                    hit.setXYZDetId( 
                        gRandom->Uniform(-500, 500), // random x between -500 and 500
                        gRandom->Uniform(-500, 500), // random y between -500 and 500
                        gRandom->Uniform(-500, 500), // random z between -500 and 500
                        kFstId           // random detector id between 0 and 2
                    );
                    
                    hit._covmat.ResizeTo( 3, 3 );
                    hit._covmat(0, 0) = 1; // set covariance matrix to identity
                    hit._covmat(1, 1) = 1;
                    hit._covmat(2, 2) = 1;
                    hit._covmat(0, 1) = 0;
                    hit._covmat(1, 0) = 0;
                    hit._covmat(0, 2) = 0;
                    hit._covmat(2, 0) = 0;
                    hit._covmat(1, 2) = 0;
                    hit._covmat(2, 1) = 0;
                    stressHits.push_back(hit);
                }
            }
        
            const int n = 10000; // number of seeds to fit
            // loop on the track seeds and fit them
            genfit::Track* fitTrack = new genfit::Track();
            for ( size_t i = 0; i < n; i++ ) {
                // generate a random seed by sampling the hits
                Seed_t seed;
                for ( int j = 0; j < rand() % 7 + 3; j++ ) { // 2 - 9 hits per seed
                    size_t hitIndex = rand() % stressHits.size();
                    seed.push_back( &stressHits[hitIndex] );    

                    int hitId = 0;
                    
                    fitTrack->insertPoint(
                        createTrackSpacepointFromMeasurement(nullptr, &stressHits[hitIndex], hitId)
                    );
                } // loop of seed generation     
            } // loop tracks
            
            // Test fit
            performFit(fitTrack);

            fitTrack->Clear();
            delete fitTrack; // delete the track
            fitTrack = nullptr; // clear the pointer

            StMemStat::PrintMem("TrackFitter::stressTest END (inside of scope)");
            memEndInside = StMemStat::Used();
        }
        StMemStat::PrintMem("TrackFitter::stressTest END (out of scope)");
        double memEndOutside = StMemStat::Used();

#ifdef __GLIBC__
        malloc_trim(0);
#endif

        StMemStat::PrintMem("TrackFitter::stressTest END (clear HEAP)");
        double memEndFinal= StMemStat::Used();

        printf("Memory used in TrackFitter::stressTest: %.2f MB (start) -> %.2f MB (end inside scope) -> %.2f MB (end outside scope) -> %.2f MB (final clear)\n",
            memStart, memEndInside, memEndOutside, memEndFinal);
        printf("Memory difference: %.2f MB (inside scope) -> %.2f MB (outside scope) -> %.2f MB (final clear)\n",
            memEndInside - memStart, memEndOutside - memEndInside, memEndFinal - memEndOutside);
        printf("Total memory used: %.2f MB\n", memEndFinal - memStart);


        auto mi = mallinfo();
        printf("Heap in use: %.2f MB | Free blocks: %.2f MB | Total arena: %.2f MB\n",
            mi.uordblks / 1024.0 / 1024.0,
            mi.fordblks / 1024.0 / 1024.0,
            mi.arena / 1024.0 / 1024.0);

    }

    genfit::TrackPoint* createTrackPointFromPlanarMeasurement(std::shared_ptr<genfit::Track> fitTrack, FwdHit *fh, int &hitId){
        if (fh == nullptr) {
            LOG_ERROR << "FwdHit pointer is null, cannot create planar measurement" << endm;
            return nullptr;
        }
        genfit::SharedPlanePtr plane = getPlaneFor( fh );
        if ( !plane ) {
            LOG_ERROR << "No plane for hit, cannot create planar measurement" << endm;
            return nullptr;
        }

        // A PlanarMeasurement's coordinates are (u,v) measured FROM THE PLANE
        // ORIGIN, not global x,y. This used to assign global x and y directly,
        // which is only right for a plane whose origin sits on the beam axis --
        // true of nothing here. The FTT chamber planes are centred near
        // x = +-11 cm, y = 9 cm, so a hit was displaced by the chamber offset,
        // silently, because a PlanarMeasurement keeps only the in-plane
        // components and cannot notice. Never seen because the planar branch is
        // unreachable while useSpacePoints is true.
        TVectorD hitOnPlane(2);

        // For an FST hit that still carries its strips, form the measurement
        // where the measurement was MADE -- in the sensor's own frame, from the
        // strip -- instead of taking the global position apart again. The global
        // x,y,z on the hit were built from this same strip and then rotated into
        // global; projecting them back costs the precision the strip had, and it
        // reintroduces the rotation as a second place to get the convention
        // wrong. The sensor's own u and v come from StFstDb::sensorPlacement()
        // (createAllFstPlanes below), and so does the plane origin, so (r, phi)
        // here are expressed in exactly the frame the plane is built in:
        //     hitOnPlane[0] = r*cos(phiLocal)   along U, the wedge bisector
        //     hitOnPlane[1] = r*sin(phiLocal)   along V
        // with nothing subtracted, because the origin of that frame IS the
        // plane origin. V is deliberately not sign-corrected: the front/back
        // flip of the wedge is part of the placement, so the frame carries it.
        //
        // Nothing here reads the geometry cache. It used to: the shape limits
        // came from each sensor's TGeoTubeSeg, via a 92-line sensor map in
        // FwdGeomUtils, which is why the tracker needed fGeom.root even when
        // every placement already came from the DB. StFstDb::sensorShape() is
        // the same twelve numbers, derived from StFstConsts and MEASURED equal
        // to all 108 AGML shapes.
        //
        // Strip mapping measured from data, script/fstLocalMap.C, pitch
        // 0.234375 deg:
        //   sensor 0 = inner, shape [345,375], wedge strips 0-127, phi DECREASING
        //   sensor 1 = outer, shape [344.5,359.5], wedge strips 0-63,  increasing
        //   sensor 2 = outer, shape [0.5,15.5],    wedge strips 64-127, increasing
        // Cross-check: the geometry puts inner strip 0 at
        // 375 - 0.5*0.234375 = 374.883, and the data says 374.883.
        double fstPhi1 = 0, fstPhi2 = 0, fstRmin = 0, fstRmax = 0;
        const int fstSensor = fh->isFst()
                            ? StFstDb::sensorIndexSensor( fh->_genfit_plane_index ) : -1;
        if ( fh->isFst() && fh->_localPosition[0] >= 0.f && fstSensor >= 0
             && StFstDb::sensorShape( fstSensor, fstPhi1, fstPhi2, fstRmin, fstRmax ) ) {

            // R. _localPosition[0] is StFstDb::stripR() of the r-strip, so this
            // only identifies WHICH of the sensor's four R strips it is; the
            // position itself then comes from the shape, the same source as phi.
            // The two agree exactly today -- AGML's 5.0/16.5/28.0 are kFstrStart's
            // strip edges to the micron -- so this re-quantisation is a no-op now
            // and stays correct if either side ever moves.
            double r = fh->_localPosition[0];
            if ( fstRmax > fstRmin ) {
                const double pitchR = ( fstRmax - fstRmin ) / kFstNumRStripsPerSensor;
                int iR = (int) TMath::Floor( ( r - fstRmin ) / pitchR );
                if ( iR < 0 ) iR = 0;
                if ( iR >= kFstNumRStripsPerSensor ) iR = kFstNumRStripsPerSensor - 1;
                r = fstRmin + ( iR + 0.5 ) * pitchR;
            }

            // phi. _localPosition[1] is the phi strip times the pitch, and the
            // strip is numbered across the WEDGE (0-127), not within the sensor,
            // which is why sensor 2 takes off the half-wedge.
            const double strip  = fh->_localPosition[1] / kFstStripPitchPhi;
            const int    nStrip = ( fstSensor == 0 ) ? kFstNumPhiSegPerWedge
                                                     : kFstNumPhiSegPerWedge / 2;
            const double pitchDeg = ( fstPhi2 - fstPhi1 ) / nStrip;
            double phiLocalDeg;
            if ( fstSensor == 0 ) {                 // inner: strip counts DOWN in phi
                phiLocalDeg = fstPhi2 - ( strip + 0.5 ) * pitchDeg;
            } else {                                // outer: strip counts up
                const double sLocal = ( fstSensor == 2 )
                                    ? ( strip - kFstNumPhiSegPerWedge / 2 ) : strip;
                phiLocalDeg = fstPhi1 + ( sLocal + 0.5 ) * pitchDeg;
            }

            // Undo AGML's phi mirror. The wedge flip is real and so is the z
            // change with it, but the strip-to-phi relation is NOT mirrored: a
            // given phi strip sits at the same global azimuth it always did,
            // which is what the data says (the 36 measured per-wedge corrections
            // are 1-3 mrad, where a mirrored phi would be 15 deg). AGML cannot
            // express that split -- it implements the flip as a 180 deg rotation
            // about the wedge's local x, which moves the silicon to the right
            // face AND mirrors local phi -- so the shape limits carry a mirror
            // the detector does not have. The same is true of sensorPlacement(),
            // which reproduces AGML's placement on purpose, so the correction is
            // needed here exactly as it was with the TGeo shapes. StFstDb owns
            // the way back and the switch that controls it (default
            // kFstmAsInstalled); it also handles the outer halves, because
            // reflecting about the bisector maps one half's phi range onto the
            // other's. It returns its argument unchanged under kFstmPreMirror,
            // so this is unconditional here.
            phiLocalDeg = StFstDb::agmlLocalPhi( phiLocalDeg );

            const double phiLocal = phiLocalDeg * TMath::DegToRad();
            hitOnPlane[0] = r * TMath::Cos( phiLocal );
            hitOnPlane[1] = r * TMath::Sin( phiLocal );
        } else {
            TVector3 diff = TVector3( fh->getX(), fh->getY(), fh->getZ() ) - plane->getO();
            hitOnPlane[0] = diff.Dot( plane->getU() );
            hitOnPlane[1] = diff.Dot( plane->getV() );
        }
        auto tp = new genfit::TrackPoint();
        genfit::PlanarMeasurement *measurement = new genfit::PlanarMeasurement(hitOnPlane, CovMatPlane(fh), fh->_detid, ++hitId, tp);
        int planeId = fh->_genfit_plane_index;
        
        // I do this to make the planeId unique between FST and FTT
        if (fh->isFtt()) {
            planeId = kFstNumSensors + fh->_genfit_plane_index;
        }          
        measurement->setPlane(plane, planeId);

        tp->addRawMeasurement(measurement);
        tp->setTrack(fitTrack.get());
        tp->setSortingParameter(planeId); // or use the hitId?
        if (fitTrack)
            fitTrack->insertPoint( tp );
        return tp;
    }


    // A covariance genfit cannot invert is not a usable measurement. Both
    // SpacepointMeasurement and ProlateSpacepointMeasurement hand this matrix
    // to the Kalman update, which inverts it; a NaN or a non-positive-definite
    // matrix poisons the fitted state instead of failing loudly.
    //
    // Sylvester's criterion on the leading principal minors, which for a
    // symmetric matrix is equivalent to positive definiteness. The minors are
    // written out rather than taken from TMatrixDSym::Determinant() because
    // that factorises the whole matrix and prints its own errors.
    //
    // Note what this does NOT check: the minors use cov(0,1) on both sides of
    // the diagonal, so they test the symmetric reading of the matrix, which is
    // what genfit uses. A caller that fills only one triangle is a separate
    // bug, and this guard catches it only when the stray term is large enough
    // to break definiteness.
    static bool isCovMatPositiveDefinite( const TMatrixDSym &cov ) {
        const int n = cov.GetNrows();
        for ( int i = 0; i < n; i++ ) {
            for ( int j = 0; j < n; j++ ) {
                if ( !std::isfinite( cov(i, j) ) ) return false;
            }
        }
        if ( n >= 1 && cov(0, 0) <= 0 ) return false;
        if ( n >= 2 ) {
            const double det2 = cov(0,0)*cov(1,1) - cov(0,1)*cov(0,1);
            if ( det2 <= 0 ) return false;
        }
        if ( n >= 3 ) {
            const double det3 = cov(0,0)*(cov(1,1)*cov(2,2) - cov(1,2)*cov(1,2))
                              - cov(0,1)*(cov(0,1)*cov(2,2) - cov(1,2)*cov(0,2))
                              + cov(0,2)*(cov(0,1)*cov(1,2) - cov(1,1)*cov(0,2));
            if ( det3 <= 0 ) return false;
        }
        return true;
    }

    genfit::TrackPoint* createTrackSpacepointFromMeasurement( std::shared_ptr<genfit::Track> fitTrack, FwdHit *fh, int &hitId ) {
        if (fh == nullptr) {
            LOG_ERROR << "FwdHit pointer is null, cannot create space point" << endm;
            return nullptr;
        }

        if ( !isCovMatPositiveDefinite( fh->_covmat ) ) {
            LOG_WARN << "createTrackSpacepointFromMeasurement: dropping hit with a covariance genfit cannot use"
                     << " (detid=" << fh->_detid
                     << " x=" << fh->getX() << " y=" << fh->getY() << " z=" << fh->getZ() << ")" << endm;
            return nullptr;
        }

        TVectorD pv(3);
        pv[0] = fh->getX();
        pv[1] = fh->getY();
        pv[2] = fh->getZ();
        LOG_DEBUG << "x = " << pv[0] << "+/- " << fh->_covmat(0,0) << ", y = " << pv[1] << " +/- " << fh->_covmat(1,1) << ", z = " << pv[2] << " +/- " << fh->_covmat(2,2) << endm;

        // TMatrixDSym _covmat = TMatrixDSym(3);
        // _covmat(0, 0) = 0.5;
        // _covmat(1, 1) = 0.5;
        // _covmat(2, 2) = 0.5;
        // LOG_INFO << "FAKE COVARIANCE MATRIX: " << endm;
        auto tp = new genfit::TrackPoint();

        genfit::SpacepointMeasurement *measurement = nullptr;
        if (fh->isFst() ){
            // largest error direction is in the radial direction, compute from cartesian coordinates
            TVector3 led( fh->getX(), fh->getY(), 0 );
            led.SetMag(1.0);
            measurement = new genfit::ProlateSpacepointMeasurement(pv, fh->_covmat, fh->_detid, ++hitId, tp);
            static_cast<genfit::ProlateSpacepointMeasurement*>(measurement)->setLargestErrorDirection( led );
        } else if (fh->isFtt() ){
            // largest error direction is in the radial direction, compute from cartesian coordinates
            TVector3 led( fh->getX(), fh->getY(), 0 );
            if ( fh->_covmat(0,0) > fh->_covmat(1,1))
                led.SetXYZ( 1.0, 0, 0 );
            else 
                led.SetXYZ( 0.0, 1.0, 0 );
            measurement = new genfit::ProlateSpacepointMeasurement(pv, fh->_covmat, fh->_detid, ++hitId, tp);
            static_cast<genfit::ProlateSpacepointMeasurement*>(measurement)->setLargestErrorDirection( led );
        } else {
            measurement = new genfit::SpacepointMeasurement(pv, fh->_covmat, fh->_detid, ++hitId, tp);
        }
        
        tp->addRawMeasurement(measurement);
        if ( fitTrack ){
            tp->setTrack(fitTrack.get());
        }
        return tp;
    }

    void setSortingParameter( FwdHit*fh, genfit::TrackPoint*tp, size_t &idxFtt, size_t &idxFst ) {
        // Set the sorting parameter
        if ( fh->isPV() ){
            tp->setSortingParameter(0);
        }
        // These below are only used if mUseSpacePoints is true
        if ( fh->isFtt() ){
            tp->setSortingParameter(4 + idxFtt);
            idxFtt++;
        }
        if ( fh->isFst() ){
            tp->setSortingParameter(1 + idxFst);
            idxFst++;
        }
    }

    void summarizeTrackReps() {
        LOG_INFO << "Track Reps: " << mFitTrack->getNumReps() << endm;
        for (size_t i = 0; i < mFitTrack->getNumReps(); i++) {
            auto tr = mFitTrack->getTrackRep(i);
            // LOG_INFO << "Track Rep " << i << ": " << tr->getName() << endm;
            LOG_INFO << "Track Rep " << i << " " << endm;
            tr->Print();
            auto fs = mFitTrack->getFitStatus(tr);
            if (fs != nullptr) {
                fs->Print();
            } else {
                LOG_ERROR << "Track Rep " << i << " has no fit status" << endm;
            }
        }
    }

    /**
     * @brief setup the track from the given seed and optional primary vertex
     * @param trackSeed : seed points
     * @param seedMom : seed momentum
     * @param seedPos : seed position
     * @param Vertex : primary vertex
     */
    /// \param externalCharge if non-zero, the seed charge to use INSTEAD of the one
    /// GenericFitSeeder derives from the seed geometry. A caller that already has a
    /// converged fit knows the charge better than a curvature estimate over the same
    /// hits plus a vertex: the vertex hit sits far from the detector planes and
    /// pulls the three-point curvature toward zero, where its sign is noise.
    bool setupTrack(Seed_t trackSeed, TVector3 *externalSeedMom = nullptr, int externalCharge = 0 ) {
        
        mCurrentTrackSeed = trackSeed;
        // setup the track fit seed parameters
        GenericFitSeeder gfs;
        mCurrentSeedCharge = 0; // explicitly reset because a zero charge indicates a failed seed
        gfs.makeSeed(   trackSeed, 
                        mCurrentSeedPosition, 
                        mCurrentSeedMomentum, 
                        mCurrentSeedCharge 
                    );
        // Hold the seed to the one seeding momentum scale (FitSeedMaker::kMaxSeedPt),
        // which GenericFitSeeder already caps itself at -- so this is a backstop for a
        // seeder that does not. Scale the vector instead of replacing it: the direction
        // is measured (phi, and theta from the seed baseline) even when the magnitude is
        // not, and the previous (0,0,1) discarded both, leaving a seed with pT exactly 0.
        if ( mCurrentSeedMomentum.Perp() > FitSeedMaker::kMaxSeedPt ) {
            LOG_WARN << "Seed pT " << mCurrentSeedMomentum.Perp() << " over the "
                     << FitSeedMaker::kMaxSeedPt << " GeV/c seed limit, scaling to it" << endm;
            mCurrentSeedMomentum *= FitSeedMaker::kMaxSeedPt / mCurrentSeedMomentum.Perp();
        }

        if ( externalCharge != 0 ) {
            LOG_DEBUG << "Note: Using externally provided seed charge " << externalCharge
                      << " in place of the seeder's " << mCurrentSeedCharge << endm;
            mCurrentSeedCharge = externalCharge;
        }

        if ( externalCharge != 0 ) {
            LOG_DEBUG << "Note: Using externally provided seed charge " << externalCharge
                      << " in place of the seeder's " << mCurrentSeedCharge << endm;
            mCurrentSeedCharge = externalCharge;
        }

        if ( externalSeedMom != nullptr ) {
            LOG_INFO << "Note: Using externally provided seed momentum" << endm;
            mCurrentSeedMomentum = *externalSeedMom;
        } else {
            // mCurrentSeedMomentum.SetXYZ(0, 0, 10);
        }

        LOG_DEBUG << "Setting track fit seed position = " << TString::Format( "(px=%f, py=%f, pz=%f)", mCurrentSeedPosition.X(), mCurrentSeedPosition.Y(), mCurrentSeedPosition.Z() )  << endm; 
        LOG_DEBUG << "Setting track fit seed momentum = " << TString::Format( "(%f, %f, %f)", mCurrentSeedMomentum.X(), mCurrentSeedMomentum.Y(), mCurrentSeedMomentum.Z() ) << endm;
        if ( mCurrentSeedMomentum.Perp() > 1e-5 && (mCurrentSeedMomentum.Perp() / mCurrentSeedMomentum.Pz()) > 1e-5 ) {
            LOG_DEBUG << "\t" << TString::Format( "(pT=%f, eta=%f, phi=%f)", mCurrentSeedMomentum.Perp(), mCurrentSeedMomentum.Eta(), mCurrentSeedMomentum.Phi() ) << endm;
        }
        LOG_DEBUG << "Setting track fit seed charge = " << mCurrentSeedCharge << endm;

        if ( mCurrentSeedCharge == 0 ) {
            LOG_ERROR << "Seed charge is zero, skipping track -> usually means collinear points" << endm;
            return false;
        }

        // create the track representations
        // Note that multiple track reps differing only by charge results in a silent failure of GenFit
        auto pionRep = new genfit::RKTrackRep(mPdgPiPlus * mCurrentSeedCharge);

        // Create the track
        mFitTrack = std::make_shared<genfit::Track>(pionRep , mCurrentSeedPosition, mCurrentSeedMomentum);
        mFitTracks.push_back(mFitTrack);
        // now add the points to the track

        int hitId(0);       // hit ID
        
        /******************************************************************************************************************
		 * loop over the hits, add them to the track
		 ******************************************************************************************************************/
        // use these to enforce our sorting parameters
        size_t idxFst = 0; // index of the FST hit
        size_t idxFtt = 0; // index of the FTT hit
        for (auto h : trackSeed) {
            auto fh = dynamic_cast<FwdHit*>(h);
            if (fh == nullptr) {
                LOG_ERROR << "Hit is not a FwdHit, cannot add to track" << endm;
                continue;
            }

            TString hitType = "Unknown";
            if ( fh->isPV() ) hitType = "PV";
            else if ( fh->isFst() ) hitType = "FST";
            else if ( fh->isFtt() ) hitType = "FTT";
            else if ( fh->isEpd() ) hitType = "EPD";
            else {
                LOG_ERROR << "Hit is not a valid FwdHit, cannot add to track" << endm;
                continue;
            }
            

            /******************************************************************************************************************
            * If the Primary vertex is included
            ******************************************************************************************************************/
            // isEpd(): getPlaneFor() knows only FTT and FST, so an EPD hit in
            // planar mode would get a null plane and be dropped.
            if ( mUseSpacePoints || fh->isPV() || fh->isEpd() ) {
                LOG_DEBUG << "Treating " << hitType << " hit as a spacepoint" << endm;
                auto tp = createTrackSpacepointFromMeasurement( mFitTrack, fh, hitId );
                if ( tp == nullptr ) {
                    // setSortingParameter() dereferences tp on its first line,
                    // so skipping the hit here is what keeps a rejected
                    // measurement from being a null dereference.
                    continue;
                }
                setSortingParameter(fh, tp, idxFtt, idxFst);
                // add the spacepoint to the track
                mFitTrack->insertPoint( tp );
                continue;
            } else {
                createTrackPointFromPlanarMeasurement( mFitTrack, fh, hitId );
            }
        } // loop on trackSeed

        if ( mFitTrack == nullptr ) {
            LOG_ERROR << "Track is null, cannot setup track" << endm;
            return false;
        }
        if (kVerbose){
            LOG_INFO << "Track Setup complete, track has " << mFitTrack->getNumPoints() << " points" << endm;
            LOG_INFO << " sorting changed track points: "  << mFitTrack->sort() << endm;
        }
        return true;
    } // setupTrack

    /** @brief performs the fit on a track
     *  @param t : track to fit
    */
    void performFit( genfit::Track* trackPointer ){
        if (trackPointer == nullptr) {
            LOG_ERROR << "Track pointer is null, cannot perform fit" << endm;
            return;
        }
        /******************************************************************************************************************
		 * Do the fit
		 ******************************************************************************************************************/
        try {
            // check the track for consistency
            trackPointer->checkConsistency();
            // do the fit
            mFitter->processTrack(trackPointer);
            
            // check the track for consistency
            trackPointer->checkConsistency();

            // find track rep with smallest chi2
            trackPointer->determineCardinalRep();
            
            auto status = trackPointer->getFitStatus();
            if ( status == nullptr ) {
                LOG_ERROR << "Track fit status is null" << endm;
                return;   
            }
            if ( kVerbose > 0 ) {
                LOG_INFO << "Fit status:  " << status->isFitConverged() << endm;
                LOG_INFO << "-Fit pvalue: " << status->getPVal() << endm;
                LOG_INFO << "-Fit Chi2:   " << status->getChi2() << endm;
                LOG_INFO << "-Fit Chi2:   " << status->getChi2() << endm;
            }

            if ( status->isFitConverged() && kVerbose > 0 ){
             
                auto cr = trackPointer->getCardinalRep();
                auto p = cr->getMom( trackPointer->getFittedState( 0, cr ));
                
                LOG_INFO << "Track fit charge: " << status->getCharge();
                LOG_INFO << "Fit momentum: " << p.X() << ", " << p.Y() << ", " << p.Z() << endm;
                LOG_INFO << "\tFit Pt: " << p.Pt() << ", eta: " << p.Eta() << ", phi: " << p.Phi() << endm;
            }


        } catch (genfit::Exception &e) {
            LOG_ERROR << "Exception on fit update" << e.what() << endm;
        }
        if ( kVerbose > 0 ) {
            LOG_INFO << "Track fit update complete!" << endm;
        }
    }

    /*
     * @brief Get all FST planes
     *
     * @return std::vector<genfit::SharedPlanePtr>
     */
    // One GenFit plane per FST sensor, from StFstDb.
    //
    // The sensor placement is StFstDb::sensorPlacement(), which is the matrix
    // FstmGeoSM.xml builds for FTUS in FSTM -- Rz(wedgeAzimuth) * Rx(flip), at
    // z = sensorZ() -- with the survey delta composed on top. It is built from
    // the same tables StFstHitMaker puts the hit on, so plane and measurement
    // come from one source and cannot drift apart.
    //
    // NOT getSurveyDeltaSensorOnGlobal(), which this used to call. That is the
    // survey DELTA, not a placement: identity rotation and a few mm of
    // translation, the same for every wedge of a half, carrying no azimuth, no
    // disk z and no face offset. Taking its origin and columns as the plane put
    // all 108 planes at (0.07, -0.30, 0.00) cm with u,v = global x and y.
    // Measured against the simulation's own AGML local coordinates
    // (script/checkFstTwoSource.C, PR #40 for the truth it needs),
    // sensorPlacement reproduces the geometry to 0.25 um in z, with the only
    // residual a single rigid 0.3503 cm translation that is exactly fstOnTpc --
    // the one survey row the XML's <Misalign> chain omits and the database has.
    //
    // This used to ask FwdGeomUtils, which navigated to
    // /HALL_1/CAVE_1/FSTM_1/FSTD_<4+d>/FSTW_<w>/FTUS_<s>. That path does not
    // exist in FstmGeoM or FstmGeoSM (dev2022m, dev2022sm, dev2026): those drop
    // the FSTD disk mother and lift the sensors straight into FSTM so that each
    // of the 108 can carry its own <Misalign> matrix. The lookup failed there and
    // every plane sat at the origin. The database has no such variant
    // dependence, and unlike the geometry it is per run.
    //
    // Index convention: the GenFit plane index IS StFstDb's flat sensor index,
    // so there is no conversion to do here -- sensorPlacementByIndex takes it
    // directly, and StFstDb::decodeSensorIndex is the one place that knows it
    // unpacks to wedge 1-36 and sensor 0-2.
    //
    // The plane origin lands ON THE BEAM AXIS, at (0,0,sensorZ) plus survey,
    // because FTUS is a tube segment placed on that axis and its local origin is
    // there rather than at the sensor centroid. That is correct for a DetPlane,
    // whose origin only has to lie IN the plane; what distinguishes the sensors
    // is u and v, the measurement basis, which is what a planar measurement
    // needs.
    //
    // RECONCILED #41 x #49, integration bench 2026-12-07.  #49 added atRunInit
    // to stop 108 LOG_ERRORs before InitRun, when StFstDb had no matrices yet.
    // #41 removed that failure mode outright: sensorPlacement() builds the
    // nominal placement from StFstConsts -- Rz(wedgeAzimuth) * Rx(flip) at
    // sensorZ() -- and only the survey DELTA comes from the database. So before
    // InitRun the planes are the NOMINAL geometry, not placeholders at the
    // origin, and the only thing left to fail is an index that does not decode.
    // atRunInit therefore survives as a reporting flag, and #49's "these are
    // placeholders" wording had to change with it.
    void createAllFstPlanes( bool atRunInit = true )
    {
        int nFstMissing = 0;
        for (int globalSensorIndex = 0; globalSensorIndex < kFstNumSensors; globalSensorIndex++)
        {
            const int wedge  = StFstDb::sensorIndexWedge( globalSensorIndex );
            const int sensor = StFstDb::sensorIndexSensor( globalSensorIndex );

            if ( wedge < 1 || sensor < 0 ) {
                // #49's counter, kept: one summary line beats 108 of them, and
                // a plane left at the origin has to be said out loud once.
                nFstMissing++;
                if ( atRunInit )
                    LOG_ERROR << "FST sensor index " << globalSensorIndex
                              << " does not decode to a wedge and sensor" << endm;
                mFstSensorPlanes.push_back(
                    genfit::SharedPlanePtr(
                        new genfit::DetPlane( TVector3(0, 0, 0), TVector3(1, 0, 0), TVector3(0, 1, 0) )));
                continue;
            }

            // No survey flag passed: StFstDb::applySurvey() is the one owner, and
            // StFstHitMaker::SetApplySurvey() is what sets it. The plane and the
            // hit therefore cannot disagree about whether the survey is on --
            // which matters because that particular disagreement makes the fit
            // self-consistent at the wrong geometry, so the residual goes flat
            // instead of responding and alignment cannot converge through it.
            const TGeoHMatrix m = StFstDb::sensorPlacementByIndex( globalSensorIndex );

            const TVector3 o = StFstDb::matrixOrigin( m );
            const TVector3 u = StFstDb::matrixLocalX( m );
            const TVector3 v = StFstDb::matrixLocalY( m );

            if (kVerbose > 1) {
                LOG_INFO << "Adding FST Sensor " << globalSensorIndex << " at " << o.X() << ", " << o.Y() << ", " << o.Z() << endm;
                LOG_INFO << "\tSensor " << globalSensorIndex << " U = " << u.X() << ", " << u.Y() << ", " << u.Z() << endm;
                LOG_INFO << "\tSensor " << globalSensorIndex << " V = " << v.X() << ", " << v.Y() << ", " << v.Z() << endm;
            }
            mFstSensorPlanes.push_back(
                genfit::SharedPlanePtr(
                    new genfit::DetPlane(o, u, v)));
        }

        if ( !atRunInit ) {
            LOG_INFO << "FST sensor planes: " << (kFstNumSensors - nFstMissing) << " of "
                     << kFstNumSensors << " placed, before InitRun. These carry the NOMINAL "
                     << "geometry from StFstConsts; StFwdTrackMaker::InitRun() rebuilds them "
                     << "with the survey delta from StFstDb." << endm;
        } else if ( nFstMissing ) {
            LOG_ERROR << "FST sensor planes: " << nFstMissing << " of " << kFstNumSensors
                      << " have an index that does not decode to a wedge and sensor, so they "
                      << "sit at the origin. Every FST hit on one of them is fitted against "
                      << "a plane through (0,0,0)." << endm;
        } else {
            LOG_INFO << "FST sensor planes: all " << kFstNumSensors
                     << " placed from StFstDb" << endm;
        }
    }

    /*
     * @brief Get all FTT planes
     *
     * @return std::vector<genfit::SharedPlanePtr>
     */
    void createAllFttPlanes( FwdGeomUtils &fwdGeoUtils, bool atRunInit = true ) {
        // One plane per sTGC CHAMBER: 4 stations x 4 pentagons = 16, indexed by
        // StFttDb::surveyRow(station, quad) -- the same index as the survey row,
        // the AGML chamber number STFM_<row+1>, and FwdHit::_genfit_plane_index.
        //
        // This used to build 32 planes from the two GAS layers of each pentagon
        // (getFttQuadrant). Two things were wrong with that. The z was a gas
        // layer, while the FTT point z from StFttDb is the chamber centre; and
        // nothing ever set _genfit_plane_index on an FTT hit, so every FTT hit
        // took mFttPlanes[0] -- station 1, quadrant A. A PlanarMeasurement keeps
        // only the in-plane components, so that silently moved every FTT hit
        // onto the station-1 plane, up to 52 cm away in z. Harmless while
        // kUseSpacePoints was true (FTT went down the spacepoint path), which is
        // why it survived: it only becomes live in planar mode.
        //
        // The origin comes from StFttDb, which owns it, so a plane follows an
        // alignment iteration instead of being pinned to whichever fGeom.root
        // was loaded. The TGeo value is still read and COMPARED, because the two
        // have to be the same chamber and a disagreement is invisible in planar
        // mode -- it just moves the hit instead of failing.
        //
        // COMPARE IN-PLANE, NOT JUST IN Z, and do not read the z number as a
        // verdict.  Measured on 417 events of st_fwd_23081001_raw_0000002: the
        // hardcoded constants, the DB lane and fGeom.root all agree in z, so the
        // worst dz is 9.15527e-08 cm -- float32 quantization -- both before and
        // after the planes moved to InitRun.  The z check cannot see the error
        // that was actually present, because 17.55 mm is an IN-PLANE quantity:
        // a plane origin can be exactly right in z and 1.8 cm out in x,y and
        // the dz test still passes.  On that same run the in-plane number went
        // from worst |dxy| = 1.95 cm (chamber 4, dx 1.743 -- the strip-frame
        // constant, StFttDb's hardcoded shifts being the raw survey while
        // fGeom.root was misaligned geometry built from the DB lane) to exactly
        // 0 on all 16 chambers once the planes were built after InitRun.
        //
        // So what this pair of numbers actually certifies is that fGeom.root and
        // the live DB lane are the same geometry, and |dxy| is the component
        // that carries it.  The plane ORIGIN cancels in a PlanarMeasurement --
        // hit and prediction share it -- so this is not a residual by itself;
        // but the hits come from StFttDb while the material comes from TGeo, and
        // if those disagree the hits are displaced relative to everything else
        // in the fit.
        int nFttPlaneMismatch = 0;
        double worstFttPlaneDz = 0.0;
        double worstFttPlaneDxy = 0.0, worstFttPlaneDx = 0.0, worstFttPlaneDy = 0.0;
        int    worstFttPlaneDxyIdx = -1;
        for (int globalPlaneIndex = 0; globalPlaneIndex < 16; globalPlaneIndex++)
        {
            TVector3 u(1, 0, 0); 
            TVector3 v(0, 1, 0);
            // A material-free geometry holds no sTGC volumes, so getFttChamber
            // would LOG_ERROR 16 times and hand back the origin, and the
            // cross-check below would report 16 phantom mismatches against it.
            // StFttDb owns the plane either way.
            TVector3 o( 0, 0, 0 );
            if ( mGeoHasDetectors ) o = fwdGeoUtils.getFttChamber(globalPlaneIndex, u, v);

            TVector3 oDb;
            if ( mFttDb && mFttDb->chamberCentre( globalPlaneIndex, oDb ) ){
                if ( mGeoHasDetectors ) {
                    const double dz = oDb.Z() - o.Z();
                    if ( fabs(dz) > fabs(worstFttPlaneDz) ) worstFttPlaneDz = dz;
                    if ( fabs(dz) > 0.1 ) nFttPlaneMismatch++;   // 1 mm
                    const double ddx = oDb.X() - o.X(), ddy = oDb.Y() - o.Y();
                    const double dxy = sqrt( ddx*ddx + ddy*ddy );
                    if ( dxy > worstFttPlaneDxy ) {
                        worstFttPlaneDxy = dxy; worstFttPlaneDxyIdx = globalPlaneIndex;
                        worstFttPlaneDx = ddx;  worstFttPlaneDy = ddy;
                    }
                }
                o = oDb;
            } else if ( globalPlaneIndex == 0 && atRunInit ) {
                if ( mGeoHasDetectors ) {
                    LOG_WARN << "FTT chamber planes: no StFttDb, falling back to the "
                             << "TGeo cache for the plane origins" << endm;
                } else {
                    LOG_ERROR << "FTT chamber planes: no StFttDb and a material-free "
                              << "geometry, so there is nothing to place them from; "
                              << "all 16 chambers stay at the origin" << endm;
                }
            }

            if (kVerbose > 1) { 
                LOG_INFO << "Adding FTT Plane " << globalPlaneIndex << " at " << o.X() << ", " << o.Y() << ", " << o.Z() << endm;
                LOG_INFO << "\tPlane " << globalPlaneIndex << " U = " << u.X() << ", " << u.Y() << ", " << u.Z() << endm;
                LOG_INFO << "\tPlane " << globalPlaneIndex << " V = " << v.X() << ", " << v.Y() << ", " << v.Z() << endm;
            }
            mFttPlanes.push_back(
                genfit::SharedPlanePtr(
                    new genfit::DetPlane(o, u, v)));
        }

        // Before InitRun these are placeholders built from StFttDb's hardcoded
        // defaults, and the TGeo comparison below would compare those defaults
        // against the cache built from the same nominal numbers -- it would
        // report perfect agreement and mean nothing. Say so and report nothing.
        if ( !atRunInit ) {
            LOG_INFO << "FTT chamber planes: " << mFttPlanes.size() << " built before InitRun "
                     << "from StFttDb's pre-run defaults. Placeholders; "
                     << "StFwdTrackMaker::InitRun() rebuilds them from the DB geometry." << endm;
            return;
        }

        // The DB geometry has to be in by now, or the planes we just built are
        // the hardcoded defaults wearing a run number.
        if ( mFttDb && !mFttDb->geometryFromDb() ) {
            LOG_ERROR << "FTT chamber planes were built from StFttDb's HARDCODED geometry: "
                      << "loadGeometryFromDb() has not run. The planes will not follow the "
                      << "survey or an alignment iteration. Check that StFttDbMaker is in "
                      << "the chain AHEAD of StFwdTrackMaker, so its InitRun() runs first."
                      << endm;
        }

        // One line per run: the four station z, straight from the geometry that
        // was actually used.
        if ( mFttPlanes.size() == 16 ) {
            LOG_INFO << "FTT chamber planes (16 = 4 stations x 4 pentagons), station z ="
                     << " " << mFttPlanes[0]->getO().Z()
                     << " " << mFttPlanes[4]->getO().Z()
                     << " " << mFttPlanes[8]->getO().Z()
                     << " " << mFttPlanes[12]->getO().Z() << endm;
        } else {
            LOG_ERROR << "FTT chamber planes: expected 16, built " << mFttPlanes.size() << endm;
        }
        if ( mFttDb ){
            if ( nFttPlaneMismatch ){
                LOG_ERROR << "FTT chamber planes: StFttDb and the TGeo cache disagree on "
                          << nFttPlaneMismatch << " of 16 chamber z, worst "
                          << worstFttPlaneDz << " cm. The hits come from StFttDb, so a "
                          << "plane built from the other one silently displaces every FTT "
                          << "hit in planar mode. Check that fGeom.root and the DB lane "
                          << "are the same geometry." << endm;
            } else {
                LOG_INFO << "FTT chamber planes: StFttDb agrees with the TGeo cache on all "
                         << "16 chamber z, worst " << worstFttPlaneDz << " cm. NOTE: all "
                         << "known geometry sources agree in z, so this line is a "
                         << "consistency check and not a measurement -- read the in-plane "
                         << "number below." << endm;
            }
            // The informative one. 1.755 cm here is the strip-frame constant,
            // i.e. StFttDb serving the raw survey against a misaligned
            // fGeom.root; 0 means the geometry file and the DB lane are the
            // same geometry.
            LOG_INFO << "FTT chamber planes IN-PLANE: worst |dxy| = " << worstFttPlaneDxy
                     << " cm on chamber " << worstFttPlaneDxyIdx
                     << " (dx " << worstFttPlaneDx << ", dy " << worstFttPlaneDy << " cm)"
                     << endm;
        }
    }

    /// The chain's StFttDb, set by StFwdTrackMaker before setup() runs. It owns
    /// the FTT chamber geometry; without it the plane build falls back to the
    /// TGeo cache and says so.
    void setFttDb( StFttDb *db ) { mFttDb = db; }
    

    /**
     * @brief Primary track fitting routine
     *
     * @param trackSeed :
     * @param Vertex : Primary Vertex
     * @param seedMomentum : seed momentum (can be from MC)
     * @return void : the results can be accessed via the getTrack() method
     */
    long long fitTrack(Seed_t trackSeed, TVector3 *seedMomentum = 0, int seedCharge = 0) {
        long long itStart = FwdTrackerUtils::nowNanoSecond();
        LOG_DEBUG << "Fitting track with " << trackSeed.size() << " FWD Measurements" << endm;

        /******************************************************************************************************************
		 * First sort the seed, bc GENFIT seemingly cannot handle out of order points
		 ******************************************************************************************************************/
        std::sort(trackSeed.begin(), trackSeed.end(), 
            [](KiTrack::IHit *a, KiTrack::IHit *b) 
                { return a->getZ() < b->getZ(); }
        );

        /******************************************************************************************************************
		 * Setup the track fit seed parameters and objects
		 ******************************************************************************************************************/
        bool valid = setupTrack(trackSeed, seedMomentum, seedCharge);
        if ( !valid ){
            LOG_ERROR << "Failed to setup track for fit" << endm;
            return -1;
        }
        LOG_DEBUG << "Ready to fit with " << mFitTrack->getNumPoints() << " track points" << endm;

        /******************************************************************************************************************
		 * Do the fit
		 ******************************************************************************************************************/
        performFit( mFitTrack.get() );
        if ( kVerbose ) summarizeTrackReps();
        long long duration = (FwdTrackerUtils::nowNanoSecond() - itStart) * 1e-6; // milliseconds
        return duration;
    } // fitTrack

    genfit::SharedPlanePtr getPlaneFor( FwdHit * fh ){
        
        // sTGC
        if ( fh->isFtt() ){
            if ( fh->_genfit_plane_index >= mFttPlanes.size() ) {   // >=, not >
                LOG_ERROR << "Invalid FTT genfit plane index: " << fh->_genfit_plane_index << endm;
                return nullptr;
            }
            return mFttPlanes[fh->_genfit_plane_index];
        }

        // FST
        if ( fh->isFst() ){
            if ( fh->_genfit_plane_index >= mFstSensorPlanes.size() ) {   // >=, not >
                LOG_ERROR << "Invalid FST sensor genfit plane index: " << fh->_genfit_plane_index << endm;
                return nullptr;
            }
            return mFstSensorPlanes[ fh->_genfit_plane_index ];
        }
        LOG_ERROR << "Unknown FwdHit type, cannot get plane - if this is a PV then use an abs measurement" << endm;
        return nullptr;
    }

    // Store the planes for FTT and FST
    vector<genfit::SharedPlanePtr> mFttPlanes;
    vector<genfit::SharedPlanePtr> mFstSensorPlanes; // 108 planes, one for each sensor

    genfit::SharedPlanePtr mEpdPlane; // EPD plane

    /** @brief Give GenFit a closed TGeoManager to navigate.
     *
     * TrackFitter:MaterialEffects decides where it comes from, because the two
     * questions are the same question:
     *
     *   true   the fit wants material, so the real geometry is needed: import
     *          the cache named by the Geometry config key or by the geoCache
     *          constructor argument.
     *   false  (the default) GenFit is told setNoEffects below and never
     *          consults the material, so the cache's only remaining job is to
     *          give the navigator a world volume. Build one vacuum box in
     *          memory instead and read NO FILE.
     *
     * Nothing else in the fitter needs the cache any more: every FST placement
     * and shape comes from StFstDb (see the note above createFstPlanes) and
     * every FTT chamber from StFttDb::chamberCentre(). What is left is the
     * pre-run FTT z placeholder in StFwdTrackMaker::Init(), which InitRun()
     * replaces and which already warns when the geometry has no chambers.
     *
     * The import used to be unchecked, so a missing or misnamed cache left
     * whatever happened to be in memory, or nothing at all, and said nothing.
     */
    void setupGeometry() {
        if ( !mConfig.get<bool>( "TrackFitter:MaterialEffects", false ) ) {
            buildEmptyGeometry();
            return;
        }

        const TString geoFile = mConfig.get<std::string>( "Geometry", mGeoCache.Data() ).c_str();
        LOG_INFO << "StFwdTrackMaker is loading the geometry cache: " << geoFile << endm;
        if ( 0 != TGeoManager::Import( geoFile ) ) { replaceFcsMaterialWithAir(); return; }

        if ( gGeoManager ) {
            LOG_WARN << "could not import the geometry cache [" << geoFile
                     << "]; using the geometry already in memory ("
                     << gGeoManager->GetName() << ") instead" << endm;
            replaceFcsMaterialWithAir();
        } else {
            LOG_ERROR << "material effects are ON but the geometry cache [" << geoFile
                      << "] could not be imported and nothing has built a geometry; "
                      << "falling back to a material-free box, so there will be NO "
                      << "material after all" << endm;
            buildEmptyGeometry();
        }
    }

    /** @brief One vacuum box, large enough to hold the whole forward
     * extrapolation range. GenFit needs a closed TGeoManager for its
     * navigator; zero density means it finds no material in it.
     */
    void buildEmptyGeometry() {
        // Half-lengths in cm. The FCS front face is at z ~ 725, so 1200 covers
        // every plane the tracker extrapolates to, and 600 in x and y covers
        // the magnet bore.
        TGeoManager *gm   = new TGeoManager( "fwdEmptyGeom", "material-free forward tracking volume" );
        TGeoMaterial *vac = new TGeoMaterial( "VACUUM", 0., 0., 0. );
        TGeoMedium   *med = new TGeoMedium( "VACUUM", 1, vac );
        TGeoVolume   *top = gm->MakeBox( "TOP", med, 600., 600., 1200. );
        gm->SetTopVolume( top );
        gm->CloseGeometry();
        mGeoHasDetectors = false;
        LOG_INFO << "StFwdTrackMaker built a material-free geometry in memory; "
                 << "no cache file was read, and GenFit will find no material" << endm;
    }

    /** @brief Swap the FCS ECAL and HCAL media for air.
     *
     * GenFit has to reach z = 725 cm to project onto FCS, and it cannot step
     * through the calorimeters. build_geom_misalign.C does this when it writes
     * a cache; doing it here as well is what lets an already-loaded geometry
     * serve without one. The field is already zero beyond |z| = 450
     * (STARField.h), so zero material plus zero field is a straight line.
     */
    void replaceFcsMaterialWithAir() {
        if ( !gGeoManager ) return;
        TObjArray *vols = gGeoManager->GetListOfVolumes();
        if ( !vols ) return;
        TGeoMaterial *airMat = new TGeoMaterial( "AIR_FCS", 14.61, 7.3, 1.205e-3 );
        TGeoMedium   *airMed = new TGeoMedium( "AIR_FCS", vols->GetEntries() + 1, airMat );
        int nReplaced = 0;
        for ( int iv = 0; iv < vols->GetEntries(); iv++ ) {
            TGeoVolume *v = (TGeoVolume*)vols->At( iv );
            if ( !v || !v->GetMaterial() ) continue;
            const TString mname = v->GetMaterial()->GetName();
            if ( mname.BeginsWith( "WcalGeo" ) || mname.BeginsWith( "HcalGeo" ) ) {
                v->SetMedium( airMed );
                nReplaced++;
            }
        }
        LOG_INFO << "StFwdTrackMaker replaced " << nReplaced
                 << " FCS calorimeter volumes with air" << endm;
    }

  protected:
    std::unique_ptr<genfit::AbsBField> mBField;

    FwdTrackerConfig mConfig; // main config object
    TString mGeoCache; // the name of the geometry cache file
    bool mGeoHasDetectors = true; ///< false once buildEmptyGeometry() has run

    // Main GenFit fitter instance
    StFttDb *mFttDb = nullptr;   ///< owner of the FTT chamber geometry; not owned here
    std::unique_ptr<genfit::AbsKalmanFitter> mFitter = nullptr;

    // PDG codes for the default plc type for fits
    static const int mPdgPiPlus = 211;
    // GenFit state - resused
    std::shared_ptr<genfit::Track> mFitTrack;
    vector<std::shared_ptr<genfit::Track>> mFitTracks; // save all genfitTracks to make sure we clear them properly
    Seed_t mCurrentTrackSeed;
    int mCurrentSeedCharge = 0; // current seed charge, used for debugging
    TVector3 mCurrentSeedMomentum = TVector3(0, 0, 10); // current seed momentum, used for debugging
    TVector3 mCurrentSeedPosition = TVector3(0, 0, 0); // current seed position, used for debugging
};


#endif
