#ifndef TRACK_FITTER_H
#define TRACK_FITTER_H

#include "GenFit/ConstField.h"
#include "GenFit/EventDisplay.h"
#include "GenFit/Exception.h"
#include "GenFit/FieldManager.h"
#include "GenFit/IO.h"
#include "GenFit/KalmanFitStatus.h"
#include "GenFit/KalmanFitter.h"
#include "GenFit/GblFitter.h"
#include "GenFit/ProlateSpacepointMeasurement.h"

#include "TDatabasePDG.h"
#include "TGeoManager.h"
#include "TMath.h"
#include "TRandom.h"
#include "TRandom3.h"
#include "TVector3.h"

#include <vector>
#include <memory>
#include <fstream>
#include "malloc.h"

#include "StFwdTrackMaker/Common.h"

#include "StFwdTrackMaker/include/Tracker/FwdHit.h"
#include "StFwdTrackMaker/include/Tracker/TrackFitter.h"
#include "StFwdTrackMaker/include/Tracker/STARField.h"
#include "StFwdTrackMaker/include/Tracker/FwdGeomUtils.h"
#include "StFttDbMaker/StFttDb.h"

#include "StarGenerator/UTIL/StarRandom.h"
#include "FitterUtils.h"

#include "StMemStat.h"
#include "StFstDbMaker/StFstDb.h"   // agmlLocalPhi: the one owner of the FST phi convention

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
    // Was "static constexpr bool kUseSpacePoints = false". Made runtime so the
    // space-point and planar arms can be compared from ONE build, which is the
    // only way the A/B is honest. Default stays PLANAR here (false), which is
    // what this tree has run since 2026-09-24.
    //   fwdTrack->setConfigKeyValue("TrackFitter:useSpacePoints", 1);  // back to spacepoints
    bool mUseSpacePoints = false;
    static constexpr int kVerbose = 0; // was 1 -- unconditional per-track-fit LOG_INFO spam, dominant source of MC log bloat (~4M lines/run in QCD bg sample)

    void clear(){
        LOG_DEBUG << "TrackFitter::clear() called" << endm;
        mFitTrack.reset();
        for (auto &track : mFitTracks) {
            if (track) {
                track->Clear();
                track.reset();
            }
        }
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

        // the geometry manager that GenFit will use
        TGeoManager * gMan = nullptr;

        // Setup the Geometry used by GENFIT
        mUseSpacePoints = mConfig.get<bool>( "TrackFitter:useSpacePoints", false );
        LOG_INFO << "TrackFitter measurement mode: "
                 << ( mUseSpacePoints ? "SPACE POINTS" : "PLANAR" )
                 << " (TrackFitter:useSpacePoints)" << endm;

        LOG_INFO << "StFwdTrackMaker is loading the geometry cache: " << mConfig.get<string>("Geometry", mGeoCache.Data()).c_str() << endm;
        TGeoManager::Import(mConfig.get<string>("Geometry", mGeoCache.Data()).c_str());
        gMan = gGeoManager;

        // Low-pT/looper tracks routinely fail RKTrackRep propagation. GenFit's own
        // catch sites (e.g. KalmanFitterRefTrack.cc: "errorOut << e.what();") print
        // the full RKutta diagnostic to errorOut (== std::cerr by default) on every
        // single occurrence, unconditionally -- with the volume of looper tracks in
        // a QCD background sample this alone produced 500+ MB log files per MC run.
        // genfit::Exception::quiet(true) only silences the separate info() dump
        // (numbers/matrices), not this -- errorOut itself must be redirected.
        // The exception handling/fit-failure bookkeeping is unaffected; only the
        // stderr spam is suppressed. (static ofstream: must outlive the rdbuf link)
        genfit::Exception::quiet(true);
        static std::ofstream sGenfitErrNull("/dev/null");
        genfit::errorOut.rdbuf(sGenfitErrNull.rdbuf());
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

        // Determine which Magnetic field to use: zero, or the real field from
        // StarFieldAdaptor. For a CONSTANT field use StarMagField::setConstBz(true),
        // which makes the map itself constant over the whole forward region and so
        // reaches the adaptor, the simulation and every other maker alike.
        if (mConfig.get<bool>("TrackFitter:zeroB", false)) {
            mBField = std::unique_ptr<genfit::AbsBField>(new genfit::ConstField(0., 0., 0.)); // ZERO FIELD
            LOG_INFO << "StFwdTrackMaker: Tracking with ZERO magnetic field" << endm;
        } else {
            const bool   fstConstBz = mConfig.get<bool>("TrackFitter:fieldFstConstBz", true);
            const double zMaxField  = mConfig.get<double>("TrackFitter:fieldZMax", 450.);
            mBField = std::unique_ptr<genfit::AbsBField>(new StarFieldAdaptor(fstConstBz, zMaxField));
            LOG_INFO << "StFwdTrackMaker: Tracking with StarFieldAdapter (fieldFstConstBz=" << fstConstBz
                     << ", fieldZMax=" << zMaxField << ")" << endm;
        }
        // we must have one of the two available fields at this point
        // note, the pointer is still bound to the lifetime of the TackFitter
        genfit::FieldManager::getInstance()->init(mBField.get());

        setupGenfitKalmanFitter();

        // The detector planes.  setup() runs from StFwdTrackMaker::Init(), and
        // StMaker calls EVERY maker's Init() before ANY maker's InitRun(), so
        // StFttDb still holds resetGeometryToHardcoded()'s constants here --
        // see rebuildDetectorPlanes().  What this pass builds is a placeholder
        // set; StFwdTrackMaker::InitRun() rebuilds it once StFttDbMaker has
        // loaded the run's geometry.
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

        // Bug fix: this block was previously nested inside "if (kVerbose > 0)"
        // above, so mWarmFitter would silently never construct when verbosity is
        // off -- the entire warm-start feature (issue #24) would then silently
        // no-op via its own "if (!mWarmFitter) return false;" guard in
        // warmFitFstTightSigma(). Moved outside so it always runs regardless of
        // kVerbose.
        // Warm-start KalmanFitter: simple forward/backward Kalman, small blowUpFactor.
        // Used to refine an already-converged track with tight FST r+phi sigma (pitch/sqrt12)
        // without the instability caused by blowing up the covariance 1e9x each iteration.
        mWarmFitter = std::unique_ptr<genfit::KalmanFitter>(
            new genfit::KalmanFitter(20, 1e-3, 1e3, true /*sqrt formalism*/)
        );
        mWarmFitter->setBlowUpFactor( 1e6 ); // large enough to reset, small enough vs RefTrack 1e9
        mWarmFitter->setMaxFailedHits(-1);

    } // setupGenfitKalmanFitter

    /**
     * @brief Check whether a covariance matrix is positive definite (Sylvester's criterion).
     *        Returns false for any NaN/Inf entries or non-positive leading principal minors.
     *        Call this before creating GenFit measurements to avoid matrix inversion failures
     *        that would otherwise cause a fatal crash inside processTrack().
     */
    static bool isCovMatPositiveDefinite(const TMatrixDSym &cov) {
        const int n = cov.GetNrows();
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (!std::isfinite(cov(i, j))) return false;
            }
        }
        // Check leading principal minors via Sylvester's criterion
        if (n >= 1 && cov(0, 0) <= 0) return false;
        if (n >= 2) {
            double det2 = cov(0,0)*cov(1,1) - cov(0,1)*cov(0,1);
            if (det2 <= 0) return false;
        }
        if (n >= 3) {
            double det3 = cov(0,0)*(cov(1,1)*cov(2,2) - cov(1,2)*cov(1,2))
                        - cov(0,1)*(cov(0,1)*cov(2,2) - cov(1,2)*cov(0,2))
                        + cov(0,2)*(cov(0,1)*cov(1,2) - cov(1,1)*cov(0,2));
            if (det3 <= 0) return false;
        }
        return true;
    }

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
        // TMatrixDSym does NOT mirror an assignment -- measured 2026-12-24: after
        // cm(0,1)=2 the element cm(1,0) still reads 0, and Invert() returns the
        // inverse of a matrix whose determinant is 36 where the symmetric one has
        // 32. So GenFit received the covariance with the CORRELATION DROPPED, not
        // merely asymmetric. An FTT diagonal-strip point carries its orientation
        // entirely in that off-diagonal, so without this the strip direction never
        // reached the fit. Same bug Xihe found in CovMatPlaneLocal(); this copy is
        // the one on the default path.
        cm(1, 0) = static_cast<FwdHit*>(h)->_covmat(1, 0);
        return cm;
    }

    /**
     * @brief Rotate the 3x3 global covmat into the plane's local (u,v) frame -> 2x2
     *
     * For a tilted plane the measurement covariance must be expressed in the
     * same local basis that is used for the hit coordinates, otherwise the
     * errors are inconsistent with the residuals GenFit computes.
     *
     * C_local = R * C_global * R^T   where R = [u^T; v^T] (2x3)
     *
     * @param h     : hit with 3x3 global covariance matrix
     * @param plane : genfit DetPlane whose U/V axes define the local frame
     * @return TMatrixDSym : 2x2 covariance in local (u,v) frame
     */
    TMatrixDSym CovMatPlaneLocal(KiTrack::IHit *h, genfit::SharedPlanePtr plane) {
        auto fh = static_cast<FwdHit*>(h);
        TVector3 u = plane->getU();
        TVector3 v = plane->getV();

        // 2x3 rotation matrix  R = [ u^T ]
        //                           [ v^T ]
        TMatrixD R(2, 3);
        R(0, 0) = u.X();  R(0, 1) = u.Y();  R(0, 2) = u.Z();
        R(1, 0) = v.X();  R(1, 1) = v.Y();  R(1, 2) = v.Z();

        // Copy 3x3 global covariance
        TMatrixD C(3, 3);
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                C(i, j) = fh->_covmat(i, j);

        // C_local = R * C * R^T
        TMatrixD Rt(TMatrixD::kTransposed, R);
        TMatrixD Cl = R * C * Rt;

        // TMatrixDSym does NOT mirror an assignment -- MEASURED 2026-12-20: after
        // cm(0,1)=1.5, cm(1,0) is still 0. Setting only the upper off-diagonal
        // therefore handed GenFit an ASYMMETRIC covariance for every hit whose
        // plane is oblique to (x,y), which is every FST hit in planar mode. Both
        // off-diagonals must be written explicitly. Found by Xihe Han, 2026-12-09.
        TMatrixDSym cm(2);
        cm(0, 0) = Cl(0, 0);
        cm(1, 1) = Cl(1, 1);
        cm(0, 1) = Cl(0, 1);
        cm(1, 0) = Cl(1, 0);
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
     * @brief (Re)build the FST sensor and FTT chamber planes.
     *
     * WHY THIS IS NOT DONE ONCE.  The FTT chamber planes are derived from
     * per-run database geometry, and StFttDb does not have it when setup()
     * runs: StFttDb::chamberCentre() reads mXShift/mYShift/mZLoc, which the
     * constructor fills from resetGeometryToHardcoded() and only
     * StFttDb::loadGeometryFromDb() <- StFttDbMaker::InitRun replaces.  Before
     * that it hands back the legacy hardcoded constants, so the chamber planes
     * would be pinned to those and would never follow the survey, an alignment
     * iteration, or a run change.  Worse, the TGeo cross-check in
     * createAllFttPlanes() would then compare those hardcoded values against a
     * cache built from the same nominal numbers -- agreement by construction,
     * which is why the pre-fix log reported a worst dz of 9e-08 cm.
     *
     * StMaker calls every maker's Init() before any maker's InitRun(), so
     * setup() cannot see the DB geometry.  The planes are therefore built
     * twice: once in setup() as placeholders, and again from
     * StFwdTrackMaker::InitRun() with atRunInit = true, which is the set that
     * gets used and the only one that reports diagnostics.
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
        if (fstSensorPlaneIndex >= mFstSensorPlanes.size()) {
            genfit::MeasuredStateOnPlane nil;
            LOG_ERROR << "FST plane index out of range: " << fstSensorPlaneIndex << endm;
            return nil;
        }
        return projectToPlane(mFstSensorPlanes[fstSensorPlaneIndex], fitTrack);
    }

    /**
     * @brief Project a track to a whole FST DISK, not to one of its sensors.
     *
     * The hit search asks where a track crosses disk d, and that is not a
     * question about any single plane: mFstSensorPlanes holds 108, one per
     * SENSOR (3 disks x 12 wedges x 3 r-sensors, see createAllFstPlanes), so
     * handing a 0-2 disk number to projectToFst() selects sensors 0, 1 and 2 --
     * the three r-sensors of disk 0's first wedge -- and every disk then
     * projects to disk 0's z.
     *
     * The 36 sensors of a disk are individually mounted, so take the MEAN of
     * their z rather than trust one wedge's, and use a flat z-normal plane
     * rather than any one wedge's own azimuthally rotated orientation: which
     * wedge the track crosses is precisely what the search has yet to decide.
     * (The FTT needs none of this -- the four quadrants of a station are the
     * same physical layer and are coplanar, so one quadrant's plane is the
     * station's plane.)
     *
     * Recomputed on each call rather than cached: InitRun() rebuilds the planes
     * from the run's DB geometry, so a cache would freeze the first run's z,
     * and 36 additions are nothing beside the extrapolation that follows.
     *
     * @param disk : FST disk index, 0-2
     * @param fitTrack : track to project
     * @return genfit::MeasuredStateOnPlane
     */
    genfit::MeasuredStateOnPlane projectToFstDisk(size_t disk, std::shared_ptr<genfit::Track> fitTrack) {
        const size_t nSensorsPerDisk = kFstNumWedgePerDisk * kFstNumSensorsPerWedge; // 12 x 3
        if ( (disk + 1) * nSensorsPerDisk > mFstSensorPlanes.size() ) {
            genfit::MeasuredStateOnPlane nil;
            LOG_ERROR << "FST disk index out of range: " << disk << endm;
            return nil;
        }
        double zSum = 0;
        for ( size_t iSensor = disk * nSensorsPerDisk; iSensor < (disk + 1) * nSensorsPerDisk; iSensor++ )
            zSum += mFstSensorPlanes[iSensor]->getO().Z();
        auto diskPlane = genfit::SharedPlanePtr(
            new genfit::DetPlane( TVector3( 0, 0, zSum / nSensorsPerDisk ), TVector3( 0, 0, 1 ) ) );
        return projectToPlane( diskPlane, fitTrack );
    }

    /**
     * @brief Get projection to given FTT plane
     *
     * @param iFttPlane : plane index
     * @param fitTrack : track to project
     * @return genfit::MeasuredStateOnPlane
     */
    genfit::MeasuredStateOnPlane projectToFtt(size_t iFttPlane, std::shared_ptr<genfit::Track> fitTrack) {
        if (iFttPlane >= mFttPlanes.size()) {
            LOG_ERROR << "FTT plane index out of range: " << iFttPlane << endm;
            genfit::MeasuredStateOnPlane nil;
            return nil;
        }
        return projectToPlane(mFttPlanes[iFttPlane], fitTrack);
    }

    /**
     * @brief The four FTT station z the planes were actually built on.
     *
     * Handed out so that a caller projecting to "the FTT" cannot pick a
     * different z from the one the fit was done on. The planes are the only
     * authority: they come from StFttDb::chamberCentre() once
     * rebuildDetectorPlanes() has run, and the four quadrants of one station
     * share a z, so plane 4*station is representative.
     *
     * Empty if the planes are not the expected 16, so a caller can tell "not
     * built yet" from a real answer rather than reading a zero.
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

        malloc_trim(0);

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
        if (!plane) {
            LOG_ERROR << "No plane for hit, cannot create planar measurement" << endm;
            return nullptr;
        }

        if (kVerbose >= 1) {
            LOG_INFO << "Plane for hit (detid=" << fh->_detid << ", planeIdx=" << fh->_genfit_plane_index << "):"
                 << " O=(" << plane->getO().X() << "," << plane->getO().Y() << "," << plane->getO().Z() << ")"
                 << " U=(" << plane->getU().X() << "," << plane->getU().Y() << "," << plane->getU().Z() << ")"
                 << " V=(" << plane->getV().X() << "," << plane->getV().Y() << "," << plane->getV().Z() << ")"
                 << " FwdHit=(" << fh->getX() << "," << fh->getY() << "," << fh->getZ() << ")"
                 << endm;
        }

        // Compute the hit position in the plane's local (u,v) Cartesian frame.
        // U is the sensor's local x in global (the wedge bisector) and V its local
        // y, both from the node matrix, and the origin is the node's own origin:
        //   hitOnPlane[0] = r*cos(phiLocal)   (along U)
        //   hitOnPlane[1] = r*sin(phiLocal)   (along V)
        // with phiLocal the strip's ABSOLUTE azimuth in that local frame, taken
        // from the sensor shape's own phi limits below. This description used to
        // read "dphi = signed angular offset of the hit from the sensor centre"
        // with a "- r_origin" on the first component; both belonged to the
        // earlier convention and are gone -- see the note at the assignment.
        // V is NOT normalised: the sensor's own local frame carries the front/back
        // flip, so no sign convention is needed here.
        // For FTT, the stored global position is projected directly onto the plane.
        TVectorD hitOnPlane(2);
        if (fh->isFst() && fh->_localPosition[0] >= 0.f) {
            // Strip -> position taken ENTIRELY from the sensor's own AGML shape, in the
            // sensor's own local frame; the node matrix (u,v, un-normalised) then carries
            // it to global.  Nothing here depends on kFstzFilp / kFstzDirct /
            // kFstStripGapPhi: the per-wedge and per-disk flips ARE the placement, and
            // the 1 degree gap IS the outer shapes' phi limits.
            // Mapping measured from data (script/fstLocalMap.C), pitch 0.234375 deg:
            //   hit sensor 0 = inner, FTUS_3, shape [345,375], 128 strips, phi DECREASING
            //   hit sensor 1 = outer, FTUS_1, shape [344.5,359.5], 64 strips, increasing
            //   hit sensor 2 = outer, FTUS_2, shape [0.5,15.5],   64 strips, increasing
            // Cross-check: geometry puts inner strip 0 at 375 - 0.5*0.234375 = 374.883,
            // and the data says 374.883.
            const int gidx   = fh->_genfit_plane_index;
            const int sensor = gidx % 3;                    // 0 inner, 1 and 2 outer
            const double phi1 = ( gidx < (int)mFstSensorPhi1.size() ) ? mFstSensorPhi1[gidx] : 0;
            const double phi2 = ( gidx < (int)mFstSensorPhi2.size() ) ? mFstSensorPhi2[gidx] : 0;
            // R from the geometry, like phi. _localPosition[0] is the strip's
            // radius as StFstDb::stripR() computes it from kFstrStart, so it is
            // used only to identify WHICH of the sensor's 4 R strips this is;
            // the position itself then comes from the shape, the same source as
            // phi1/phi2. Before this, phi was geometry-driven while R was
            // constants-driven, and nothing checked that the two agreed. They do
            // today, exactly -- AGML's 5.0/16.5/28.0 are kFstrStart's strip
            // edges to the micron -- so this is a no-op now and stays correct if
            // either side ever moves.
            const double srmin = ( gidx < (int)mFstSensorRmin.size() ) ? mFstSensorRmin[gidx] : 0;
            const double srmax = ( gidx < (int)mFstSensorRmax.size() ) ? mFstSensorRmax[gidx] : 0;
            float r = fh->_localPosition[0];
            if ( srmax > srmin ) {
                const double pitchR = ( srmax - srmin ) / kFstNumRStripsPerSensor;
                int iR = (int) TMath::Floor( ( r - srmin ) / pitchR );
                if ( iR < 0 ) iR = 0;
                if ( iR >= kFstNumRStripsPerSensor ) iR = kFstNumRStripsPerSensor - 1;
                r = srmin + ( iR + 0.5 ) * pitchR;
            }
            // recover the strip index this hit came from
            const double strip  = fh->_localPosition[1] / kFstStripPitchPhi;
            const int    nStrip = (sensor == 0) ? kFstNumPhiSegPerWedge : kFstNumPhiSegPerWedge / 2;
            const double pitch  = (phi2 - phi1) / nStrip;   // degrees per strip
            double phiLocalDeg;
            if (sensor == 0) {                              // inner: strip counts down in phi
                phiLocalDeg = phi2 - (strip + 0.5) * pitch;
            } else {                                        // outer: strip counts up in phi
                const double sLocal = (sensor == 2) ? (strip - kFstNumPhiSegPerWedge / 2) : strip;
                phiLocalDeg = phi1 + (sLocal + 0.5) * pitch;
            }
            // Undo AGML's phi mirror. The wedge flip is real and so is the z
            // change with it, but the strip-to-phi relation is NOT mirrored: a
            // given phi strip sits at the same global azimuth it always did,
            // which is what the data says (the 36 measured per-wedge
            // corrections, script/computeWedgeCorrection.C, are 1-3 mrad, where
            // a mirrored phi would be 15 deg). AGML has no way to express that split -- it implements
            // the flip as a 180 deg rotation about the wedge's local x axis,
            // which moves the silicon to the right face AND mirrors local phi --
            // so the shape limits above carry a mirror the detector does not
            // have. StFstDb owns the way back and the switch that controls it
            // (default kFstmAsInstalled = flip the phi back); it also handles the
            // outer halves, because reflecting about the wedge bisector maps one
            // half's phi range onto the other's, which is the same thing as
            // reading the other half's shape limits. Returns its argument
            // unchanged under kFstmPreMirror, so this is unconditional here.
            phiLocalDeg = StFstDb::agmlLocalPhi( phiLocalDeg );

            const double phiLocal = phiLocalDeg * TMath::DegToRad();
            // hitOnPlane is the strip's position in the sensor's OWN (u,v) basis,
            // measured from the plane origin O -- and O is the FTUS node
            // translation (createAllFstPlanes below), i.e. the origin of the very
            // frame (r, phiLocal) is expressed in. So the local coordinates are
            // r*cos and r*sin, with nothing subtracted.
            //
            // There used to be a "- r_origin" here, r_origin = plane->getO().Perp().
            // It came from 4736667a4c, where dphi was measured from the sensor
            // CENTRE and the comment read "r_origin = radial distance of plane
            // origin": coherent only if O sat at the sensor's radial midpoint on
            // the bisector. It does not -- FTUS is a TUBS about the beam axis, so
            // O.Perp() is identically 0 in an ideal geometry and the term never
            // did anything. It woke up the day the cache carried the survey, when
            // O.Perp() became the survey shift magnitude: measured 0.3093 cm on
            // one half and 0.4026 cm on the other, pulling every FST measurement
            // inward along its wedge bisector by that much, coherently, on data
            // only -- MC never saw it because our samples are ideal. The
            // convention it belonged to is gone too: phiLocal is now an absolute
            // local azimuth from the shape limits, not an offset from the centre.
            hitOnPlane[0]  = r * TMath::Cos(phiLocal);
            hitOnPlane[1]  = r * TMath::Sin(phiLocal);
        } else {
            TVector3 diff = TVector3(fh->getX(), fh->getY(), fh->getZ()) - plane->getO();
            hitOnPlane[0] = diff.Dot(plane->getU());
            hitOnPlane[1] = diff.Dot(plane->getV());
        }

        // Debug: compare the FwdHit global position (from ideal geometry at hit loading)
        // with the global position GenFit derives from the local measurement on the
        // realistic GEANT plane.  Any difference reflects sensor misalignment.
        TVector3 measGlobal = plane->toLab(TVector2(hitOnPlane[0], hitOnPlane[1]));
        if (kVerbose >= 1) {
            LOG_INFO << "PlanarMeasurement pos check (detid=" << fh->_detid << "):"
                  << " FwdHit=(" << fh->getX() << "," << fh->getY() << "," << fh->getZ() << ")"
                  << " GenFit=(" << measGlobal.X() << "," << measGlobal.Y() << "," << measGlobal.Z() << ")"
                  << " deltaPhi=" << ( TMath::ATan2(measGlobal.Y(), measGlobal.X()) * TMath::RadToDeg()
                                       - TMath::ATan2(fh->getY(), fh->getX()) * TMath::RadToDeg() )
                  << " deltaR=" << ( measGlobal.Perp() - TMath::Sqrt(fh->getX()*fh->getX() + fh->getY()*fh->getY()) )
                  << endm;
        }

        auto tp = new genfit::TrackPoint();
        genfit::PlanarMeasurement *measurement = new genfit::PlanarMeasurement(hitOnPlane, CovMatPlaneLocal(fh, plane), fh->_detid, ++hitId, tp);
        int planeId = fh->_genfit_plane_index;
        // Offset FTT plane ids to keep them unique from FST plane ids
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


    genfit::TrackPoint* createTrackSpacepointFromMeasurement( std::shared_ptr<genfit::Track> fitTrack, FwdHit *fh, int &hitId ) {
        if (fh == nullptr) {
            LOG_ERROR << "FwdHit pointer is null, cannot create space point" << endm;
            return nullptr;
        }

        if (!isCovMatPositiveDefinite(fh->_covmat)) {
            LOG_WARN << "createTrackSpacepointFromMeasurement: skipping hit with non-positive-definite covariance matrix "
                     << "(detid=" << fh->_detid << " x=" << fh->getX() << " y=" << fh->getY() << " z=" << fh->getZ() << ")" << endm;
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
    bool setupTrack(Seed_t trackSeed, TVector3 *externalSeedMom = nullptr, int externalCharge = 0 ) {

        mCurrentTrackSeed = trackSeed;
        // setup the track fit seed parameters
        GenericFitSeeder gfs( mConfig.get<bool>("TrackFitter:zeroB", false) );
        // Seed pT floor; see GenericFitSeeder::kMinSeedPt for why there is one.
        gfs.setMinSeedPt( mConfig.get<double>( "TrackFitter:minSeedPt",
                                               GenericFitSeeder::kMinSeedPt ) );
        mCurrentSeedCharge = 0; // explicitly reset because a zero charge indicates a failed seed
        gfs.makeSeed(   trackSeed,
                        mCurrentSeedPosition,
                        mCurrentSeedMomentum,
                        mCurrentSeedCharge
                    );
        if ( mCurrentSeedMomentum.Perp() > 1000 ) {
            LOG_WARN << "Seed momentum is too high, setting to (0,0,1)" << endm;
            mCurrentSeedMomentum.SetXYZ(0, 0, 1);
        }

        if ( externalSeedMom != nullptr ) {
            LOG_DEBUG << "Note: Using externally provided seed momentum" << endm;
            mCurrentSeedMomentum = *externalSeedMom;
        }

        //AAA fix: when the global fit has a reliable charge, propagate it directly instead of
        //         re-deriving from GenericFitSeeder::averageCurvature.  For near-straight
        //         forward tracks (curvature ≈ 0) the signed curvature is numerically unstable
        //         and flips the charge sign ~20% of the time.
        if ( externalCharge != 0 ) {
            // Log BOTH charges: the comparison is the useful part. Measured 2026-11-16
            // on 25 events of Run 22 pp500, the seeder disagreed with the converged
            // parent in 39.3 +- 1.6 % of these refits, nearly symmetrically (201 cases
            // of +1 against -1, 172 of -1 against +1), so it is noise and not a bias.
            LOG_DEBUG << "Seed charge: seeder=" << mCurrentSeedCharge
                      << " external=" << externalCharge
                      << ( mCurrentSeedCharge != externalCharge ? " (differ)" : " (same)" ) << endm;
            mCurrentSeedCharge = externalCharge;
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
            // EPD/FCS-pres hits (kFcsPresId) have no plane in getPlaneFor(), which
            // handles only FST and FTT. addEpdHits() appends them to the SHARED seed
            // for every track type (FwdTracker.h:636, no guard), so under
            // mUseSpacePoints=false they were silently dropped from Global and
            // Primary too -- measured ~2.1 per event. Treat them like the PV: keep
            // them as spacepoints whatever the flag says, so the flag means
            // "FST/FTT planar vs spacepoint" and nothing else.
            if ( mUseSpacePoints || fh->isPV() || fh->isEpd() ) {
                LOG_DEBUG << "Treating " << hitType << " hit as a spacepoint" << endm;
                auto tp = createTrackSpacepointFromMeasurement( mFitTrack, fh, hitId );
                if (tp == nullptr) {
                    LOG_WARN << "Skipping hit with invalid covariance (detid=" << fh->_detid << ")" << endm;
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
            LOG_ERROR << "Exception on fit update (genfit): " << e.what() << endm;
        } catch (std::exception &e) {
            LOG_ERROR << "Exception on fit update (std): " << e.what() << endm;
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

        // The per-sensor AGML shape bounds the planar measurement is built
        // from. createTrackPointFromPlanarMeasurement() reads mFstSensorPhi1/
        // Phi2/Rmin/Rmax; without this loop nothing ever writes them, every
        // read takes its `: 0` default, the strip pitch (phi2-phi1)/nStrip
        // comes out 0, and every FST hit is handed to GenFit at the same local
        // azimuth -- all 1536 phi strips of a wedge on one ray. Filled before
        // the loop below so the early `continue` cannot skip it and the
        // vectors stay index-aligned with mFstSensorPlanes.
        mFstSensorPhi1.clear(); mFstSensorPhi2.clear();
        mFstSensorRmin.clear(); mFstSensorRmax.clear();
        for ( int iShape = 0; iShape < kFstNumSensors; iShape++ ) {
            double sp1 = 0, sp2 = 0, srn = 0, srx = 0;
            StFstDb::sensorShape( iShape % kFstNumSensorsPerWedge, sp1, sp2, srn, srx );
            mFstSensorPhi1.push_back( sp1 );
            mFstSensorPhi2.push_back( sp2 );
            mFstSensorRmin.push_back( srn );
            mFstSensorRmax.push_back( srx );
        }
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
        // One plane per sTGC CHAMBER: 4 stations x 4 pentagons = 16, indexed
        // 4*plane + pent with pent = (4 - StFttDb quadrant) % 4.  See
        // FwdGeomUtils::fttChamberIndex for the measured pent <-> quadrant map.
        //
        // This used to build 32 planes from the two GAS layers of each pentagon
        // (getFttQuadrant).  Two things were wrong with that.  The z was a gas
        // layer, while the FTT point z from StFttDb is the chamber centre; and
        // nothing ever set _genfit_plane_index on an FTT hit, so every FTT hit
        // took mFttPlanes[0] -- station 1, quadrant A.  A PlanarMeasurement
        // keeps only the in-plane components, so that silently moved every FTT
        // hit onto the station-1 plane, up to 52 cm away in z.  Harmless while
        // mUseSpacePoints was true (FTT went down the spacepoint path), which is
        // why it survived: it only became live when planar mode was adopted.
        //
        // The origin now comes from StFttDb, which owns it: chamberCentre(row)
        // with row = 4*station + pent, the same index as the survey row and as
        // FwdHit::_genfit_plane_index. Taking it from the DB-driven geometry
        // means a plane follows an alignment iteration instead of being pinned
        // to whatever fGeom.root was built from.
        //
        // The TGeo value is still read and COMPARED, because the two have to be
        // the same chamber: the hit position comes from StFttDb and the plane
        // used to come from TGeo, and a silent disagreement between them is
        // invisible in planar mode -- a PlanarMeasurement keeps only the
        // in-plane components, so a z offset just moves the hit.
        int nFttPlaneMismatch = 0;
        double worstFttPlaneDz = 0.0;
        double worstFttPlaneDxy = 0.0, worstFttPlaneDx = 0.0, worstFttPlaneDy = 0.0;
        int    worstFttPlaneDxyIdx = -1;
        for (int globalPlaneIndex = 0; globalPlaneIndex < 16; globalPlaneIndex++)
        {
            TVector3 u(1, 0, 0); 
            TVector3 v(0, 1, 0);
            TVector3 o = fwdGeoUtils.getFttChamber(globalPlaneIndex, u, v);

            TVector3 oDb;
            if ( mFttDb && mFttDb->chamberCentre( globalPlaneIndex, oDb ) ){
                const double dz = oDb.Z() - o.Z();
                if ( fabs(dz) > fabs(worstFttPlaneDz) ) worstFttPlaneDz = dz;
                // IN-PLANE too, reported but not fatal. The z check alone is blind
                // exactly where a strip-frame error lives: 17.55 mm is an in-plane
                // quantity, so a plane origin can be right in z and 1.8 cm out in
                // x,y and this check still passes. The plane ORIGIN cancels in a
                // PlanarMeasurement (hit and prediction share it), so this is not a
                // residual by itself -- but the hits come from StFttDb while the
                // material and the cache come from TGeo, and if those disagree
                // about where a chamber is, the hits are displaced relative to
                // everything else in the fit.
                const double ddx = oDb.X() - o.X(), ddy = oDb.Y() - o.Y();
                const double dxy = sqrt( ddx*ddx + ddy*ddy );
                if (kVerbose > 0)
                    LOG_INFO << "FTT plane " << globalPlaneIndex
                             << " (station " << globalPlaneIndex/4 << " pent " << globalPlaneIndex%4
                             << ")  StFttDb-TGeo  dx " << ddx << "  dy " << ddy << " cm" << endm;
                if ( dxy > worstFttPlaneDxy ) {
                    worstFttPlaneDxy = dxy; worstFttPlaneDxyIdx = globalPlaneIndex;
                    worstFttPlaneDx = ddx;  worstFttPlaneDy = ddy;
                }
                // 1 mm: the compiled geometry and StgmGeo1.xml already disagree
                // by up to 9 mm in z (note_stgc_geometry_20260925.txt), so this
                // is tight enough to catch a wrong index or a unit slip and
                // loose enough not to fire on that known difference in x/y.
                if ( fabs(dz) > 0.1 ) nFttPlaneMismatch++;
                o = oDb;
            } else if ( globalPlaneIndex == 0 && atRunInit ) {
                LOG_WARN << "FTT chamber planes: no StFttDb, falling back to the "
                         << "TGeo cache for the plane origins" << endm;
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
        // against a cache built from the same nominal numbers -- it would
        // report perfect agreement and mean nothing.  Say so and report nothing.
        if ( !atRunInit ) {
            LOG_INFO << "FTT chamber planes: " << mFttPlanes.size() << " built before InitRun "
                     << "from StFttDb's pre-run defaults. Placeholders; "
                     << "StFwdTrackMaker::InitRun() rebuilds them from the DB geometry." << endm;
            return;
        }

        // The DB geometry has to be in by now, or the planes just built are the
        // hardcoded defaults wearing a run number.
        if ( mFttDb && !mFttDb->geometryFromDb() ) {
            LOG_ERROR << "FTT chamber planes were built from StFttDb's HARDCODED geometry: "
                      << "loadGeometryFromDb() has not run. The planes will not follow the "
                      << "survey or an alignment iteration. Check that StFttDbMaker is in "
                      << "the chain AHEAD of StFwdTrackMaker, so its InitRun() runs first."
                      << endm;
        }

        // One line per job: the four station z, straight from the built
        // geometry.  Worth having in every log -- the compiled geometry and
        // StgmGeo1.xml currently disagree by up to 9 mm in z (see
        // note_stgc_geometry_20260925.txt), so this is the number that was
        // actually used.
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
                         << "16 chamber z, worst " << worstFttPlaneDz << " cm" << endm;
                LOG_INFO << "FTT chamber planes IN-PLANE: worst |dxy| = " << worstFttPlaneDxy
                         << " cm on chamber " << worstFttPlaneDxyIdx
                         << " (dx " << worstFttPlaneDx << ", dy " << worstFttPlaneDy
                         << " cm). 1.755 cm here would be the strip-frame constant." << endm;
            }
        }
    }
    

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

    /**
     * @brief Warm-start refinement of mFitTrack using tight FST sigma (pitch/sqrt12 for both r and phi).
     *  Steps:
     *   1. Re-seed mFitTrack with current fitted momentum (warm start).
     *   2. Tighten FST U (radial) and V (phi) covariance in-place by factor 12.
     *   3. Run mWarmFitter (KalmanFitter, blowUpFactor=1e6) on mFitTrack.
     *  mFitTrack is left in the tight-sigma fitted state on success; caller calls
     *  gtr.refreshFromTrack() to propagate updated momentum, charge, and covariance.
     *  No restore: every subsequent fitTrack() creates a new shared_ptr<genfit::Track>.
     *  @return true if warm fit converged
     */
    bool warmFitFstTightSigma( Seed_t &seed ) {
        if ( !mFitTrack || !mWarmFitter ) return false;
        // The warm pass works on mFitTrack in place. When it does not converge the
        // caller keeps the previous result (momentum, flags), but the Track object
        // would be left in the diverged state that setDCA, the detector projections
        // and FCSTRK then extrapolate from ("Already extrapolated 361 deg"). On
        // field-on 2022 data that was 57% of warm passes and 40% of stored tracks.
        // Keep a copy and put it back.
        genfit::Track backup( *mFitTrack );
        const bool ok = warmFitFstTightSigmaInPlace( seed );
        if ( !ok ) {
            mFitTrack->swap( backup );
            // swap() leaves each TrackPoint's back-pointer on the Track it came from
            for ( auto tp : mFitTrack->getPoints() ) tp->setTrack( mFitTrack.get() );
            for ( auto tp : backup.getPoints() )     tp->setTrack( &backup );
        }
        return ok;
    }
    bool warmFitFstTightSigmaInPlace( Seed_t &seed ) {

        // Step 1: re-seed from fitted state
        try {
            auto cr  = mFitTrack->getCardinalRep();
            auto msp = mFitTrack->getFittedState(0, cr);
            if ( msp.getMom().Mag() < 0.05 ) return false;
            // set seed state = fitted pos+mom so warm fitter starts from good estimate
            mFitTrack->setStateSeed( msp.getPos(), msp.getMom() );
            TMatrixDSym warmCov(6); warmCov.Zero();
            double p2 = msp.getMom().Mag2();
            for(int i=0;i<3;i++) warmCov(i,i) = 0.01;       // 1mm pos uncertainty
            for(int i=3;i<6;i++) warmCov(i,i) = 0.01 * p2;  // 10% mom uncertainty
            mFitTrack->setCovSeed(warmCov);
        } catch (...) { return false; }

        // Step 2: tighten FST U (radial) and V (phi) covariance in-place.
        // The 2×2 local plane covariance is stored as rawHitCov_ in each PlanarMeasurement.
        // U = radial direction, V = azimuthal direction.
        // Both start from full pitch in the initial fit (to keep the Kalman search window wide).
        // Here, post-convergence, hits are already associated — safe to tighten both to pitch/sqrt12.
        // We divide all 4 elements by scale = 12 = (pitch_full/pitch_sqrt12)^2.
        const float scale = 12.f;  // (full_pitch / (pitch/sqrt12))^2
        std::vector<std::pair<genfit::AbsMeasurement*,TMatrixDSym>> savedMeas;
        for (int ip = 0; ip < (int)mFitTrack->getNumPoints(); ip++) {
            auto tp = mFitTrack->getPointWithMeasurement(ip);
            if (!tp) continue;
            for (int im = 0; im < (int)tp->getNumRawMeasurements(); im++) {
                auto meas = tp->getRawMeasurement(im);
                if (!meas) continue;
                // Identify FST hits by their detId (kFstId) stored in AbsMeasurement.
                // For PlanarMeasurements: detId = fh->_detid = kFstId or kFttId.
                // For spacepoints (BLC): detId may be kTpcId (beamline/PV) or kFcsPresId.
                // Only tighten phi on FST PlanarMeasurements.
                if ( meas->getDetId() != kFstId ) continue; // skip non-FST (FTT, beamline, EPD)
                TMatrixDSym origCov = meas->getRawHitCov(); // save
                savedMeas.push_back({meas, origCov});
                // Tighten both C_UU (radial) and C_VV (phi) — and cross-terms — by scale=12.
                // This brings full-pitch sigma down to pitch/sqrt12 for both directions.
                TMatrixDSym tightCov = origCov;
                tightCov(0,0) /= scale;
                tightCov(1,1) /= scale;
                tightCov(0,1) /= scale;
                tightCov(1,0) /= scale;
                meas->setRawHitCov(tightCov);
            }
        }

        // Step 3: run KalmanFitter on mFitTrack IN-PLACE with tight phi.
        // mFitTrack is left in the tight-phi fitted state — the caller (refitTrack)
        // calls gtr.refreshFromTrack() to pick up the updated momentum, charge,
        // covariance, and convergence flags.  No restore is needed because every
        // subsequent fitTrack() call creates a brand-new shared_ptr<genfit::Track>.
        bool converged = false;
        try {
            mWarmFitter->processTrack(mFitTrack.get());
            mFitTrack->checkConsistency();
            mFitTrack->determineCardinalRep();
            auto status = mFitTrack->getFitStatus();
            converged = status && status->isFitConverged();
        } catch (genfit::Exception &e) {
            LOG_WARN << "warmFitFstTightSigma exception: " << e.what() << endm;
            // Restore measurement covariances so mFitTrack is at least self-consistent
            for (auto &sv : savedMeas) sv.first->setRawHitCov(sv.second);
        } catch (...) {
            for (auto &sv : savedMeas) sv.first->setRawHitCov(sv.second);
        }
        return converged;
    }

    /// The chain's StFttDb, set by StFwdTrackMaker before setup() runs. It owns
    /// the FTT chamber geometry; without it the plane build falls back to the
    /// TGeo cache and says so.
    void setFttDb( StFttDb *db ) { mFttDb = db; }

    genfit::SharedPlanePtr getPlaneFor( FwdHit * fh ){
        
        // sTGC
        if ( fh->isFtt() ){
            if ( fh->_genfit_plane_index >= mFttPlanes.size() ) {
                LOG_ERROR << "Invalid FTT genfit plane index: " << fh->_genfit_plane_index << endm;
                return nullptr;
            }
            return mFttPlanes[fh->_genfit_plane_index];
        }

        // FST
        if ( fh->isFst() ){
            if ( fh->_genfit_plane_index >= mFstSensorPlanes.size() ) {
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
    // Azimuthal limits of each sensor's AGML shape, in its own local frame (degrees).
    // This is where the 1 degree outer gap lives, so the strip decode reads it from
    // here instead of from kFstStripGapPhi.
    vector<double> mFstSensorPhi1, mFstSensorPhi2;
    vector<double> mFstSensorRmin, mFstSensorRmax;  // the shape's radial limits, cm

    genfit::SharedPlanePtr mEpdPlane; // EPD plane

  protected:

    std::unique_ptr<genfit::AbsBField> mBField;

    FwdTrackerConfig mConfig; // main config object
    TString mGeoCache; // the name of the geometry cache file

    // Main GenFit fitter instance
    StFttDb *mFttDb = nullptr;   ///< owner of the FTT chamber geometry; not owned here
    std::unique_ptr<genfit::AbsKalmanFitter> mFitter = nullptr;
    // Warm-start fitter: simple KalmanFitter (no reference-track blow-up)
    // used after normal fit to refine with tight FST phi sigma
    std::unique_ptr<genfit::KalmanFitter> mWarmFitter = nullptr;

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
