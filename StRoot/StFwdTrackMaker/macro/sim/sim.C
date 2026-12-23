//usr/bin/env root4star -l -b -q $0'("'${1:-/gpfs01/star/pwg_tasks/FwdCalib/akio/data/ele45.dev2022sm.vz0.run1.fzd}'",'${2:-100}')'; exit $?
// that is a valid shebang to run script as executable, but with only two arg

// generate some input data using genfzd

TFile *output = 0;

// ---------------------------------------------------------------------------
// WHICH SIMULATION PATH.  One knob, three levels, replacing the two booleans
// that used to encode a third state by both being false.
//
//   kSimSlow  (DEFAULT)  slow sim -> raw hits -> cluster -> hit/point, i.e. the
//                        SAME makers real data goes through, from the raw hit
//                        onward.  This is what makes an MC validation mean
//                        anything, and it is the only level where the FST
//                        strip coordinates exist at all (the fast sim never
//                        sets them -- see StFwdHitLoader::setFstStripNative).
//   kSimFast             StFstFastSimMaker + StFttFastSimMaker.  Fast, and a
//                        test path only: it skips clustering entirely, so the
//                        FTT point comes straight out of the simulator and the
//                        FST hit carries no strip.
//   kSimGeant            GEANT truth hits straight into the tracker, DEBUG
//                        ONLY.  The weakest path we have: no FST sensor index
//                        on the hits, no strips, and the position rasterised
//                        by mFstRasterizer.  Kept because it is useful when
//                        asking whether a problem is in the digitisation.
const int kSimSlow  = 0;
const int kSimFast  = 1;
const int kSimGeant = 2;
int SimLevel = kSimSlow;

bool RunFcsChain = true;
bool RunFwdChain = true;
bool RunMuDstMaker = true;

// OFF by default since 2026-12-07, and the reason is a crash, not a preference.
// StPicoDstMaker takes the YEAR from the run number, a .fzd made by genfzd
// carries run = 1, and 1999 is what that decodes to:
//     StPicoDstMaker:INFO - Run = 1 year = 1999
//     StPicoDstMaker:INFO - Retrieving mtdModuleToQTmap table from database ...
//     StPicoDstMaker:INFO - Retrieving mtdQTSlewingCorr table from database ...
//     <SIGSEGV, exit 139>
// It dies on the FIRST event, after the forward tracking and the MuDst have
// already succeeded, so the loss is silent unless you check the exit code --
// and a pipe into `tr -d '\000'` hides it, because the shell reports the exit
// of tr.  This is $STAR DEV code (no local copy exists in any of our trees) and
// it has nothing to do with the forward detectors; the MTD table it dies on
// does not exist for 1999.  The MuDst is what a forward validation reads
// anyway.  Turn it on only for a sample whose run number decodes to a real
// year, and check the exit code when you do.
bool RunPicoDstMaker = false;

// Which GenFit measurement the forward fit uses.  true = SpacepointMeasurement,
// which is production today; false = PlanarMeasurement, i.e. the strip-native
// arm (#88 makes it selectable, #89 fills it in for the FST, #49 for the FTT).
//
// At SimLevel = kSimGeant this MUST stay true: loadFstHitsFromGEANT sets no
// FwdHit::_genfit_plane_index, so planar mode would put every FST hit on
// mFstSensorPlanes[0].  sim() refuses the combination.
bool UseSpacePoints = true;

// Warm-start refit: seed the track fit from the previous fit's result instead
// of from the seed helix.  This macro has turned it on unconditionally since it
// was written, so true keeps every past sim.C result reproducible -- but it was
// not a knob, and the A/B that decides whether it is still needed could not be
// run from here at all.
//
// The CODE default is false (FwdTracker.h reads
// mConfig.get<bool>("TrackFitter:refit", false) at three sites), so this has to
// be written into the config either way round.  Setting it only when true would
// make UseWarmStartRefit=false mean "say nothing" rather than "off", which
// happens to be correct today and would silently stop being correct the moment
// anything else set the key first.
bool UseWarmStartRefit = true;

// addFttHits guard, see FwdTracker.h.  The historical guard refuses any track
// whose fit reports pT < 0.05, which an FST-only fit NEVER exceeds -- measured
// 2026-12-21, 3688 firings in 100 J/psi events -- so the FTT is never reached
// and the momentum can never recover.  FttGuardDiag logs pT/sigU/sigV at the
// guard without changing behaviour; FttSigUMax > 0 replaces the pT proxy with a
// cut on the projected state's positional sigma, which is what Issue #2 was
// about.  Both off by default, so an unchanged run is byte-comparable.
bool   FttGuardDiag = false;
double FttSigUMax   = -1.0;

// FTT search window.  thresholdX/Y in findFttStripsNearProjectedState are fixed
// at 7.5 cm however good the projection is, so a state with sigma_u ~ 1 cm --
// which is what most ACCEPTED states are -- takes its nearest neighbour out to
// 7 sigma.  >0 scales the measured-coordinate window by this many sigma of the
// projected state, CLAMPED at the existing thresholds so it can only tighten.
double FttWindowNSigma = -1.0;

// Beamline constraint transverse sigma [cm].  The BLC/Primary fits anchor their
// longest lever arm on a point at (0,0,0) whose sigma has been sqrt(0.1) =
// 3.16 mm since the beginning.  A 1 GeV/c track at eta 3.3 bends by a sagitta
// of only ~1.2 mm from the vertex to the last FTT station, so that anchor is
// 2.7x looser than the quantity the fit is trying to measure.  >0 overrides it
// (TrackFinder:beamlineSigmaXY); -1 leaves the historical value in place, so an
// unchanged run stays byte-comparable.
double BeamlineSigmaXY = -1.0;

// Seed pT floor [GeV/c].  The FST-only triple the seeder uses spans ~2.9 cm in
// xy at forward eta and carries no curvature, so it hands GenFit a median seed
// pT of 0.0022 GeV/c for a 1 GeV/c track (measured 2026-12-23).  A too-soft
// seed is the one error KalmanFitterRefTrack cannot recover from.  -1 keeps the
// compiled-in default (GenericFitSeeder::kMinSeedPt = 0.1); 0 restores the old
// unfloored behaviour for A/B; >0 scans the floor.
double MinSeedPt = -1.0;

// FTT time cut, and it MUST NOT be left at the StFttClusterMaker default in
// simulation.  MEASURED 2026-12-08: at kSimSlow the chain made 25-35 StFttRawHit
// per event and then ZERO clusters and ZERO points, in all 20 events of the
// ele45 sample -- the FTT contributed nothing to tracking and nobody noticed,
// because no maker prints a cluster count and the job still exits 0.
//
// Cause: StFttClusterMaker::mTimeCutMode defaults to 0 = kTimeCutModeDB, which
// asks StFttDb for a window and compares it against StFttRawHit::time(), the
// CALIBRATED bcid delta.  That field is written only by StFttHitCalibMaker
// (chain word FttHitCalib), which is not in any simulation chain, and
// StFttSlowSimMaker builds its hits with bcid 0, tb 0, bcidDelta 0 and never
// calls setTime().  So every simulated hit is tested on an uncalibrated time
// against a window derived from Run-22 data, and the window rejects all of them.
//
// kTimeCutModeAcceptAll is the only correct mode for simulated hits: there is no
// calibrated time to cut on.  StFttSimMaker/macro/testFttSlowSim.C already does
// exactly this -- the knowledge existed, sim.C just never applied it.
int FttTimeCutMode = 1;      // 0=DB 1=AcceptAll 2=CalibratedTime 3=Timebin
int FttTimeCutMin  = -9999;  // used only by modes 2 and 3
int FttTimeCutMax  =  9999;

// FST wedge mounting parity, and this one costs TRACKS, not just hits.
//
// StFstDb::setFstmConfig picks which face of its disk each wedge is mounted on:
//   kFstmPreMirror   (1)  AGML wholewedge 1.0 -- every sample generated on
//                         FSTMv1/v1s/v1m/v1sm, i.e. y2022..y2025, dev2021,
//                         dev2022, dev2022m, dev2022sm, dev2026.  ALL EXISTING MC.
//   kFstmAsInstalled (2)  AGML wholewedge 2.0, the real detector.  What DATA and
//                         y2022c/ft2022c samples need.  StFstDb's DEFAULT.
//
// The default is deliberately the real detector, so a simulation macro that says
// nothing reconstructs MC with the DATA parity -- which is what this macro did.
//
// MEASURED 2026-12-08 on ele45.dev2022sm, 20 events: every slow-path FST hit came
// out mirrored about its disk centre.  Inner sensor, wedge at phi 45 deg:
//     GEANT crossed at z = 153.492 / 163.506 / 180.523   (real FTUS nodes)
//     the hit was written at 150.008 / 166.990 / 177.039 (= 2*diskCentre - truth)
// i.e. 2 x 1.7419 cm off on all three disks, x and y exactly right -- the
// signature StFstDb.h names for the wrong parity.  Mirrored hits do not lie on a
// trajectory, so seeding fails: 6 of 13 in-acceptance electrons reconstructed.
//
// Default here is PRE-MIRROR because this macro reads .fzd MC.  A sample built on
// y2022c/ft2022c, or real data, needs 2.
// 0 = decide from the geometry cache name (see sim()'s fstmConfig argument),
// 1 = kFstmPreMirror, 2 = kFstmAsInstalled. Setting this by hand still works and
// still wins over the automatic choice; passing sim()'s fstmConfig argument wins
// over both.
int FstmConfig = 0;

// Apply the FST SURVEY in reco.  -1 = leave StFstHitMaker's own default (OFF),
// 0 = explicitly off, 1 = on.
//
// On an MC sample this is a MISALIGNMENT INJECTION, not a correction, and that
// is what it is here for.  StFstHitMaker::SetApplySurvey()'s own note says a hit
// placed at the pure nominal geometry matches the GEANT hit to better than
// 0.4 mm while the survey would move it ~3 mm, so switching it on in MC moves
// the hit away from the particle that made it by a KNOWN amount.  Reconstructing
// an ideal-geometry sample with the survey on therefore gives a controlled
// misalignment of the survey's own size -- and with the opposite sign to
// generating misaligned and reconstructing ideal.  A charge asymmetry that
// appears here and REVERSES between the two arms is hard to explain as anything
// but misalignment; one that appears in neither bounds the effect.
int ApplyFstSurvey = -1;

// Where the FTT chamber geometry comes from in RECO.
//  -1 = leave StFttDb alone (its own default, the DB survey tables)
//   0 = StFttDb::setUseDbGeometry(false), the hardcoded table
//   1 = the DB survey tables, explicitly
//
// The two subsystems do NOT default the same way: StFttDb::mUseDbGeometry is
// true, StFstDb::mgApplySurvey is false. So in an MC job the FTT reconstructs
// on SURVEYED chamber geometry while the FST is nominal -- and gen.C builds its
// chain without the "misalign" word, so the sample's GEANT hits are ideal for
// both. That mismatch is what "FTT chamber planes: StFttDb and the TGeo cache
// disagree" reports against a misalign0 cache: 8 of 16 chamber z, worst
// -0.291 cm, on y2022c/sdt20211112.000004.
//
// SETTING THIS TO 0 DOES NOT FIX THAT, measured 2026-12-15. The hardcoded
// fallback is resetGeometryToHardcoded(), whose mZLoc comes from
// idealPlaneZLocations_Quad{A,B,C,D} -- and those give the SAME 8 of 16, worst
// -0.291 cm, against the same cache. StFttDb's "ideal" z is itself survey-like,
// not ideal AGML, so there is no setting here that puts the FTT on the geometry
// the sample was generated on. The only pairing the check passes is a misalign1
// cache. Putting MC fully on one footing needs idealPlaneZLocations_* re-derived
// from ideal AGML, which is a separate job.
int UseDbFttGeom = -1;

// DEFAULT CHANGED 2026-12-15 to false: build the named geometry here instead of
// reading a prebuilt fGeom cache. The cache was the only way to get a NAMED tag
// into reco while the on-the-fly arm silently built y2022b (see GeomTag), and
// keeping a cache in step with the sample meant keeping a filename, a tag, a DB
// lane and a mounting parity in step by hand -- which is what went wrong twice
// in December. Building here costs ~30 s a job and cannot drift.
// Set it back to true to use _geomCache, e.g. to reproduce an old result.
bool UseCachedGeom = false;
bool UseConstBz = false;
bool UseZeroB = false;
bool UseFwdVertexBeamConstraint = false; // diagnostic, see where it is used below
int     RaveVerbosity = 0;   // RAVE's own verbosity; 0 says nothing, even on failure
TString RaveMethod    = "";  // "" = GenFit default; try "avr", "kalman", "mvf"

// The chain words per level are set in sim() from SimLevel; these are only the
// FCS and tracking halves, which do not depend on it.
//
// NOTE, and this was a latent bug: the FTT word used to be hardcoded "fttSim",
// which exists ONLY in this fork's BigFullChain.h and was never pushed.  It was
// never reached because RunFttChain=false blanked the string, so the default
// chain ran without it -- but the moment anybody turned the FTT chain on
// against main, BFC would not know the word.  main's words are "fttFastSim" and
// "fttSlowSim", and those are what this macro names now.
TString _fttChain = "";
TString _fcsChain = "fcsSim fcsWFF fcsCluster";
TString _fstChain = "";
TString _fwdTrackChain = "fwdTrack";

// AGML geometry tag, used only when UseCachedGeom is false.  It MUST be the tag
// the sample was generated with; see the banner sim() prints.
// AGML tag, used when UseCachedGeom is false. MUST be the tag the sample was
// generated with -- gen.C's genGeomTag, which is also y2022c. Nothing in the
// .fzd records it, so the two macros agreeing is a convention, not a check.
//
// WAS "dev2022sm agml usexgeom", which did NOT build dev2022sm. MEASURED from
// the Dec-07 suite logs: every UseCachedGeom=false run logged "AgML: Building
// geometry y2022b", 3173 volumes against 3097 in the dev2022sm cache. The bare
// tag word is honoured only by StBFChain::SetGeantOptions() for GEANT's detp
// geometry; on the reco side SetDbOptions() sets only the directory alias and
// St_db_Maker's timestamp picks which Geometry.<tag>.C inside it to run. A
// timestamp change cannot fix that -- dev2022sm begins 20221210 and the lane
// is sdt20211112, and one timestamp serves both the geometry and the sTGC
// constants. The fix, taken from build_geom_misalign.C, is to drop usexgeom
// and call StarGeometry::Construct(tag) explicitly, which is what sim() does.
TString GeomTag = "y2022c";

// 1 = add the bfc "misalign" option so AgPosition reads the survey tables,
// 0 = ideal geometry, tables never read. Must match how the sample was made:
// gen.C builds its chain with no misalign word, so 0 is the pairing for every
// sample generated to date. Set BOTH to 1 to run misaligned end to end.
int Misalign = 0;

// Built from GeomTag and Misalign in sim(); "" means "read _geomCache instead".
TString _geom = "";

// Where sim() parks the geometry it builds on the fly. TrackFitter.h:101 calls
// TGeoManager::Import unconditionally, so the tracker needs a FILE even when the
// geometry is already in memory -- exporting the one we just built is cheaper
// than changing that and keeps this a macro-only change. Goes to $TMPDIR, not
// the work tree and not gpfs, because it is a per-job artefact nobody should
// reuse: the whole point is that it is rebuilt from the tag every time.
TString _otfGeomFile = "";

// Which DB table lane the reconstruction reads. This MUST match the lane the
// sample was generated on, or reco applies different sTGC constants than GEANT
// used -- see the sdt note in build_geom.C: the trailing field is a TIME, so
// plain "sdt20211112" is midnight and silently selects the nominal tables.
// Run-22 post-strip-frame-fix is sdt20211112.000004; the old default here was
// sdt20211016, which is the unaligned lane.
// DEFAULT CHANGED 2026-12-07: was "sdt20211016", which is the UNALIGNED lane,
// while the geometry default above was y2024 -- a Run-24 geometry read with a
// Run-22 unaligned DB lane, and nothing said so.  The default is now a
// CONSISTENT triple: dev2022sm geometry, the Run-22 post-strip-frame-fix
// aligned lane, and the cache built from both.  sim() prints all three and
// checks the cache's own filename against the lane.
TString _sdt = "sdt20211112.000004";

// The geometry cache GenFit builds its planes from. This MUST have been built
// for the same geometry tag and the same DB lane as _sdt above, and as the
// generator used -- there is nothing in the file that says which, so the name
// is the only record. build_geom_misalign.C names them
// fGeom.<geomtag>.misalign<N>.sdt<sdt>[.<label>].root for exactly that reason.
//
// "fGeom.root" is a symlink in the top of the checkout that usually points at
// the Run-22 cache, so leaving this at the default while reconstructing a
// Run-24 sample silently tracks with the wrong geometry. Set it explicitly:
//
// PREFER THE ARGUMENTS. Both knobs are also trailing arguments of sim(), which
// is the safe way to set them -- one call, nothing to get out of order:
//
//   root4star -l -b -q 'sim.C("fwd_lambda_gun.fzd",10,"sdt20240622","fGeom.y2024.misalign0.sdt20240622.root")'
//
// The globals remain for the LoadMacro-then-set route, which is still required
// for every OTHER toggle above (RunFcsChain, UseConstBz, RaveMethod, ...)
// because those are not arguments:
//
//   gROOT->LoadMacro("StRoot/StFwdTrackMaker/macro/sim/sim.C");
//   _sdt = "sdt20240622";
//   _geomCache = "fGeom.y2024.misalign0.sdt20240622.root";
//   sim("fwd_lambda_gun.fzd", 10);
// Absolute, and named for what it is.  "fGeom.root" was a symlink at the top of
// the checkout, so the default silently followed whatever it last pointed at --
// and a fresh checkout (the integration bench, for instance) has no such file
// at all.
// CACHE CHANGED 2026-12-08 to the .prewedgeflip one, to match the default input.
// ele45.dev2022sm.vz0.run1.fzd was generated 2026-10-24 18:00; FstmConfig.xml made
// FSTMv1sm select fstmconfig=2 at 2026-10-25 10:08 and the non-prewedgeflip cache
// was rebuilt at 11:08, i.e. AFTER the mirror -- so pairing them put the sample on
// one mounting phase and the cache on the other.  The check that caught it lived
// in TrackFitter::createAllFstPlanes and compared StFstDb::wedgeOrientation()
// against the flip TGeo reported; it measured this cache with config 2 at 0/108
// mismatches, the prewedgeflip cache with config 2 at 108/108, and the
// prewedgeflip cache with config 1 at 0/108.  GONE since the bench merge of
// 2026-12-15, which took the bench's createAllFstPlanes -- that one builds the
// planes from StFstDb::sensorPlacementByIndex and never reads TGeo for the FST,
// so it has nothing to compare.  Until something replaces it, the parity is only
// as right as the cache name, which is why sim() now derives it from there.
// So the consistent triple for the CURRENT default input is
// prewedgeflip + FstmConfig 1, and that is what the name gives.
// The y2022c pairing works today: cache fGeom.y2022c.misalign{0,1}.sdt20211112
// .000004.root (BOTH are on gpfs now) with FstmConfig 2, which the name selects.
TString _geomCache = "/gpfs01/star/pwg_tasks/FwdCalib/akio/fGeom/fGeom.dev2022sm.misalign1.sdt20211112.000004.prewedgeflip.root";

// Refuse to run when the cache's filename disagrees with _sdt.  The name is the
// only record of which lane a cache was built for, so this is the only check
// available -- set false if you are deliberately crossing them.
bool StrictGeomCheck = true;

// Take the geometry tag, the survey state and the DB lane off the INPUT
// FILENAME when it carries them -- gen.C writes
//     <stem>.run<N>.<geomtag>.<ideal|misalign>.<sdt>.fzd
// and that name is the only record any .fzd has of what GEANT ran on.  The
// stamp beats the defaults above, and loses to anything passed as an argument;
// either way sim() says where each value came from.
//
// Set this false for the LoadMacro-then-set route if you mean the globals to
// stand against a stamped name -- otherwise you will get a WARNING and the
// filename, which is the right default when the two disagree.
bool TrustFileName = true;

void DisableTrackFitting() {
    // Disable track fitting
    StFwdTrackMaker * fwdTrack = (StFwdTrackMaker*) chain->GetMaker( "fwdTrack" );
    assert( fwdTrack );
    fwdTrack->setTrackFittingOff();
}

void DoOnlyGlobalTrackFitting() {
    // Disable track fitting
    StFwdTrackMaker * fwdTrack = (StFwdTrackMaker*) chain->GetMaker( "fwdTrack" );
    if ( fwdTrack ){
        fwdTrack->setConfigKeyValue("TrackFitter:refit", false);
        fwdTrack->setConfigKeyValue("TrackFitter:doGlobalTrackFitting", true);
        fwdTrack->setConfigKeyValue("TrackFitter:doBeamlineTrackFitting", false);
        fwdTrack->setConfigKeyValue("TrackFitter:doPrimaryTrackFitting", false);
        fwdTrack->setConfigKeyValue("TrackFitter:doSecondaryTrackFitting", false);
        // skip finding fwd vertices
        fwdTrack->setConfigKeyValue("TrackFitter:findFwdVertices", false);
    }
}

// ----------------------------------------------------------------------------
// Read the geometry footing back off the input filename, the counterpart of
// gen.C's fwdStampGeom.  Keys on the token that is exactly "ideal" or
// "misalign": the field before it is the AGML tag, and EVERYTHING after it is
// the DB lane, which is how a dotted lane like sdt20211112.000004 survives.
// Requires that lane to begin with "sdt", so a stem that happens to contain the
// word cannot be mistaken for a stamp.  Basename only -- there are directories
// here called ideal-sim-fst-seed.
//
// Returns false, and touches nothing, for every unstamped sample ever made.
bool fwdParseGeomStamp( const char *path, TString &tagOut, int &misalignOut, TString &sdtOut,
                        TString &runOut )
{
    runOut = "";
    TString base = gSystem->BaseName( path );
    if ( base.EndsWith(".fzd") ) base.Remove( base.Length()-4 );

    TObjArray *stampTok = base.Tokenize(".");
    int nStampTok = stampTok->GetEntries();
    int iStampMark = -1;
    for ( int iStampScan = 0; iStampScan < nStampTok; iStampScan++ ) {
        TString oneStampTok = ((TObjString*)stampTok->At(iStampScan))->GetString();
        if ( oneStampTok == "ideal" || oneStampTok == "misalign" ) iStampMark = iStampScan;
    }
    // Needs a tag before it and a lane after it to be a stamp at all.
    if ( iStampMark < 1 || iStampMark >= nStampTok-1 ) { delete stampTok; return false; }

    TString laneFromName = "";
    for ( int iStampJoin = iStampMark+1; iStampJoin < nStampTok; iStampJoin++ ) {
        if ( iStampJoin > iStampMark+1 ) laneFromName += ".";
        laneFromName += ((TObjString*)stampTok->At(iStampJoin))->GetString();
    }
    if ( !laneFromName.BeginsWith("sdt") ) { delete stampTok; return false; }

    misalignOut = ( ((TObjString*)stampTok->At(iStampMark))->GetString() == "misalign" ) ? 1 : 0;
    tagOut      = ((TObjString*)stampTok->At(iStampMark-1))->GetString();
    sdtOut      = laneFromName;
    // The job identity, when the generator put one there: the field just before
    // the tag, spelled run<N>. Reported, not acted on -- it is the only way to
    // tell two otherwise identical samples apart in a log.
    if ( iStampMark >= 2 ) {
        TString maybeRun = ((TObjString*)stampTok->At(iStampMark-2))->GetString();
        if ( maybeRun.BeginsWith("run") && maybeRun.Length() > 3 ) runOut = maybeRun;
    }
    delete stampTok;
    return true;
}

// sdt and geomCache: "" means "leave the global as it is", so every existing
// caller -- including the LoadMacro-then-set route -- behaves exactly as before.
// Passing either one overrides the corresponding global.
void sim(   char *inFile =  "/gpfs01/star/pwg_tasks/FwdCalib/akio/data/ele45.dev2022sm.vz0.run1.fzd",
            int n = 100, // nEvents to run
            const char *sdt = "",       // DB lane, e.g. "sdt20211112.000004"
            const char *geomCache = "", // e.g. "fGeom.y2022c.misalign0.sdt20211112.000004.root"
            int fstmConfig = 0,         // 0 = read it off the cache name; 1 pre-mirror, 2 as installed
            int useDbFttGeom = -1,      // -1 = read it off the cache name; 0 nominal, 1 DB survey
            const char *geomTag = "",   // AGML tag to build, e.g. "y2022c"; "" keeps GeomTag
            int misalign = -1           // 1 survey tables, 0 ideal; -1 keeps Misalign
        ) {
    if ( sdt       && sdt[0]       ) _sdt       = sdt;
    if ( geomCache && geomCache[0] ) _geomCache = geomCache;
    if ( geomTag   && geomTag[0]   ) GeomTag    = geomTag;
    if ( misalign == 0 || misalign == 1 ) Misalign = misalign;

    // Naming a cache on the command line is taken to mean "use it".
    if ( geomCache && geomCache[0] ) UseCachedGeom = true;

    // ---- the footing recorded in the input filename ------------------------
    // gen.C writes <stem>.run<N>.<geomtag>.<ideal|misalign>.<sdt>.fzd; read it back so
    // that the ONE thing which travels with the sample decides what reco stands
    // on. An explicit argument still wins -- that is how you deliberately cross
    // them -- but it has to be passed, not forgotten.
    const char *tagWhy  = "the GeomTag global";
    const char *mislWhy = "the Misalign global";
    const char *laneWhy = "the _sdt global";
    if ( sdt     && sdt[0]     )            laneWhy = "sim()'s sdt argument";
    if ( geomTag && geomTag[0] )            tagWhy  = "sim()'s geomTag argument";
    if ( misalign == 0 || misalign == 1 )   mislWhy = "sim()'s misalign argument";
    {
        TString stampTag = "", stampSdt = "", stampRun = "";
        int stampMisalign = -1;
        if ( !TrustFileName ) {
            cout << "sim.C: TrustFileName is off -- not reading the geometry footing off the "
                    "input filename." << endl;
        } else if ( !fwdParseGeomStamp( inFile, stampTag, stampMisalign, stampSdt, stampRun ) ) {
            cout << "sim.C: NOTE the input filename carries no geometry stamp, so the tag, the "
                    "survey state and the DB lane come from the arguments and the globals and "
                    "NOTHING checks them against the sample. Regenerating with a current gen.C "
                    "gives a name of the form <stem>.run<N>.<geomtag>.<ideal|misalign>.<sdt>.fzd, "
                    "which "
                    "sim.C reads back." << endl;
        } else {
            cout << "sim.C: the input filename says geometry " << stampTag
                 << ( stampMisalign ? " + survey (misalign)" : " ideal" )
                 << ", lane " << stampSdt
                 << ( stampRun.Length() ? TString(", job ") + stampRun : TString("") ) << endl;

            if ( geomTag && geomTag[0] ) {
                if ( GeomTag != stampTag )
                    cout << "sim.C: WARNING geomTag \"" << GeomTag << "\" was asked for, but the "
                            "sample was generated on " << stampTag
                         << ". Going with what was asked for." << endl;
            } else {
                if ( GeomTag != stampTag )
                    cout << "sim.C: WARNING the GeomTag global is \"" << GeomTag << "\" but the "
                            "sample says " << stampTag << " -- going with the filename. Pass "
                            "geomTag, or set TrustFileName=false, to keep the global." << endl;
                GeomTag = stampTag;  tagWhy = "the input filename";
            }

            if ( misalign == 0 || misalign == 1 ) {
                if ( Misalign != stampMisalign )
                    cout << "sim.C: WARNING misalign " << Misalign << " was asked for, but the "
                            "sample was generated " << ( stampMisalign ? "misaligned" : "ideal" )
                         << ". Going with what was asked for." << endl;
            } else {
                if ( Misalign != stampMisalign )
                    cout << "sim.C: WARNING the Misalign global is " << Misalign << " but the "
                            "sample says " << stampMisalign << " -- going with the filename."
                         << endl;
                Misalign = stampMisalign;  mislWhy = "the input filename";
            }

            if ( sdt && sdt[0] ) {
                if ( _sdt != stampSdt )
                    cout << "sim.C: WARNING lane " << _sdt << " was asked for, but the sample was "
                            "generated on " << stampSdt << ". Going with what was asked for."
                         << endl;
            } else {
                if ( _sdt != stampSdt )
                    cout << "sim.C: WARNING the _sdt global is " << _sdt << " but the sample says "
                         << stampSdt << " -- going with the filename." << endl;
                _sdt = stampSdt;  laneWhy = "the input filename";
            }

            // A cache still governs the geometry when one is read, so the stamp
            // becomes a CHECK on the cache instead of the source of the tag.
            // This is exactly the pairing that went wrong twice in December.
            if ( UseCachedGeom ) {
                TString cacheBase = gSystem->BaseName( _geomCache.Data() );
                if ( !cacheBase.Contains( stampTag ) )
                    cout << "sim.C: WARNING the sample is " << stampTag << " but the cache is "
                         << cacheBase << " -- the cache decides the geometry, and it looks like "
                            "a different tag." << endl;
                if ( !cacheBase.Contains( stampMisalign ? "misalign1" : "misalign0" ) )
                    cout << "sim.C: WARNING the sample is "
                         << ( stampMisalign ? "misaligned" : "ideal" ) << " but the cache "
                         << cacheBase << " does not say misalign"
                         << ( stampMisalign ? 1 : 0 ) << "." << endl;
            }
        }
    }

    // ---- FST wedge mounting parity -----------------------------------------
    // Getting this wrong mirrors every FST hit about its disk centre, so the
    // hits no longer lie on a trajectory and seeding fails -- see the FstmConfig
    // note at the top for the measurement. It has to agree with the GEOMETRY the
    // cache was built from, and the cache's NAME is the only record of that, so
    // read it from there rather than make the caller remember. y2022c and
    // ft2022c are the mirrored (as-installed) tags, which is what PR28 wired
    // fstmConfig 2 to; everything else is pre-mirror.
    // Precedence: this argument, then a FstmConfig the caller set by hand, then
    // the name.
    {
        // Whichever geometry is actually in force: the cache's filename when one
        // is read, the tag itself when it is built here.
        TString geomSrc  = UseCachedGeom ? TString(_geomCache) : GeomTag;
        const char *srcWhat = UseCachedGeom ? "the geometry cache name" : "the AGML tag";
        int fstmFromName = ( geomSrc.Contains("y2022c") || geomSrc.Contains("ft2022c") ) ? 2 : 1;
        const char *fstmWhy = srcWhat;
        if ( fstmConfig == 1 || fstmConfig == 2 ) {
            if ( fstmConfig != fstmFromName )
                cout << "sim.C: WARNING fstmConfig " << fstmConfig << " was asked for, but "
                     << geomSrc << " looks like mounting " << fstmFromName
                     << ". Going with what was asked for." << endl;
            FstmConfig = fstmConfig;  fstmWhy = "sim()'s fstmConfig argument";
        } else if ( FstmConfig == 1 || FstmConfig == 2 ) {
            if ( FstmConfig != fstmFromName )
                cout << "sim.C: WARNING the FstmConfig global is " << FstmConfig << ", but "
                     << geomSrc << " looks like mounting " << fstmFromName
                     << ". Going with the global." << endl;
            fstmWhy = "the FstmConfig global";
        } else {
            FstmConfig = fstmFromName;
        }
        cout << "sim.C: FST wedge mounting = " << FstmConfig << ", from " << fstmWhy << endl;

        // ---- and where the FTT chamber geometry comes from ------------------
        // NOT derived from the cache name, unlike the mounting parity above:
        // see the UseDbFttGeom note at the top for the measurement that says
        // neither setting agrees with a misalign0 cache. Left alone unless asked.
        if ( useDbFttGeom == 0 || useDbFttGeom == 1 ) UseDbFttGeom = useDbFttGeom;
        if ( UseDbFttGeom == 0 || UseDbFttGeom == 1 )
            cout << "sim.C: FTT chamber geometry forced to "
                 << ( UseDbFttGeom ? "the DB survey tables" : "StFttDb's hardcoded table" ) << endl;
        bool geomIsIdeal = UseCachedGeom ? geomSrc.Contains("misalign0") : ( Misalign == 0 );
        if ( geomIsIdeal )
            cout << "sim.C: NOTE the geometry in force is IDEAL (no survey), while StFttDb serves "
                    "survey-like chamber z either way -- expect the FTT chamber-plane check to "
                    "report ~0.3 cm on 8 of 16. Misalign=1 is the pairing that passes, but it "
                    "only matches the sample if gen.C was run misaligned too." << endl;
    }
    // ---- what this run is, said out loud -----------------------------------
    TString simLevelName = "slow sim + clustering (the real-data makers)";
    if ( SimLevel == kSimFast  ) simLevelName = "FAST sim (test path: no clustering, no FST strips)";
    if ( SimLevel == kSimGeant ) simLevelName = "GEANT direct (DEBUG ONLY: no sensor index, no strips)";

    cout << "=====================================================================" << endl;
    cout << "sim.C" << endl;
    cout << "  input       = " << inFile << endl;
    cout << "  events      = " << n << endl;
    cout << "  SimLevel    = " << SimLevel << "  " << simLevelName << endl;
    cout << "  measurement = " << (UseSpacePoints ? "space points (production)" : "PLANAR (strip-native)") << endl;
    cout << "  DB lane     = " << _sdt << "   (from " << laneWhy << ")" << endl;
    cout << "  geometry    = " << (UseCachedGeom
              ? TString("cache ") + _geomCache
              : TString("AGML ") + GeomTag + ( Misalign ? " + survey (misalign)" : " ideal" )) << endl;
    cout << "                tag from " << tagWhy << ", survey state from " << mislWhy << endl;
    cout << "  ^ the lane AND the geometry must both match what the sample was" << endl;
    cout << "    GENERATED with. Nothing INSIDE either file records that -- the" << endl;
    cout << "    input FILENAME is the record, which is why sim() reads it." << endl;
    cout << "=====================================================================" << endl;

    // The cache's filename is the only record of the lane it was built for, so
    // cross-check it against _sdt before trusting a single number out of this.
    if ( UseCachedGeom && StrictGeomCheck ){
        TString cacheBase = gSystem->BaseName( _geomCache );
        if ( !cacheBase.Contains( _sdt ) ){
            cout << "sim.C: FATAL -- the geometry cache does not name this DB lane." << endl;
            cout << "  lane  = " << _sdt << endl;
            cout << "  cache = " << cacheBase << endl;
            cout << "  Reconstructing with a cache built for a different lane tracks" << endl;
            cout << "  with the wrong geometry and says nothing about it.  Pass a" << endl;
            cout << "  matching cache, or set StrictGeomCheck = false on purpose." << endl;
            return;
        }
    }

    // Planar mode on GEANT hits is a silent wrong answer, not a slow one.
    if ( !UseSpacePoints && SimLevel == kSimGeant ){
        cout << "sim.C: FATAL -- planar measurements with SimLevel = kSimGeant." << endl;
        cout << "  loadFstHitsFromGEANT sets no FwdHit::_genfit_plane_index, so" << endl;
        cout << "  every FST hit would be fitted on mFstSensorPlanes[0] and the" << endl;
        cout << "  fit would still converge.  Use kSimSlow for planar mode." << endl;
        return;
    }

    // ---- the chain words that depend on SimLevel ---------------------------
    // kSimSlow: the slow sims write raw hits, so clustering follows, exactly as
    //   on real data.  FTT: fttSlowSim -> StFttRawHit, FttClu -> clusters,
    //   FttCluPoint -> StFttClusterPointMaker's points (#47, merged 12-02).
    //   FST: fstSlowSim -> StFstCollection, then fstCluster and fstHit.
    //   fstRawHit is NOT named: that maker reads real DAQ, and in MC the slow
    //   sim is the raw-hit producer.
    // kSimFast: StFttFastSimMaker makes StFttPoint DIRECTLY and StFstFastSimMaker
    //   makes hits directly, so neither needs a clustering word.
    // kSimGeant: no simulator at all; the tracker reads GEANT, and the FTT
    //   points are made by a hand-added StFttClusterPointMaker below.
    if ( SimLevel == kSimSlow ){
        _fstChain = "fstSlowSim fstCluster fstHit";
        _fttChain = "fttSlowSim FttClu FttCluPoint";
    } else if ( SimLevel == kSimFast ){
        _fstChain = "fstFastSim";
        _fttChain = "fttFastSim";
    } else {
        // NOT empty, and this was MEASURED the hard way on 2026-12-07: with no
        // FTT word at all, nothing loads libStFttDbMaker, and then
        // libStFwdTrackMaker fails at dlopen with
        //     undefined symbol: _ZTI7StFttDb
        //     BFC:FATAL - problem with loading of libStFwdTrackMaker
        // because the tracker takes the FTT geometry from StFttDb now.  The
        // whole chain then aborts in StBFChain::Load.  So the GEANT level asks
        // for the two DB makers and nothing else: no simulator, no clustering.
        _fstChain = "fstDb";
        _fttChain = "fttDb";
    }

    // "" puts no geometry words in the chain and makes StFwdTrackMaker read
    // _geomCache instead. Otherwise ask AgML for the tag -- deliberately WITHOUT
    // usexgeom, which is what made this arm build y2022b; see GeomTag.
    if ( UseCachedGeom ) _geom = "";
    else                 _geom = GeomTag + " agml" + ( Misalign ? " misalign" : "" );

    // Misaligned geometry IS built here; see the two calls in the build block
    // below. It needs more than the chain word -- that alone silently yields an
    // ideal detector.

    // Setup the chain for reading an FZD
    TString _chain = "";

    // Now turn off parts of the chain that we don't need
    if (!RunFcsChain)
        _fcsChain = "";
    if (!RunFwdChain)
        _fwdTrackChain = "";

    if (RunFcsChain && RunFwdChain){
        _fwdTrackChain = "fwdTrack fcsTrackMatch";
    }
    
    // Form the complete chain
    _chain = Form("fzin %s %s %s %s %s %s MakeEvent StEvent McEvent ReverseField bigbig evout cmudst tree", _geom.Data(), _sdt.Data(), _fttChain.Data(), _fcsChain.Data(), _fstChain.Data(), _fwdTrackChain.Data());
    // Note, I dont include the PicoWrite and PicoVtxless in chain because they load a bunch of things I dont want (and somehow cannot remove with -options)
    printf("Chain: \n%s\n", _chain.Data());
    

    gSystem->Load( "libStarRoot.so" );

    // Needed before bfc when the survey tables will be read: they live as CINT
    // macros that #include "tables/St_Survey_Table.h", and CINT cannot parse
    // that header's ClassDefTable unless the dictionary is already loaded --
    // without it LoadTable errors and St_db_Maker.cxx:932 asserts. Lifted from
    // build_geom_misalign.C, which hit exactly this.
    if ( !UseCachedGeom && Misalign ) {
        gSystem->Load( "libSt_base.so" );
        gSystem->Load( "libStDb_Tables.so" );
        if ( !TClass::GetClass("St_Survey") ) {
            cout << "sim.C: FATAL -- St_Survey dictionary not loaded, the survey "
                    "tables would fail to parse" << endl;
            return;
        }
    }

    gROOT->LoadMacro("bfc.C");
    bfc(-1, _chain, inFile);

    // ---- build the named geometry, if we are not reading a cache ------------
    // The chain word alone does NOT do this; see the GeomTag note. Same recipe
    // as build_geom_misalign.C, minus the Export at the end -- including the
    // FCS-to-air swap, without which GenFit extrapolates to the shower max at
    // z=725 cm through calorimeter material the cache would not have had.
    if ( !UseCachedGeom ) {
        if ( Misalign ) {
            // THE TWO THINGS THE CHAIN WORD DOES NOT DO, both required, neither
            // sufficient alone. MEASURED 2026-12-15 against the prebuilt
            // fGeom.y2022c.misalign1 cache, summing all 8072 node translations:
            //
            //   ideal                     sumX 623624.489035  sumY -14372.291236
            //   SetReal() only            sumX 623624.489035  sumY -14372.291236
            //   SetReal() + db->Init()    sumX 623628.887385  sumY -14334.864456
            //   the prebuilt cache        sumX 623628.887385  sumY -14334.864456
            //
            // i.e. the pair reproduces the cache exactly, to all nine decimals.
            //
            // (1) AgPosition::SetReal() swaps the AgMLDbFunctor that returns
            //     identity for an AgMLDbMatrix that actually reads the tables.
            //     StBFChain.cxx:1012 does this -- but inside StBFChain::Init(),
            //     which bfc(-1,...) never calls. Without it every lookup comes
            //     back as no misalignment and the geometry is ideal, silently:
            //     the chain still logs "misalign is ON: Misaligned Geometry".
            // (2) St_db_Maker has to be initialised before the functor can read
            //     anything. Calling Init() directly is safe here -- the
            //     St_db_Maker::Init() sets kInitBeg on ITSELF at its second
            //     line, and StMaker.cxx:689 asserts that bit is clear when
            //     chain->Init() reaches the maker -- so the bit is cleared
            //     again once the geometry is built, below, and the chain then
            //     initialises db the normal way. Measured: without the clear
            //     the job aborts with
            //       Assertion `!( maker->TestBIT(kInitBeg) || ... )' failed.
            //
            // Not the timestamp: SetDbOptions runs in StBFChain::Instantiate(),
            // so the lane is already set under bfc(-1).
            StMaker *dbMkGeo = chain->GetMaker("db");
            if ( !dbMkGeo ) {
                cout << "sim.C: FATAL -- no \"db\" maker, cannot read the survey tables" << endl;
                return;
            }
            dbMkGeo->Init();

            TInterpreter::EErrorCode incErr;
            gInterpreter->ProcessLine( "#include \"tables/St_Survey_Table.h\"", &incErr );
            if ( incErr != TInterpreter::kNoError ) {
                cout << "sim.C: FATAL -- could not pre-parse tables/St_Survey_Table.h" << endl;
                return;
            }
        }
        if ( Misalign ) AgPosition::SetReal();
        AgModule::SetStacker( new StarTGeoStacker() );
        AgPosition::SetDebug( Misalign ? 2 : 0 );
        cout << "sim.C: building geometry [" << GeomTag << "] lane " << _sdt
             << " misalign=" << Misalign << endl;
        StarGeometry::Construct( GeomTag.Data() );

        TGeoMaterial *airMatFwd = new TGeoMaterial("AIR_FCS", 14.61, 7.3, 1.205e-3);
        TGeoMedium   *airMedFwd = new TGeoMedium("AIR_FCS",
                                    gGeoManager->GetListOfMedia()->GetEntries()+1, airMatFwd);
        TObjArray *volsFwd = gGeoManager->GetListOfVolumes();
        int nAirFwd = 0;
        for ( int ivFwd = 0; ivFwd < volsFwd->GetEntries(); ivFwd++ ) {
            TGeoVolume *vFwd = (TGeoVolume*)volsFwd->At(ivFwd);
            TString mnameFwd = vFwd->GetMaterial()->GetName();
            if ( mnameFwd.BeginsWith("WcalGeo") || mnameFwd.BeginsWith("HcalGeo") ) {
                vFwd->SetMedium( airMedFwd );  nAirFwd++;
            }
        }
        cout << "sim.C: geometry built, " << gGeoManager->GetListOfVolumes()->GetEntries()
             << " volumes, " << nAirFwd << " FCS volumes replaced with air" << endl;
        if ( nAirFwd == 0 )
            cout << "sim.C: WARNING nothing was replaced -- does [" << GeomTag
                 << "] have an FCS?" << endl;

        // Hand db back exactly as the chain expects to find it. Everything the
        // survey needed has already been read into the geometry above, so the
        // re-Init that follows is redundant work, not a correctness problem.
        if ( Misalign ) {
            StMaker *dbMkGeo2 = chain->GetMaker("db");
            if ( dbMkGeo2 ) {
                dbMkGeo2->ResetBIT( StMaker::kInitBeg );
                dbMkGeo2->ResetBIT( StMaker::kInitEnd );
            }
        }

        _otfGeomFile = TString::Format( "%s/fGeom.%s.misalign%d.%s.pid%d.root",
                                        gSystem->TempDirectory(), GeomTag.Data(),
                                        Misalign, _sdt.Data(), gSystem->GetPid() );
        gGeoManager->Export( _otfGeomFile.Data() );
        cout << "sim.C: geometry exported for the tracker: " << _otfGeomFile << endl;
    }

    // gSystem->Load("StEEmcDb.so");

    if ( UseConstBz )
        StarMagField::setConstBz(true);

    // FCS setup, if included
    if (RunFcsChain) {

        StFcsDbMaker* fcsdbmkr = (StFcsDbMaker*) chain->GetMaker("fcsDbMkr");
        cout << "fcsdbmkr="<<fcsdbmkr<<endl;
        StFcsDb* fcsdb = (StFcsDb*) chain->GetDataSet("fcsDb");
        fcsdb->forceFixGain();
        fcsdb->forceFixGainCorrection();
        cout << "fcsdb="<<fcsdb<<endl;
        //fcsdbmkr->setDbAccess(1);

        // Configure FCS simulator
        StFcsFastSimulatorMaker *fcssim = (StFcsFastSimulatorMaker*) chain->GetMaker("fcsSim");
        fcssim->setDebug(1);
        //fcssim->setLeakyHcal(0);

        StFcsWaveformFitMaker *fcsWFF= (StFcsWaveformFitMaker*) chain->GetMaker("StFcsWaveformFitMaker");
        fcsWFF->setEnergySelect(0);

        StFcsClusterMaker *fcsclu = (StFcsClusterMaker*) chain->GetMaker("StFcsClusterMaker");
        fcsclu->setDebug(1);
    }

    gSystem->Load("StFwdUtils.so");

    // Apply (or not) the FST survey -- see ApplyFstSurvey at the top.
    if ( ApplyFstSurvey == 0 || ApplyFstSurvey == 1 ) {
        // sim.C carries no #includes, so CINT needs the dictionary before the
        // cast -- and it aborts SILENTLY on the first unknown method, which
        // would look like the toggle having had no effect.
        gSystem->Load( "libStFstHitMaker" );
        // NOT GetMaker("fstHit"): BigFullChain.h:1570 leaves the NAME field empty
        // for this option, so nothing is registered under "fstHit" and the lookup
        // silently returns 0.  Ask by CLASS instead.
        StFstHitMaker *fstHitMkr =
            (StFstHitMaker*) chain->GetMakerInheritsFrom( "StFstHitMaker" );
        if ( fstHitMkr ) {
            fstHitMkr->SetApplySurvey( ApplyFstSurvey == 1 );
            cout << "sim.C: FST survey in reco is "
                 << ( ApplyFstSurvey == 1 ? "ON (a ~3 mm MISALIGNMENT INJECTION on an "
                                            "ideal-geometry sample)" : "explicitly OFF" ) << endl;
        } else {
            cout << "sim.C: WARNING ApplyFstSurvey was set but there is no fstHit maker "
                    "in this chain -- nothing applied." << endl;
        }
    }

    // Configure FST FastSim -- only exists at kSimFast
    if (SimLevel == kSimFast){
        StFstFastSimMaker *fstFastSim = (StFstFastSimMaker*) chain->GetMaker( "fstFastSim" );
        if (fstFastSim) {
            printf("fstFastSim = %p\n", fstFastSim);
            TString qaoutname(gSystem->BaseName(inFile));
            qaoutname.ReplaceAll(".fzd", ".FastSimu.QA.root");
            
            // if (SiIneff)
            //     fstFastSim->SetInEfficiency(0.1); // inefficiency of Si

            fstFastSim->SetQAFileName(qaoutname);
        }
    }

    // FST wedge mounting parity.  A static on StFstDb, so it only has to be set
    // before the first event; see the FstmConfig note at the top for what the
    // wrong value does to the hit z and to the track efficiency.
    gSystem->Load( "libStFstDbMaker" );
    StFstDb::setFstmConfig( FstmConfig );
    cout << "sim.C: StFstDb fstmConfig = " << FstmConfig
         << ( FstmConfig == 1 ? "  (pre-mirror -- correct for every existing MC sample)"
                              : "  (as installed -- data/y2022c parity)" ) << endl;

    gSystem->Load( "StFttDbMaker" );
    gSystem->Load( "libStFttSimMaker" );

    // The FTT time cut.  Only kSimSlow runs StFttClusterMaker at all (kSimFast
    // makes points directly, kSimGeant makes them from GEANT hits), so this is
    // the only level where the cut can throw anything away -- and at the default
    // mode it threw away everything.  See the FttTimeCutMode note at the top.
    if ( SimLevel == kSimSlow ){
        // BFC's FttClu word has already loaded this, but CINT needs the
        // dictionary in hand before it will accept the cast.
        gSystem->Load( "libStFttClusterMaker" );
        StFttClusterMaker * fttClu = (StFttClusterMaker*) chain->GetMaker( "stgcCluster" );
        if ( fttClu ){
            fttClu->SetTimeCut( FttTimeCutMode, FttTimeCutMin, FttTimeCutMax );
            cout << "sim.C: StFttClusterMaker time cut mode=" << FttTimeCutMode
                 << " min=" << FttTimeCutMin << " max=" << FttTimeCutMax
                 << ( FttTimeCutMode == 1 ? "  (AcceptAll -- correct for sim)" : "" )
                 << endl;
        } else {
            cout << "sim.C: WARNING -- no maker named stgcCluster, FTT time cut NOT set."
                 << endl;
        }
    }

    // At kSimGeant there is no simulator and no clustering, so the FTT points
    // have to be made by hand from the GEANT hits.  At kSimSlow the SAME maker
    // runs from the chain as "FttCluPoint", on real clusters, and adding a
    // second copy here would double the points -- which is why this is gated.
    if ( SimLevel == kSimGeant ){
        gSystem->Load( "libStFttClusterPointMaker" );
        StFttClusterPointMaker * fttClusterPointMaker = new StFttClusterPointMaker("fttClusterPointMaker");
        fttClusterPointMaker->SetDebug(1);
        fttClusterPointMaker->setUseGeantData( true );
        chain->AddBefore("fwdTrack", fttClusterPointMaker);
    }
        
    // Configure the Forward Tracker
        StFwdTrackMaker * fwdTrack = (StFwdTrackMaker*) chain->GetMaker( "fwdTrack" );

        if ( fwdTrack ){
            // setGeoCache ALWAYS, whichever geometry is in force. Leaving it
            // unset makes StFwdTrackMaker::Init() derive a name from the input
            // file and import that, which does not exist -- a segfault, and the
            // reason the on-the-fly arm was never usable.
            if ( _geom == "" ){
                if ( gSystem->AccessPathName( _geomCache ) ){
                    cout << "sim.C: FATAL -- geometry cache [" << _geomCache
                         << "] does not exist. Build it with build_geom_misalign.C" << endl;
                    return;
                }
                cout << "Using the Geometry cache: " << _geomCache << endl;
                fwdTrack->setGeoCache( _geomCache );
            } else {
                cout << "Using the geometry built here: " << _otfGeomFile << endl;
                fwdTrack->setGeoCache( _otfGeomFile );
            }

            // Output beside the MACRO's working directory, not beside the input:
            // the input often lives in somebody else's area, or in a read-only
            // sample directory, and "%s.output.root" on an absolute input path
            // tried to write there.
            TString outBase( gSystem->BaseName( inFile ) );
            outBase.ReplaceAll( ".fzd", "" );
            fwdTrack->setOutputFilename( TString::Format( "%s.output.root", outBase.Data() ).Data() );

            // Seeding, stated explicitly.  It used to be left to the code default
            // ("fst" in doTrackFinding), which is the same thing -- but the real-data
            // path (fwd_afterburner_db.C) calls setSeedFindingWithFst() outright, and
            // two paths that must agree should not agree only by both happening to
            // take an unstated default.
            fwdTrack->setSeedFindingWithFst();

            // Fitter
            fwdTrack->setFitDebugLvl( 0 );
            fwdTrack->setFitMinIterations( 10 );
            fwdTrack->setFitMaxIterations( 20 );
            
            fwdTrack->setDeltaPval( 1e-1 );
            fwdTrack->setRelChi2Change( 1e-6 );
            
            // The hit sources follow SimLevel.  The enum is
            // {GEANT=0, STEVENT=1, MUDST=2, IGNORE=3}.
            //
            // FTT is ALWAYS StEvent: at kSimSlow the chain's FttCluPoint put the
            // points there, at kSimFast StFttFastSimMaker did, and at kSimGeant
            // the hand-added maker above did.  There is never a reason to read
            // FTT from GEANT directly.
            //
            // FST is StEvent except at kSimGeant.  Reading FST from GEANT is
            // what makes that level the weakest path: loadFstHitsFromGEANT sets
            // no FwdHit::_genfit_plane_index, so in PLANAR mode every FST hit
            // would land on mFstSensorPlanes[0].  Space points are the default,
            // so it is not wrong today -- but do not combine kSimGeant with
            // TrackFitter:useSpacePoints = 0.
            fwdTrack->setFttHitSource( 1 /*STEVENT*/ );
            fwdTrack->setFstHitSource( SimLevel == kSimGeant ? 0 /*GEANT*/ : 1 /*STEVENT*/ );

            // DisableTrackFitting();
            // DoOnlyGlobalTrackFitting();
            // fwdTrack->setTrackFittingOff();
            // Printed, because FwdTracker.h's own "TrackFitter:refit = N" line
            // is a LOG_INFO and Info is off for this maker, so the log would
            // otherwise not say which arm ran.
            cout << "sim.C: warm-start refit is " << ( UseWarmStartRefit ? "ON" : "OFF" )
                 << " (TrackFitter:refit = " << ( UseWarmStartRefit ? 1 : 0 ) << ")" << endl;
                        fwdTrack->setConfigKeyValue( "TrackFitter:refit", UseWarmStartRefit );

            // Only set when asked, so an unchanged run writes nothing new.
            if ( FttGuardDiag ) {
                cout << "sim.C: addFttHits guard diagnostics ON" << endl;
                fwdTrack->setConfigKeyValue( "TrackFitter:fttGuardDiag", 1 );
            }
            if ( FttSigUMax > 0 ) {
                cout << "sim.C: addFttHits sigma gate ON, fttSigUMax = "
                     << FttSigUMax << " cm (pT proxy bypassed)" << endl;
                fwdTrack->setConfigKeyValue( "TrackFitter:fttSigUMax", FttSigUMax );
            }
            if ( FttWindowNSigma > 0 ) {
                cout << "sim.C: FTT search window sigma-scaled at "
                     << FttWindowNSigma << " sigma (clamped at the fixed thresholds)" << endl;
                fwdTrack->setConfigKeyValue( "TrackFitter:fttWindowNSigma", FttWindowNSigma );
            }
            if ( MinSeedPt >= 0 ) {
                cout << "sim.C: seed pT floor = " << MinSeedPt
                     << " GeV/c (0 = unfloored, the pre-2026-12-23 behaviour)" << endl;
                fwdTrack->setConfigKeyValue( "TrackFitter:minSeedPt", MinSeedPt );
            }
            if ( BeamlineSigmaXY > 0 ) {
                cout << "sim.C: beamline constraint sigma_xy = " << BeamlineSigmaXY
                     << " cm (default is sqrt(0.1) = 0.316)" << endl;
                fwdTrack->setConfigKeyValue( "TrackFinder:beamlineSigmaXY", BeamlineSigmaXY );
            }

            // The measurement type.  Only set when false, so an unchanged run
            // writes nothing new into the config and stays byte-comparable with
            // the baseline.
            if ( !UseSpacePoints ){
                cout << "sim.C: PLANAR measurements (TrackFitter:useSpacePoints = 0)" << endl;
                fwdTrack->setConfigKeyValue( "TrackFitter:useSpacePoints", 0 );
            }

            // Diagnostic only: regularise the RAVE vertex fit with the
            // beamspot. Forward tracks are within ~10 deg of the beam, so the
            // unconstrained fit is badly conditioned along z. Turning this on
            // biases a SECONDARY vertex towards the beamline, so it is not a
            // setting for a Lambda study -- it is how you find out whether
            // conditioning is why RAVE returns nothing.
            if ( RaveVerbosity > 0 )
                fwdTrack->setConfigKeyValue( "TrackFitter:raveVerbosity", RaveVerbosity );
            if ( RaveMethod != "" )
                fwdTrack->setConfigKeyValue( "TrackFitter:raveMethod", RaveMethod.Data() );

            if ( UseFwdVertexBeamConstraint ){
                cout << "sim.C: RAVE beam constraint ON (diagnostic)" << endl;
                fwdTrack->setConfigKeyValue( "TrackFitter:fwdVertexBeamConstraint", 1 );
            }
            
            if ( UseZeroB ){
                cout << "Setting B = 0" << endl;
                fwdTrack->setZeroB( true );
            }
            // StFwdTrackMaker has no setConstBz(): PR #35 replaced it with a config
            // key, and CINT aborts silently on the first unknown method, so this
            // whole macro died here whenever UseConstBz was set. It must also be set
            // either way, because TrackFitter:fieldFstConstBz DEFAULTS TO TRUE --
            // setting it only when UseConstBz is true would leave "UseConstBz =
            // false" running with a constant Bz over the FST volume anyway.
            cout << "Bz over the FST volume is " << ( UseConstBz ? "CONSTANT" : "the field map" ) << endl;
            fwdTrack->setConfigKeyValue( "TrackFitter:fieldFstConstBz", UseConstBz ? 1 : 0 );

            
            cout << "fwd tracker setup" << endl;
        }
    
    bool doFitQA = false;
    if ( doFitQA ){
        StFwdFitQAMaker *fwdFitQA = new StFwdFitQAMaker();
        fwdFitQA->SetDebug();
        TString fitqaoutname(gSystem->BaseName(inFile));
        fitqaoutname.ReplaceAll(".fzd", ".FwdFitQA.root");
        fwdFitQA->setOutputFilename( fitqaoutname );
        chain->AddAfter("fwdTrack", fwdFitQA);
    }

    bool doFwdAna = false;
    if (!RunFcsChain && doFwdAna ){
        StFwdAnalysisMaker *fwdAna = new StFwdAnalysisMaker();
        fwdAna->SetDebug();
        chain->AddAfter("fwdTrack", fwdAna);
    }


    StMuDstMaker * muDstMaker = (StMuDstMaker*)chain->GetMaker( "MuDst" );
    // if (RunFcsChain) {
    //     // FwdTrack and FcsCluster assciation
    //     gSystem->Load("StFcsTrackMatchMaker");
    //     StFcsTrackMatchMaker *match = new StFcsTrackMatchMaker();
    //     match->setMaxDistance(6,10);
    //     match->setFileName("fcstrk.root");
    //     match->SetDebug();
    //     chain->AddMaker(match);

    //     if ( doFwdAna ){
    //         StFwdAnalysisMaker *fwdAna = new StFwdAnalysisMaker();
    //         fwdAna->SetDebug();
    //         chain->AddAfter("FcsTrkMatch", fwdAna);
    //     }

    //     // Produce MuDst output
    //     if ( muDstMaker )
    //         chain->AddAfter( "FcsTrkMatch", muDstMaker );
    // } else {
    //     if ( muDstMaker && doFwdAna )
    //         chain->AddAfter( "fwdAna", muDstMaker );
    // }

    // The PicoDst -- see RunPicoDstMaker at the top of this file for why this
    // is off by default.
    if ( RunPicoDstMaker ){
        gSystem->Load("libStPicoEvent");
        gSystem->Load("libStPicoDstMaker");
        StPicoDstMaker *picoMk = new StPicoDstMaker(StPicoDstMaker::IoWrite);
        cout << "picoMk = " << picoMk << endl;
        picoMk->setVtxMode(StPicoDstMaker::Vtxless);
    }

    StMemStat stmem;
    stmem.PrintMem("MEM before Chain::Init");
chain_loop:
	chain->Init();

    // After Init() and before the first event, which is when StFttDbMaker's
    // InitRun() actually loads the chamber geometry. The object exists from the
    // maker's constructor (AddData(new StFttDb("fttDb"))), so it can be asked
    // this early; the geometry it will load cannot.
    {
        if ( UseDbFttGeom == 0 || UseDbFttGeom == 1 ) {
            StFttDb *fttDbForGeom = dynamic_cast<StFttDb*>( chain->GetDataSet("fttDb") );
            if ( fttDbForGeom ) fttDbForGeom->setUseDbGeometry( UseDbFttGeom == 1 );
            else cout << "sim.C: WARNING no fttDb dataset, so the FTT geometry source "
                         "cannot be set; this chain may have no FTT" << endl;
        }
    }
    stmem.PrintMem("MEM after Chain::Init");

    //_____________________________________________________________________________
    //
    // MAIN EVENT LOOP
    //_____________________________________________________________________________
    for (int i = 0; i < n; i++) {

        cout << "--------->START EVENT: " << i << endl;

        if (i > 1)
            stmem.PrintMem("MEM before Chain::Clear + Make");
        chain->Clear();
        if (kStOK != chain->Make())
            break;

        if (i > 1)
            stmem.PrintMem("MEM after Chain::Clear + Make");

        // StMuDst * mds = muDstMaker->muDst();
        // StMuFwdTrackCollection * ftc = mds->muFwdTrackCollection();
        // cout << "Number of StMuFwdTracks: " << ftc->numberOfFwdTracks() << endl;
        // for ( size_t iTrack = 0; iTrack < ftc->numberOfFwdTracks(); iTrack++ ){
        //     StMuFwdTrack * muFwdTrack = ftc->getFwdTrack( iTrack );
        //     cout << "muFwdTrack->mPt = " << muFwdTrack->momentum().Pt() << endl;

        // }
        cout << "<---------- END EVENT" << endl;
    } // event loop

    stmem.PrintMem("MEM after event loop");
    // delete chain;
    stmem.PrintMem("MEM after delete chain");
}
