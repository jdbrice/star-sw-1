// genElectron45.C
//
// Single-electron particle gun at a chosen phi, narrow enough to stay inside
// one FTT quadrant -- same idea as ~/fcstrk11/star-sw-fwd/jpsi/electron_45.html.
// Loads StFwdTrackMaker/macro/sim/gen.C for its helper functions (geometry,
// command, trig, Kinematics) and global tunables, but does NOT call its
// gen() wrapper directly: gen()'s own gROOT->SetMacroPath() call overwrites
// the macro path with a stale, AFS-only list that no longer contains
// wherever this STAR environment's bfc.C actually lives, breaking the very
// next line's ".L bfc.C" in-function. Inlines the rest of gen()'s body
// instead, using the correct (STAR-configured, untouched) macro path.
//
// Usage:
//   root4star -b -q 'script/genElectron45.C(20, 1, 45.0)'
//   root4star -b -q 'script/genElectron45.C(500, 1, 95.0)'   // wedge-11 edge
//
// GEOMETRY. The tag and sdt are arguments, because the default used to be y2024
// and that is the WRONG geometry for anything about FST wedges: y2022*, y2023*,
// y2024* and y2025 all use FSTM config FSTMv1 -> FstmGeo.xml, which has ZERO
// <Misalign> tags and no halfid logic (measured: all 108 FTUS nodes sit at
// exactly (0,0)). Only the M variants carry the survey --
//     FSTMv1m  -> FstmGeoM.xml   tags dev2022m, dev2026
//     FSTMv1sm -> FstmGeoSM.xml  tag  dev2022sm
// -- and the iwedgem.ge.6 half-support-structure fix (d4378cbde9) was applied to
// those two files only. dev2022sm is also what every Run-22 fGeom reco cache is
// built from, so it is the default here: generated truth then sits on the same
// misaligned geometry the reconstruction reads back.
//
// The "misalign" bfc option is what makes AgPosition actually read the survey
// tables; without it the M variant builds ideal anyway. sdt selects WHICH tables
// (latest beginTime <= sdt wins), so it has to match the cache the reco side
// uses -- 20211112.000004 is the post-strip-frame-fix Run-22 entry.
//
// Pass tag="y2024", sdt="20240622", misalign=0 to reproduce the old ideal-FST
// behaviour.
// PHI DEFAULT CHANGED 2026-12-08: 45.0 -> 43.0.  45 deg is a wedge BISECTOR, and
// the outer silicon is split there into -15.5..-0.5 and 0.5..15.5 local deg, i.e.
// it has a 1 deg dead gap centred on the bisector (global 44.5-45.5).  A gun at 45
// therefore aims every large-r track straight down that gap, which is why the old
// sample could only ever use the inner sensor.  Measured confirmation that the
// bisector is at 45: hits at global phi 44.648 sit at phiStrip 65 of 128, the
// middle of the range, while a hit at 60.586 sits at strip 125, the wedge edge --
// so centres are at 45/75 deg and boundaries at 30/60.  43 deg is local -2.0,
// inside the outer segment with 1.5 deg of clearance, and well clear of both the
// gun's own +-0.057 deg and the ~0.25 deg of phi the 1.5 GeV bend costs across
// the three disks.
// The FUNCTION keeps its name because CINT requires it to match the FILE name; the
// output file is named from phiDeg, so the default now writes ele43.*, not ele45.*.
void genElectron45(int nevents = 20, int seed = 1, float phiDeg = 43.0,
                   // TAG CHANGED 2026-12-08: was "dev2022sm".  FstmConfig.xml made
                   // FSTMv1sm select fstmconfig=2 on 2026-10-25, so dev2022sm can no
                   // longer build the pre-mirror geometry the old samples were made on
                   // -- and y2022c is the tag that pairs the survey (FSTMv2m ->
                   // FstmGeoM, 13 Misalign tags) with Flemming's as-installed wedge
                   // mounting, which is what StFstDb::fstmConfig() defaults to.  See
                   // macro/sim/gen.C's genGeomTag note.  y2022c has an xgeometry case
                   // (xgeometry.age:2547); ft2022c and dev2026 do NOT and cannot
                   // generate.
                   const char* tag = "y2022c", const char* sdt = "20211112.000004",
                   int misalign = 1,
                   // Appended, not inserted, so existing positional calls still
                   // mean what they meant.  See the eta note in the body.
                   float etaMin = 2.65, float etaMax = 3.85,
                   // pT in GeV.  Appended for the Crit2_DeltaPhi tuning scan:
                   // the criterion's value grows with the bend, so the cut has to
                   // be chosen at the LOW-pT end, not at 1.5.
                   float ptGeV = 1.5) {
    gROOT->LoadMacro("StRoot/StFwdTrackMaker/macro/sim/gen.C");

    nameParticle = "e-";
    numParticles = 1;
    minPt = ptGeV - 0.001; maxPt = ptGeV + 0.001; // flat() needs a nonzero range
    minEta = etaMin; maxEta = etaMax;

    // ETA RANGE, and why the default is no longer 2.5-4.0.
    //
    // 2.5-4.0 IS the FST acceptance, edges included, so it cannot give 100%
    // efficiency even with everything working.  MEASURED on the old 20-event
    // sample: 5 of 20 electrons made NO FST g2t hit at all and 2 more made only
    // one or two, i.e. 7 of 20 could never be tracked, and the fast sim found
    // exactly the 13 that were left.
    //
    // The default now covers BOTH sensors -- inner r 5.0-16.5 and outer
    // 16.5-28.0 -- while keeping every disk on silicon.  With vz = 0,
    // r = z*tan(theta), and the sensor z extremes over both mounting phases are
    // 150.0 (disk 1 front) and 180.6 (disk 3 back), so the binding ends are:
    //     r >= 6.0  at z = 150.0  ->  eta <= 3.91
    //     r <= 27.0 at z = 180.6  ->  eta >= 2.60
    // 2.65-3.85 gives r = 6.4 cm at the tight end and 25.5 cm at the wide end,
    // i.e. 1.4 cm clear of the inner rmin and 2.5 cm clear of the outer rmax.
    //
    // Tracks with eta between about 2.90 and 3.09 cross the 16.5 cm inner/outer
    // boundary BETWEEN disk 1 and disk 3.  That is deliberate -- it is the one
    // topology that exercises both sensor types on one track -- but it is also
    // where a legitimate sensor-edge inefficiency would show up, so do not read
    // a dip there as a bug without checking the radii first.
    //
    // Pass 2.5/4.0 to reproduce the full-acceptance sample.

    float phiRad = phiDeg * TMath::Pi() / 180.0;
    minPhi = phiRad - 0.001;
    maxPhi = phiRad + 0.001;

    vtxX = 0.0; vtxY = 0.0; vtxZ = 0.0;
    vtxSigmaX = 0.0001; vtxSigmaY = 0.0001; vtxSigmaZ = 0.0001;

    // The output name carries BOTH phiDeg and the geometry tag. It used to be
    // hardcoded "ele45" whatever was asked for, so a second angle silently
    // overwrote the first -- and now that the tag is settable, an ideal-FST
    // sample and a misaligned one would collide the same way. Two different
    // geometries under one filename is the worst of the three outcomes, so the
    // tag goes in even though it renames the old ele45.vz0.* (which was y2024,
    // i.e. ideal FST, and should not be confused with a dev2022sm sample).
    fzdFilename = Form("ele%g.pt%g.%s.vz0.run%d.fzd", phiDeg, ptGeV, tag, seed);
    primaryName = Form("ele%g.%s.vz0.run%d.root", phiDeg, tag, seed);

    // The banner carries eta and the radii it implies, because the FILENAME does
    // not: ele45.<tag>.vz0.runN.fzd is the same name whatever eta was thrown, so
    // the eta range lives in the log and in the PROVENANCE.txt beside the file.
    const double thMin = 2.0 * atan( exp(-etaMax) );   // smallest theta <- largest eta
    const double thMax = 2.0 * atan( exp(-etaMin) );
    printf("genElectron45: nevents=%d seed=%d phiDeg=%.1f -> phi=[%.5f,%.5f] rad, file=%s\n"
           "genElectron45: tag=%s sdt=%s misalign=%d\n"
           "genElectron45: eta=[%.3f,%.3f] -> r=[%.2f,%.2f] cm at z=150.0 (disk1 front)\n"
           "genElectron45:                     r=[%.2f,%.2f] cm at z=180.6 (disk3 back)\n"
           "genElectron45: FST silicon is r 5.0-16.5 (inner) + 16.5-28.0 (outer) cm;\n"
           "genElectron45:   both radii above must sit inside 5.0-28.0 at BOTH z ends\n",
           nevents, seed, phiDeg, minPhi, maxPhi, fzdFilename.Data(), tag, sdt, misalign,
           etaMin, etaMax,
           150.0 * tan(thMin), 150.0 * tan(thMax),
           180.6 * tan(thMin), 180.6 * tan(thMax));

    // ---- inlined gen(nevents, seed), minus the macro-path-breaking line ----
    gSystem->Load("libStarRoot.so");
    gROOT->LoadMacro("bfc.C");
    {
        TString simple = Form("sdt%s %s geant gstar usexgeom agml %s",
                              sdt, tag, misalign ? "misalign " : "");
        printf("genElectron45: bfc chain = [%s]\n", simple.Data());
        bfc(0, simple);
    }

    gSystem->Load("libVMC.so");
    gSystem->Load("StarGeneratorUtil.so");
    gSystem->Load("StarGeneratorEvent.so");
    gSystem->Load("StarGeneratorBase.so");
    gSystem->Load("libMathMore.so");
    gSystem->Load("xgeometry.so");

    StarRandom::seed(seed);
    StarRandom::capture();

    _primary = new StarPrimaryMaker();
    _primary->SetFileName(primaryName);
    chain->AddBefore("geant", _primary);

    Kinematics();

    _primary->Init();
    _primary->SetSigma(vtxSigmaX, vtxSigmaY, vtxSigmaZ);
    _primary->SetVertex(vtxX, vtxY, vtxZ);

    geometry(tag);   // gen.C helper, DETP GEOM <tag> field=-5.0: fz header records the reversed field
    command("gkine -4 0");
    command(TString::Format("gfile o %s", fzdFilename.Data()));

    trig(nevents);

    command("call agexit");
}
