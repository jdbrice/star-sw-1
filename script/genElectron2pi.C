// genElectron2pi.C
//
// Electron particle gun with phi released to the full 2pi range (unlike
// genElectron45.C's single narrow-phi quadrant gun), and a configurable
// number of electrons per event -- for testing matching under more
// realistic occupancy (numParticles>1 puts multiple tracks/disk/event, closer
// to real multi-track data than the single-track 45deg sample).
// Same gen.C-inlining rationale as genElectron45.C (its own gen() wrapper
// breaks the macro path for bfc.C).
//
// Usage:
//   root4star -b -q 'script/genElectron2pi.C(4000, 1, 1)'   // 1 e-/event
//   root4star -b -q 'script/genElectron2pi.C(4000, 1, 8)'   // 8 e-/event
//
// GEOMETRY: same arguments and the same reason as script/genElectron45.C -- the
// old hardcoded y2024 uses FSTM config FSTMv1 -> FstmGeo.xml, which has ZERO
// <Misalign> tags and no halfid logic, so every sample generated before
// 2026-10-24 sat on IDEAL FST. Only the M variants carry the survey, and
// dev2022sm is what the Run-22 fGeom reco caches are built from. The "misalign"
// bfc option is what makes AgPosition read the tables at all, and sdt picks
// which tables. See genElectron45.C's header for the full variant map.
void genElectron2pi(int nevents = 4000, int seed = 1, int numPerEvent = 1,
                    // TAG CHANGED 2026-12-08: was "dev2022sm"; see genElectron45.C and
                    // macro/sim/gen.C's genGeomTag note.  dev2022sm cannot build the
                    // pre-mirror geometry any more (FstmConfig.xml, 2026-10-25), and
                    // y2022c is survey + as-installed mounting with an xgeometry case.
                    const char* tag = "y2022c", const char* sdt = "20211112.000004",
                    int misalign = 1,
                    // Appended, not inserted, so existing positional calls still
                    // mean what they meant.  pT was hardcoded at 1.5 GeV, which made
                    // this macro unusable for a momentum study: an FST-only fit
                    // measures the sagitta, the sagitta goes as 1/pT, and at 1.5 GeV
                    // it is far below the FST r resolution -- so the reconstructed
                    // value there says more about the resolution than the track.
                    float ptGeV = 1.5,
                    float etaMin = 2.5, float etaMax = 4.0) {
    gROOT->LoadMacro("StRoot/StFwdTrackMaker/macro/sim/gen.C");

    nameParticle = "e-";
    numParticles = numPerEvent;
    minPt = ptGeV - 0.001; maxPt = ptGeV + 0.001; // flat() needs a strictly nonzero range
    minEta = etaMin;  maxEta = etaMax;
    minPhi = 0.0;  maxPhi = 2.0 * TMath::Pi();

    vtxX = 0.0; vtxY = 0.0; vtxZ = 0.0;
    vtxSigmaX = 0.0001; vtxSigmaY = 0.0001; vtxSigmaZ = 0.0001;

    // Name carries the geometry tag: an ideal-FST sample and a misaligned one
    // under one filename is the worst outcome. Renames the old ele2pi_np*.vz0.*
    // (which were y2024, i.e. ideal FST).
    // pT goes in the NAME.  It was hardcoded before, so every sample was 1.5 GeV
    // and the name did not need it; now that it is settable, two pT samples would
    // otherwise collide under one filename -- the same hazard the geometry tag was
    // added to close, and the worse one, because nothing inside the file records
    // the throw.
    fzdFilename = Form("ele2pi_np%d.pt%g.%s.vz0.run%d.fzd", numPerEvent, ptGeV, tag, seed);
    primaryName = Form("ele2pi_np%d.pt%g.%s.vz0.run%d.root", numPerEvent, ptGeV, tag, seed);

    printf("genElectron2pi: nevents=%d seed=%d numPerEvent=%d pt=%.3f eta=[%.2f,%.2f]\n"
           "genElectron2pi: phi=[0,2pi], file=%s\n"
           "genElectron2pi: tag=%s sdt=%s misalign=%d\n",
           nevents, seed, numPerEvent, ptGeV, etaMin, etaMax,
           fzdFilename.Data(), tag, sdt, misalign);

    // ---- inlined gen(nevents, seed), minus the macro-path-breaking line ----
    gSystem->Load("libStarRoot.so");
    gROOT->LoadMacro("bfc.C");
    {
        TString simple = Form("sdt%s %s geant gstar usexgeom agml %s",
                              sdt, tag, misalign ? "misalign " : "");
        printf("genElectron2pi: bfc chain = [%s]\n", simple.Data());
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

    geometry(tag);   // gen.C helper, DETP GEOM ... field=-5.0: fz header records the reversed field
    command("gkine -4 0");
    command(TString::Format("gfile o %s", fzdFilename.Data()));

    trig(nevents);

    command("call agexit");
}
