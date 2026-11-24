// fttStripMapDump.C -- dump the strip geometry StFttDb::hardwareMap() writes
// onto every raw hit, so two builds of StFttDbMaker can be compared bit for bit.
//
// WHY. #76 lifted stripEdges() out of hardwareMap(); the follow-up commit makes
// hardwareMap() call it instead of keeping its own copy. The two bodies are
// character-identical, so the delegation is a no-op by inspection -- but
// "by inspection" is not a measurement. This dumps what the hit actually
// carries, one line per (plane, quadrant, row, strip, orientation):
//
//     plane quad row strip orient center leftEdge rightEdge length
//
// Run it against the delegating build and against a build with the old inline
// block restored, sort -u both, and diff. An empty diff is the measurement.
// StFttClusterMaker::Make() is what calls hardwareMap() on a MuDst, so the
// cluster maker has to be in the chain even though clusters are not used here.
//
//   root4star -l -b -q 'script/fttStripMapDump.C("file.MuDst.root",200,"out.txt")'
void loadLibsSMD();

void fttStripMapDump(const Char_t *fileList = "st_physics.MuDst.root",
                     size_t nEvents = 200,
                     const char *outTxt = "ftt_stripmap.txt")
{
    loadLibsSMD();

    StChain *chain = new StChain("StChain");
    StMuDstMaker *muDstMaker = new StMuDstMaker(0, 0, "", fileList, "MuDst.root", 1);
    TChain &muDstChain = *muDstMaker.chain();
    printf("fttStripMapDump: %d events in tree\n", muDstChain.GetEntries());

    St_db_Maker *dbMk = new St_db_Maker("db", "MySQL:StarDb", "$STAR/StarDb", "StarDb");
    StMuDst2StEventMaker *mu2ev = new StMuDst2StEventMaker();

    StFttDbMaker *fttDbMk = new StFttDbMaker();
    chain->AddMaker(fttDbMk);
    StFttHitCalibMaker *ftthcm = new StFttHitCalibMaker();
    StFttClusterMaker *fttclu = new StFttClusterMaker();   // this is the hardwareMap() caller
    fttclu->SetTimeCut(2, -40, 100);

    Int_t iInit = chain->Init();
    if (iInit) chain->Fatal(iInit, "on init");

    FILE *fp = fopen(outTxt, "w");
    if (!fp) { printf("cannot write %s\n", outTxt); return; }

    size_t nEntries = muDstChain.GetEntries();
    if (nEntries > nEvents && nEvents > 0) nEntries = nEvents;

    long nRaw = 0, nNoCenter = 0;
    int nEvtSeen = 0;
    for (size_t iev = 0; iev < nEntries; iev++) {
        chain->Clear();
        if (kStOK != chain->Make()) { printf("event %d: Make() non-OK, stopping\n", (int)iev); break; }
        nEvtSeen++;

        StEvent *event = (StEvent *)chain->GetInputDS("StEvent");
        if (!event || !event->fttCollection()) continue;

        StSPtrVecFttRawHit &raw = event->fttCollection()->rawHits();
        for (size_t ir = 0; ir < raw.size(); ir++) {
            StFttRawHit *h = raw[ir];
            if (!h) continue;
            // %.6f on a Float_t: every bit that differs shows up, and an
            // unmapped strip prints as the -1.000000 default rather than vanishing
            fprintf(fp, "%d %d %d %3d %d %12.6f %12.6f %12.6f %12.6f\n",
                    (int)h->plane(), (int)h->quadrant(), (int)h->row(),
                    (int)h->strip(), (int)h->orientation(),
                    h->stripCenter(), h->stripLeftEdge(),
                    h->stripRightEdge(), h->stripLength());
            if (h->stripCenter() < 0) nNoCenter++;
            nRaw++;
        }
    }
    fclose(fp);
    printf("\nfttStripMapDump: %d events, %ld raw hits, %ld with stripCenter < 0\n",
           nEvtSeen, nRaw, nNoCenter);
    printf("fttStripMapDump: wrote %s\n", outTxt);
}

void loadLibsSMD() {
    gSystem->Load("libStarClassLibrary.so");
    gSystem->Load("libStarRoot.so");
    gROOT->LoadMacro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    loadSharedLibraries();
    gSystem->Load("StarMagField");       gSystem->Load("StMagF");
    gSystem->Load("StDetectorDbMaker");  gSystem->Load("StTpcDb");
    gSystem->Load("StDaqLib");           gSystem->Load("StDbBroker");
    gSystem->Load("StDbUtilities");      gSystem->Load("St_db_Maker");
    gSystem->Load("StEvent");            gSystem->Load("StEventMaker");
    gSystem->Load("St_base.so");         gSystem->Load("StUtilities.so");
    gSystem->Load("libPhysics.so");      gSystem->Load("StarClassLibrary");
    gSystem->Load("StStrangeMuDstMaker");gSystem->Load("StMuDSTMaker");
    gSystem->Load("StFttDbMaker");       gSystem->Load("StFttHitCalibMaker");
    gSystem->Load("StFttClusterMaker");  gSystem->Load("StStarLogger.so");
}
