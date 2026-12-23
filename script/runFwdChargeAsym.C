// Driver: load the MuDst libraries, put the tree's StRoot on the include path,
// then COMPILE fwdChargeAsym.C with ACLiC.  Compilation is required, not a
// preference: StMuFwdTrack carries mFSTPoints/mFTTPoints as std::vector of a
// custom class, and CINT cannot even call .size() on those -- "Can't call
// vector<StMuFwdTrackSeedPoint>::size() in current scope".  Compiled, the real
// dictionary in libStMuDSTMaker gives native access.
void runFwdChargeAsym(const char* fname, const char* tag = ""){
    gROOT->Macro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    gSystem->AddIncludePath(" -I/star/u/akio/fcstrk11/star-sw-fwd/StRoot ");
    gROOT->LoadMacro("/star/u/akio/fcstrk11/star-sw-fwd/script/fwdChargeAsym.C+");
    fwdChargeAsym(fname, tag);
}
