void runFwdFttAttach(const char* fname, const char* tag){
    gROOT->Macro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
    gSystem->AddIncludePath(" -I/star/u/akio/fcstrk11/star-sw-fwd/StRoot ");
    gROOT->LoadMacro("/star/u/akio/fcstrk11/star-sw-fwd/script/fwdFttAttach.C+");
    fwdFttAttach(fname, tag);
}
