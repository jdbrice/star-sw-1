void runFwdPicoAB( const char* fname, const char* label ){
    gROOT->ProcessLine(".L /star/u/akio/fcstrk11/star-sw-fwd/script/fwdPicoAB.C+");
    gROOT->ProcessLine( Form("fwdPicoAB(\"%s\",\"%s\")", fname, label) );
}
