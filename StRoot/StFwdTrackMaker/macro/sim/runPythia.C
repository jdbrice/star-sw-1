// macro to instantiate the Geant3 from within
// STAR  C++  framework and get the starsim prompt
// To use it do
//  root4star starsim_pythia6.C

class St_geant_Maker;
St_geant_Maker *geant_maker = 0;

class St_db_Maker;
St_db_Maker *db_maker = 0;

class StarGenEvent;
StarGenEvent   *event       = 0;

class StarPrimaryMaker;
StarPrimaryMaker *primaryMaker = 0;

class StarPythia6;
StarPythia6 *pythia6 = 0;

class StarFilterMaker;
class FcsDYFilter;
class FcsJetFilter;
StarFilterMaker *dyfilter =0;
StarFilterMaker *dybgfilter=0;
StarFilterMaker *jetfilter=0;
StarFilterMaker *jpsifilter=0;

// The container's own copy, which is the one that has a pdfsets.index.  This
// used to point at /star/u/akio/lhapdf, a personal directory that no longer
// holds the data, so the job died after PYTHIA had already initialised:
//     terminate called after throwing an instance of 'LHAPDF::ReadError'
//       what():  Could not find a pdfsets.index file
// $STAR_HOST_SYS rather than a hardcoded sl73_x8664_gcc485, so this still
// resolves after the gcc11 switch; expanded below, since Setenv does not.
//TString LHAPDF_DATA_PATH="/star/u/akio/lhapdf";
TString LHAPDF_DATA_PATH="/opt/star/$STAR_HOST_SYS/share/LHAPDF";

// ----------------------------------------------------------------------------
void geometry( TString tag, Bool_t agml=true )
{
  TString cmd = "DETP GEOM "; cmd += tag + " field=-5.0"; // reversed full field, as in the 2022+ data
  if ( !geant_maker ) geant_maker = (St_geant_Maker *)chain->GetMaker("geant");
  geant_maker -> LoadGeometry(cmd);
  //  if ( agml ) command("gexec $STAR_LIB/libxgeometry.so");
}
// ----------------------------------------------------------------------------
void command( TString cmd )
{
  if ( !geant_maker ) geant_maker = (St_geant_Maker *)chain->GetMaker("geant");
  geant_maker -> Do( cmd );
}
// ----------------------------------------------------------------------------
void trig( Int_t n=1 )
{
  for ( Int_t i=0; i<n; i++ ) {
    chain->Clear();
    chain->Make();
  }
}
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
void Pythia6( TString mode="pp:DY", Int_t tune=370)
{
  
  //  gSystem->Load( "libStarGeneratorPoolPythia6_4_23.so" );
  if ( LHAPDF_DATA_PATH.Contains("afs") ) {
     cout << "WARNING: LHAPDF_DATA_PATH points to an afs volume" << endl << endl;
     cout << "         You are advised to copy the PDF files you need into a local" << endl;
     cout << "         directory and set the LHAPDF_DATA_PATH to point to it."      << endl;
  }

  gSystem->ExpandPathName( LHAPDF_DATA_PATH );
  gSystem->Setenv("LHAPDF_DATA_PATH", LHAPDF_DATA_PATH.Data() );
  cout << "LHAPDF_DATA_PATH = " << LHAPDF_DATA_PATH << endl;

  gSystem->Load( "/opt/star/$STAR_HOST_SYS/lib/libLHAPDF.so");
  gSystem->Load( "libPythia6_4_28.so");

  pythia6 = new StarPythia6("pythia6");
  pythia6->SetFrame("CMS", 510.0 );
  pythia6->SetBlue("proton");
  pythia6->SetYell("proton");

  // SetFrame()/SetBlue()/SetYell() set the MEMBERS; StarGenerator::Init() reads
  // the ATTRIBUTES and calls SetFrame(StAttr("FRAME"), DAttr("Ecms")) from them.
  // With Ecms unset that is SetFrame("CMS", 0) -> mDirect = 0/0 = NaN ->
  //     StarGenerator.cxx:87: Assertion `mDirect==1.0 || mDirect==-1.0' failed.
  // script/runPythia.C has carried these four lines for a while; this copy never
  // got them, so it aborted before the first event.
  pythia6->SetAttr("FRAME", "CMS");
  pythia6->SetAttr("Ecms",  510.0);
  pythia6->SetAttr("BLUE",  "proton");
  pythia6->SetAttr("YELL",  "proton");
  pythia6->PyTune(tune);
  PySubs_t &pysubs = pythia6->pysubs();
  if ( mode == "pp:minbias" ) {
      pysubs.msel = 2;
  }else if( mode == "pp:qcd" ) {
      pysubs.msel = 1;
  }else if( mode == "pp:DY" ) {
      pysubs.msel = 0;
      pysubs.msub(1)=1; //qq->ll & qq->Z  
  }else if( mode == "pp:JPsi" ) {
      pysubs.msel = 0;
      pysubs.msub(86)=1;
      pysubs.msub(106)=1;
      pysubs.msub(107)=1;
  }

  // NO pythia6->Init() here. primaryMaker->Init() calls it via StMaker::Init(),
  // and a second Init() runs SetFrame("CMS", DAttr("Ecms")) with Ecms still 0,
  // so mDirect = 0/0 = NaN and StarGenerator.cxx:87 aborts:
  //     Assertion `mDirect==1.0 || mDirect==-1.0' failed.
  // script/runPythia.C dropped this call long ago; this copy never got the fix.
  PyPars_t &pypars = pythia6->pypars();
  printf("PARP(90) was %f, replacing it with 0.213\n",pypars.parp(90));
  pypars.parp(90)=0.213;

  // Set pi0 (id=102), pi+ (id=106) and eta (id=109) stable
  PyDat3_t &pydat3 = pythia6->pydat3();
  printf("MDCY(102,1) was %f, replacing it with 0\n",pydat3.mdcy(102,1));

  pydat3.mdcy(102,1) = 0; //PI0
  pydat3.mdcy(106,1) = 0; //PI+
  pydat3.mdcy(109,1) = 0; // ETA
  pydat3.mdcy(116,1) = 0; // K+
  pydat3.mdcy(112,1) = 0; // K_SHORT
  pydat3.mdcy(105,1) = 0; // K_LONG
  pydat3.mdcy(164,1) = 0; // ! LAMBDA0 3122
  pydat3.mdcy(167,1) = 0; // ! SIGMA0 3212
  pydat3.mdcy(162,1) = 0; // ! SIGMA- 3112
  pydat3.mdcy(169,1) = 0; // ! SIGMA+ 3222
  pydat3.mdcy(172,1) = 0; // ! Xi- 3312
  pydat3.mdcy(174,1) = 0; // ! Xi0 3322
  pydat3.mdcy(176,1) = 0; // ! OMEGA- 3334

  primaryMaker->AddGenerator(pythia6);
}
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
// ----------------------------------------------------------------------------
// The geometry footing, in ONE place.  It used to be spelled out twice and the
// two did not agree: the bfc line said y2023 while geometry() below said y2022c
// (and still says so in main).  The bare tag in the bfc string reaches only
// StBFChain::SetGeantOptions() for GEANT's "detp geometry", which the explicit
// DETP GEOM in geometry() then overrides -- so GEANT built y2022c -- but the
// chain tag also picks the DB directory alias, so the two halves of the job were
// reading different years.  There was also NO sdt at all, which means the
// generator took TODAY'S DATE as the DB timestamp: every pythia sample made
// before 2026-12-16 was generated on whatever lane the day it ran selected.
//
// y2022c + sdt20211112.000004 is the consistent Run-22 triple, the same one
// gen.C, lambda.C and jpsi.C use.
void runPythia( Int_t nevents=100, Int_t run=1, char* particle="JPsi", float vz=0.0, Int_t tune=370,
                // The shared footing; see the note on gen() for why the lane is
                // not the "ideal" one.
                TString sdt = "sdt20211112.000004",
                TString geomtag = "y2022c",
                Int_t misalign = 0 ){
  TString pythiaGeomTag  = geomtag;
  TString pythiaSdt      = sdt;
  Int_t   pythiaMisalign = misalign;
  cout<<"Random seed : "<<run<<endl;

  gROOT->ProcessLine(".L bfc.C");{
    TString simple = pythiaSdt + " " + pythiaGeomTag + " geant gstar agml usexgeom ";
    if ( pythiaMisalign ) simple += "misalign ";
    bfc(0, simple );
  }

  // pythia.<particle>.vz<vz>.run<run>.<geomtag>.<ideal|misalign>.<sdt> -- note
  // the run number is already in the stem here (it doubles as the RNG seed), so
  // it lands in the same slot the other generators put it in.  The
  // geometry footing goes in the NAME, because nothing inside a .fzd records it
  // and sim.C has to stand on the same detector.  sim.C's fwdParseGeomStamp
  // reads it back; see gen.C's fwdStampGeom for the convention.  Keep the stamp
  // LAST: the parser joins everything after the ideal|misalign token into the
  // lane, so nothing may follow it.
  // The separator was "_" throughout; it is "." now because that is what the
  // parser splits on.  Old files keep their old names and still run -- sim.C
  // just says the footing is unstamped and falls back to its arguments.
  TString pythiaStem = TString::Format( "pythia.%s.vz%d.run%d.%s.%s.%s",
                                        particle, int(vz), run, pythiaGeomTag.Data(),
                                        ( pythiaMisalign ? "misalign" : "ideal" ),
                                        pythiaSdt.Data() );
  cout << "runPythia.C: geometry " << pythiaGeomTag
       << ( pythiaMisalign ? " + survey (misalign)" : " ideal" )
       << ", lane " << pythiaSdt << endl;
  cout << "runPythia.C: output " << pythiaStem << ".fzd" << endl;
  
  gSystem->Load("libfastjet.so");
  gSystem->Load( "libVMC.so");
  gSystem->Load( "StarGeneratorUtil.so" );
  gSystem->Load( "StarGeneratorEvent.so" );
  gSystem->Load( "StarGeneratorBase.so" );
  gSystem->Load( "StarGeneratorFilt.so");
  gSystem->Load( "libMathMore.so"   );  
  gSystem->Load( "xgeometry.so"     );


  db_maker = (St_db_Maker *)chain->GetMaker("db");
  if(db_maker){
      db_maker->SetAttr("blacklist", "tpc");
      db_maker->SetAttr("blacklist", "svt");
      db_maker->SetAttr("blacklist", "ssd");
      db_maker->SetAttr("blacklist", "ist");
      db_maker->SetAttr("blacklist", "pxl");
      db_maker->SetAttr("blacklist", "pp2pp");
      db_maker->SetAttr("blacklist", "ftpc");
      db_maker->SetAttr("blacklist", "emc");
      db_maker->SetAttr("blacklist", "eemc");
      db_maker->SetAttr("blacklist", "mtd");
      db_maker->SetAttr("blacklist", "pmd");
      db_maker->SetAttr("blacklist", "tof");
  }

  // Setup RNG seed and map all ROOT TRandom here
  StarRandom::seed( run );
  StarRandom::capture();
  
  //
  // Create the primary event generator and insert it
  // before the geant maker
  //
  //  StarPrimaryMaker *
  primaryMaker = new StarPrimaryMaker();
  {
      primaryMaker -> SetFileName( pythiaStem + ".root" );
      chain -> AddBefore( "geant", primaryMaker );
  }

  //
  // Setup an event generator
  //
  TString proc(particle);
  if(proc.Contains("mb")){
      Pythia6("pp:minbias", tune);
  }else if(proc.Contains("jet")){  //JET
      Pythia6("pp:qcd", tune);
      jetfilter = (StarFilterMaker *)new FcsJetFilter();
      primaryMaker->AddFilter(jetfilter);
  }else if( proc.Contains("dy") && !proc.Contains("dybg") ){ // DY signal
      Pythia6("pp:DY", tune);
      dyfilter = (StarFilterMaker *)new FcsDYFilter();
      primaryMaker->AddFilter(dyfilter);
  }else if(proc.Contains("dybg") && !proc.Contains("dybgSingle") ){ //DY background via QCD
      Pythia6("pp:qcd", tune);
      dybgfilter = new FcsDYBGFilter();
      primaryMaker->AddFilter(dybgfilter);
  }else if(proc.Contains("dybgSingle")){ //DY background via QCD
      Pythia6("pp:qcd", tune);
      dybgSinglefilter = new FcsDYBGFilterSingle();
      primaryMaker->AddFilter(dybgSinglefilter);
  }else if( proc.Contains("JPsi")){ // Jpsi signal
      Pythia6("pp:JPsi", tune);
      jpsifilter = (StarFilterMaker *)new FcsJPsiFilter();
      primaryMaker->AddFilter(jpsifilter);
  }

  //
  // Setup cuts on which particles get passed to geant for
  // simulation.  
  //
  // If ptmax < ptmin indicates an infinite ptmax.
  // ptmin will always be the low pT cutoff.
  //
  //                    ptmin  ptmax
  primaryMaker->SetPtRange  (0.0,  -1.0);         // GeV
  //
  // If etamax < etamin, there is no cut in eta.
  // otherwise, particles outside of the specified range are cut.
  //
  //                    etamin etamax
  primaryMaker->SetEtaRange ( 0.0, +10.0 );
  //
  //  phirange will be mapped into 0 to 2 pi internally.
  //
  //                    phimin phimax
  primaryMaker->SetPhiRange ( 0., TMath::TwoPi() );
  
    // Setup a realistic z-vertex distribution:
  //   x = 0 gauss width = 1mm
  //   y = 0 gauss width = 1mm
  //   z = 0 gauss width = 30cm
  // 
  primaryMaker->SetVertex( 0., 0., vz );
  //primaryMaker->SetSigma( 0.1, 0.1, 30.0 );
  primaryMaker->SetSigma( 0., 0., 0. );

  //
  // Initialize primary event generator and all sub makers
  //
  primaryMaker -> Init();

  //chenging pypars(90) 
  if(tune==370){
      PyPars_t &pypars = pythia6->pypars();
      printf("PARP(90) was %f, replacing it with 0.213\n",pypars.parp(90));
      pypars.parp(90)=0.213;
  }
  //
  // Setup geometry and set starsim to use agusread for input
  //
  //geometry("fwddev1a");
  //geometry("ftsref6a");
  // TAG CHANGED 2026-12-08: was y2023, which uses FSTM config FSTMv1 -> FstmGeo.xml
  // and has ZERO <Misalign> tags, so no pythia sample could ever carry the FST
  // survey.  y2022c is FSTMv2m -> FstmGeoM (13 Misalign tags) with Flemming's
  // as-installed wedge mounting, i.e. the phase StFstDb::fstmConfig() defaults to.
  // See macro/sim/gen.C's genGeomTag note.
  geometry(pythiaGeomTag);  // same global as the bfc line, so the two cannot drift apart
  //geometry("sitrver0");
  command("gkine -4 0");
  command( "gfile o " + pythiaStem + ".fzd" );
  
  //
  // Trigger on nevents
  //
  trig( nevents );

  pythia6->PyStat(1);

  command("call agexit");  // Make sure that STARSIM exits properly
}
// ----------------------------------------------------------------------------

