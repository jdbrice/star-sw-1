// vertexSeedCheck.C -- what beamline does Calibrations/rhic/vertexSeed hold?
// MySQL only, the BFC NoCintDb case.  Read-only.
void loadLibsVsChk()
{
  gSystem->Load("libStarClassLibrary.so");
  gSystem->Load("libStarRoot.so");
  gROOT->LoadMacro("$STAR/StRoot/StMuDSTMaker/COMMON/macros/loadSharedLibraries.C");
  loadSharedLibraries();
  gSystem->Load("StDbBroker");
  gSystem->Load("StDbUtilities");
  gSystem->Load("St_db_Maker");
  gSystem->Load("libStDb_Tables.so");
}

void vertexSeedCheck(int date = 20220322, int time = 221026)
{
  loadLibsVsChk();
  St_db_Maker *dbMkVs = new St_db_Maker("db", "MySQL:StarDb");
  dbMkVs->SetFlavor("ofl");
  dbMkVs->SetDateTime(date, time);
  dbMkVs->Init();
  dbMkVs->Make();

  printf("\nvertexSeedCheck: Calibrations/rhic/vertexSeed at %d %06d\n", date, time);
  TDataSet *dsVs = dbMkVs->GetInputDB("Calibrations/rhic/vertexSeed");
  if (!dsVs) { printf("  NO Calibrations/rhic/vertexSeed\n"); return; }
  St_vertexSeed *tVs = (St_vertexSeed *) dsVs->Find("vertexSeed");
  if (!tVs) { printf("  dataset present but no vertexSeed table\n"); return; }
  TDatime valVs[2];
  dbMkVs->GetValidity((TTable *)tVs, valVs);
  vertexSeed_st *rVs = tVs->GetTable();
  printf("  valid from %s  rows %d\n", valVs[0].AsSQLString(), (int)tVs->GetNRows());
  printf("  x0   = %10.5f +- %8.5f  cm\n", rVs->x0,   rVs->err_x0);
  printf("  y0   = %10.5f +- %8.5f  cm\n", rVs->y0,   rVs->err_y0);
  printf("  dxdz = %10.3e +- %8.1e\n",     rVs->dxdz, rVs->err_dxdz);
  printf("  dydz = %10.3e +- %8.1e\n",     rVs->dydz, rVs->err_dydz);
  printf("  => offset at z=200cm:  dx = %8.4f cm,  dy = %8.4f cm\n",
         rVs->x0 + rVs->dxdz*200.0, rVs->y0 + rVs->dydz*200.0);
}
