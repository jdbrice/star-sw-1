// writeFstAlignment.C -- turn an FST alignment result into a loadable StarDb
// Survey table, with every convention enforced rather than remembered.
//
//   root4star -l -b -q 'StRoot/StFstDbMaker/macro/writeFstAlignment.C'
//   root4star -l -b -q 'StRoot/StFstDbMaker/macro/writeFstAlignment.C("align.txt",20211016)'
//
// Step by step, for a reader who has not done this before:
// StRoot/StFstDbMaker/macro/HOWTO_alignment.txt
//
// WHAT THE ALIGNMENT PERSON SUPPLIES, per element, six numbers:
//
//     du  dv  dw        local translation,  CENTIMETRES
//     alpha beta gamma  local Euler angles, RADIANS
//
// in the same sense as Xihe Han's fit (FST Zero Field Alignment QA, 2026-09-22):
//
//     delta_u = du - gamma*v + (du/dw)(dw + alpha*v - beta*u)
//     delta_v = dv + gamma*u + (dv/dw)(dw + alpha*v - beta*u)
//
// alpha and beta tilt the plane out of w, gamma rotates it in plane. To first
// order this is exactly the Survey table's own convention, which is why the
// mapping is direct and why getting the UNITS wrong is the likeliest mistake:
// nothing downstream checks them, so a table in mm or mrad loads cleanly and is
// simply wrong by 10x or 1000x. StFstDb::checkSurveyPars() is the only guard,
// and it only catches gross errors.
//
// INPUT FILE FORMAT (whitespace, '#' comments ignored), one line per element in
// ROW ORDER for fstWedgeOnHss (row = 12*disk + wedge, disk 0-2, wedge 0-11):
//
//     # du[cm] dv[cm] dw[cm] alpha[rad] beta[rad] gamma[rad] [6 sigmas]
//     0.0123  -0.0045  0.0  1.2e-4  -3.1e-4  4.0e-3
//
// Sigmas are optional; supply all six or none. Zero sigma in the table means
// UNKNOWN, not perfectly known.

// beginDate is the LANE: <yyyy><mm>16 is the alignment lane, and 20211016 is
// Run 22's. Use 20230416 for Run 23, 20231216 for Run 24, 20241216 for Run 25.
// iteration is the seconds field, 1 for a first result, 2 for the next.
void writeFstAlignment(const char *inFile = "",
                       int beginDate = 20211016,
                       const char *tableName = "fstWedgeOnHss",
                       const char *outDir = ".",
                       int iteration = 1)
{
   // StFstDb inherits StObject, so St_base and StEvent must be in before
   // libStFstDbMaker or the dlopen fails with "undefined symbol: _ZTI8StObject".
   gSystem->Load("St_base.so");
   gSystem->Load("StChain.so");
   gSystem->Load("StUtilities.so");
   gSystem->Load("libStDb_Tables.so");
   gSystem->Load("StDbLib.so");
   gSystem->Load("libgen_Tables.so");
   gSystem->Load("libsim_Tables.so");
   gSystem->Load("libglobal_Tables.so");
   gSystem->Load("StEvent.so");
   gSystem->Load("StTpcDb.so");          // StFstDb references gStTpcDb
   gSystem->Load("libStFstDbMaker.so");

   const int nW = 36;                       // fstWedgeOnHss: 36 rows, one per wedge
   const int nS = 108;                      // fstSensorOnWedge: 108 rows
   int nRows = (TString(tableName) == "fstSensorOnWedge") ? nS : nW;

   // par is FLAT, 6 per row: du dv dw alpha beta gamma
   double par[648];                         // 108*6, the larger of the two
   double sig[648];
   for (int iz = 0; iz < 648; iz++) { par[iz] = 0; sig[iz] = 0; }
   bool haveSig = false;

   if (inFile && inFile[0]) {
      ifstream fin(inFile);
      if (!fin) { printf("cannot open %s\n", inFile); return; }
      TString line;
      int ir = 0;
      while (line.ReadLine(fin) && ir < nRows) {
         line = line.Strip(TString::kBoth);
         if (line.Length() == 0 || line.BeginsWith("#")) continue;
         // Tokenize, not sscanf: CINT refuses more than 12 sscanf arguments
         // ("Limitation: sscanf only takes upto 12 arguments"), and 6 values
         // plus 6 sigmas plus the format string is 13.
         double a[12];
         for (int ia = 0; ia < 12; ia++) a[ia] = 0;
         TObjArray *tok = line.Tokenize(" \t");
         int n = 0;
         for (int it = 0; it < tok->GetEntries() && n < 12; it++) {
            TString sv = ((TObjString *)tok->At(it))->GetString();
            if (sv.Length() == 0) continue;
            a[n] = sv.Atof();
            n++;
         }
         delete tok;
         if (n < 6) { printf("row %d: need 6 numbers, got %d -- skipping\n", ir, n); continue; }
         for (int ib = 0; ib < 6; ib++) par[6*ir + ib] = a[ib];
         if (n >= 12) { for (int ic = 0; ic < 6; ic++) sig[6*ir + ic] = a[6 + ic]; haveSig = true; }
         ir++;
      }
      fin.close();
      printf("read %d rows from %s\n", ir, inFile);
      if (ir != nRows) printf("WARNING: %d rows read but %s needs %d -- the rest stay IDENTITY\n",
                              ir, tableName, nRows);
   } else {
      printf("no input file given -- writing an IDENTITY %s as a template\n", tableName);
   }

   // Built in statements, not a ternary: CINT loses TString inside a ?: here
   // ("Symbol TString is not defined in current scope").
   TString prov("identity template, no alignment input");
   if (inFile && inFile[0]) { prov = "from "; prov += inFile; }

   TString out = StFstDb::surveyFileName(outDir, tableName, beginDate, iteration);
   double *sigPtr = 0;
   if (haveSig) sigPtr = sig;
   bool ok = StFstDb::writeSurveyTableC(out.Data(), tableName, nRows, par,
                                        sigPtr, 0, prov.Data());
   printf("%s -> %s\n", ok ? "WROTE" : "FAILED", out.Data());
   if (ok) {
      printf("\nTWO WAYS TO USE IT.\n");
      printf("1. The database, which is where an alignment belongs. Copy this\n");
      printf("   file into StRoot/StFstDbMaker/macro/fst, then DRY RUN:\n");
      printf("     root4star -b -q 'StRoot/StFstDbMaker/macro/fstGeometry_db.C(\"align22\")'\n");
      printf("   align23/24/25 for later years, align22.2 for iteration 2. It\n");
      printf("   prints what it would store and touches nothing; \"writedb\" stores,\n");
      printf("   is INSERT-only and has no undo.\n");
      printf("2. Locally, to TRY it without touching the database:\n");
      printf("     mkdir -p ./StarDb/Geometry/fst && cp %s ./StarDb/Geometry/fst/\n", out.Data());
      printf("   and run the chain with  NoMySQLDb,NoStarCintDb  among its bfc\n");
      printf("   options. WITHOUT those two the copy does NOT simply win: every\n");
      printf("   source is pooled and the LATEST beginTime takes it, whichever\n");
      printf("   directory or database it came from. Remember to remove it after.\n");
      printf("The DAY is the lane and the SECONDS field is the iteration:\n");
      printf("  <year>-<mm>-15 00:00:0x  the survey baseline\n");
      printf("  <year>-<mm>-16 00:00:0x  the alignment lane -- yours\n");
      printf("so a first Run 22 alignment is 2021-10-16 00:00:01, a second 00:00:02.\n");
      printf("Leave the alignment day's 00:00:00 EMPTY: an sdt naming just that\n");
      printf("date must resolve to the baseline, not to an alignment.\n");
      printf("See macro/README for the full lane table, and\n");
      printf("macro/HOWTO_alignment.txt for the whole procedure.\n");
   }
}
