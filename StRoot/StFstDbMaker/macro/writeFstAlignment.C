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
// INPUT FILE FORMAT (whitespace, '#' comments ignored). One line per element,
// and LABEL EACH LINE -- then order does not matter and a missing element is
// reported by name instead of shifting everything after it:
//
//     # label du[cm] dv[cm] dw[cm] alpha[rad] beta[rad] gamma[rad] [6 sigmas]
//     d0w0   0.0123  -0.0045  0.0  1.2e-4  -3.1e-4  4.0e-3
//     d1w7  -0.0310   0.0122  0.0  2.0e-4   1.1e-4 -1.3e-3
//
//   fstWedgeOnHss     d<disk>w<wedge>    disk 0-2, wedge 0-11  (36 rows)
//   fstSensorOnWedge  w<wedge>s<sensor>  wedge 1-36, sensor 0-2 (108 rows)
//
// A line whose first token starts with a letter is labelled. WITHOUT a label
// the line's POSITION is the only thing that says which element it is, in row
// order (row = 12*disk + wedge), and then one missing or extra line silently
// moves every row after it onto the wrong element. Unlabelled input still
// works -- it is what an identity template uses -- but it is reported as
// positional and any gap is called out.
//
// Sigmas are optional; supply all six or none. Zero sigma in the table means
// UNKNOWN, not perfectly known. Rows not given stay IDENTITY and are listed.

// row index -> the label a human reads, and the one accepted in the input file.
TString rowLabel(const char *tableName, int irow)
{
   if (TString(tableName) == "fstSensorOnWedge")
      return TString::Format("w%ds%d", irow / 3 + 1, irow % 3);
   return TString::Format("d%dw%d", irow / 12, irow % 12);
}

// beginDate is the LANE: <yyyy><mm>16 is the alignment lane, and 20211016 is
// Run 22's. Use 20230416 for Run 23, 20231216 for Run 24, 20241216 for Run 25.
// iteration is the seconds field, 1 for a first result, 2 for the next.
//
// ITERATING -- baseFile is the control, and it is NOT optional once you are
// past iteration 1. The entries in this lane are ABSOLUTE: StFstDb uses the
// table once, as the wedgeOnHss factor of
//     fstOnTpc * hssOnFst * wedgeOnHss * sensorOnWedge
// so iteration 2's row REPLACES iteration 1's. Two cases, and you have to say
// which one you are in:
//
//   baseFile = ""         your six numbers are the TOTAL misalignment, fitted
//                         against the nominal/survey geometry. Correct for a
//                         first iteration, where the base is identity.
//   baseFile = "<path>"   your six numbers are a DELTA, fitted on geometry
//                         that already had that table loaded. The macro reads
//                         it, composes total = base * delta, writes the TOTAL,
//                         and records the base in the generated file's header.
//
// Hand it a delta and leave baseFile empty and you silently throw the previous
// iteration away. That is the whole reason this argument exists.
void writeFstAlignment(const char *inFile = "",
                       int beginDate = 20211016,
                       const char *tableName = "fstWedgeOnHss",
                       const char *outDir = ".",
                       int iteration = 1,
                       const char *baseFile = "")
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
   bool isSensorTab = (TString(tableName) == "fstSensorOnWedge");
   int nRows = isSensorTab ? nS : nW;

   // par is FLAT, 6 per row: du dv dw alpha beta gamma
   double par[648];                         // 108*6, the larger of the two
   double sig[648];
   for (int iz = 0; iz < 648; iz++) { par[iz] = 0; sig[iz] = 0; }
   bool haveSig = false;

   if (inFile && inFile[0]) {
      ifstream fin(inFile);
      if (!fin) { printf("cannot open %s\n", inFile); return; }
      TString line;
      int ir = 0;          // next row, for an unlabelled (positional) file
      int nLab = 0, nPos = 0, nDup = 0, nBadLab = 0;
      int filled[108];
      for (int iq = 0; iq < 108; iq++) filled[iq] = 0;

      while (line.ReadLine(fin)) {
         line = line.Strip(TString::kBoth);
         if (line.Length() == 0 || line.BeginsWith("#")) continue;

         // Tokenize, not sscanf: CINT refuses more than 12 sscanf arguments
         // ("Limitation: sscanf only takes upto 12 arguments"), and 6 values
         // plus 6 sigmas plus the format string is 13.
         TObjArray *tok = line.Tokenize(" \t");
         if (!tok) continue;

         // A LABEL is a first token starting with a letter. With labels the
         // file may be in any order and may be incomplete; without them the
         // line's POSITION is the only thing saying which element it is.
         int jrow = -1;
         int itFirst = 0;
         TString sv0 = ((TObjString *)tok->At(0))->GetString();
         if (sv0.Length() > 0 && isalpha(sv0[0])) {
            itFirst = 1;
            int lb1 = -1, lb2 = -1;
            if (isSensorTab) {
               // w<wedge>s<sensor>, wedge 1-36, sensor 0-2
               if (sscanf(sv0.Data(), "w%ds%d", &lb1, &lb2) == 2 &&
                   lb1 >= 1 && lb1 <= 36 && lb2 >= 0 && lb2 <= 2)
                  jrow = 3 * (lb1 - 1) + lb2;
            } else {
               // d<disk>w<wedge>, disk 0-2, wedge 0-11
               if (sscanf(sv0.Data(), "d%dw%d", &lb1, &lb2) == 2 &&
                   lb1 >= 0 && lb1 <= 2 && lb2 >= 0 && lb2 <= 11)
                  jrow = 12 * lb1 + lb2;
            }
            if (jrow < 0) {
               printf("BAD LABEL \"%s\" -- expected %s. Line SKIPPED.\n",
                      sv0.Data(), isSensorTab ? "w<1-36>s<0-2>" : "d<0-2>w<0-11>");
               nBadLab++;
               delete tok;
               continue;
            }
            nLab++;
         } else {
            if (ir >= nRows) { delete tok; continue; }
            jrow = ir;
            ir++;
            nPos++;
         }

         double a[12];
         for (int ia = 0; ia < 12; ia++) a[ia] = 0;
         int n = 0;
         for (int it = itFirst; it < tok->GetEntries() && n < 12; it++) {
            TString sv = ((TObjString *)tok->At(it))->GetString();
            if (sv.Length() == 0) continue;
            a[n] = sv.Atof();
            n++;
         }
         delete tok;
         if (n < 6) { printf("row %d: need 6 numbers, got %d -- skipping\n", jrow, n); continue; }

         if (filled[jrow]) {
            printf("DUPLICATE for row %d (%s) -- later line wins\n",
                   jrow, rowLabel(tableName, jrow).Data());
            nDup++;
         }
         for (int ib = 0; ib < 6; ib++) par[6*jrow + ib] = a[ib];
         if (n >= 12) { for (int ic = 0; ic < 6; ic++) sig[6*jrow + ic] = a[6 + ic]; haveSig = true; }
         filled[jrow] = 1;
      }
      fin.close();

      // Mixing the two is almost certainly a half-edited file.
      if (nLab > 0 && nPos > 0)
         printf("\n*** %d LABELLED and %d UNLABELLED lines in one file. The\n"
                "*** unlabelled ones were taken by POSITION, counting only\n"
                "*** themselves, which is very unlikely to be what you meant.\n\n",
                nLab, nPos);

      int nGot = 0;
      for (int ik = 0; ik < nRows; ik++) if (filled[ik]) nGot++;
      printf("read %d of %d rows from %s (%d labelled, %d positional)\n",
             nGot, nRows, inFile, nLab, nPos);
      if (nBadLab) printf("%d line(s) had an unusable label and were skipped\n", nBadLab);
      if (nDup)    printf("%d duplicate row(s)\n", nDup);

      // Say WHICH rows are missing, by name. "10 of 36" alone does not tell
      // you whether the ones you care about got in.
      if (nGot != nRows) {
         printf("WARNING: these stay IDENTITY:");
         int nShown = 0;
         for (int il = 0; il < nRows; il++) {
            if (filled[il]) continue;
            if (nShown < 20) printf(" %s", rowLabel(tableName, il).Data());
            nShown++;
         }
         if (nShown > 20) printf(" ... and %d more", nShown - 20);
         printf("\n");
         if (nPos > 0 && nLab == 0)
            printf("         The file is UNLABELLED, so this is position-based:"
                   " a missing or\n         extra line shifts every row after"
                   " it. Label the lines (%s)\n         and order stops"
                   " mattering.\n",
                   isSensorTab ? "w1s0 ..." : "d0w0 ...");
      }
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

   bool ok = false;
   if (!baseFile || !baseFile[0]) {
      // No base: the input IS the total. Right for iteration 1 only.
      if (iteration > 1)
         printf("\n*** iteration %d with NO baseFile. That is only right if your\n"
                "*** numbers are the TOTAL misalignment. If they are a delta on\n"
                "*** top of iteration %d, you are discarding it -- pass baseFile.\n\n",
                iteration, iteration - 1);
      ok = StFstDb::writeSurveyTableC(out.Data(), tableName, nRows, par,
                                      sigPtr, 0, prov.Data());
   } else {
      // Compose: total = base * delta, the delta acting in the base's own
      // local frame, so it POST-multiplies. Read the base the same way
      // fstGeometry_db.C does, by loading the .C and calling CreateTable().
      if (gSystem->AccessPathName(baseFile)) {
         printf("cannot read baseFile %s -- nothing written\n", baseFile);
         return;
      }
      gROOT->ProcessLine(Form(".L %s", baseFile));
      TDataSet *dsBase = (TDataSet *) gROOT->ProcessLineFast("CreateTable()");
      if (!dsBase) {
         printf("CreateTable() returned 0 for %s -- nothing written\n", baseFile);
         gROOT->ProcessLine(Form(".U %s", baseFile));
         return;
      }
      St_Survey *tbBase = (St_Survey *) dsBase;
      if (tbBase->GetNRows() != nRows) {
         printf("baseFile has %d rows but %s needs %d -- nothing written\n",
                tbBase->GetNRows(), tableName, nRows);
         gROOT->ProcessLine(Form(".U %s", baseFile));
         return;
      }
      Survey_st *rwBase = tbBase->GetTable();

      double rotOut[972];                  // 108*9
      double trOut[324];                   // 108*3
      for (int im = 0; im < nRows; im++) {
         TGeoHMatrix mBase;
         mBase.SetRotation(&rwBase[im].r00);
         mBase.SetTranslation(&rwBase[im].t0);

         // the delta, built the same way the writer does
         double *pd = par + 6 * im;
         double caD = TMath::Cos(pd[3]), saD = TMath::Sin(pd[3]);
         double cbD = TMath::Cos(pd[4]), sbD = TMath::Sin(pd[4]);
         double cgD = TMath::Cos(pd[5]), sgD = TMath::Sin(pd[5]);
         double rD[9];
         rD[0] =  cgD*cbD;  rD[1] = cgD*sbD*saD - sgD*caD;  rD[2] = cgD*sbD*caD + sgD*saD;
         rD[3] =  sgD*cbD;  rD[4] = sgD*sbD*saD + cgD*caD;  rD[5] = sgD*sbD*caD - cgD*saD;
         rD[6] = -sbD;      rD[7] = cbD*saD;                rD[8] = cbD*caD;
         double tD[3];
         tD[0] = pd[0]; tD[1] = pd[1]; tD[2] = pd[2];
         TGeoHMatrix mDelta;
         mDelta.SetRotation(rD);
         mDelta.SetTranslation(tD);

         TGeoHMatrix mTot = mBase * mDelta;
         const double *rT = mTot.GetRotationMatrix();
         const double *tT = mTot.GetTranslation();
         for (int ie = 0; ie < 9; ie++) rotOut[9*im + ie] = rT[ie];
         for (int ig = 0; ig < 3; ig++) trOut[3*im + ig] = tT[ig];
      }
      gROOT->ProcessLine(Form(".U %s", baseFile));

      prov += "  [DELTA composed onto base ";
      prov += gSystem->BaseName(baseFile);
      prov += ", total = base * delta]";
      ok = StFstDb::writeSurveyTableRT(out.Data(), tableName, nRows, rotOut, trOut,
                                       sigPtr, 0, prov.Data(), 0);
      printf("composed onto base %s\n", baseFile);
   }
   printf("%s -> %s\n", ok ? "WROTE" : "FAILED", out.Data());
   if (ok) {
      printf("\nTWO WAYS TO USE IT.\n");
      printf("1. The database, which is where an alignment belongs. Copy this\n");
      printf("   file into StRoot/StFstDbMaker/macro/fst, then DRY RUN:\n");
      printf("     root4star -b -q 'StRoot/StFstDbMaker/macro/fstGeometry_db.C(\"align22\")'\n");
      printf("   align23/24/25 for later years, align22.2 for iteration 2. It\n");
      printf("   prints what it would store and touches nothing. Storing adds\n");
      printf("   \"writedb\", which needs INSERT permission on Geometry_fst that\n");
      printf("   a dry run does NOT test, is INSERT-only and has no undo.\n");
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
