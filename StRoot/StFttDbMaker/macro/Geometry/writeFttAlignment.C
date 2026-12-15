// writeFttAlignment.C -- turn an sTGC alignment result into a loadable StarDb
// Survey table, with every convention enforced rather than remembered.
//
//   cd <your working directory>
//   root4star -l -b -q 'StRoot/StFttDbMaker/macro/Geometry/writeFttAlignment.C'
//
//     an IDENTITY template in ./StarDb/Geometry/ftt (created if missing)
//
//   root4star -l -b -q 'StRoot/StFttDbMaker/macro/Geometry/writeFttAlignment.C("align.txt")'
//
//     a FIRST Run 22 alignment, fitted against the baseline -> iteration 1
//
//   root4star -l -b -q 'StRoot/StFttDbMaker/macro/Geometry/writeFttAlignment.C(
//       "delta.txt",20211016,"pentOnStation","./StarDb/Geometry/ftt",1)'
//
//     a delta fitted on top of iteration 1 -> reads iteration 1 from that
//     directory, composes, writes iteration 2
//
// Step by step, for a reader who has not done this before:
// StRoot/StFttDbMaker/macro/Geometry/HOWTO_alignment.txt
//
// This is the sTGC twin of StRoot/StFstDbMaker/macro/writeFstAlignment.C. The
// two are deliberately separate: what differs is not the arithmetic but the
// CONVENTIONS, and those are the whole point. Three of them differ.
//
//   1. THE ROWS ARE POSITIONAL. The sTGC tables are read by row POSITION, and
//      AGML's <Misalign row="N"/> indexes the same way. (fstSensorOnWedge is
//      addressed by its Id column instead.) A permuted table still loads.
//   2. PENT IS NOT QUAD. AGML orders the four pentagons of a station A,D,C,B by
//      rotation about z; StFttDb numbers its quadrants A,B,C,D. The permutation
//      {0,3,2,1} stands between your fit, which is per QUADRANT, and the row,
//      which is per PENTAGON. StFttDb::surveyRow(station, quad) is the only
//      way to cross it and is what this macro uses -- do not do it by hand.
//   3. THE FTT HAS NO SURVEY. Every baseline entry is a best guess, so
//      "fitted against the survey" has no meaning here; iteration 0 means
//      fitted against whatever the baseline lane holds for that run year.
//
// WHAT THE ALIGNMENT PERSON SUPPLIES, per element, six numbers:
//
//     du  dv  dw        local translation,  CENTIMETRES
//     alpha beta gamma  local Euler angles, RADIANS
//
//     delta_u = du - gamma*v + u' * (dw + alpha*v - beta*u)
//     delta_v = dv + gamma*u + v' * (dw + alpha*v - beta*u)
//
// where u' and v' are the TRACK's slopes du/dw and dv/dw at the chamber -- the
// track direction, NOT a ratio of the six shift parameters above.
//
// alpha and beta tilt the plane out of w, gamma rotates it in plane. To first
// order this is exactly the Survey table's own convention, which is why the
// mapping is direct and why getting the UNITS wrong is the likeliest mistake:
// nothing downstream checks them, so a table in mm or mrad loads cleanly and is
// simply wrong by 10x or 1000x. StFttDb::checkSurveyPars() is the only guard,
// and it only catches gross errors.
//
// THE TABLES ARE CENTIMETRES. If you have read that "the FTT is in mm", that is
// the LOCAL HIT coordinate, on the far side of loadGeometryFromDb()'s x10. The
// Survey tables are cm like every other STAR Survey table -- StFttDb.h says so
// where the scaling is applied. Nothing in this macro is in mm.
//
// INPUT FILE FORMAT (whitespace, '#' comments ignored). One line per element,
// and LABEL EACH LINE -- then order does not matter and a missing element is
// reported by name instead of shifting everything after it:
//
//     # label du[cm] dv[cm] dw[cm] alpha[rad] beta[rad] gamma[rad] [6 sigmas]
//     s1qA   0.0123  -0.0045  0.0  1.2e-4  -3.1e-4  4.0e-3
//     s3qC  -0.0310   0.0122  0.0  2.0e-4   1.1e-4 -1.3e-3
//
//   pentOnStation   s<station>q<quad>  station 1-4, quad A-D   (16 rows)
//   stationOnStgc   s<station>         station 1-4             (4 rows)
//   stgcOnTpc       stgc               the one row             (1 row)
//
// STATION IS 1-4 IN THE LABEL and 0-3 in the table, which is the numbering the
// rest of the FTT code uses. The label follows the detector, the row follows
// the code, and this macro is where the two meet -- so you never convert.
//
// A line whose first token starts with a letter is labelled. WITHOUT a label
// the line's POSITION is the only thing that says which element it is, in ROW
// order -- which for pentOnStation is PENTAGON order, not quadrant order, so an
// unlabelled file for that table is asking for the permutation to bite you.
// Unlabelled input still works (it is what an identity template uses) but for
// pentOnStation it is reported as a warning, not just as positional.
//
// Sigmas are optional; supply all six or none. Zero sigma in the table means
// UNKNOWN, not perfectly known. Rows not given stay IDENTITY and are listed.

// Row index -> the label a human reads, and the one accepted in the input file.
// Defined ABOVE every caller on purpose: in CINT a default argument on a
// function defined below its call site is unreliable.
TString fttRowLabel(const char *tableName, int irow)
{
   TString t(tableName);
   if (t == "pentOnStation") {
      int st = -1, qd = -1;
      if (!StFttDb::surveyRowToStationQuad(irow, st, qd)) return TString("row?");
      return TString::Format("s%dq%c", st + 1, (char)('A' + qd));
   }
   if (t == "stationOnStgc") return TString::Format("s%d", irow + 1);
   return TString("stgc");
}

// The label a person writes -> the row it belongs in. -1 for an unusable label.
// This is the ONLY place the quadrant->pentagon permutation is crossed, and it
// is crossed by StFttDb, which owns it.
int fttLabelToRow(const char *tableName, const char *label)
{
   TString t(tableName);
   TString lab(label);
   lab.ToUpper();

   if (t == "pentOnStation") {
      int lst = -1;
      char lq = '?';
      if (sscanf(lab.Data(), "S%dQ%c", &lst, &lq) != 2) return -1;
      if (lst < 1 || lst > 4) return -1;
      if (lq < 'A' || lq > 'D') return -1;
      // Rebuild and compare, so the WHOLE token has to be the label. sscanf
      // stops at the first thing it cannot use and reports success on what it
      // got, so "s1qAB" and "s1qA_old" would otherwise be accepted quietly --
      // and, worse, an FST-style label fed to the wrong table would parse.
      if (lab != TString::Format("S%dQ%c", lst, lq)) return -1;
      return StFttDb::surveyRow(lst - 1, (int)(lq - 'A'));
   }

   if (t == "stationOnStgc") {
      int sst = -1;
      if (sscanf(lab.Data(), "S%d", &sst) != 1) return -1;
      if (sst < 1 || sst > 4) return -1;
      // Same reason, and here it is not hypothetical: "s1qA" parses as station
      // 1 under "S%d", so a per-quadrant file handed to stationOnStgc would
      // fold all four quadrants of a station onto one row.
      if (lab != TString::Format("S%d", sst)) return -1;
      return sst - 1;
   }

   if (lab == "STGC") return 0;
   return -1;
}

// beginDate is the LANE: <yyyy><mm>16 is the alignment lane, and 20211016 is
// Run 22's. Use 20230416 for Run 23, 20231216 for Run 24, 20241216 for Run 25.
//
// ITERATING. usedIteration is the ONE number you have to get right: it is the
// iteration that was LOADED when you made the fit, not the one being written.
// 0 means none -- you fitted against the baseline lane.
//
//     dir/<table>.<beginDate>.<usedIteration>.C    the BASE, read
//     dir/<table>.<beginDate>.<usedIteration+1>.C  the result, written
//
// so the base is DERIVED from the same two numbers that say which geometry you
// ran on, instead of being a path you retype and can get wrong.
//
// It matters because the entries in this lane are ABSOLUTE: StFttDb uses each
// table once, as one factor of
//     stgcOnTpc * stationOnStgc[station] * pentOnStation[4*station+pent]
// so iteration 2's row REPLACES iteration 1's rather than adding to it.
//
//   usedIteration = 0    your six numbers are the TOTAL misalignment relative
//                        to the baseline. No base is read. Writes iter 1.
//   usedIteration = N>0  your six numbers are a DELTA on top of iteration N.
//                        Reads that table, composes total = base * delta,
//                        writes the TOTAL as iteration N+1, and records the
//                        base by name in the generated file.
//
// dir defaults to ./StarDb/Geometry/ftt, which is BOTH where a local chain run
// reads its tables from and where this writes -- so the base really is the
// table the job used, and the next iteration lands ready to run. It is created
// if missing. Remember it overrides the database for every later job you run
// from this directory until you delete it.
void writeFttAlignment(const char *inFile = "",
                       int beginDate = 20211016,
                       const char *tableName = "pentOnStation",
                       const char *dir = "./StarDb/Geometry/ftt",
                       int usedIteration = 0,
                       int forceOutIteration = 0,
                       const char *baseFileOverride = "")
{
   // StFttDb inherits StMaker's data-set world, so the base libraries must be
   // in before libStFttDbMaker or the dlopen fails on an undefined typeinfo.
   gSystem->Load("St_base.so");
   gSystem->Load("StChain.so");
   gSystem->Load("StUtilities.so");
   gSystem->Load("libStDb_Tables.so");
   gSystem->Load("StDbLib.so");
   gSystem->Load("libgen_Tables.so");
   gSystem->Load("libsim_Tables.so");
   gSystem->Load("libglobal_Tables.so");
   gSystem->Load("StEvent.so");
   gSystem->Load("libStFttDbMaker.so");

   // ---- which table, and how many rows it must have -------------------------
   const int nRows = StFttDb::surveyTableRows(tableName);
   if (nRows < 0) {
      printf("\"%s\" is not an sTGC survey table. Use one of:\n"
             "   pentOnStation   16 rows, one per chamber  <- what an alignment writes\n"
             "   stationOnStgc    4 rows, one per station\n"
             "   stgcOnTpc        1 row,  the whole sTGC\n", tableName);
      return;
   }
   const bool isPent = (TString(tableName) == "pentOnStation");

   // ---- where we read the base from and write the result to -----------------
   TString dirUse = (dir && dir[0]) ? dir : ".";
   if (gSystem->AccessPathName(dirUse.Data())) {
      gSystem->mkdir(dirUse.Data(), kTRUE);     // kTRUE = make parents too
      printf("created %s\n", dirUse.Data());
   }

   int iterOut = (forceOutIteration != 0) ? forceOutIteration : usedIteration + 1;
   if (iterOut < 1) {
      printf("output iteration %d is not valid -- the alignment day's 00:00:00\n"
             "must stay empty so an sdt naming just that date gives the baseline.\n",
             iterOut);
      return;
   }
   if (forceOutIteration != 0)
      printf("forceOutIteration=%d: writing iteration %d, NOT usedIteration+1=%d\n",
             forceOutIteration, iterOut, usedIteration + 1);

   TString baseUse;
   if (baseFileOverride && baseFileOverride[0]) {
      baseUse = baseFileOverride;
      printf("base OVERRIDDEN: %s\n", baseUse.Data());
   } else if (usedIteration > 0) {
      baseUse = StFttDb::surveyFileName(dirUse.Data(), tableName, beginDate, usedIteration);
   }
   if (baseUse.Length())
      printf("fit was made on   %s\n", baseUse.Data());
   else
      printf("fit was made on   the baseline lane (usedIteration=0): input is a TOTAL\n");

   // par is FLAT, 6 per row: du dv dw alpha beta gamma
   double par[96];                          // 16*6, the largest of the three
   double sig[96];
   for (int iz = 0; iz < 96; iz++) { par[iz] = 0; sig[iz] = 0; }
   bool haveSig = false;

   if (inFile && inFile[0]) {
      ifstream fin(inFile);
      if (!fin) { printf("cannot open %s\n", inFile); return; }
      TString line;
      int ir = 0;          // next row, for an unlabelled (positional) file
      int nLab = 0, nPos = 0, nDup = 0, nBadLab = 0;
      int filled[16];
      for (int iq = 0; iq < 16; iq++) filled[iq] = 0;

      while (line.ReadLine(fin)) {
         line = line.Strip(TString::kBoth);
         if (line.Length() == 0 || line.BeginsWith("#")) continue;

         // Tokenize, not sscanf: CINT refuses more than 12 sscanf arguments
         // ("Limitation: sscanf only takes upto 12 arguments"), and 6 values
         // plus 6 sigmas plus the format string is 13.
         TObjArray *tok = line.Tokenize(" \t");
         if (!tok) continue;

         int jrow = -1;
         int itFirst = 0;
         TString sv0 = ((TObjString *)tok->At(0))->GetString();
         if (sv0.Length() > 0 && isalpha(sv0[0])) {
            itFirst = 1;
            jrow = fttLabelToRow(tableName, sv0.Data());
            if (jrow < 0 || jrow >= nRows) {
               if (isPent)
                  printf("BAD LABEL \"%s\" -- expected s<1-4>q<A-D>. Line SKIPPED.\n",
                         sv0.Data());
               else
                  printf("BAD LABEL \"%s\" -- expected %s. Line SKIPPED.\n", sv0.Data(),
                         (TString(tableName) == "stationOnStgc") ? "s<1-4>" : "stgc");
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
                   jrow, fttRowLabel(tableName, jrow).Data());
            nDup++;
         }
         for (int ib = 0; ib < 6; ib++) par[6*jrow + ib] = a[ib];
         if (n >= 12) { for (int ic = 0; ic < 6; ic++) sig[6*jrow + ic] = a[6 + ic]; haveSig = true; }
         filled[jrow] = 1;
      }
      fin.close();

      if (nLab > 0 && nPos > 0)
         printf("\n*** %d LABELLED and %d UNLABELLED lines in one file. The\n"
                "*** unlabelled ones were taken by POSITION, counting only\n"
                "*** themselves, which is very unlikely to be what you meant.\n\n",
                nLab, nPos);

      // For pentOnStation an unlabelled file is worse than merely positional:
      // the positions are PENTAGONS and a fit is per QUADRANT, so row order is
      // A,D,C,B and not A,B,C,D. Say so where it is still fixable.
      if (isPent && nPos > 0)
         printf("\n*** %d UNLABELLED line(s) for pentOnStation. Row order here is\n"
                "*** PENTAGON order, which is quadrant A,D,C,B -- not A,B,C,D. If\n"
                "*** you wrote them in quadrant order, rows 1 and 3 of every\n"
                "*** station are SWAPPED. Label the lines (s1qA ...) and the\n"
                "*** permutation is handled for you.\n\n", nPos);

      int nGot = 0;
      for (int ik = 0; ik < nRows; ik++) if (filled[ik]) nGot++;
      printf("read %d of %d rows from %s (%d labelled, %d positional)\n",
             nGot, nRows, inFile, nLab, nPos);
      if (nBadLab) printf("%d line(s) had an unusable label and were skipped\n", nBadLab);
      if (nDup)    printf("%d duplicate row(s)\n", nDup);

      // Say WHICH rows are missing, BY NAME. "10 of 16" alone does not tell you
      // whether the ones you care about got in.
      if (nGot != nRows) {
         printf("WARNING: these stay IDENTITY:");
         for (int il = 0; il < nRows; il++)
            if (!filled[il]) printf(" %s", fttRowLabel(tableName, il).Data());
         printf("\n");
      }
   } else {
      printf("no input file given -- writing an IDENTITY %s as a template\n", tableName);
   }

   // Built in statements, not a ternary: CINT loses TString inside a ?: here
   // ("Symbol TString is not defined in current scope").
   TString prov("identity template, no alignment input");
   if (inFile && inFile[0]) { prov = "from "; prov += inFile; }

   TString out = StFttDb::surveyFileName(dirUse.Data(), tableName, beginDate, iterOut);
   // REFUSE rather than overwrite. A slot already in the database must never be
   // stored twice -- its primary key is (table, beginTime) -- and silently
   // replacing the file is how you end up pushing a second one. Deleting it by
   // hand is the deliberate act that says "this was never pushed".
   if (!gSystem->AccessPathName(out.Data())) {
      printf("\n*** REFUSING to overwrite:\n***   %s\n", out.Data());
      printf("*** Nothing written. If that file is already in the DATABASE, do\n");
      printf("*** NOT replace it -- the primary key is (table, beginTime) and the\n");
      printf("*** same slot must never be stored twice. Write the next iteration\n");
      printf("*** instead. If it was never pushed, delete it and run again:\n");
      printf("***   rm %s\n\n", out.Data());
      return;
   }
   double *sigPtr = 0;
   if (haveSig) sigPtr = sig;

   bool ok = false;
   if (!baseUse.Length()) {
      if (iterOut > 1)
         printf("\n*** writing iteration %d with NO base. That is only right if\n"
                "*** your numbers are the TOTAL misalignment. If they are a delta\n"
                "*** on top of an earlier iteration, say which with\n"
                "*** usedIteration -- otherwise you discard it.\n\n", iterOut);
      ok = StFttDb::writeSurveyTableC(out.Data(), tableName, nRows, par,
                                      sigPtr, prov.Data());
   } else {
      // Compose: total = base * delta, the delta acting in the base's own local
      // frame, so it POST-multiplies. Read the base the same way
      // fttGeometry_db.C does, by loading the .C and calling CreateTable().
      if (gSystem->AccessPathName(baseUse.Data())) {
         printf("\nthe base table is not there:\n  %s\n"
                "usedIteration=%d says the fit ran on iteration %d, so that file\n"
                "has to exist. Check usedIteration, or pass the 7th argument to\n"
                "point somewhere else (e.g. StRoot/StFttDbMaker/macro/Geometry/ftt).\n"
                "Nothing written.\n", baseUse.Data(), usedIteration, usedIteration);
         return;
      }
      gROOT->ProcessLine(Form(".L %s", baseUse.Data()));
      TDataSet *dsBase = (TDataSet *) gROOT->ProcessLineFast("CreateTable()");
      if (!dsBase) {
         printf("CreateTable() returned 0 for %s -- nothing written\n", baseUse.Data());
         gROOT->ProcessLine(Form(".U %s", baseUse.Data()));
         return;
      }
      St_Survey *tbBase = (St_Survey *) dsBase;
      if (tbBase->GetNRows() != nRows) {
         printf("the base has %d rows but %s needs %d -- nothing written\n",
                tbBase->GetNRows(), tableName, nRows);
         gROOT->ProcessLine(Form(".U %s", baseUse.Data()));
         return;
      }
      Survey_st *rwBase = tbBase->GetTable();

      double rotOut[144];                  // 16*9
      double trOut[48];                    // 16*3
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
      gROOT->ProcessLine(Form(".U %s", baseUse.Data()));

      prov += "  [DELTA on iteration ";
      prov += Form("%d", usedIteration);
      prov += ", composed onto ";
      prov += gSystem->BaseName(baseUse.Data());
      prov += ", total = base * delta]";
      ok = StFttDb::writeSurveyTableRT(out.Data(), tableName, nRows, rotOut, trOut,
                                       sigPtr, prov.Data(), 0);
      printf("composed onto %s\n", baseUse.Data());
   }
   // Say which happened without implying the file exists when it does not: a
   // "FAILED -> <path>" line reads as if something landed there.
   if (ok) printf("WROTE %s\n", out.Data());
   else    printf("FAILED -- NOTHING WRITTEN. The errors above say why; %s was\n"
                  "not created. A unit mistake is the usual cause.\n", out.Data());
   if (ok) {
      printf("\nTWO WAYS TO USE IT.\n");
      printf("1. The database, which is where an alignment belongs. Copy this\n");
      printf("   file into StRoot/StFttDbMaker/macro/Geometry/ftt, then DRY RUN:\n");
      printf("     root4star -b -q 'StRoot/StFttDbMaker/macro/Geometry/fttGeometry_db.C(\"align22\")'\n");
      printf("   It prints what it would store and touches nothing. Storing adds\n");
      printf("   \"writedb\", which needs INSERT permission on Geometry_ftt that\n");
      printf("   a dry run does NOT test, is INSERT-only and has no undo.\n");
      printf("   NOTE fttGeometry_db.C writes ALL THREE tables together, because\n");
      printf("   they do not share every stamp -- pushing one alone leaves the\n");
      printf("   other two behind. Read macro/Geometry/README before pushing.\n");
      // St_db_Maker resolves ./StarDb relative to the job's working directory,
      // so what the person needs is the directory CONTAINING the StarDb tree --
      // and only if dir actually is one. Do not compute it blindly: a custom
      // dir is not a StarDb tree at all.
      TString stub = "StarDb/Geometry/ftt";
      TString runFrom;
      if (dirUse.EndsWith(stub.Data())) {
         runFrom = dirUse(0, dirUse.Length() - stub.Length());
         while (runFrom.EndsWith("/")) runFrom.Remove(runFrom.Length() - 1);
         if (runFrom.Length() == 0) runFrom = ".";
      }
      printf("2. Locally first, which is what you want while iterating.\n");
      if (runFrom.Length())
         printf("   Run the chain FROM %s with NoMySQLDb,NoStarCintDb among its\n"
                "   options and an sdt later than %08d.%06d. Your files then win\n"
                "   outright and timestamps stop mattering.\n",
                runFrom.Data(), beginDate, iterOut);
      else
         printf("   Put the file in <workdir>/StarDb/Geometry/ftt and run the chain\n"
                "   from <workdir> with NoMySQLDb,NoStarCintDb among its options.\n"
                "   (dir was not a StarDb tree, so there is no path to print.)\n");
      printf("\nTHEN CHECK IT LOADED, do not assume:\n");
      printf("   root4star -b -q 'StRoot/StFttDbMaker/macro/Geometry/fttGeometryCheck.C(...)'\n");
      printf("   A table that fails to load is silent -- the previous entry just\n");
      printf("   stays in force. See HOWTO_alignment.txt section 8.\n\n");
   }
}
