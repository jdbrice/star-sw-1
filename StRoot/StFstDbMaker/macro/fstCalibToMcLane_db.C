// fstCalibToMcLane_db.C -- copy FST Calibrations rows into the MC/ideal lane.
//
//   root4star -b -q 'fstCalibToMcLane_db.C()'                    dry run (default)
//   root4star -b -q 'fstCalibToMcLane_db.C("","writemode")'      write server,
//                                                                 but store nothing
//   root4star -b -q 'fstCalibToMcLane_db.C("","writedb")'        store the two
//   root4star -b -q 'fstCalibToMcLane_db.C("all")'               dry run, all five
//   root4star -b -q 'fstCalibToMcLane_db.C("fstControl")'        dry run, one table
//
// Run the dry form first. It reads from the database, prints the row it would
// store and the beginTime it actually resolved to, and touches nothing.
//
// WHY THIS EXISTS
//
// Gene's rule reserves 2021-10-10 as the Run-22 ideal/MC timestamp, and
// StFstDbMaker/macro/fst fills it for all four Geometry/fst tables. Nothing
// fills it in Calibrations_fst: every one of those five tables begins at
// 2021-10-25. So a job on the MC lane dies --
//
//     StFstDbMaker:INFO  - *** StFstDbMaker::Make() == StFATAL(4) ***
//     nStOK 7   nStErr 0   nStFatal 1        and the process still exits 0
//
// -- because StFstDbMaker::InitRun() fetches all five unconditionally and
// returns kStErr on the first miss. MEASURED 2026-12-16 with
// sdt20211010.000000; sdt20211015/-16 fail the same way, which is also why
// build_geom.C cannot build a cache on its own sdt20211016 lane.
//
// THE MC LANE IS NOT REACHED BY REAL DATA. Resolution is latest-beginTime-wins,
// so a row at 2021-10-10 00:00:00 serves every request in [2021-10-10,
// 2021-10-25) -- Gene's ideal (-10), survey baseline (-15), alignment (-16) and
// spare (-20) slots -- and NO request at or after 2021-10-25, which is where
// real data lives. It also does not disturb the current simulation default:
// sdt20211112.000004 resolves fstControl to the 2021-10-26 row either way.
// The write is strictly additive and only affects lanes that FATAL today.
//
// WHICH SOURCE ROW, AND WHY
//
// fstControl has THREE entries, and they are not revisions of one thing -- they
// track the FST readout configuration through Run 22. They differ in exactly the
// two fields simulation reads:
//
//     beginTime              kFstDefaultTimeBin   kFstCurrentTimeBinNum
//     2021-10-25 00:00:00            1                     9
//     2021-10-26 00:00:00            4                     9
//     2021-12-21 17:51:51            1                     3     <- this one
//
// The MC lane takes the 2021-12-21 row because 3 time bins is the PRODUCTION
// readout, which is what simulation should mirror. Note the consequence: MC on
// the MC lane then runs 3 time bins while MC on the current sdt20211112 default
// runs 9, so samples from the two lanes are not comparable. Decide which lane is
// the default once this row exists.
//
// fstMapping, fstGain and fstChipConfig have exactly one entry each, all at
// 2021-10-25, so for them the copy is exact.
//
// WHAT SIMULATION ACTUALLY READS, measured by grep 2026-12-16:
//
//     fstControl     StFstSlowSimMaker, but only 2 of its 15 fields --
//                    kFstDefaultTimeBin and kFstCurrentTimeBinNum. The noise
//                    and S/N cut fields are real-data only (StFstRawHitMaker
//                    reads 14 of 15).
//     fstMapping     StFstSlowSimMaker, gM[0].mapping[elecId] -> geoId.
//     fstPedNoise    StFstRawHitMaker ONLY, and fstRawHit is not in the MC
//     fstGain        chain at all (sim.C: the slow sim writes the collection
//                    directly), so neither is ever applied in simulation.
//     fstChipConfig  NO consumer anywhere in the tree.
//
// So "fstControl,fstMapping" -- the default here -- is what simulation needs.
// It is NOT enough to clear the FATAL: InitRun() fetches fstPedNoise FIRST and
// bails on the first miss, so until all five exist at 2021-10-10 the lane still
// dies. Pass "all" for the other three. They are pure copies of rows nothing in
// the MC chain reads; they exist only to satisfy the fetch.
//
// BEFORE WRITING
//
//   - INSERT on Calibrations_fst IS held. Confirmed from the grant list
//     2026-12-16: GRANT SELECT, INSERT ON `Calibrations_fst`.* TO
//     'akio'@'%.bnl.gov', alongside Calibrations_{fgt,fps,fms,fcs,ftt} and
//     Geometry_{fcs,ftt,fst,fms,fgt,fps}. So the write WILL go through --
//     there is no permission error standing between the dry run and a
//     permanent row. Read the dry-run output before passing "writedb".
//   - DB_ACCESS_MODE=write is set by this macro BEFORE the first connection,
//     because the load balancer picks the server at connect time. If you see
//     "The MySQL server is running with the --read-only option", the process
//     reached a read replica first and nothing was stored. Belt and braces, the
//     variable can also be set in the shell:
//         DB_ACCESS_MODE=write root4star -b -q 'fstCalibToMcLane_db.C("","writedb")'
//   - Writes are INSERT-only. There is no DELETE and the rows replicate to
//     eight read servers. NEVER store the same (table, beginTime) twice.
//     This macro refuses to write to a beginTime that already holds a row.
//   - storeDbTable()'s return value is checked. A macro that ignores it prints
//     "stored ..." directly under "INSERT command denied"; that cost a day once.

// getBeginDateTime() returns the compact YYYYMMDDHHMMSS form while the
// timestamps written here are "YYYY-MM-DD HH:MM:SS", so the two are compared
// digits-only. Do not compare them as strings: the first version of this macro
// did, and refused every row it had correctly fetched.
TString fstMcLaneDigits( const char *t )
{
    TString outDigits = "";
    for ( const char *pDig = t; pDig && *pDig; pDig++ )
        if ( *pDig >= '0' && *pDig <= '9' ) outDigits += *pDig;
    return outDigits;
}

bool fstMcLaneOne( const char *tbl, const char *srcTime, const char *dstTime,
                   bool writedb )
{
    StDbManager *mgr = StDbManager::Instance();

    // ---- read the source row -------------------------------------------
    StDbConfigNode *nodeRd = mgr->initConfig("Calibrations_fst");
    if ( !nodeRd ) { std::cout << "ERROR: initConfig failed\n"; return false; }
    StDbTable *src = nodeRd->addDbTable( tbl );
    if ( !src ) { std::cout << "ERROR: addDbTable failed for " << tbl << "\n"; return false; }

    mgr->setRequestTime( srcTime );
    if ( !mgr->fetchDbTable( src ) ) {
        std::cout << "ERROR: fetch of " << tbl << " at " << srcTime << " failed\n";
        return false;
    }
    const int nrows = src->GetNRows();
    char *payload   = src->GetTable();
    if ( nrows <= 0 || !payload ) {
        std::cout << "ERROR: " << tbl << " came back empty at " << srcTime << "\n";
        return false;
    }

    // The row we asked for is not necessarily the row we got -- resolution is
    // latest-at-or-before. Print what actually resolved, and refuse if it is
    // not the exact row intended.
    TString got( src->getBeginDateTime() );
    std::cout << "\n  " << tbl << "\n"
              << "    requested  " << srcTime << "\n"
              << "    resolved   " << got << "   (" << nrows << " row(s), "
              << src->getTableSize() << " bytes/row)\n";
    if ( fstMcLaneDigits( got.Data() ) != fstMcLaneDigits( srcTime ) ) {
        std::cout << "*** REFUSING: resolved to a different beginTime than asked"
                     " for. The source row is not what this macro documents.\n";
        return false;
    }

    // ---- never twice at the same beginTime -----------------------------
    StDbTable *probe = nodeRd->addDbTable( tbl );
    mgr->setRequestTime( dstTime );
    if ( probe && mgr->fetchDbTable( probe ) && probe->GetNRows() > 0 ) {
        TString pgot( probe->getBeginDateTime() );
        if ( fstMcLaneDigits( pgot.Data() ) == fstMcLaneDigits( dstTime ) ) {
            std::cout << "*** REFUSING: " << tbl << " already has a row at "
                      << dstTime << ". Writes are INSERT-only and there is no"
                         " DELETE -- a second row here cannot be taken back.\n";
            return false;
        }
        std::cout << "    target " << dstTime << " currently resolves to "
                  << pgot << " (this insert would shadow it for the MC lane"
                     " only)\n";
    } else {
        std::cout << "    target " << dstTime << " currently resolves to"
                     " NOTHING -- this is the FATAL\n";
    }

    if ( !writedb ) {
        std::cout << "    DRY RUN: would store " << nrows << " row(s) of " << tbl
                  << " at " << dstTime << "\n";
        return true;
    }

    // ---- store ----------------------------------------------------------
    // DB_ACCESS_MODE is NOT set here. It selects the server at CONNECT time,
    // and by now this macro has already fetched, so the connection is open to
    // a read replica -- setting it at this point changes nothing and the write
    // comes back "The MySQL server is running with the --read-only option".
    // It is set once, before the first fetch, in fstCalibToMcLane_db() below.
    StDbConfigNode *nodeWr = mgr->initConfig("Calibrations_fst");
    StDbTable *dst = nodeWr->addDbTable( tbl );
    mgr->setStoreTime( dstTime );
    dst->SetTable( payload, nrows );
    const bool ok = mgr->storeDbTable( dst );
    if ( !ok ) {
        std::cout << "\n*** WRITE FAILED for " << tbl << " at " << dstTime
                  << " -- NOTHING WAS STORED ***\n"
                  << "    see the MysqlDb/StDbSql errors above\n";
        return false;
    }
    std::cout << "    stored " << tbl << " at " << dstTime << "\n";
    return true;
}

void fstCalibToMcLane_db( const char *what = "", const char *opt = "",
                          const char *dstTime = "2021-10-10 00:00:00" )
{
    // BEFORE ANY DATABASE CONTACT, and this is the whole reason the first
    // attempt failed. DB_ACCESS_MODE is read by the load balancer when the
    // connection is MADE, not when a query is issued: reads go to a star-db0N
    // replica, writes to robinson. This macro reads its source row first, so
    // setting the variable just before storeDbTable() left the process talking
    // to a read-only replica and the write came back
    //     "The MySQL server is running with the --read-only option"
    // with nothing stored. fstGeometry_db.C never hit this because it reads
    // from local .C files and so does not connect until write time.
    //
    // Set once, here, and left set for the whole run: the source row is then
    // read from the write server too, which is the master, so what is copied is
    // exactly what is current.
    // "writemode" is the rung between the dry run and the real thing: it puts
    // the process on the write server and fetches, but stores nothing. Use it
    // to confirm the "Server Connecting" line before an INSERT that cannot be
    // taken back.
    if ( TString(opt).Contains("writedb") || TString(opt).Contains("writemode") ) {
        gSystem->Setenv("DB_ACCESS_MODE","write");
        std::cout << "\nDB_ACCESS_MODE=write set before the first connection."
                     " CHECK the \"Server Connecting\" line below: it must name"
                     " the write server, not a star-db0N replica.\n";
    }

    gROOT->Macro("LoadLogger.C");
    gSystem->Load("St_base.so");
    gSystem->Load("libStDb_Tables.so");
    gSystem->Load("StDbLib.so");

    TString option(opt);
    const bool writedb  = option.Contains("writedb");
    const bool writemode = option.Contains("writemode") && !writedb;

    // Default: the two tables simulation actually reads.
    TString sel(what);
    if ( sel.Length() == 0 ) sel = "fstControl,fstMapping";
    if ( sel == "all" )      sel = "fstControl,fstMapping,fstPedNoise,fstGain,fstChipConfig";

    std::cout << "\n=== fstCalibToMcLane_db ===\n"
              << "  tables     " << sel << "\n"
              << "  target     " << dstTime << "   (Gene's Run-22 ideal/MC slot)\n"
              << "  mode       " << ( writemode ? "WRITEMODE -- write server, but nothing is stored"
                                       : writedb ? "WRITEDB -- this will INSERT"
                                              : "dry run -- nothing is written" )
              << "\n";

    const char *allTbl[5] = { "fstControl", "fstMapping", "fstPedNoise",
                              "fstGain",    "fstChipConfig" };
    // fstControl takes the 3-time-bin PRODUCTION row; the rest have one entry.
    const char *allSrc[5] = { "2021-12-21 17:51:51", "2021-10-25 00:00:00",
                              "2021-10-25 00:00:00", "2021-10-25 00:00:00",
                              "2021-10-25 00:00:00" };

    int nDone = 0, nFail = 0;
    for ( int iTbl = 0; iTbl < 5; iTbl++ ) {
        if ( !sel.Contains( allTbl[iTbl] ) ) continue;
        if ( fstMcLaneOne( allTbl[iTbl], allSrc[iTbl], dstTime, writedb ) ) nDone++;
        else { nFail++; break; }   // stop on the first failure, do not half-write
    }

    std::cout << "\n=== " << ( writedb ? "stored " : "would store " ) << nDone
              << " table(s), " << nFail << " failed ===\n";
    if ( nFail )
        std::cout << "STOPPED at the first failure -- nothing further was"
                     " attempted.\n";
    else if ( !writedb )
        std::cout << "Nothing was written. Re-run with the second argument"
                     " \"writedb\" to store.\n";
    if ( writedb || writemode ) gSystem->Unsetenv("DB_ACCESS_MODE");

    if ( writemode )
        std::cout << "\nWRITEMODE: nothing was stored. If the \"Server Connecting\" line"
                     " above named the write server, re-run with \"writedb\".\n";

    if ( !writedb && !sel.Contains("fstPedNoise") )
        std::cout << "\nNOTE: these two are what simulation READS, but"
                     " StFstDbMaker::InitRun() fetches all five and bails on"
                     " the first miss -- fstPedNoise FIRST. The MC lane keeps"
                     " FATALing until all five exist. Pass \"all\" to cover"
                     " them.\n";
}
