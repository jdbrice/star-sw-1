#include "StFstDbMaker/StFstDbMaker.h"
#include "StFstDbMaker/StFstDb.h"
#include "St_base/StMessMgr.h"
#include "St_db_Maker/St_db_Maker.h"

#include "tables/St_Survey_Table.h"
#include "tables/St_fstPedNoise_Table.h"
#include "tables/St_fstGain_Table.h"
#include "tables/St_fstMapping_Table.h"
#include "tables/St_fstControl_Table.h"
#include "tables/St_fstChipConfig_Table.h"

ClassImp(StFstDbMaker)


/**
 * \author Yaping Wang
 * \date Oct. 2021
 */
StFstDbMaker::StFstDbMaker(const char *name) : StMaker(name), mFstDb(new StFstDb()), mReady(kStErr)
{
}


Int_t StFstDbMaker::Init()
{
   ToWhiteConst("fst_db", mFstDb);

   return kStOk;
}


Int_t StFstDbMaker::InitRun(Int_t runNumber)
{
   mReady = kStFatal;

   LOG_DEBUG << "StFstDbMaker::InitRun() - Access data from database" << endm;

   // Get FST positionment relative to TPC
   St_Survey *st_fstOnTpc = (St_Survey *) GetDataBase("Geometry/fst/fstOnTpc");

   if (!st_fstOnTpc) {
      LOG_ERROR << "No relevant entry found in 'Geometry/fst/fstOnTpc' table."
         " StFstDb object will not be created" << endm;
      return kStErr;
   }
   st_fstOnTpc->Print(0,1);

   // Get half of the support structure (HSS) positionments relative to FST
   St_Survey *st_fstHssOnFst = (St_Survey *) GetDataBase("Geometry/fst/hssOnFst");

   if (!st_fstHssOnFst) {
      LOG_ERROR << "No relevant entry found in 'Geometry/fst/hssOnFst' table."
         " StFstDb object will not be created" << endm;
      return kStErr;
   }
   st_fstHssOnFst->Print(0,1);

   // Get wedge positionments relative to HSS
   St_Survey *st_fstWedgeOnHss = (St_Survey *) GetDataBase("Geometry/fst/fstWedgeOnHss");

   if (!st_fstWedgeOnHss) {
      LOG_ERROR << "No relevant entry found in 'Geometry/fst/fstWedgeOnHss' table."
         " StFstDb object will not be created" << endm;
      return kStErr;
   }
   st_fstWedgeOnHss->Print(0,1);

   // Get sensor positionments relative to wedge
   St_Survey *st_fstSensorOnWedge = (St_Survey *) GetDataBase("Geometry/fst/fstSensorOnWedge");

   if (!st_fstSensorOnWedge) {
      LOG_ERROR << "No relevant entry found in 'Geometry/fst/fstSensorOnWedge' table."
         " StFstDb object will not be created" << endm;
      return kStErr;
   }
   st_fstSensorOnWedge->Print(0,1);

   Survey_st *tables[4] = {st_fstOnTpc->GetTable(), st_fstHssOnFst->GetTable(),
                           st_fstWedgeOnHss->GetTable(), st_fstSensorOnWedge->GetTable()
                          };
   // hssOnFst is one row per half and fstWedgeOnHss one per wedge, so the row
   // counts go with the tables -- StFstDb indexes them instead of taking row 0.
   // GetNRows() returns Long_t; these counts are 1..36, so narrow explicitly
   const int nRows[4] = {(int) st_fstOnTpc->GetNRows(),      (int) st_fstHssOnFst->GetNRows(),
                         (int) st_fstWedgeOnHss->GetNRows(), (int) st_fstSensorOnWedge->GetNRows()
                        };
   mFstDb->setGeoHMatrices(tables, nRows);

   // ---------------------------------------------------------------------
   // THREE OF THESE TABLES ARE OPTIONAL, AND THAT IS NOT A RELAXATION OF THE
   // CHECK -- IT MOVES IT TO THE MAKER THAT USES THEM.
   //
   // fstPedNoise, fstGain and fstChipConfig are read by StFstRawHitMaker and by
   // nothing else: they describe how to turn real DAQ ADC into raw hits.
   // StFstSlowSimMaker writes the StFstCollection directly and never sees them,
   // and fstRawHit is not in a simulation chain at all. fstChipConfig has no
   // other consumer anywhere in the tree.
   //
   // Requiring them here made StFstDbMaker fatal on any timestamp where they are
   // absent, which includes EVERY MC timestamp: all five Calibrations/fst tables
   // begin at 2021-10-25, while Gene's rule puts the Run-22 ideal/MC slot at
   // 2021-10-10 and Geometry/fst fills it. So a job on the MC lane died with
   //
   //     StFstDbMaker:INFO  - *** StFstDbMaker::Make() == StFATAL(4) ***
   //
   // over pedestals it was never going to apply -- and, because Make() just
   // returns mReady, the event loop stopped while the process still exited 0.
   // The same applied to the survey (-15) and alignment (-16) lanes, which is
   // also why build_geom.C could not build a cache on its own sdt20211016.
   //
   // Nothing is silently weakened. StFstDb initialises all three pointers to
   // NULL in its constructor, and StFstRawHitMaker::InitRun() already null-
   // checks each one and returns kStErr (kStWarn for gain), so a REAL-DATA job
   // that genuinely needs them still fails, at the maker that knows it needs
   // them and can say so. StFstDbMaker is not the right place to decide that a
   // chain which never reads a table cannot run.
   //
   // fstControl and fstMapping stay REQUIRED: StFstSlowSimMaker reads both
   // (kFstDefaultTimeBin / kFstCurrentTimeBinNum, and mapping[elecId] -> geoId),
   // so a simulation chain without them is wrong rather than merely incomplete.
   // ---------------------------------------------------------------------

   // Now access FST pedestal and noise tables -- OPTIONAL, see above.
   St_fstPedNoise *mPedNoise = (St_fstPedNoise *) GetDataBase("Calibrations/fst/fstPedNoise");

   if (!mPedNoise) {
      LOG_WARN << "No relevant entry found in 'Calibrations/fst/fstPedNoise' table."
         " Leaving it unset: it is read only by StFstRawHitMaker, which checks"
         " for it and will report if this chain needs it." << endm;
   }
   else {
      mFstDb->setPedNoise(mPedNoise->GetTable());
      if(Debug()) mPedNoise->Print(0,1);
   }

   // Access FST gain table -- OPTIONAL, see above.
   St_fstGain *mGain = (St_fstGain *) GetDataBase("Calibrations/fst/fstGain");

   if (!mGain) {
      LOG_WARN << "No relevant entry found in 'Calibrations/fst/fstGain' table."
         " Leaving it unset: it is read only by StFstRawHitMaker, which checks"
         " for it and will report if this chain needs it." << endm;
   }
   else {
      mFstDb->setGain(mGain->GetTable());
      if(Debug()) mGain->Print(0,1);
   }

   St_fstMapping *mMapping = (St_fstMapping *) GetDataBase("Calibrations/fst/fstMapping");

   if (!mMapping) {
      LOG_ERROR << "No relevant entry found in 'Calibrations/fst/fstMapping' table."
         " StFstDb object will not be created" << endm;
      return kStErr;
   }

   mFstDb->setMapping(mMapping->GetTable());
   if(Debug()) mMapping->Print(0,1);

   // Access FST control table
   St_fstControl *mControl = (St_fstControl *) GetDataBase("Calibrations/fst/fstControl");

   if (!mControl) {
      LOG_ERROR << "No relevant entry found in 'Calibrations/fst/fstControl' table."
         " StFstDb object will not be created" << endm;
      return kStErr;
   }

   mFstDb->setControl(mControl->GetTable());
   if(Debug()) mControl->Print(0,1);

   // Access FST chip status table -- OPTIONAL, see above.
   St_fstChipConfig *mChipConfig = (St_fstChipConfig *) GetDataBase("Calibrations/fst/fstChipConfig");

   if (!mChipConfig) {
      LOG_WARN << "No relevant entry found in 'Calibrations/fst/fstChipConfig' table."
         " Leaving it unset: it is read only by StFstRawHitMaker, which checks"
         " for it and will report if this chain needs it." << endm;
   }
   else {
      mFstDb->setChipStatus(mChipConfig->GetTable());
      if(Debug()) mChipConfig->Print(0,1);
   }
                                    
   if ( GetDebug() >= 2)
      mFstDb->Print();

   mReady = kStOK;

   return kStOK;
}


Int_t StFstDbMaker::Make()
{
   return mReady;
}
