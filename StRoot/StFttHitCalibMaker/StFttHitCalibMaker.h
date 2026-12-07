#ifndef STAR_StFttHitCalibMaker_H
#define STAR_StFttHitCalibMaker_H


/***************************************************************************                                          
 *                                                                                                                    
 * $Id: StFttHitCalibMaker.h,v 0.1 2017/02/21 17:50:32 tlusty Exp $                                                    
 * StFttHitCalibMaker - class to fille the StEvent from DAQ reader                                                        
 *--------------------------------------------------------------------------                                          
 *                                                                                                                    
 ***************************************************************************/
#include "StMaker.h"

// ROOT
#include "TH1.h"
#include "TH2.h"
#include "TH2Poly.h"
#include "TTree.h"
#include "TCanvas.h"
#include "TString.h"

// STL
#include <vector>

#include "HitCalibHelper.h"

class StEvent;
class StFttCollection;
class StFttRawHit;
class StFttDb;

class StFttHitCalibMaker: public StMaker
{
private:

public:

/// Default constructor                                                                                          
    StFttHitCalibMaker(const char *name="fttHitCalib");
    ~StFttHitCalibMaker();
 
    Int_t  Init();
    Int_t  InitRun(Int_t);
    Int_t  FinishRun(Int_t);
    Int_t  Finish();
    Int_t  Make();

    void WriteCalibrationToPlainText();

    enum CalibMode {
        Live = 0,
        Production = 1,
        Calibration = 2
    };

    // StMaker::SetMode(Int_t) stays visible. Declaring any SetMode in this
    // class hides it, which is the -Woverloaded-virtual warning this header
    // used to carry, and CI builds -Werror.
    using StMaker::SetMode;

    // SetCalibMode, not SetMode: StMaker already declares virtual
    // SetMode(Int_t), so a SetMode(CalibMode) here hid it and
    //
    //     fttHitCalib->SetMode( 2 );        // reads as "Calibration"
    //
    // compiled, set StMaker's mode, and left the calibration mode at its
    // default with nothing warning about it. A distinct name ends that.
    void SetCalibMode( StFttHitCalibMaker::CalibMode  mode ){
        mCalibMode = mode;
    }

    // The old spelling, kept and forwarded so nothing that already calls it
    // breaks -- including interpreted macros, which cannot be given a deleted
    // overload. An enum argument lands here and does the right thing; an int
    // still goes to StMaker::SetMode, exactly as it did before.
    void SetMode( StFttHitCalibMaker::CalibMode  mode ){ SetCalibMode( mode ); }

    StEvent*             mEvent;
    StFttCollection*     mFttCollection;
    StFttDb*             mFttDb;
    HitCalibHelper*      mHelper;
    StFttHitCalibMaker::CalibMode            mCalibMode;

    bool mDebug = false;

    // per-run bookkeeping of how each hit's time was obtained (logged in FinishRun)
    Long64_t mNHitsDbAnchor = 0;
    Long64_t mNHitsOnTheFly = 0;
    Long64_t mNHitsNotReady = 0;
    bool     mBookkeepingPrinted = false;
    void     printTimeBookkeeping( const char *where );

    ClassDef(StFttHitCalibMaker, 1)

};

#endif