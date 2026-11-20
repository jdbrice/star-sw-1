/***************************************************************************
 *
 * $Id: StFttClusterMaker.cxx,v 1.4 2019/03/08 18:45:40 fseck Exp $
 *
 * Author: Florian Seck, April 2018
 ***************************************************************************
 *
 * Description: StFttClusterMaker - class to fill the StEvent from DAQ reader:
 * unpack raw data & save StETofHeader & StETofDigis in StETofCollection 
 *
 ***************************************************************************/
#include <vector>
#include <set>
#include <map>
#include <array>
#include <algorithm>    // std::is_sorted
#include <climits>

#include "StEvent.h"
#include "StEnumerations.h"

#include "StFttClusterMaker.h"


#include "StEvent/StFttRawHit.h"
#include "StEvent/StFttCluster.h"
#include "StEvent/StEvent.h"
#include "StEvent/StFttCollection.h"

#include "StFttDbMaker/StFttDb.h"


//_____________________________________________________________
StFttClusterMaker::StFttClusterMaker( const char* name )
: StMaker( name ),
  mEvent( 0 ),          /// pointer to StEvent
  mRunYear( 0 ),        /// year in which the data was taken (switch at 1st Oct)
  mDebug( false ),       /// print out of all full messages for debugging
  mFttDb( nullptr )
{
    LOG_DEBUG << "StFttClusterMaker::ctor"  << endm;
}

//_____________________________________________________________
StFttClusterMaker::~StFttClusterMaker()
{  /* no op */

}

//_____________________________________________________________
Int_t
StFttClusterMaker::Init()
{
    LOG_INFO << "StFttClusterMaker::Init" << endm;

    return kStOk;
}

//_____________________________________________________________
Int_t
StFttClusterMaker::InitRun( Int_t runnumber )
{ 
    mRunYear = ( runnumber + 727000 ) / 1000000 + 1999;

    LOG_INFO << "runnumber: " << runnumber << "  --> year: " << mRunYear << endm;

    return kStOk;
}

// Per-file gating of the STAR logging macros on mDebug, back-ported from PR #9
// (#815). When mDebug==false the whole LOG expression is skipped at the AST level, so
// nothing is streamed or allocated -- the PR reports a ~312 B leak per LOG_INFO call in
// the log4cxx pipeline, which a suppressed log level does not avoid because the message
// is built before the level is tested. Affects only this translation unit. The
// `if (!mDebug) {} else` form stops a dangling else from attaching to a caller's `if`.
// LOG_WARN is deliberately left alone so warnings always come out.
//
// Placed here, after Init/InitRun, rather than at the top of the file as in the PR: the
// two messages above are once per run and are what tells us which year's code path ran,
// so they stay ungated. Everything below is per event or per cluster.
#undef  LOG_INFO
#undef  LOG_DEBUG
#define LOG_INFO  if (!mDebug) {} else LOGGERMESSAGE(Info)
#define LOG_DEBUG if (!mDebug) {} else LOGGERMESSAGE(Debug)

//_____________________________________________________________
Int_t
StFttClusterMaker::FinishRun( Int_t runnumber )
{ 
    return kStOk;
}

//_____________________________________________________________
Int_t
StFttClusterMaker::Finish()
{ 
    return kStOk;
}


//_____________________________________________________________
Int_t
StFttClusterMaker::Make()
{ 
    mEvent = (StEvent*)GetInputDS("StEvent");
    if(mEvent) {
    } else {
        LOG_WARN<<"No StEvent!"<<endm;
        return kStWarn;
    }
    mFttCollection=mEvent->fttCollection();
    if(!mFttCollection) {
        LOG_WARN << "No StFttCollection" << endm;
        return kStOk;
    }

    mFttDb = static_cast<StFttDb*>(GetDataSet("fttDb"));
    assert( mFttDb );

    LOG_DEBUG << "Found " << mFttCollection->rawHits().size() << " Ftt Hits" << endm;
    ApplyHardwareMap();

    

    // InjectTestData();

    // next we need to sort the hits into 1D projections
    // process 1 quadrant (ROB) at a time,
    // process horizontal, vertical or diagonal strips one at a time

    // key == ROB
    std::map< UChar_t, std::vector<StFttRawHit *> > hStripsPerRob; // Horizontal
    std::map< UChar_t, std::vector<StFttRawHit *> > vStripsPerRob; // Vertical
    std::map< UChar_t, std::vector<StFttRawHit *> > dhStripsPerRob; // Diagonal on Horizontal
    std::map< UChar_t, std::vector<StFttRawHit *> > dvStripsPerRob; // Diagonal on Vertical

    size_t nStripsHit = 0;
    for ( StFttRawHit* hit : mFttCollection->rawHits() ) {
        UChar_t rob = mFttDb->rob( hit );
        UChar_t so = mFttDb->orientation( hit );

        // Apply the time cut
        if ( !PassTimeCut( hit ) ) continue;

        if ( kFttHorizontal == so ){
            hStripsPerRob[ rob ].push_back(hit);
            nStripsHit++;
        }
        if ( kFttVertical   == so ){
            vStripsPerRob[ rob ].push_back(hit);
            nStripsHit++;
        }
        if ( kFttDiagonalH   == so ){
            dhStripsPerRob[ rob ].push_back(hit);
            nStripsHit++;
        }
        if ( kFttDiagonalV   == so ){
            dvStripsPerRob[ rob ].push_back(hit);
            nStripsHit++;
        }
    } // loop on hit

    size_t nClusters = 0;
    LOG_DEBUG << "StFttClusterMaker::Make{ nStripsHit = " << nStripsHit << " }" << endm;

    static const std::vector<StFttRawHit*> emptyHits;
    auto getHits = [&]( const std::map<UChar_t, std::vector<StFttRawHit*>>& m, UChar_t key ) -> const std::vector<StFttRawHit*>& {
        auto it = m.find( key );
        return it != m.end() ? it->second : emptyHits;
    };

    if ( nStripsHit > 0 ){ // could make more strict?
        for ( UChar_t iRob = 1; iRob < StFttDb::nRob+1; iRob++ ){

            auto hClusters = FindClusters( getHits( hStripsPerRob, iRob ) );
            // Add them to StEvent
            for ( StFttCluster * clu : hClusters ){
                mFttCollection->addCluster( clu );
                nClusters++;
            }
            auto vClusters = FindClusters( getHits( vStripsPerRob, iRob ) );
            // Add them to StEvent
            for ( StFttCluster * clu : vClusters ){
                mFttCollection->addCluster( clu );
                nClusters++;
            }
            auto hdClusters = FindClusters( getHits( dhStripsPerRob, iRob ) );
            // Add them to StEvent
            for ( StFttCluster * clu : hdClusters ){
                mFttCollection->addCluster( clu );
                nClusters++;
            }
            auto vdClusters = FindClusters( getHits( dvStripsPerRob, iRob ) );
            // Add them to StEvent
            for ( StFttCluster * clu : vdClusters ){
                mFttCollection->addCluster( clu );
                nClusters++;
            }
        } // loop on iRob
    } // nStripsHit
    LOG_DEBUG << "Found " << nClusters << " clusters this event" << endm;

    return kStOk;
} // Make

void StFttClusterMaker::InjectTestData(){
    mFttCollection->rawHits().clear();

    StFttRawHit *hit = new StFttRawHit( 1, 1, 1, 1, 1, 55, 1, 1, 0 );
    hit->setMapping( 1, 1, 1, 23, kFttHorizontal ); // LEFT 2
    mFttCollection->addRawHit( hit );

    hit = new StFttRawHit( 1, 1, 1, 1, 1, 90, 1, 1, 0 );
    hit->setMapping( 1, 1, 1, 24, kFttHorizontal ); // LEFT 1
    mFttCollection->addRawHit( hit );

    hit = new StFttRawHit( 1, 1, 1, 1, 1, 60, 1, 1, 0 );
    hit->setMapping( 1, 1, 1, 27, kFttHorizontal );
    mFttCollection->addRawHit( hit );

    hit = new StFttRawHit( 1, 1, 1, 1, 1, 95, 1, 1, 0 );
    hit->setMapping( 1, 1, 1, 25, kFttHorizontal ); // CENTER
    mFttCollection->addRawHit( hit );

    hit = new StFttRawHit( 1, 1, 1, 1, 1, 93, 1, 1, 0 );
    hit->setMapping( 1, 1, 1, 26, kFttHorizontal );
    mFttCollection->addRawHit( hit );

    hit = new StFttRawHit( 1, 1, 1, 1, 1, 19, 1, 1, 0 );
    hit->setMapping( 1, 1, 1, 28, kFttHorizontal );
    mFttCollection->addRawHit( hit );
} // InjectTestData


/**
 * @brief Checks if a hit passes the time cut.
 *
 * This function checks if a given hit passes the time cut based on 
 * the current time cut mode.
 * - mTimeCutMode = kTimeCutModeAcceptAll: accept all hits
 * - mTimeCutMode = kTimeCutModeDB: use the time cut from the database
 * - mTimeCutMode = kTimeCutModeCalibratedTime: use the calibrated time cut 
 *      set by the user
 * - mTimeCutMode = kTimeCutModeTimebin: use the timebin cut set by the user
 * 
 * if unrecognized time cut mode is set, the function will return true accepting all hits
 *
 * @param hit Pointer to the StFttRawHit object to be checked.
 * @return true if the hit passes the time cut, false otherwise.
 */
bool StFttClusterMaker::PassTimeCut( StFttRawHit * hit ){
    if (mTimeCutMode == kTimeCutModeAcceptAll) 
        return true;
    else if (mTimeCutMode == kTimeCutModeDB ) {
        int timeCutMin = INT_MIN;
        int timeCutMax = INT_MAX;
        int hitTimeMode = (int)kHitCalibratedTime;

        mFttDb->getTimeCut(hit, hitTimeMode, timeCutMin, timeCutMax);
        LOG_DEBUG << TString::Format( "StFttClusterMaker::PassTimeCut - DB gave hit time mode: %d, time cut min: %d, time cut max: %d", hitTimeMode, timeCutMin, timeCutMax ) << endm;
        if (hitTimeMode == kHitCalibratedTime) {
            return (hit->time() >= timeCutMin && hit->time() <= timeCutMax);
        } else if ( hitTimeMode == kHitTimebin ) {
            return (hit->tb() >= timeCutMin && hit->tb() <= timeCutMax);
        } else {
            LOG_WARN << "StFttClusterMaker::PassTimeCut - Unknown hit time mode from database: " << hitTimeMode << endm;
            LOG_WARN << "Accepting all hits" << endm;
            return true;
        }
    } else if (mTimeCutMode == kTimeCutModeCalibratedTime) {
        return (hit->time() >= mTimeCutMin && hit->time() <= mTimeCutMax);
    } else if (mTimeCutMode == kTimeCutModeTimebin) {
        return (hit->tb() >= mTimeCutMin && hit->tb() <= mTimeCutMax);
    } else {
        LOG_WARN << "StFttClusterMaker::PassTimeCut - Unknown time cut mode: " << mTimeCutMode << endm;
        LOG_WARN << "Accepting all hits" << endm;
        return true; // Default return value if no conditions are met
    }
    return true;
} // PassTimeCut


StFttRawHit * StFttClusterMaker::FindMaxAdc( const std::vector<StFttRawHit *>& hits, size_t &pos ){
    auto itMax = std::max_element(hits.begin(),
                             hits.end(),
                             [](const StFttRawHit* a,const StFttRawHit* b) { return a->adc() < b->adc(); });

    pos = (itMax - hits.begin());
    if ( itMax == hits.end() ) return nullptr;
    return *itMax;
}

void StFttClusterMaker::SearchClusterEdges( const std::vector< StFttRawHit * >& hits, 
                                            size_t start, // start index at MaxADC
                                            size_t &left, size_t &right ){
    // set initial values
    left     = start;
    right    = start;

    auto lastHitLeft  = hits[start];
    auto lastHitRight = hits[start];

    bool searchRight = true;
    bool searchLeft = true;

    StFttRawHit *hitLeft = nullptr, *hitRight = nullptr;

    while ( searchRight || searchLeft ){
            LOG_DEBUG << "LEFT: " << left << ", RIGHT: " << right <<  ", start = " << start << ", size=" << hits.size() << endm;
        if ( searchRight ){
            if ( right == hits.size() || right == hits.size() - 1 ){ 
                searchRight = false;
            }
            else {
                
                hitRight = hits[right+1];
                if ( hitRight->adc() > lastHitRight->adc() || hitRight->adc() < GetThresholdFor( hitRight ) ){
                    searchRight = false;
                }
                if ( hitRight->row() != lastHitRight->row() || abs( hitRight->strip() - lastHitRight->strip() ) > 1 ){
                    searchRight = false;
                }

                if ( searchRight ){
                    right ++;
                    lastHitRight = hitRight;
                }
            } // right < size - 1
        } // searchRight

        if ( searchLeft ){
            if ( left == 0 ){
                searchLeft = false;
            } else {
                hitLeft = hits[left-1];
                if ( hitLeft->adc() > lastHitLeft->adc() || hitLeft->adc() < GetThresholdFor( hitLeft ) ){
                    searchLeft = false;
                }
                if ( hitLeft->row() != lastHitLeft->row() || abs( hitLeft->strip() - lastHitLeft->strip() ) > 1 ){
                    searchLeft = false;
                }

                if (searchLeft){
                    left--;
                    lastHitLeft = hitLeft;
                }
            } // left != 0
        } // searchLeft
    } // while searching
} // SearchClusterEdges


void StFttClusterMaker::CalculateClusterInfo( StFttCluster * clu ){

    clu->setNStrips( clu->rawHits().size() );

    // Compute the sumAdc, strip gravity center, and variance.
    //
    // The position weight is accumulated separately from sumAdc: a strip whose
    // centre is missing from the DB map has no position and must stay out of the
    // centroid, but its charge is real and sumAdc has to remain the full cluster
    // charge -- StFttChargeSharingMaker's X-U ratios are built on it. In
    // practice the two sums are equal; no production log has ever shown
    // StFttDb's "Cannot find StripCenter".
    //
    // Accumulated in DOUBLE, and the variance taken in TWO passes rather than
    // one. x is an ABSOLUTE strip centre in quadrant-local mm, up to ~722, so
    // SUM q*x*x and (SUM q*x)^2 / SUM q are two large and nearly equal numbers
    // and the one-pass variance ( m2 - m1*m1/w0 ) / w0 is their difference. In
    // float that difference loses most of its significance: measured on 334k
    // clusters from a Run 22 production MuDst (script/fttClusterSigma.C), a
    // SINGLE-strip cluster, whose variance is exactly zero, came out NEGATIVE
    // 46% of the time and wrong by up to 0.042 mm^2. Subtracting the centroid
    // strip by strip keeps every term small and non-negative, so no
    // cancellation happens and the clamp below becomes belt and braces instead
    // of load-bearing.
    double m0Sum = 0;   // sumAdc, every strip
    double w0Sum = 0;   // weight of the strips that have a position
    double m1Sum = 0;
    int    nNoCenter = 0;

    std::for_each (clu->rawHits().begin(), clu->rawHits().end(), [&](const StFttRawHit *h) {
        m0Sum += h->adc();

        // Strip centre in QUADRANT-local mm, from StFttDb's strip map, put on the
        // raw hit by ApplyHardwareMap() above (so simulated hits get it too).
        //
        // This was the analytic ( strip*3.2 - 1.6 ), which is the STRIP-local
        // coordinate: it places strip 0 at -1.6 mm while the map places it at
        // +15.95 mm. The 17.55 mm between them is the real gap from the
        // quadrant-local origin -- the pentagon corner, which StFttDb's origin
        // sits on to 0.000 mm (script/fttOriginProbe.C) -- out to the first
        // strip's leading edge, and nothing downstream ever added it. Every
        // reconstructed FTT point was short by that much in its precision
        // coordinate, and the sTGC alignment absorbed it as a per-quadrant
        // translation. Diagonal strips carry 26.74 mm instead, which is why this
        // has to be a lookup and not a constant. See StFttDb::stripCenter().
        const double x = h->stripCenter();
        if ( x < 0 ) { nNoCenter++; return; }   // unmapped strip: charge but no position

        w0Sum += h->adc();
        m1Sum += (h->adc() * x);
    });

    if ( nNoCenter > 0 && mDebug ) {
        LOG_WARN << "CalculateClusterInfo: " << nNoCenter << " of " << clu->rawHits().size()
                 << " strips have no centre in the DB map; left out of the centroid" << endm;
    }

    if ( mDebug ) {
        LOG_INFO << "m0Sum = " << m0Sum << endm;
        LOG_INFO << "m1Sum = " << m1Sum << endm;
    }

    // m0Sum = sumAdc
    // m1Sum / w0Sum = gravity center (1st moment)

    clu->setSumAdc( m0Sum );
    if ( w0Sum > 0 ){
        const double xBar = m1Sum / w0Sum;
        clu->setX( xBar );

        // Second pass for the 2nd moment: SUM q*(x-xBar)^2, so every term is
        // small and non-negative and the cancellation described above never
        // happens.
        double s2Sum = 0;
        std::for_each (clu->rawHits().begin(), clu->rawHits().end(), [&](const StFttRawHit *h) {
            const double x = h->stripCenter();
            if ( x < 0 ) return;                // same strips as the first pass
            const double dx = x - xBar;
            s2Sum += h->adc() * dx * dx;
        });
        const double var = s2Sum / w0Sum;

        //AAA fix: for single-strip clusters var==0 (all the charge sits in one
        // strip, so there is nothing for the 2nd moment to measure). A zero
        // sigma gives GenFit infinite weight in the precise direction, forcing
        // the track through the strip centre exactly and causing numerical
        // instability. Clamp to pitch/sqrt(12) = 0.924 mm.
        // x is a strip centre in quadrant-local mm, so units here are mm
        // (pitch = 3.2 mm). The 17.55 mm frame fix above is a constant added to
        // every x in the cluster, so it leaves this variance unchanged.
        //
        // NOTE this sigma is the cluster's CHARGE WIDTH, not the uncertainty on
        // its centroid, and StFttClusterPointMaker uses it as the latter. See
        // script/fttClusterSigma.C: the two differ by an order of magnitude and
        // which number belongs in the covariance is a separate, open question.
        const double kSigmaMin = 3.2 / sqrt(12.0); // 0.924 mm = pitch/sqrt12
        clu->setSigma( std::max( sqrt( std::max( var, 0.0 ) ), kSigmaMin ) );
    } else {
        clu->setX( -999 );
        clu->setSigma( -999 );
    }
}



std::vector<StFttCluster*> StFttClusterMaker::FindClusters( std::vector< StFttRawHit * > hits ){
    std::vector<StFttCluster*> clusters;

    /* early data (i.e. cosmic data pre dec 10 2021)
     * had duplicates where the hits are identical except 
     * a different tb. Tonko fixed at some point
     * So this could be wrapped in a run range block, but
     * does no harm.
     */
    const bool dedup = false;
    if ( dedup ){
        auto cmp = [](StFttRawHit* a, StFttRawHit* b) { 
            
            return  a->plane() < b->plane() ||
                    a->quadrant() < b->quadrant() ||
                    a->row() < b->row() ||
                    a->strip() < b->strip() ||
                    a->orientation() < b->orientation(); 
        };
    
        // NOTE according to SO this is faster than using ctor
        set<StFttRawHit*, decltype(cmp)> s(cmp);
        unsigned size = hits.size();
        for( auto h : hits ) s.insert( h );
        hits.assign( s.begin(), s.end() );
    }

    // Sort the hits by row and strip
    sort(hits.begin(), hits.end(), [](const StFttRawHit * a, const StFttRawHit * b) -> bool { 
            size_t indexA = a->orientation() + StFttDb::nStripOrientations * ( a->strip() + a->row() * StFttDb::maxStripPerRow);
            size_t indexB = b->orientation() + StFttDb::nStripOrientations * ( b->strip() + b->row() * StFttDb::maxStripPerRow);
            return indexA < indexB; 
        });

    if ( mDebug ) {
        LOG_INFO << "We have " << hits.size() << " hits after removing duplicates" << endm;
    }


    // Get the max ADC hit in this projection
    size_t anchor  = hits.size()+1;
    auto maxAdcHit = FindMaxAdc( hits, anchor );

    // Loop as long as there is at least 1 hit left
    while ( maxAdcHit ){
        StFttCluster * clu = new StFttCluster();

        if ( Debug() ){
            LOG_DEBUG << "CLUSTER FIND START WITH HITS:" << endm;
            size_t i = 0;
            for ( auto *h : hits ){
                LOG_DEBUG << "[" << i << "]" << *h;
                i++;
            }
        }

        // Set cluster "location" from max ADC hit
        clu->setPlane       ( maxAdcHit->plane       ( ) );
        clu->setQuadrant    ( maxAdcHit->quadrant    ( ) );
        clu->setRow         ( maxAdcHit->row         ( ) );
        clu->setOrientation ( maxAdcHit->orientation ( ) );
        // Fix (2026-07-17): this was the only max-ADC-hit field never copied onto the
        // cluster, so StFttCluster::maxStripLength() stayed at its -999 default forever.
        // That -999 flows into StFttClusterPointMaker's row-position formula
        // (YX_StripGroupEdge[row] + maxStripLength()/2), producing a huge negative local
        // value that -- combined with the per-quadrant sign flips -- swaps which end of
        // each row lands near vs. far from y=0. See fttgeom/index.html for the
        // derivation (this single line explains the top/bottom+north/south swap and the
        // bowtie shape both).
        clu->setMaxStripLength( maxAdcHit->stripLength( ) );
        // Fix (2026-07-18): same bug shape as maxStripLength above -- setMaxStripCenter
        // was also never called, so StFttCluster::maxStripCenter() stayed at its -999
        // default forever. StFttClusterPointMaker used a row-averaged fallback
        // (YX_StripGroupEdge[row]+maxStripLength/2) for the off-axis coordinate instead,
        // which collapses ~92% of same-row hits (identical maxStripLength) to one
        // constant position, discarding real per-strip resolution.
        //
        // Correction (2026-10-24): that comment claimed stripCenter() "comes from the
        // same scMapXY table already used for the precision coordinate via cluster
        // x()/y()". It did not -- x() used the bare analytic form and was 17.55 mm
        // away from this value. As of the frame fix in CalculateClusterInfo() the
        // claim is finally true. Note it also makes x() and maxStripCenter() nearly
        // EQUAL, so StFttClusterPointMaker's point x,y now sit on y=x rather than
        // y=x+17.55: still the same 45 degree line, because the off-axis coordinate
        // is a placeholder either way. See project_ftt_hitxy_placeholder -- a
        // precision coordinate is the wrong KIND of quantity for the along-strip
        // slot, which should be the row band's centre; that is a separate fix.
        clu->setMaxStripCenter( maxAdcHit->stripCenter( ) );

        // Now find the cluster edges
        size_t left = anchor, right = anchor;
        SearchClusterEdges( hits, anchor, left, right);
        
        LOG_DEBUG << "Cluster points ( " << left << ", " << anchor << ", " << right << " )" << endm;
        
        
        // OK now add these hits to the cluster
        for ( size_t i = left; i < right + 1; i++ ){
            clu->addRawHit( hits[i] );
        }

        // Take ownership before calling CalculateClusterInfo so clu is not leaked on throw
        clusters.push_back( clu );

        // Compute cluster information from the added hits
        CalculateClusterInfo( clu );

        if (mDebug){
            LOG_INFO << *clu << endm;;
        }

        // Now erase all hits from this cluster so that we can move on to find the next one
        hits.erase( hits.begin() + left, hits.begin() + right + 1 );
        maxAdcHit = FindMaxAdc( hits, anchor );
    } // while maxAdcHit
    return clusters;
}



void StFttClusterMaker::ApplyHardwareMap(){
    for ( StFttRawHit* rawHit : mFttCollection->rawHits() ) {
        mFttDb->hardwareMap( rawHit );
    }

}

