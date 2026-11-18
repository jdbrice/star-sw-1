#ifndef STFTTHITCALIBMAKER_HELPER_H
#define STFTTHITCALIBMAKER_HELPER_H

#include <map>
#include <utility>

// ---------------------------------------------------------------------------
// COLD-START anchor derivation -- NOT the production calibration path.
//
// The production path is: QA plus the calibration macro produce per-run dbcid
// offsets, those go into Calibrations/ftt/fttDataWindowsB, and
// StFttHitCalibMaker::Make() reads the anchor straight from
// StFttDb::getAnchor() for every hit of any run that has an entry. That path
// is per-run, reproducible, and needs no warm-up.
//
// This class is only the fallback for when that entry does not exist yet: a
// brand-new run being looked at before its offsets have been produced, or
// reprocessing from before the DB lane existed. It derives the anchor from the
// data itself, which costs a per-file warm-up -- MIN_BCID_SAMPLES hits per VMM
// before that VMM's time is usable at all -- and on sparse input it never
// converges: on the zero-field physics stream only 4 of 373 VMMs became ready
// in 300 events.
//
// So this is a quick walk-around for a new run and a way to reproduce historical
// results. It is NOT how calibrated FTT time should be obtained in production.
// If you are bringing a run into production, produce its offsets and load them
// into the DB rather than leaning on this.
// ---------------------------------------------------------------------------

// Minimum number of HITS a VMM must have seen before its on-the-fly anchor is trusted.
#define MIN_BCID_SAMPLES 200

class HitCalibHelper {
public:
    HitCalibHelper() : mNBadUuid( 0 ) {
    }

    // Valid uuid range, mirroring the construction in StFttHitCalibMaker::Make():
    //     uuid = vmm + StFttDb::nVMMPerFob * fob
    // with vmm in [0, nVMMPerFob) and StFttDb::fob() ONE-based (its body ends
    // in "+ 1"), so fob is in [1, nFob]. With nVMMPerFob = 4 and nFob = 96 that
    // puts uuid in [4, 387]. A uuid outside it means fob/vmm decoding failed
    // upstream; because fob() returns UChar_t and is cast to UShort_t, a failed
    // decode would otherwise land on a plausible-looking uuid and quietly
    // corrupt a real VMM's histogram instead of being noticed.
    enum { kUuidMin = 4, kUuidMax = 387 };

    // What time() returns when the VMM has no anchor; same sentinel
    // StFttHitCalibMaker writes for a not-ready hit.
    enum { kTimeNotAvailable = -4097 };

    static bool validUuid( UShort_t uuid ){
        return ( uuid >= kUuidMin && uuid <= kUuidMax );
    }

    // FIX (2026-09-14): this used to test dbcidHist[uuid].size() > 200, i.e. the
    // number of DISTINCT dbcid values seen, not the number of hits. A well-timed
    // VMM concentrates its hits on a handful of dbcid values and so could stay
    // "not ready" indefinitely, while a noisy VMM spreading over many values
    // became ready fast -- the criterion rewarded noise. Harmless while production
    // ran with an AcceptAll time cut; decisive once the calibrated cut was on.
    // Measured on zero-field run 23063028 after 300 events: 4 of 373 VMMs ready
    // (horizontal strips 0/128), ~21 distinct values per VMM against ~212 hits.
    // Field-on run 23081049 reached the old threshold in <100 events only because
    // it has 31x more FTT hits per event.
    bool ready( UShort_t uuid ) const {
        std::map< UShort_t, Int_t >::const_iterator it = nSamples.find( uuid );
        return ( it != nSamples.end() && it->second > MIN_BCID_SAMPLES );
    }

    void fill( UShort_t uuid, Short_t dbcid ){
        if ( !validUuid( uuid ) ) { mNBadUuid++; return; }

        // dbcid is a 12-bit counter, so a VMM contributes at most 4096 keys and
        // needs no cap. (The previous cap -- stop adding NEW keys once there were
        // >200 distinct ones -- could freeze a histogram before its real peak had
        // been seen, if noise filled those keys first.)
        const std::pair< UShort_t, Short_t > key( uuid, dbcid );
        std::map< std::pair< UShort_t, Short_t >, Int_t >::iterator it = dbcidHist.find( key );
        if ( it == dbcidHist.end() )
            it = dbcidHist.insert( std::make_pair( key, 0 ) ).first;
        const Int_t c = ++( it->second );

        nSamples[ uuid ]++;

        // Anchor = the most populated dbcid, same definition as before, but
        // maintained incrementally. It used to be a full std::max_element scan of
        // the map on every hit once past threshold, which is O(keys) per hit.
        Int_t& best = anchorCount[ uuid ];
        if ( c > best ) {
            best = c;
            dbcidAnchor[ uuid ] = dbcid;
        }
    }

    Short_t time( UShort_t uuid, Short_t dbcid ) const {
        std::map< UShort_t, Short_t >::const_iterator it = dbcidAnchor.find( uuid );
        if ( it == dbcidAnchor.end() ) return kTimeNotAvailable;

        // dbcid is a 12-bit (4096) circular counter -- a channel whose true
        // anchor sits near the 0/4095 edge would otherwise get hits on the
        // far side of the wrap reported as a difference near +-4096 instead
        // of their true small offset. Wrap to the shortest signed distance.
        Short_t diff = dbcid - it->second;
        if ( diff >  2048 ) diff -= 4096;
        if ( diff < -2048 ) diff += 4096;
        return diff;
    }

    Short_t anchor( UShort_t uuid ) const {
        std::map< UShort_t, Short_t >::const_iterator it = dbcidAnchor.find( uuid );
        if ( it == dbcidAnchor.end() ) return -1;
        return it->second;
    }

    size_t samples( UShort_t uuid ) const {
        std::map< UShort_t, Int_t >::const_iterator it = nSamples.find( uuid );
        if ( it == nSamples.end() ) return 0;
        return (size_t) it->second;
    }

    // Number of DISTINCT dbcid values seen for one VMM -- the only thing the old
    // histFor() was ever used for. histFor() returned the inner map by const
    // reference, its one caller took it by value (so copied the whole histogram
    // per VMM), and it reached the map with dbcidHist[uuid], which INSERTS an
    // empty entry for any uuid merely asked about: writing the calibration file
    // grew the map by one entry per probed uuid. All three go away here.
    size_t distinctDbcids( UShort_t uuid ) const {
        // Full Short_t span, so a dbcid outside the nominal 12-bit range still counts.
        std::map< std::pair< UShort_t, Short_t >, Int_t >::const_iterator lo =
            dbcidHist.lower_bound( std::make_pair( uuid, (Short_t) -32768 ) );
        std::map< std::pair< UShort_t, Short_t >, Int_t >::const_iterator hi =
            dbcidHist.upper_bound( std::make_pair( uuid, (Short_t)  32767 ) );
        size_t n = 0;
        for ( ; lo != hi; ++lo ) ++n;
        return n;
    }

    // Hits dropped because their uuid failed validUuid().
    Int_t badUuids() const { return mNBadUuid; }

    void clear(){
        dbcidHist.clear();
        dbcidAnchor.clear();
        nSamples.clear();
        anchorCount.clear();
        mNBadUuid = 0;
    }

protected:

    // key   - (unique VMM Id, deltaBCID)
    // value - counts
    // Flat, replacing map< UShort_t, map<Short_t,Int_t> >: one node per
    // (VMM,dbcid) pair rather than that plus one inner map object per VMM, and
    // one comparison path on read instead of two nested ones.
    std::map< std::pair< UShort_t, Short_t >, Int_t > dbcidHist;

    // key - unique VMM Id; value - dbcid reference
    std::map< UShort_t, Short_t > dbcidAnchor;

    // key - unique VMM Id; value - total hits seen (what ready() tests)
    std::map< UShort_t, Int_t > nSamples;

    // key - unique VMM Id; value - count in the current anchor bin
    std::map< UShort_t, Int_t > anchorCount;

    Int_t mNBadUuid;

};

#endif
