/***************************************************************************
 * StFttDb.cxx
 * jdb & Zhen Feb, 2022
 ***************************************************************************
 * Description: This interface between FTT and the STAR database
 ***************************************************************************/

#include "StFttDb.h"
#include "StMaker.h"
#include "StMessMgr.h"
#include "StEvent/StFttRawHit.h"
#include "StEvent/StFttCluster.h"
#include "StEvent/StFttPoint.h"
#include <math.h>
#include <fstream>
#include <time.h>
#include "TMath.h"
#include "TString.h"

#include "tables/St_fttHardwareMap_Table.h"
#include "tables/St_fttDataWindowsB_Table.h"
#include "tables/St_Survey_Table.h"


ClassImp(StFttDb)


TString StFttDb::Direction_name[] = {"kFttHorizontal","kFttVertical","kFttDiagonalH","kFttDiagonalV","kFttUnknownOrientation"};

double StFttDb::stripPitch = 3.2; // mm
double StFttDb::gapPitch = 0.5; // mm
double StFttDb::stripWidth = 2.7; // mm
double StFttDb::rowLength = 180; // mm
double StFttDb::lowerQuadOffsetX = 101.6; // mm
// double StFttDb::idealPlaneZLocations[] = { 281.082,304.062,325.058,348.068 };//ideal position
double StFttDb::idealPlaneZLocations[] = { 312.342,329.953,347.637,365.422 };//suvery data, cm or mm? now just use quad A's data
// cm, from StgmGeo1.xml: PENT_hcdz/2 + PENT_dz + PENT_gdz/2, with PENT_dz =
// 0.1593, PENT_gdz = 2*PENT_dz and PENT_hcdz = PENT_dz/0.3. The two gas foils
// sit at -+this about the pentagon centre. See StFttDb.h.
double StFttDb::foilZOffset = 0.5841;
double StFttDb::LocalStripZLocations[] = { 1.1    ,1.53   ,2.18   ,2.61    };// from yingying's measurement, cm ,
double StFttDb::idealPlaneZLocations_QuadA[] = {312.342,329.953,347.637,365.422};//cm
double StFttDb::idealPlaneZLocations_QuadB[] = {312.165,330.094,347.543,365.409};//cm
double StFttDb::idealPlaneZLocations_QuadC[] = {312.317,329.723,347.346,365.311};//cm
double StFttDb::idealPlaneZLocations_QuadD[] = {312.098,329.731,347.444,365.455};//cm
 
double StFttDb::HVStripShift = 15.95;//mm
double StFttDb::DiagStripShift = 19.42;//mm
double StFttDb::FirstStripEdge[] = {14.6, 19.42};
vector<string> StFttDb::orientationLabels = { "Horizontal", "Vertical", "DiagonalH", "DiagonalV", "Unknown" };
// Quadrant origins for the fallback, in the STRIP-MAP frame.
//
// These are the hardcoded offsets used when the DB geometry is switched off or
// Geometry/ftt/pentOnStation is missing, and they are consumed as
// (local*s + d)/10 -- see getGloablOffset_ClusterPoint(). Moving the cluster
// centroid onto the strip map (this PR) raises every local precision coordinate
// by a constant 17.5500 mm, so each origin drops by 17.55*s to leave the global
// position where it was, with s the quadrant's reflection: A(+,+) B(+,-)
// C(-,-) D(-,+). Previous values, in the analytic (strip-0.5)*stripPitch frame,
// are in this commit's message.
//
// This is the same correction, to the digit, that the DB tables already carry:
// Geometry_ftt.pentOnStation went from 20211015.000003 to .000004 by exactly
// -1.755*s cm in t0/t1 on all 16 rows. Leaving it out is what would have made
// the fallback 17.55 mm inconsistent with both the DB path and the hits.
//
// XY and diagonal strips need DIFFERENT offsets (17.5500 vs 26.7400 mm) and one
// origin cannot carry both. It takes the XY value, as the DB tables do:
// diagonal points are dropped before tracking by StFwdHitLoader's
// equal-covariance test, so only the XY number ever reaches a fit.
double StFttDb::X_shift_QuadA[] = {-9.46, -9.21, -10.93, -10.01};//mm
double StFttDb::X_shift_QuadB[] = {95.19, 94.59, 95.75, 95.94};//mm
double StFttDb::X_shift_QuadC[] = {-89.96, -90.67, -92.32, -91.36};//mm
double StFttDb::X_shift_QuadD[] = {13.86, 12.59, 13.19, 13.80};//mm
double StFttDb::Y_shift_QuadA[] = {77.79, 76.78, 78.48, 77.46};//mm
double StFttDb::Y_shift_QuadB[] = {101.79, 100.92, 101.16, 101.36};//mm
double StFttDb::Y_shift_QuadC[] = {101.15, 100.97, 101.92, 100.36};//mm
double StFttDb::Y_shift_QuadD[] = {78.15, 76.85, 78.00, 76.61};//mm
double StFttDb::YX_StripGroupEdge[] = {11.49, 172.29, 360.09};//mm 
double StFttDb::D_StripGroupEdge[] = {11.49};//mm 
double StFttDb::X_StripGroupEdge[] = {14.60, 172.29, 216.89, 315.4, 360.09, 410.9, 504.2, 548.7};//mm 
double StFttDb::Y_StripGroupEdge[] = {14.60, 172.29, 216.89, 315.4, 360.09, 410.9, 504.2, 548.7};//mm 


StFttDb::StFttDb(const char *name) : TDataSet(name) {
    // Strip centers, edges and lengths: compiled-in constants, always needed.
    initStripGeometry();
    // Per-quadrant offsets: the original hardcoded numbers are the starting point
    // and the placeholder. loadGeometryFromDb() overwrites them from the survey
    // tables unless setUseDbGeometry(false) was called.
    resetGeometryToHardcoded();
};

StFttDb::~StFttDb() {}

int StFttDb::Init(){

  return kStOK;
}

void StFttDb::setDbAccess(int v) {mDbAccess =  v;}
void StFttDb::setRun(int run) {mRun = run;}

int StFttDb::InitRun(int runNumber) {
    mRun=runNumber;
    return kStOK;
}


size_t StFttDb::uuid( StFttRawHit * h, bool includeStrip ) {
    // this UUID is not really universally unique
    // it is unique up to the hardware location 
    // at the give precision
    // NOT including strip level is useful for cluster 
    // calculations that combine all strips from given 
    // plane, quad, row, orientation

    
    size_t _uuid = (size_t)h->orientation() + (nStripOrientations) * ( h->row() + nRowsPerQuad * ( h->quadrant() + nQuadPerPlane * h->plane() ) );
    
    if ( includeStrip ){
        _uuid = (size_t) h->strip() * maxStripPerRow *( h->orientation() + (nStripOrientations) * ( h->row() + nRowsPerQuad * ( h->quadrant() + nQuadPerPlane * h->plane() ) ) );
    } 

    return _uuid;
}

size_t StFttDb::uuid( StFttCluster * c ) {
    // this UUID is not really universally unique
    // it is unique up to the hardware location

    size_t _uuid = (size_t)c->orientation() + (nStripOrientations) * ( c->row() + nRowsPerQuad * ( c->quadrant() + nQuadPerPlane * c->plane() ) );
    return _uuid;
}

size_t StFttDb::vmmId( StFttRawHit * h ) {
    // Calculate VMM hardware ID based on electronic readout structure
    // VMM_ID = vmm + nVMMPerFob * (feb + nFobPerQuad * (quadrant + nQuadPerPlane * plane))
    // Where: plane [0-3], quadrant [0-3], feb [0-5], vmm [0-3]
    // Valid range: 0-383 (total of 384 VMMs)

    u_char iPlane = h->sector() - 1;     // sector is 1-based
    u_char iQuad  = h->rdo() - 1;        // rdo is 1-based
    u_char iFeb   = h->feb();            // feb is 0-based
    u_char iVmm   = h->vmm();            // vmm is 0-based

    size_t vmm_id = iVmm + nVMMPerFob * ( iFeb + nFobPerQuad * ( iQuad + nQuadPerPlane * iPlane ) );

    return vmm_id;
}


void StFttDb::getTimeCut( StFttRawHit * hit, int &mode, int &l, int &h ){
        mode = mTimeCutMode;
        l = mTimeCutLow;
        h = mTimeCutHigh;
        if (mUserDefinedTimeCut)
            return;

        // load calibrated data windows from DB
        // NOTE: dwMap is indexed by VMM hardware ID, not geometric UUID
        size_t hit_vmmid = vmmId( hit );

        // Validate VMM ID is in expected range
        if ( hit_vmmid >= nVMM ) {
            LOG_WARN << "StFttDb::getTimeCut - VMM ID out of range: " << hit_vmmid
                     << " (max=" << (nVMM-1) << ")" << endm;
            LOG_WARN << "  Hit: plane=" << (int)plane(hit)
                     << " quad=" << (int)quadrant(hit)
                     << " feb=" << (int)hit->feb()
                     << " vmm=" << (int)hit->vmm() << endm;
            return;
        }

        if ( dwMap.count( hit_vmmid ) ){
            mode = dwMap[ hit_vmmid ].mode;
            l = dwMap[ hit_vmmid ].min;
            h = dwMap[ hit_vmmid ].max;
        } else if ( !mDwFallbackWarned ) {
            LOG_WARN << "StFttDb::getTimeCut - no data-window entry for VMM " << hit_vmmid
                     << (dwMap.empty() ? " (no fttDataWindowsB loaded at all)" : "")
                     << "; using default mode " << (int)mode << " window [" << l << ", " << h
                     << "]. Warned once; other VMMs may also fall back." << endm;
            mDwFallbackWarned = true;
        }

    }


uint16_t StFttDb::packKey( int feb, int vmm, int ch ) const{
    // feb = [1 - 6] = 3 bits
    // vmm = [1 - 4] = 3 bits
    // ch  = [1 - 64] = 7 bits
    return feb + (vmm << 3) + (ch << 6);
}
void StFttDb::unpackKey( int key, int &feb, int &vmm, int &ch ) const{
    feb = key & 0b111;
    vmm = (key >> 3) & 0b111;
    ch  = (key >> 6) & 0b1111111;
    return;
}
uint16_t StFttDb::packVal( int row, int strip ) const{
    // row = [1 - 4] = 3 bits
    // strip = [1 - 152] = 8 bits
    return row + ( strip << 3 );
}
void StFttDb::unpackVal( int val, int &row, int &strip ) const{
    row = val & 0b111; // 3 bits
    strip = (val >> 3) & 0b11111111; // 8 bit
    return;
}

void StFttDb::loadDataWindowsFromDb( St_fttDataWindowsB * dataset ) {
    if (dataset) {
        Int_t rows = dataset->GetNRows();

        if ( !rows ) return;

        dwMap.clear();
        mDwStampRun = -1;
        mDwAnchorsValid = false;

        fttDataWindowsB_st *table = dataset->GetTable();
        const int nEntries = sizeof(table[0].uuid) / sizeof(table[0].uuid[0]);
        for (Int_t i = 0; i < rows; i++) {
            for ( int j = 0; j < nEntries; j++ ) {
                // Run stamp (see StFttDb.h): not a VMM, never goes into dwMap.
                if ( table[i].uuid[j] == -1 ) {
                    mDwStampRun = table[i].min[j] * 10000 + table[i].max[j];
                    continue;
                }
                if ( table[i].uuid[j] < 0 ) continue;
                // printf( "[feb=%d, vmm=%d, ch=%d] ==> [row=%d, strip%d]\n", table[i].feb[j], table[i].vmm[j], table[i].vmm_ch[j], table[i].row[j], table[i].strip[j] );


                // uint16_t key = packKey( table[i].feb[j], table[i].vmm[j], table[i].vmm_ch[j] );
                // uint16_t val = packVal( table[i].row[j], table[i].strip[j] );
                // mMap[ key ] = val;
                // rMap[ val ] = key;
                FttDataWindow fdw;
                fdw.uuid   = table[i].uuid[j];
                fdw.mode   = table[i].mode[j];
                fdw.min    = table[i].min[j];
                fdw.max    = table[i].max[j];
                fdw.anchor = table[i].anchor[j];
                dwMap[ fdw.uuid ] = fdw;

                // std::cout << (int)table[i].feb[j] << std::endl;
            }
            // sample output of first member variable
        }
    } else {
        LOG_ERROR << "dataset does not contain requested table" << endm;
    }
}

// Reads fttDataWindow.<run>.txt as written by script/fttDataWindow.C: '#' lines are
// comments (the "# run N" header supplies the run stamp); data lines start with
// "uuid mode min max anchor" and any further QA columns are ignored. Same content
// and conventions as the DB table, so the same run-stamp check applies.
void StFttDb::loadDataWindowsFromFile( std::string fn ) {
    std::ifstream inf( fn.c_str() );
    if ( !inf.good() ) {
        LOG_ERROR << "StFttDb::loadDataWindowsFromFile - cannot open " << fn << endm;
        return;
    }
    dwMap.clear();
    mDwStampRun = -1;
    mDwAnchorsValid = false;

    std::string line;
    int nRead = 0;
    while ( std::getline( inf, line ) ) {
        if ( line.empty() ) continue;
        if ( line[0] == '#' ) {
            int r = 0;
            if ( sscanf( line.c_str(), "# run %d", &r ) == 1 ) mDwStampRun = r;
            continue;
        }
        int u, m, lo, hi, an;
        if ( sscanf( line.c_str(), "%d %d %d %d %d", &u, &m, &lo, &hi, &an ) != 5 ) continue;
        if ( u < 0 || u >= (int)nVMM ) continue;
        FttDataWindow fdw;
        fdw.uuid   = u;
        fdw.mode   = m;
        fdw.min    = lo;
        fdw.max    = hi;
        fdw.anchor = an;
        dwMap[ fdw.uuid ] = fdw;
        nRead++;
    }
    LOG_INFO << "StFttDb::loadDataWindowsFromFile - " << nRead << " VMM entries from " << fn
             << ", run stamp " << mDwStampRun << endm;
}

bool StFttDb::getAnchor( StFttRawHit * hit, Short_t &anchor ) {
    if ( !mDwAnchorsValid ) return false;
    size_t id = vmmId( hit );
    if ( id >= nVMM ) return false;
    std::map< uint16_t, FttDataWindow >::const_iterator it = dwMap.find( (uint16_t)id );
    if ( it == dwMap.end() ) return false;
    if ( it->second.anchor < 0 ) return false;
    anchor = it->second.anchor;
    return true;
}


void StFttDb::loadHardwareMapFromDb( St_fttHardwareMap * dataset ) {
    if (dataset) {
        Int_t rows = dataset->GetNRows();
        if (rows > 1) {
            std::cout << "INFO: found INDEXED table with " << rows << " rows" << std::endl;
        }

        mMap.clear();
        rMap.clear();

        fttHardwareMap_st *table = dataset->GetTable();
        const int nEntries = sizeof(table[0].feb) / sizeof(table[0].feb[0]);
        for (Int_t i = 0; i < rows; i++) {
            for ( int j = 0; j < nEntries; j++ ) {
                uint16_t key = packKey( table[i].feb[j], table[i].vmm[j], table[i].vmm_ch[j] );
                uint16_t val = packVal( table[i].row[j], table[i].strip[j] );
                mMap[ key ] = val;
                rMap[ val ].push_back( key ); // a given (row,strip) has one channel per orientation -- keep all of them
            }
            // sample output of first member variable
        }
    } else {
        std::cout << "ERROR: dataset does not contain requested table" << std::endl;
    }
}


void StFttDb::loadHardwareMapFromFile( std::string fn ){
    std::ifstream inf;
    inf.open( fn.c_str() );

    // Both maps, and before the early return: the file-not-found path used to
    // empty mMap and leave rMap holding the previous load, so a failed reload
    // left the forward and reverse maps disagreeing with each other.
    mMap.clear();
    rMap.clear();
    if ( !inf ) {
        LOG_WARN << "sTGC Hardware map file not found" << endm;
        return;
    }

    string hs0, hs1, hs2, hs3, hs4;
    // HEADER:
    // Row_num    FEB_num    VMM_num    VMM_ch         strip_ch
    inf >> hs0 >> hs1 >> hs2 >> hs3 >> hs4;
    
    if ( mDebug ){
        printf( "Map Header: %s, %s, %s, %s, %s", hs0.c_str(), hs1.c_str(), hs2.c_str(), hs3.c_str(), hs4.c_str() );
        puts("");
    }
    
    uint16_t row, feb, vmm, ch, strip;
    while( inf >> row >> feb >> vmm >> ch >> strip ){
        // pack the key (feb, vmm, ch)
        uint16_t key = packKey( feb, vmm, ch );
        uint16_t val = packVal( row, strip );
        mMap[ key ] = val;
        rMap[ val ].push_back( key ); // a given (row,strip) has one channel per orientation -- keep all of them
        if ( mDebug ){
            printf( "key=%d", key );
            printf( "in=(feb=%d, vmm=%d, ch=%d)\n", feb, vmm, ch );
            int ufeb, uvmm, uch;
            unpackKey( key, ufeb, uvmm, uch );
            printf( "key=(feb=%d, vmm=%d, ch=%d)\n", ufeb, uvmm, uch ); puts("");
            assert( feb == ufeb && vmm == uvmm && ch == uch );
            int urow, ustrip;
            printf( "val=%d", val );
            unpackVal( val, urow, ustrip );
            assert( row == urow && strip == ustrip );
            printf( "(row=%d, strip=%d)\n", row, strip );
        }
    }
    inf.close();
    LOG_INFO << "sTGC Hardware map loaded from File: " << fn << endm;
}

// FTT detector hardware was retired in the static configuration captured below.
// Strip center, edge, and length tables previously lived in Row*.txt /
// Row*_StripLength.txt / Row4_edge.txt and are now compiled in. All values are
// in millimetres relative to the local pin-hole origin.
namespace {

    // Row1.txt: H/V strip centers, indexed by strip number 0..166 (167 strips)
    constexpr Float_t kStripCenterXY[] = {
        15.95f, 19.15f, 22.35f, 25.55f, 28.75f, 31.95f, 35.15f, 38.35f,
        41.55f, 44.75f, 47.95f, 51.15f, 54.35f, 57.55f, 60.75f, 63.95f,
        67.15f, 70.35f, 73.55f, 76.75f, 79.95f, 83.15f, 86.35f, 89.55f,
        92.75f, 95.95f, 99.15f, 102.35f, 105.55f, 108.75f, 111.95f, 115.15f,
        118.35f, 121.55f, 124.75f, 127.95f, 131.15f, 134.35f, 137.55f, 140.75f,
        143.95f, 147.15f, 150.35f, 153.55f, 156.75f, 159.95f, 163.15f, 166.35f,
        169.55f, 172.75f, 175.95f, 179.15f, 182.35f, 185.55f, 188.75f, 191.95f,
        195.15f, 198.35f, 201.55f, 204.75f, 207.95f, 211.15f, 214.35f, 217.55f,
        220.75f, 223.95f, 227.15f, 230.35f, 233.55f, 236.75f, 239.95f, 243.15f,
        246.35f, 249.55f, 252.75f, 255.95f, 259.15f, 262.35f, 265.55f, 268.75f,
        271.95f, 275.15f, 278.35f, 281.55f, 284.75f, 287.95f, 291.15f, 294.35f,
        297.55f, 300.75f, 303.95f, 307.15f, 310.35f, 313.55f, 316.75f, 319.95f,
        323.15f, 326.35f, 329.55f, 332.75f, 335.95f, 339.15f, 342.35f, 345.55f,
        348.75f, 351.95f, 355.15f, 358.35f, 361.55f, 364.75f, 367.95f, 371.15f,
        374.35f, 377.55f, 380.75f, 383.95f, 387.15f, 390.35f, 393.55f, 396.75f,
        399.95f, 403.15f, 406.35f, 409.55f, 412.75f, 415.95f, 419.15f, 422.35f,
        425.55f, 428.75f, 431.95f, 435.15f, 438.35f, 441.55f, 444.75f, 447.95f,
        451.15f, 454.35f, 457.55f, 460.75f, 463.95f, 467.15f, 470.35f, 473.55f,
        476.75f, 479.95f, 483.15f, 486.35f, 489.55f, 492.75f, 495.95f, 499.15f,
        502.35f, 505.55f, 508.75f, 511.95f, 515.15f, 518.35f, 521.55f, 524.75f,
        527.95f, 531.15f, 534.35f, 537.55f, 540.75f, 543.95f, 547.15f
    };

    // Row4.txt: diagonal strip centers, indexed by strip number 0..151 (152 strips)
    constexpr Float_t kStripCenterDiag[] = {
        25.14f, 28.34f, 31.54f, 34.74f, 37.94f, 41.14f, 44.34f, 47.54f,
        50.74f, 53.94f, 57.14f, 60.34f, 63.54f, 66.74f, 69.94f, 73.14f,
        76.34f, 79.54f, 82.74f, 85.94f, 89.14f, 92.34f, 95.54f, 98.74f,
        101.94f, 105.14f, 108.34f, 111.54f, 114.74f, 117.94f, 121.14f, 124.34f,
        127.54f, 130.74f, 133.94f, 137.14f, 140.34f, 143.54f, 146.74f, 149.94f,
        153.14f, 156.34f, 159.54f, 162.74f, 165.94f, 169.14f, 172.34f, 175.54f,
        178.74f, 181.94f, 185.14f, 188.34f, 191.54f, 194.74f, 197.94f, 201.14f,
        204.34f, 207.54f, 210.74f, 213.94f, 217.14f, 220.34f, 223.54f, 226.74f,
        229.94f, 233.14f, 236.34f, 239.54f, 242.74f, 245.94f, 249.14f, 252.34f,
        255.54f, 258.74f, 261.94f, 265.14f, 268.34f, 271.54f, 274.74f, 277.94f,
        281.14f, 284.34f, 287.54f, 290.74f, 293.94f, 297.14f, 300.34f, 303.54f,
        306.74f, 309.94f, 313.14f, 316.34f, 319.54f, 322.74f, 325.94f, 329.14f,
        332.34f, 335.54f, 338.74f, 341.94f, 345.14f, 348.34f, 351.54f, 354.74f,
        357.94f, 361.14f, 364.34f, 367.54f, 370.74f, 373.94f, 377.14f, 380.34f,
        383.54f, 386.74f, 389.94f, 393.14f, 396.34f, 399.54f, 402.74f, 405.94f,
        409.14f, 412.34f, 415.54f, 418.74f, 421.94f, 425.14f, 428.34f, 431.54f,
        434.74f, 437.94f, 441.14f, 444.34f, 447.54f, 450.74f, 453.94f, 457.14f,
        460.34f, 463.54f, 466.74f, 469.94f, 473.14f, 476.34f, 479.54f, 482.74f,
        485.94f, 489.14f, 492.34f, 495.54f, 498.74f, 501.94f, 505.14f, 508.34f
    };

    // Row4_edge.txt: diagonal strip left/right edges, 0..151
    constexpr Float_t kStripEdgeDiagLeft[] = {
        23.79f, 26.99f, 30.19f, 33.39f, 36.59f, 39.79f, 42.99f, 46.19f,
        49.39f, 52.59f, 55.79f, 58.99f, 62.19f, 65.39f, 68.59f, 71.79f,
        74.99f, 78.19f, 81.39f, 84.59f, 87.79f, 90.99f, 94.19f, 97.39f,
        100.59f, 103.79f, 106.99f, 110.19f, 113.39f, 116.59f, 119.79f, 122.99f,
        126.19f, 129.39f, 132.59f, 135.79f, 138.99f, 142.19f, 145.39f, 148.59f,
        151.79f, 154.99f, 158.19f, 161.39f, 164.59f, 167.79f, 170.99f, 174.19f,
        177.39f, 180.59f, 183.79f, 186.99f, 190.19f, 193.39f, 196.59f, 199.79f,
        202.99f, 206.19f, 209.39f, 212.59f, 215.79f, 218.99f, 222.19f, 225.39f,
        228.59f, 231.79f, 234.99f, 238.19f, 241.39f, 244.59f, 247.79f, 250.99f,
        254.19f, 257.39f, 260.59f, 263.79f, 266.99f, 270.19f, 273.39f, 276.59f,
        279.79f, 282.99f, 286.19f, 289.39f, 292.59f, 295.79f, 298.99f, 302.19f,
        305.39f, 308.59f, 311.79f, 314.99f, 318.19f, 321.39f, 324.59f, 327.79f,
        330.99f, 334.19f, 337.39f, 340.59f, 343.79f, 346.99f, 350.19f, 353.39f,
        356.59f, 359.79f, 362.99f, 366.19f, 369.39f, 372.59f, 375.79f, 378.99f,
        382.19f, 385.39f, 388.59f, 391.79f, 394.99f, 398.19f, 401.39f, 404.59f,
        407.79f, 410.99f, 414.19f, 417.39f, 420.59f, 423.79f, 426.99f, 430.19f,
        433.39f, 436.59f, 439.79f, 442.99f, 446.19f, 449.39f, 452.59f, 455.79f,
        458.99f, 462.19f, 465.39f, 468.59f, 471.79f, 474.99f, 478.19f, 481.39f,
        484.59f, 487.79f, 490.99f, 494.19f, 497.39f, 500.59f, 503.79f, 506.99f
    };

    constexpr Float_t kStripEdgeDiagRight[] = {
        26.49f, 29.69f, 32.89f, 36.09f, 39.29f, 42.49f, 45.69f, 48.89f,
        52.09f, 55.29f, 58.49f, 61.69f, 64.89f, 68.09f, 71.29f, 74.49f,
        77.69f, 80.89f, 84.09f, 87.29f, 90.49f, 93.69f, 96.89f, 100.09f,
        103.29f, 106.49f, 109.69f, 112.89f, 116.09f, 119.29f, 122.49f, 125.69f,
        128.89f, 132.09f, 135.29f, 138.49f, 141.69f, 144.89f, 148.09f, 151.29f,
        154.49f, 157.69f, 160.89f, 164.09f, 167.29f, 170.49f, 173.69f, 176.89f,
        180.09f, 183.29f, 186.49f, 189.69f, 192.89f, 196.09f, 199.29f, 202.49f,
        205.69f, 208.89f, 212.09f, 215.29f, 218.49f, 221.69f, 224.89f, 228.09f,
        231.29f, 234.49f, 237.69f, 240.89f, 244.09f, 247.29f, 250.49f, 253.69f,
        256.89f, 260.09f, 263.29f, 266.49f, 269.69f, 272.89f, 276.09f, 279.29f,
        282.49f, 285.69f, 288.89f, 292.09f, 295.29f, 298.49f, 301.69f, 304.89f,
        308.09f, 311.29f, 314.49f, 317.69f, 320.89f, 324.09f, 327.29f, 330.49f,
        333.69f, 336.89f, 340.09f, 343.29f, 346.49f, 349.69f, 352.89f, 356.09f,
        359.29f, 362.49f, 365.69f, 368.89f, 372.09f, 375.29f, 378.49f, 381.69f,
        384.89f, 388.09f, 391.29f, 394.49f, 397.69f, 400.89f, 404.09f, 407.29f,
        410.49f, 413.69f, 416.89f, 420.09f, 423.29f, 426.49f, 429.69f, 432.89f,
        436.09f, 439.29f, 442.49f, 445.69f, 448.89f, 452.09f, 455.29f, 458.49f,
        461.69f, 464.89f, 468.09f, 471.29f, 474.49f, 477.69f, 480.89f, 484.09f,
        487.29f, 490.49f, 493.69f, 496.89f, 500.09f, 503.29f, 506.49f, 509.69f
    };

    // Row1_StripLength.txt: H/V strip lengths for Row 0, 0..166
    constexpr Float_t kStripLengthRow1[] = {
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f, 160.8f,
        160.8f, 205.4f, 202.2f, 199.0f, 195.8f, 192.6f, 189.4f, 186.2f,
        183.0f, 179.8f, 176.6f, 173.4f, 170.2f, 167.0f, 163.8f
    };

    // Row2_StripLength.txt: H/V strip lengths for Row 1, 0..152
    constexpr Float_t kStripLengthRow2[] = {
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f,
        188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 188.5f, 232.8f, 229.6f,
        226.4f, 223.2f, 220.0f, 216.8f, 213.6f, 210.4f, 207.2f, 204.0f,
        200.8f, 197.6f, 194.4f, 191.2f, 188.0f, 184.8f, 181.6f, 178.4f,
        175.2f, 172.0f, 168.8f, 165.6f, 162.4f, 159.2f, 156.0f, 152.8f,
        149.6f, 146.4f, 143.2f, 140.0f, 136.8f, 133.6f, 130.4f, 127.2f,
        124.0f, 120.8f, 117.6f, 114.4f, 111.2f, 108.0f, 104.8f, 101.6f,
        98.4f, 95.2f, 92.0f, 88.8f, 85.6f, 82.4f, 79.2f, 76.0f,
        72.8f, 69.6f, 66.4f, 63.2f, 60.0f, 56.8f, 53.6f, 50.4f,
        47.2f
    };

    // Row3_StripLength.txt: H/V strip lengths for Row 2, 0..93
    constexpr Float_t kStripLengthRow3[] = {
        184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f,
        184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f,
        184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f,
        184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f,
        184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f,
        184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f, 184.4f,
        184.4f, 184.4f, 184.4f, 181.4f, 178.2f, 175.0f, 171.8f, 168.6f,
        165.4f, 162.2f, 159.0f, 155.8f, 152.6f, 149.4f, 146.2f, 143.0f,
        139.8f, 136.6f, 133.4f, 130.2f, 127.0f, 123.8f, 120.6f, 117.4f,
        114.2f, 111.0f, 107.8f, 104.6f, 101.4f, 98.2f, 95.0f, 91.8f,
        88.6f, 85.4f, 82.2f, 79.0f, 75.8f, 72.6f, 69.4f, 66.2f,
        63.0f, 59.8f, 56.6f, 53.4f, 50.2f, 47.0f
    };

    // Row4_StripLength.txt: diagonal strip lengths for Row 3, 0..151
    constexpr Float_t kStripLengthRow4[] = {
        6.6f, 9.8f, 13.0f, 16.2f, 19.4f, 22.6f, 25.8f, 29.0f,
        32.2f, 35.4f, 38.6f, 41.8f, 45.0f, 48.2f, 51.4f, 54.6f,
        57.8f, 61.0f, 64.2f, 67.4f, 70.6f, 73.8f, 77.0f, 80.2f,
        83.4f, 86.6f, 89.8f, 93.0f, 96.2f, 99.4f, 102.6f, 105.8f,
        109.0f, 112.2f, 115.4f, 118.6f, 121.8f, 125.0f, 128.2f, 131.4f,
        134.6f, 137.8f, 141.0f, 144.2f, 147.4f, 150.6f, 153.8f, 157.0f,
        160.2f, 163.4f, 166.6f, 169.8f, 173.0f, 176.2f, 179.4f, 182.6f,
        185.8f, 189.0f, 192.2f, 195.4f, 198.6f, 201.8f, 205.0f, 208.2f,
        211.4f, 214.6f, 217.8f, 221.0f, 224.2f, 227.4f, 230.6f, 233.8f,
        237.0f, 240.2f, 243.4f, 246.6f, 249.8f, 253.0f, 256.2f, 259.4f,
        262.6f, 265.8f, 269.0f, 272.2f, 275.4f, 278.6f, 281.8f, 285.0f,
        288.2f, 291.4f, 294.6f, 297.8f, 301.0f, 304.2f, 307.4f, 310.6f,
        313.8f, 317.0f, 320.2f, 323.4f, 326.6f, 329.8f, 333.0f, 336.2f,
        339.4f, 342.6f, 345.8f, 349.0f, 352.2f, 355.4f, 358.6f, 361.8f,
        365.0f, 368.2f, 371.4f, 374.6f, 377.8f, 381.0f, 377.8f, 374.6f,
        371.4f, 368.2f, 365.0f, 361.8f, 358.6f, 355.4f, 352.2f, 349.0f,
        345.8f, 342.6f, 339.4f, 336.2f, 333.0f, 329.8f, 326.6f, 323.4f,
        320.2f, 317.0f, 313.8f, 310.6f, 307.4f, 304.2f, 301.0f, 297.8f,
        294.6f, 291.4f, 288.2f, 285.0f, 281.8f, 278.6f, 275.4f,
        272.2f // strip 151: missing from the original calibration data (debug#26);
               // linearly extrapolated from strips 149 (278.6) & 150 (275.4), delta -3.2
    };

    // Row5_StripLength.txt: diagonal strip lengths for Row 4, 0..58
    constexpr Float_t kStripLengthRow5[] = {
        9.6f, 12.8f, 16.0f, 19.2f, 22.4f, 25.6f, 28.8f, 32.0f,
        35.2f, 38.4f, 41.6f, 44.8f, 48.0f, 51.2f, 54.4f, 57.6f,
        60.8f, 64.0f, 67.2f, 70.4f, 73.6f, 76.8f, 80.0f, 83.2f,
        86.4f, 89.6f, 92.8f, 96.0f, 99.2f, 102.4f, 105.6f, 108.8f,
        112.0f, 115.2f, 118.4f, 121.6f, 124.8f, 128.0f, 131.2f, 134.4f,
        137.6f, 140.8f, 144.0f, 147.2f, 150.4f, 153.6f, 156.8f, 160.0f,
        163.2f, 166.4f, 169.6f, 172.8f, 176.0f, 179.2f, 182.4f, 185.6f,
        188.8f, 192.0f, 195.2f
    };

    template <typename Map, typename Array>
    void fillMap( Map & m, const Array & a ) {
        m.clear();
        const size_t n = sizeof(a) / sizeof(a[0]);
        for ( size_t i = 0; i < n; ++i ) m[ (int)i ] = a[i];
    }

} // anonymous namespace

void StFttDb::initStripGeometry() {
    fillMap( scMapXY,        kStripCenterXY );
    fillMap( scMapDiag,      kStripCenterDiag );
    fillMap( seMapDiagLeft,  kStripEdgeDiagLeft );
    fillMap( seMapDiagRight, kStripEdgeDiagRight );
    fillMap( slMapRow1,      kStripLengthRow1 );
    fillMap( slMapRow2,      kStripLengthRow2 );
    fillMap( slMapRow3,      kStripLengthRow3 );
    fillMap( slMapRow4,      kStripLengthRow4 );
    fillMap( slMapRow5,      kStripLengthRow5 );
}

// same for all planes
// we have quadrants like:
// 
// D | A
// ------
// C | B
// Row 3 and 4 are always diagonal
// odd (even) FOB are horizontal (vertical) for A and C (B and D)
// even (odd) FOB are vertical (horizontal) for A and C (B and D)
UChar_t StFttDb::getOrientation( int rob, int feb, int vmm, int row ) const {
    if ( mDebug ) {
        printf( "getOrientation( %d, %d, %d, %d )", rob, feb, vmm, row ); puts("");
    }

    if ( rob % 2 == 0 ){ // even rob
        if ( feb % 2 == 0 ) { // even feb
            // row 3 and 4 are always diagonal
            if ( 3 == row || 4 == row )
                return kFttDiagonalH;    
            return kFttHorizontal;
        }
        // row 3 and 4 are always diagonal
        if ( 3 == row || 4 == row )
            return kFttDiagonalV;
        // even
        return kFttVertical;
    } else { // odd rob
        
        if ( feb % 2 == 0 ) { // even feb
            // row 3 and 4 are always diagonal
            if ( 3 == row || 4 == row )
                return kFttDiagonalV;
            return kFttVertical;
        }
        // row 3 and 4 are always diagonal
        if ( 3 == row || 4 == row )
            return kFttDiagonalH;
        // even
        return kFttHorizontal;
    }
    // should never get here!
    if ( mDebug ) {
        LOG_DEBUG << "kFttUnknownOrientation = " << kFttUnknownOrientation << endm;
    }
    return kFttUnknownOrientation;
}

/* get 
 * returns the mapping for a given input
 * 
 * input:
 *      rob: 1 - 16
 *      feb: 1 - 6
 *      vmm: 1 - 4
 *      ch : 0 - 63
 *
 * output:
 *      row: 0 - 4
 *      strip: 0 - 162
 *      orientation: one of {Horizontal, Vertical, Diagonal, Unknown}
 *
 */
bool StFttDb::hardwareMap( int rob, int feb, int vmm, int ch, int &row, int &strip, UChar_t &orientation ) const{
    uint16_t key = packKey( feb, vmm, ch );
    if ( mMap.count( key ) ){
        uint16_t val = mMap.at( key );
        unpackVal( val, row, strip );
        orientation = getOrientation( rob, feb, vmm, row );
        return true;
    }
    return false;
}

bool StFttDb::hardwareMap( StFttRawHit * hit ) const{
    uint16_t key = packKey( hit->feb()+1, hit->vmm()+1, hit->channel() );
    if ( mMap.count( key ) ){
        uint16_t val = mMap.at( key );
        int row=-1, strip=-1;
        unpackVal( val, row, strip );
        
        u_char iPlane = hit->sector() - 1;
        u_char iQuad = hit->rdo() - 1;
        int rob = iQuad + ( iPlane *nQuadPerPlane ) + 1;

        UChar_t orientation = getOrientation( rob, hit->feb()+1, hit->vmm()+1, row );
        hit->setMapping( iPlane, iQuad, row, strip, orientation );

        // The foil, from the cabling: sTGC_Cable_Mapping_ver1.pdf puts FRONT (away
        // from the IP, +foilZOffset) on the odd FEB of every ROB, with no mirroring
        // between quadrants. Only stamp it if nobody has: the slow sim sets it from
        // the g2t gas layer it actually crossed, which is the truth there, and its
        // FEB parity does not yet follow the real cabling in quadrants A and C.
        if ( StFttRawHit::kFoilUnknown == hit->foil() )
            hit->setFoil( foilForHit( hit ) );

        // set strip info -- one owner, shared with anything that builds raw
        // hits outside the DAQ path (see StFttDb.h)
        Float_t stripCenter = -1, stripLeftEdge = -1, stripRightEdge = -1, stripLength = -1;
        stripEdges( row, strip, orientation, stripCenter, stripLeftEdge, stripRightEdge, stripLength );

        hit->setStripEdges( stripCenter, stripLeftEdge, stripRightEdge );
        hit->setStripLength(stripLength);

        return true;
    }
    return false;
}
//_____________________________________________________________________________
// Endpoints of one strip, in quadrant-local mm. See the header for the frame.
// Lifted verbatim out of hardwareMap(), which now calls this. Behaviour is
// unchanged including the LOG_ERRORs and the -1 defaults.
bool StFttDb::stripEdges( int row, int strip, UChar_t orientation,
                          float &center, float &leftEdge, float &rightEdge, float &length ) const
{
    center = -1; leftEdge = -1; rightEdge = -1; length = -1;

    if (orientation == kFttHorizontal || orientation == kFttVertical){
        if ( scMapXY.count( strip ) > 0 ) {
            center = scMapXY.at(strip);
            // Pad bounds, by the same rule the diagonal rows use below: the copper
            // is stripWidth across and the dead gap to the neighbour is gapPitch,
            // so the boundary sits half a gap outside the copper, which is exactly
            // stripPitch/2 from the centre (1.35 + 0.25 = 1.6). Checked against the
            // tables rather than assumed -- all 152 diagonal strips in
            // Row4_edge.txt have copper width 2.700 and left/right = centre -+ 1.6
            // with no exception, and the 167 H/V centres in Row1.txt are a uniform
            // 3.200 apart from 15.95 to 547.15, so the identical rule applies here.
            leftEdge  = center - stripPitch/2.;
            rightEdge = center + stripPitch/2.;
        }
        else {
            LOG_ERROR << "Cannot find StripCenter for " << strip << endm;
        }
        if ( slMapRow1.count( strip ) > 0 && row == 0)// for Strip Length infomation
            length = slMapRow1.at(strip);
        else if (slMapRow2.count( strip ) > 0 && row == 1)
        {
            length = slMapRow2.at(strip);
        } else if (slMapRow3.count( strip ) > 0 && row == 2)
        {
            length = slMapRow3.at(strip);
        } else {
            LOG_ERROR << "Cannot find StripLength for row " << row << " Strip " << strip << endm;
        }
        return center > 0;
    }

    if (orientation == kFttDiagonalH || orientation == kFttDiagonalV) {
        if ( scMapDiag.count(strip) > 0 )
            center    = scMapDiag.at(strip);
        else {
            LOG_ERROR << "Cannot find StripCenter for Diag " << strip << endm;
        }
        if (seMapDiagLeft.count(strip) > 0)
            leftEdge  = seMapDiagLeft.at(strip)-gapPitch/2.;
        else {
            LOG_ERROR << "Cannot find StripLeftEdge for Diag " << strip << endm;
        }
        if (seMapDiagRight.count(strip) > 0)
            rightEdge = seMapDiagRight.at(strip)+gapPitch/2.;
        else {
            LOG_ERROR << "Cannot find StripRightEdge for " << strip << endm;
        }
        if (slMapRow4.count(strip) > 0 && row == 3)// for Strip Length infomation
            length = slMapRow4.at(strip);
        else if (slMapRow5.count(strip) > 0 && row == 4)
        {
            length = slMapRow5.at(strip);
        } else
        {
            LOG_ERROR << "Cannot find StripLength for row " << row << " Strip " << strip << endm;
        }
        return center > 0;
    }
    return false;
}


// See the block comment in StFttDb.h. One owner for "where is strip N".
bool StFttDb::stripCenter( int row, int strip, UChar_t orientation, double &center ) const
{
    if ( strip < 0 || row < 0 || row >= (int)nRowsPerQuad ) return false;
    if ( kFttVertical == orientation || kFttHorizontal == orientation ) {
        if ( row > 2 ) return false;                      // XY strips are rows 0-2
        if ( !scMapXY.count( strip ) ) return false;
        center = scMapXY.at( strip );
        return true;
    }
    if ( kFttDiagonalV == orientation || kFttDiagonalH == orientation ) {
        if ( row < 3 ) return false;                      // diagonals are rows 3-4
        if ( !scMapDiag.count( strip ) ) return false;
        center = scMapDiag.at( strip );
        return true;
    }
    return false;
}


bool StFttDb::stripFromLocal( int row, UChar_t orientation, double precisionCoord,
                              int &strip, double &offsetInStrip ) const
{
    const std::map<int,Float_t> *m = 0;
    if ( kFttVertical == orientation || kFttHorizontal == orientation ) {
        if ( row < 0 || row > 2 ) return false;
        m = &scMapXY;
    } else if ( kFttDiagonalV == orientation || kFttDiagonalH == orientation ) {
        if ( row < 3 || row >= (int)nRowsPerQuad ) return false;
        m = &scMapDiag;
    } else return false;
    if ( m->empty() ) return false;

    // The maps are exactly linear, so invert analytically off the first entry
    // rather than searching: centre(s) = centre(first) + (s - first)*pitch.
    std::map<int,Float_t>::const_iterator it0 = m->begin();
    const int    s0 = it0->first;
    const double c0 = it0->second;
    const double fs = ( precisionCoord - c0 ) / stripPitch + s0;
    strip = (int) lround( fs );
    if ( !m->count( strip ) ) return false;               // off the end of the chamber
    offsetInStrip = precisionCoord - m->at( strip );
    return true;
}


bool StFttDb::stripSegment( int row, int strip, UChar_t orientation,
                            double &x1, double &y1, double &x2, double &y2 ) const
{
    if ( strip < 0 || row < 0 || row >= (int)nRowsPerQuad ) return false;

    if ( kFttVertical == orientation || kFttHorizontal == orientation ) {
        if ( row > 2 ) return false;                    // XY strips live on rows 0-2
        if ( !scMapXY.count( strip ) ) return false;
        const std::map<int,Float_t> *sl =
            ( 0 == row ) ? &slMapRow1 : ( 1 == row ) ? &slMapRow2 : &slMapRow3;
        if ( !sl->count( strip ) ) return false;
        // scMapXY (Row1.txt, "Strip_Center") is the PRECISION coordinate, and it
        // is the one that is physically right. Measured over all 167 strips it
        // is exactly (strip-0.5)*pitch + 17.5500 mm (script/fttStripCenterCheck.C),
        // and that 17.55 mm is the real gap between the quadrant-local origin and
        // the first strip: script/fttOriginProbe.C shows StFttDb's local origin IS
        // the pentagon origin to 0.000 mm in all four quadrants, and the pentagon
        // is a TUBS spanning 0-90 degrees, so its strips cannot sit at the -1.6 mm
        // the bare (strip-0.5)*pitch would give. scMapDiag is the same, offset by
        // 26.7400 mm.
        //
        // StFttClusterMaker.cxx:363 does use the bare analytic form for the
        // cluster centroid, so reconstructed FTT points ARE 17.55 mm short in the
        // precision coordinate -- see the note there. Do not copy it here.
        //
        // The along-strip extent is the row band: a row-0 strip runs from
        // YX_StripGroupEdge[0] = 11.49 for 160.8 mm, which lands exactly on
        // YX_StripGroupEdge[1] = 172.29, the start of row 1.
        const double p = scMapXY.at( strip );
        const double L = sl->at( strip );
        if ( L <= 0 ) return false;
        const double b = YX_StripGroupEdge[row];
        if ( kFttVertical == orientation ) {            // runs along y, measures x
            x1 = x2 = p;  y1 = b;  y2 = b + L;
        } else {                                        // runs along x, measures y
            y1 = y2 = p;  x1 = b;  x2 = b + L;
        }
        return true;
    }

    if ( kFttDiagonalV == orientation || kFttDiagonalH == orientation ) {
        if ( row < 3 ) return false;                    // diagonals live on rows 3-4
        const std::map<int,Float_t> *sl = ( 3 == row ) ? &slMapRow4 : &slMapRow5;
        if ( !sl->count( strip ) ) return false;
        if ( !scMapDiag.count( strip ) ) return false;
        const double L = sl->at( strip );
        if ( L <= 0 ) return false;
        const double p = scMapDiag.at( strip );         // precision coordinate, x'

        // Which way y' runs is set by row AND orientation, opposite for the two
        // diagonals -- the same convention MakeLocalPoints() uses.
        double sgn;
        if ( kFttDiagonalV == orientation ) sgn = ( 4 == row ) ? +1.0 : -1.0;
        else                                sgn = ( 3 == row ) ? +1.0 : -1.0;

        // The strip starts at the diagonal edge, y' = 0, and runs outward by L,
        // so its centre sits at sgn*L/2 -- MakeLocalPoints() places the point there.
        const double yp1 = 0.0, yp2 = sgn * L;
        const double a = D_StripGroupEdge[0];
        const double r2 = std::sqrt( 2.0 );
        // invert x' = (x+y-2a)/sqrt2, y' = (y-x)/sqrt2
        x1 = a + ( p - yp1 ) / r2;  y1 = a + ( p + yp1 ) / r2;
        x2 = a + ( p - yp2 ) / r2;  y2 = a + ( p + yp2 ) / r2;
        return true;
    }

    return false;
}

//_____________________________________________________________________________
// Do two strips cross inside both of their lengths?
bool StFttDb::stripsCross( int rowA, int stripA, UChar_t orientA,
                           int rowB, int stripB, UChar_t orientB,
                           double &crossX, double &crossY, double tolerance ) const
{
    double ax1, ay1, ax2, ay2, bx1, by1, bx2, by2;
    if ( !stripSegment( rowA, stripA, orientA, ax1, ay1, ax2, ay2 ) ) return false;
    if ( !stripSegment( rowB, stripB, orientB, bx1, by1, bx2, by2 ) ) return false;

    // extend each segment by the tolerance at both ends, along its own direction
    if ( tolerance > 0 ) {
        double dx = ax2 - ax1, dy = ay2 - ay1, n = std::sqrt( dx*dx + dy*dy );
        if ( n > 0 ) { dx /= n; dy /= n; ax1 -= dx*tolerance; ay1 -= dy*tolerance;
                                         ax2 += dx*tolerance; ay2 += dy*tolerance; }
        dx = bx2 - bx1; dy = by2 - by1; n = std::sqrt( dx*dx + dy*dy );
        if ( n > 0 ) { dx /= n; dy /= n; bx1 -= dx*tolerance; by1 -= dy*tolerance;
                                         bx2 += dx*tolerance; by2 += dy*tolerance; }
    }

    const double rx = ax2 - ax1, ry = ay2 - ay1;
    const double sx = bx2 - bx1, sy = by2 - by1;
    const double denom = rx * sy - ry * sx;
    if ( std::fabs( denom ) < 1e-9 ) return false;      // parallel: never crosses

    const double t = ( ( bx1 - ax1 ) * sy - ( by1 - ay1 ) * sx ) / denom;
    const double u = ( ( bx1 - ax1 ) * ry - ( by1 - ay1 ) * rx ) / denom;
    if ( t < 0.0 || t > 1.0 || u < 0.0 || u > 1.0 ) return false;

    crossX = ax1 + t * rx;
    crossY = ay1 + t * ry;
    return true;
}

//used to reversve the map, from the hardware to electronic map
// plane, quad, row and strip can be calculated from the simulation maker
// the key issue if to figure out which feb, row, and strip is for the selected channel
bool StFttDb::reverseHardwareMap( int &rob, int &feb, int &vmm, int &ch, int plane, int quad, int row, int strip, UChar_t &orientation ) const {
    uint16_t val = packVal( row, strip );
    if ( !rMap.count( val ) ) return false;

    rob = quad + ( plane *nQuadPerPlane ) + 1;// input plane and quad should start from 0;

    // (row,strip) alone is ambiguous -- both an H and a V (or DiagonalH/DiagonalV
    // for row 3/4) channel exist there in the real hardware map. If the caller
    // pre-set orientation to a specific value, return the channel matching it;
    // if left at kFttUnknownOrientation, return whichever comes first (matches
    // the old, pre-multi-channel behavior for callers that don't care).
    UChar_t wantOrientation = orientation;
    for ( uint16_t key : rMap.at( val ) ) {
        int f, v, c;
        unpackKey( key, f, v, c );
        UChar_t o = getOrientation( rob, f, v, row );
        if ( wantOrientation == kFttUnknownOrientation || o == wantOrientation ) {
            feb = f; vmm = v; ch = c;
            orientation = o;
            return true;
        }
    }
    return false;
}
UChar_t StFttDb::plane( StFttRawHit * hit ){
    if ( hit->plane() < nPlane )
        return hit->plane();
    return hit->sector() - 1;
}

UChar_t StFttDb::quadrant( StFttRawHit * hit ){
    // Bug (found 2026-07-22): was checking against nQuad (=16, total
    // quadrants across all 4 planes) instead of nQuadPerPlane (=4). Since
    // the "unset" sentinel kFttUnknownQuadrant=4 is < 16, the check always
    // passed and the rdo()-1 fallback below never fired for a hit whose
    // StFttRawHit::mQuadrant hadn't been mapped yet (e.g. anything read
    // before StFttClusterMaker::ApplyHardwareMap() runs this event --
    // notably StFttHitCalibMaker::Make(), which calls StFttDb::fob(),
    // which calls this, and runs earlier in the chain than
    // ApplyHardwareMap in production). Matches StFttDb::plane()'s
    // (correct) use of nPlane just above.
    if ( hit->quadrant() < nQuadPerPlane )
        return hit->quadrant();
    return hit->rdo() - 1;
}

UChar_t StFttDb::rob( StFttRawHit * hit ){
    // NOTE: 1-based, range [1,16] -- NOT the same convention as rob(StFttCluster*) below.
    return quadrant(hit) + ( plane(hit) * nQuadPerPlane ) + 1;
}

UChar_t StFttDb::rob( StFttCluster * clu ){
    // NOTE: 0-based, range [0,15] -- NOT the same convention as rob(StFttRawHit*) above.
    return clu->quadrant() + ( clu->plane() * StFttDb::nQuadPerPlane );
}

UChar_t StFttDb::fob( StFttRawHit * hit ){
    return hit->feb() + ( quadrant( hit ) * nFobPerQuad ) + ( plane(hit) * nFobPerPlane ) + 1;
}

UChar_t StFttDb::orientation( StFttRawHit * hit ){
    if ( hit->orientation() < kFttUnknownOrientation ){
        return hit->orientation();
    }
    return kFttUnknownOrientation;
}

// ---------------------------------------------------------------------------
// Geometry offsets. See the block comment in StFttDb.h for the convention.
// ---------------------------------------------------------------------------
void StFttDb::resetGeometryToHardcoded() {
    for ( size_t ip = 0; ip < nPlane; ip++ ) {
        mXShift[0][ip] = X_shift_QuadA[ip];  mYShift[0][ip] = Y_shift_QuadA[ip];
        mXShift[1][ip] = X_shift_QuadB[ip];  mYShift[1][ip] = Y_shift_QuadB[ip];
        mXShift[2][ip] = X_shift_QuadC[ip];  mYShift[2][ip] = Y_shift_QuadC[ip];
        mXShift[3][ip] = X_shift_QuadD[ip];  mYShift[3][ip] = Y_shift_QuadD[ip];
        mZLoc[0][ip]   = idealPlaneZLocations_QuadA[ip];
        mZLoc[1][ip]   = idealPlaneZLocations_QuadB[ip];
        mZLoc[2][ip]   = idealPlaneZLocations_QuadC[ip];
        mZLoc[3][ip]   = idealPlaneZLocations_QuadD[ip];
    }
    mGeoFromDb = false;
}

// Row i of a Survey table, or 0 if it is missing or too short. Rows are taken in
// table order -- the same thing AGML's <Misalign row="N"/> indexes -- and the
// 1-based Id column is only checked, never used to address.
static Survey_st* fttSurveyRow( St_Survey *t, int irow, const char *name ) {
    if ( !t ) return 0;
    if ( irow < 0 || irow >= t->GetNRows() ) {
        LOG_WARN << "StFttDb: " << name << " has " << ( t ? t->GetNRows() : 0 )
                 << " rows, need row " << irow << " -- treating as identity" << endm;
        return 0;
    }
    Survey_st *r = ((Survey_st*) t->GetTable()) + irow;
    if ( r->Id != irow + 1 )
        LOG_WARN << "StFttDb: " << name << " row " << irow << " has Id " << r->Id
                 << ", expected " << irow + 1 << " (using row order regardless)" << endm;
    return r;
}

// The AGML nominal ("placeholder") position of each pentagon, from StgmGeo1.xml.
// STGM sits in CAVE at (0, 5.9, 338.8385) and the four STFM are placed inside it at
// x = 0, 0, -6.5, +6.5 (pentagon order A, D, C, B) and z = zplane, so the nominal
// global position of a pentagon is (phx[pent], 5.9, 338.8385 + zplane[station]).
//
// These are DESIGN values, not survey: they are the symmetric placeholder AGML starts
// from, and everything real is carried by the misalign tables on top.
//
// They duplicate StgmGeo1.xml and must change with it. That duplication is avoidable:
// the built geometry already has the tables applied, so the STFM_n node position IS
// placeholder + tables -- reading it would need neither these constants nor the table
// walk below. Verified equal on 2026-09-28 (quad A station 1: node (2.152, 12.203,
// 312.342) vs this path (2.15244, 12.2029, 312.342)). Not done that way yet because
// StFttDb would then need gGeoManager loaded before first use, which InitRun cannot
// guarantee; this path stays as the fallback for chains that never load fGeom.
static const double kAgmlPentX[4]  = {  0.0,   0.0,  -6.5,   6.5 };   // cm, by pent (A,D,C,B)
static const double kAgmlPentY     =    5.9;                          // cm, from STGM in CAVE
static const double kAgmlStationZ[4] = { 312.342, 329.953, 347.637, 365.422 };  // cm

int StFttDb::loadGeometryFromDb( St_Survey *stgcOnTpc, St_Survey *stationOnStgc,
                                 St_Survey *pentOnStation ) {
    if ( !mUseDbGeometry ) {
        resetGeometryToHardcoded();
        LOG_INFO << "StFttDb: DB geometry DISABLED, using the hardcoded quadrant offsets" << endm;
        return kStOK;
    }
    // pentOnStation is what carries the per-quadrant position. Without it the AGML
    // placeholder alone is symmetric and would be centimetres wrong, so fall back
    // rather than produce something plausible-looking and wrong.
    if ( !pentOnStation ) {
        resetGeometryToHardcoded();
        LOG_WARN << "StFttDb: no Geometry/ftt/pentOnStation table, "
                 << "falling back to the hardcoded quadrant offsets" << endm;
        return kStWarn;
    }

    // In DB mode the hardcoded StFttDb origins are NOT used. The tables were built as
    //     pentOnStation = (StFttDb origin - AGML placeholder) + alignment
    // so placeholder + table reproduces the true position exactly, and it is the same
    // quantity AGML itself computes -- the geometry and the hit positions then come
    // from one source instead of two that have to be kept in step by hand.
    // stgcOnTpc and stationOnStgc are additive corrections on top of
    // pentOnStation, so a missing one is survivable -- but it must not be
    // SILENT. Warned once here rather than inside fttSurveyRow, which is called
    // per row and would repeat itself four times for stationOnStgc.
    if ( !stgcOnTpc )
        LOG_WARN << "StFttDb: no Geometry/ftt/stgcOnTpc table; the global "
                 << "sTGC-on-TPC term is IDENTITY" << endm;
    if ( !stationOnStgc )
        LOG_WARN << "StFttDb: no Geometry/ftt/stationOnStgc table; the "
                 << "per-station terms are IDENTITY" << endm;

    Survey_st *glob = fttSurveyRow( stgcOnTpc, 0, "stgcOnTpc" );
    // The permutation now lives in quadToPent()/surveyRow(); this used to be a
    // local copy of it.

    for ( size_t ip = 0; ip < nPlane; ip++ ) {
        Survey_st *st = fttSurveyRow( stationOnStgc, (int)ip, "stationOnStgc" );
        for ( size_t iq = 0; iq < nQuadPerPlane; iq++ ) {
            const int ipent = quadToPent( (int)iq );
            Survey_st *pe = fttSurveyRow( pentOnStation, surveyRow( (int)ip, (int)iq ), "pentOnStation" );
            double tx = kAgmlPentX[ipent], ty = kAgmlPentY, tz = kAgmlStationZ[ip];   // cm
            if ( glob ) { tx += glob->t0; ty += glob->t1; tz += glob->t2; }
            if ( st   ) { tx += st->t0;   ty += st->t1;   tz += st->t2;   }
            if ( pe   ) { tx += pe->t0;   ty += pe->t1;   tz += pe->t2;   }
            mXShift[iq][ip] = 10.0 * tx;          // shifts are mm, survey is cm
            mYShift[iq][ip] = 10.0 * ty;
            mZLoc  [iq][ip] =        tz;          // z locations are already cm
        }
    }
    mGeoFromDb = true;

    const char *qn[4] = { "A", "B", "C", "D" };
    // Name which tables actually contributed. This line used to say "built from
    // ... DB survey tables" whatever happened, which was untrue the moment one
    // of the three was missing and identity was used in its place.
    LOG_INFO << "StFttDb: quadrant offsets built from AGML placeholder + DB survey"
             << " (stgcOnTpc " << ( stgcOnTpc ? "used" : "IDENTITY" )
             << ", stationOnStgc " << ( stationOnStgc ? "used" : "IDENTITY" )
             << ", pentOnStation used)"
             << " (hardcoded origins NOT used)" << endm;
    for ( size_t jq = 0; jq < nQuadPerPlane; jq++ )
        LOG_INFO << "  quad " << qn[jq]
                 << "  dx(mm) " << mXShift[jq][0] << " " << mXShift[jq][1] << " "
                                << mXShift[jq][2] << " " << mXShift[jq][3]
                 << " | dy(mm) " << mYShift[jq][0] << " " << mYShift[jq][1] << " "
                                 << mYShift[jq][2] << " " << mYShift[jq][3]
                 << " | z(cm) "  << mZLoc[jq][0]   << " " << mZLoc[jq][1]   << " "
                                 << mZLoc[jq][2]   << " " << mZLoc[jq][3] << endm;
    return kStOK;
}

// THE copy of the quadrant <-> pentagon permutation. Everything that needs it
// goes through the four functions below rather than writing the array again.
static const int kQuadToPent[4] = { 0, 3, 2, 1 };

int StFttDb::quadToPent( int quad ) {
    if ( quad < 0 || quad > 3 ) return -1;
    return kQuadToPent[quad];
}

// {0,3,2,1} happens to be its own inverse, so the same array would serve both
// directions today. That is a property of this particular permutation and not
// of the convention, so invert it properly -- otherwise a future change to the
// quadrant order would silently keep "working" in one direction only.
int StFttDb::pentToQuad( int pent ) {
    if ( pent < 0 || pent > 3 ) return -1;
    for ( int q = 0; q < 4; q++ ) if ( kQuadToPent[q] == pent ) return q;
    return -1;
}

int StFttDb::surveyRow( int station, int quad ) {
    int p = quadToPent( quad );
    if ( p < 0 || station < 0 || station >= (int)nPlane ) return -1;
    return 4 * station + p;
}

bool StFttDb::surveyRowToStationQuad( int row, int &station, int &quad ) {
    if ( row < 0 || row >= 4 * (int)nPlane ) return false;
    station = row / 4;
    quad    = pentToQuad( row % 4 );
    return quad >= 0;
}

// The chamber centre is exactly the origin getGloablOffset_ClusterPoint hands
// out for that station/quadrant: mXShift/mYShift in MILLIMETRES and mZLoc in
// centimetres, which is why x and y are divided by 10 here and z is not.
// Those are the DB-driven values (AGML nominal + survey), so a plane built from
// this moves with an alignment iteration instead of being pinned to whatever
// fGeom.root happened to be built from.
//
// Deliberately no rotation: the pentagons are placed by rotation about z, but a
// chamber plane's normal is along z either way, so the plane is the same plane.
bool StFttDb::chamberCentre( int row, TVector3 &o ) const {
    int station = -1, quad = -1;
    if ( !surveyRowToStationQuad( row, station, quad ) ) return false;
    o.SetXYZ( mXShift[quad][station] / 10.0,   // mm -> cm
              mYShift[quad][station] / 10.0,   // mm -> cm
              mZLoc  [quad][station] );        // already cm
    return true;
}

double StFttDb::orientationZOffset( UChar_t orientation )
{
   // The sign is fixed by the XML placement order in StgmGeo1.xml: the first
   // STMG goes in at -( PENT_hcdz/2 + PENT_dz + PENT_gdz/2 ) and the second at
   // +the same, so the lower-numbered gas layer is the -z one. Which ORIENTATION
   // is read out on which foil is measured, not derived -- see the commit
   // message.
   if ( kFttVertical   == orientation || kFttDiagonalV == orientation ) return +foilZOffset;
   if ( kFttHorizontal == orientation || kFttDiagonalH == orientation ) return -foilZOffset;
   return 0.0;
}

//_____________________________________________________________________________
UChar_t StFttDb::foilForHit( const StFttRawHit* hit )
{
   // One rule, two entry points. hardwareMap() stamps this onto the hit when the
   // DAQ decoder runs; anything that builds points from hits it did not decode --
   // the MuDst afterburner, where StFttRawHitMaker is not in the chain at all --
   // has to ask for it here instead, or every point falls back to the orientation
   // label and the foil is never applied.
   //
   // FRONT (away from the IP, +foilZOffset) is the odd FOB of every ROB per
   // sTGC_Cable_Mapping_ver1.pdf v1.0, with no mirroring between quadrants; feb()
   // is 0-based, hence the +1. An explicit foil always wins: the slow sim sets it
   // from the g2t gas layer the track actually crossed, which is the truth there.
   if ( !hit ) return StFttRawHit::kFoilUnknown;
   if ( StFttRawHit::kFoilUnknown != hit->foil() ) return hit->foil();
   return ( (hit->feb()+1) % 2 ) ? StFttRawHit::kFoilFront : StFttRawHit::kFoilBack;
}

double StFttDb::foilZOffsetFor( UChar_t foil )
{
   // The foil comes from the CABLING, not from the orientation label.
   //
   // sTGC_Cable_Mapping_ver1.pdf v1.0 (2021-09-30) gives FRONT (away from the IP)
   // as the odd FOB of every ROB and BACK (toward the IP) as the even one, in all
   // 16 ROBs -- the correspondence does NOT mirror between quadrants. The FTT is
   // at z = +312..+365 cm, so FRONT is the +z foil.
   //
   // The foil itself is set where the hit is born -- FEB parity on real data,
   // the g2t gas layer in simulation -- because those two sources disagree in
   // quadrants A and C and neither can be recovered downstream.
   //
   // orientationZOffset() cannot be used for this on real data. getOrientation()
   // swaps kFttVertical <-> kFttHorizontal between odd-rob (quadrants A, C) and
   // even-rob (B, D) chambers, and that swap is RIGHT: it compensates the sx/sy
   // reflection that getGloablOffset_ClusterPoint() applies to quadrants 1 and 3,
   // and the two together reproduce the 90 degree rotation AGML actually places.
   // But the reflection is in x and y only (sz is +1), so it cannot move a foil in
   // z, and feeding the swapped label to the z offset put the FRONT foil at
   // -foilZOffset in quadrants A and C -- 1.1682 cm, the full foil separation.
   if ( StFttRawHit::kFoilFront == foil ) return +foilZOffset;
   if ( StFttRawHit::kFoilBack  == foil ) return -foilZOffset;
   return 0.0;
}
//_____________________________________________________________________________
void StFttDb::getGloablOffset( UChar_t plane, UChar_t quad, 
                                float &dx, float &sx,
                                float &dy, float &sy, 
                                float &dz, float &sz ){
    // TODO: connect to DB for calibrated positions. 
    // for now we use the ideal positions (from simulated geometry)
    // calibration will come later

    // scale factors
    sx = 1.0;
    sy = 1.0;
    sz = 1.0;

    // shifts
    dx = 0.0;
    dy = 6.0;
    dz = 0.0;

    if ( plane < 4 )
    {
        // upper quadrants are not displaced.
        // UNITS, and they are mixed on purpose: dx,dy are mm (they are added to a
        // quadrant-local x,y, which is mm everywhere in the FTT chain) while dz is
        // cm (it is added to a STAR z). The caller packing all three into one
        // global vector must scale x,y by 1/10 and leave z alone -- see the block
        // over the declaration in StFttDb.h.
        // For z, take the centre of the chamber.
        if ( quad < nQuadPerPlane ) {
            dx = mXShift[quad][plane];
            dy = mYShift[quad][plane];
            dz = mZLoc[quad][plane] - (LocalStripZLocations[2]+LocalStripZLocations[3])/2.;
        }
    }
        else dz = -999;


    // these are the reflections of a pentagon into the symmetric shape for quadrants A, B, C, D
    if ( quad == 1 )
        sy = -1.0;
    else if ( quad == 2 ){
        sx = -1.0;
        sy = -1.0;
    } else if ( quad == 3 )
        sx = -1.0;

}

StThreeVectorD StFttDb::getGlobal( UChar_t plane, UChar_t quad,
                                   double xLocal, double yLocal, double zLocal ){
    float dx = 0, dy = 0, dz = 0, sx = 1, sy = 1, sz = 1;
    getGloablOffset( plane, quad, dx, sx, dy, sy, dz, sz );
    // The only copy of this expression. x,y are mm on both sides and the result is
    // cm, so they scale by 1/10; z is cm on both sides and does not. The reflection
    // is applied to the LOCAL coordinate only -- see the block over the declaration.
    return StThreeVectorD( ( ( xLocal * sx ) + dx ) / 10.0,
                           ( ( yLocal * sy ) + dy ) / 10.0,
                           zLocal + dz );
}

StThreeVectorD StFttDb::getGlobal( const StFttPoint *point ){
    if ( !point ) {
        LOG_WARN << "StFttDb::getGlobal called with a null point" << endm;
        return StThreeVectorD( 0, 0, 0 );
    }
    // Local z is 0: a point has no z of its own, the geometry supplies it.
    return getGlobal( point->plane(), point->quadrant(), point->x(), point->y(), 0.0 );
}

void StFttDb::getGloablOffset_ClusterPoint( UChar_t plane, UChar_t quad, 
                                float &dx, float &sx,
                                float &dy, float &sy, 
                                float &dz, float &sz,
                                UChar_t orientation, UChar_t foil ){
    // TODO: connect to DB for calibrated positions. 
    // for now we use the ideal positions (from simulated geometry)
    // calibration will come later

    // scale factors
    sx = 1.0;
    sy = 1.0;
    sz = 1.0;

    // shifts
    dx = 0.0;
    dy = 6.0;
    dz = 0.0;

    if ( plane < 4 )
        dz = StFttDb::idealPlaneZLocations[plane];

    // upper quadrants are not displaced.
    // Mixed units, as above: dx,dy in mm, dz in cm. See StFttDb.h.
    if ( quad < nQuadPerPlane && plane < nPlane ) {
        dx = mXShift[quad][plane];
        dy = mYShift[quad][plane];
        dz = mZLoc[quad][plane];
    }

    // Off the pentagon centre and onto the gas foil the measurement was made on.
    // Added to dz directly, which is correct only because sz is +1 and this path
    // applies no rotation. If the per-quadrant tilts are ever adopted, this has
    // to move INSIDE the rotation: it is a displacement along the chamber normal,
    // not along global z.
    // Prefer the explicit foil. The orientation label agrees with it only in
    // quadrants B and D -- see foilZOffset(). Callers that pass no foil (the slow
    // sim going global->local, which ignores dz) keep the old behaviour.
    dz += ( StFttRawHit::kFoilUnknown != foil ) ? foilZOffsetFor( foil )
                                                : orientationZOffset( orientation );

    // these are the reflections of a pentagon into the symmetric shape for quadrants A, B, C, D
    if ( quad == 1 )
        sy = -1.0;
    else if ( quad == 2 ){
        sx = -1.0;
        sy = -1.0;
    } else if ( quad == 3 )
        sx = -1.0;

}

//_____________________________________________________________________________
// The diagonal strip frame. See the comment on the declarations in StFttDb.h.
// aEdge = D_StripGroupEdge[0] = 11.49 mm is the strip-group edge; note it is
// still UNVERIFIED against the chamber drawing -- it cancels in the sim's round
// trip -- and centralising it here is precisely so there is ONE copy to correct.
void StFttDb::diagonalToLocal( double xPrime, double yPrime, double &x, double &y )
{
    const double aEdge = D_StripGroupEdge[0];
    const double rt2h  = sqrt(2.0) / 2.0;
    x = aEdge + rt2h * ( xPrime - yPrime );
    y = aEdge + rt2h * ( xPrime + yPrime );
}

void StFttDb::localToDiagonal( double x, double y, double &xPrime, double &yPrime )
{
    const double aEdge = D_StripGroupEdge[0];
    xPrime = ( x + y - 2.0 * aEdge ) / sqrt(2.0);
    yPrime = ( y - x ) / sqrt(2.0);
}

//_____________________________________________________________________________
// ---- WRITING an alignment table ---------------------------------------------
// See the block comment on these in StFttDb.h. Everything here is CENTIMETRES
// and RADIANS: the millimetres in this class live on the far side of
// loadGeometryFromDb()'s x10, in the local hit coordinate, not in the table.

int StFttDb::surveyTableRows( const char *tableName )
{
    const TString t( (tableName && tableName[0]) ? tableName : "" );
    if ( t == "stgcOnTpc"     ) return 1;
    if ( t == "stationOnStgc" ) return (int)nPlane;              // 4
    if ( t == "pentOnStation" ) return 4 * (int)nPlane;          // 16
    return -1;
}

//_____________________________________________________________________________
TString StFttDb::surveyFileName( const char *dir, const char *tableName,
                                 int beginDate, int iteration )
{
    // The DAY in beginDate is the lane; the SECONDS field is the iteration
    // within it. See StRoot/StFttDbMaker/macro/Geometry/README:
    //     <yyyy><mm>15   the baseline kept in macro/Geometry/ftt
    //     <yyyy><mm>16   the alignment program's lane
    // Iterations start at 1 because the alignment day's 00:00:00 is left
    // deliberately EMPTY, so that an sdt naming just that date resolves to the
    // baseline rather than to an alignment (build_geom.C uses sdt20211016).
    if ( iteration <= 0 ) iteration = 1;

    // Gene's answer (2026-10-16) is that a five-day window is safe, so -15
    // through -20 is ours. A day outside it is not wrong by construction, but
    // it is almost always a date typed from memory rather than a chosen lane.
    const int day = beginDate % 100;
    if ( day < 15 || day > 20 )
        LOG_WARN << "StFttDb::surveyFileName: " << tableName << " day " << day
                 << " is outside the 15-20 lane window. In that month the "
                 << "alignment lane would be " << (beginDate / 100) * 100 + 16
                 << ", but check the MONTH too: Run 22 is 20211016, Run 23 "
                 << "20230416, Run 24 20231216, Run 25 20241216" << endm;

    TString d = ( dir && dir[0] ) ? dir : ".";
    return TString::Format( "%s/%s.%08d.%06d.C", d.Data(), tableName, beginDate, iteration );
}

//_____________________________________________________________________________
bool StFttDb::checkSurveyPars( const char *tableName, int nRows, const double *par )
{
    if ( !par || nRows <= 0 ) {
        LOG_ERROR << "StFttDb::checkSurveyPars: no parameters for " << tableName << endm;
        return false;
    }
    // Loose on purpose: these catch a unit mistake, not a real misalignment. A
    // genuine sTGC pentagon offset is O(1 cm) -- bigger than the FST's, which is
    // why this threshold is not the same number -- and a genuine angle O(1e-3).
    const double kMaxTr  = 10.0;   // cm; measured Run22-vs-Run24 spread is 0.5-1.4
    const double kMaxRot = 0.05;   // rad ~ 3 deg; beyond this "small angle" is a lie
    int nBad = 0;
    for ( int ir = 0; ir < nRows; ir++ ) {
        const double *p = par + 6 * ir;
        for ( int ic = 0; ic < 6; ic++ )
            if ( !TMath::Finite( p[ic] ) ) {
                LOG_ERROR << "StFttDb::checkSurveyPars: " << tableName << " row " << ir
                          << " column " << ic << " is not finite" << endm;
                nBad++;
            }
        for ( int it = 0; it < 3; it++ )
            if ( TMath::Abs( p[it] ) > kMaxTr ) {
                LOG_ERROR << "StFttDb::checkSurveyPars: " << tableName << " row " << ir
                          << " translation " << p[it] << " cm exceeds " << kMaxTr
                          << " cm -- is this millimetres?" << endm;
                nBad++;
            }
        for ( int ia = 3; ia < 6; ia++ )
            if ( TMath::Abs( p[ia] ) > kMaxRot ) {
                LOG_ERROR << "StFttDb::checkSurveyPars: " << tableName << " row " << ir
                          << " angle " << p[ia] << " rad exceeds " << kMaxRot
                          << " rad -- is this milliradians, or degrees?" << endm;
                nBad++;
            }
    }
    if ( nBad ) {
        LOG_ERROR << "StFttDb::checkSurveyPars: " << nBad << " bad value(s) in "
                  << tableName << "; NOT writing a table" << endm;
        return false;
    }
    return true;
}

//_____________________________________________________________________________
bool StFttDb::writeSurveyTableC( const char *fileName, const char *tableName,
                                 int nRows, const double *par,
                                 const double *sig, const char *provenance )
{
    if ( !checkSurveyPars( tableName, nRows, par ) ) return false;

    // Convert (du,dv,dw,alpha,beta,gamma) to the exact orthonormal
    // Rz(gamma)Ry(beta)Rx(alpha) and hand it to the ONE emitter, so a composed
    // table and a from-scratch table cannot drift apart in how they are written.
    double *rot = new double[ 9 * nRows ];
    double *tr  = new double[ 3 * nRows ];
    for ( int ir = 0; ir < nRows; ir++ ) {
        const double *p = par + 6 * ir;
        const double ca = TMath::Cos( p[3] ), sa = TMath::Sin( p[3] );
        const double cb = TMath::Cos( p[4] ), sb = TMath::Sin( p[4] );
        const double cg = TMath::Cos( p[5] ), sg = TMath::Sin( p[5] );
        double *r = rot + 9 * ir;
        r[0] =  cg * cb;  r[1] = cg * sb * sa - sg * ca;  r[2] = cg * sb * ca + sg * sa;
        r[3] =  sg * cb;  r[4] = sg * sb * sa + cg * ca;  r[5] = sg * sb * ca - cg * sa;
        r[6] = -sb;       r[7] = cb * sa;                 r[8] = cb * ca;
        tr[ 3 * ir ]     = p[0];
        tr[ 3 * ir + 1 ] = p[1];
        tr[ 3 * ir + 2 ] = p[2];
    }
    const bool okw = writeSurveyTableRT( fileName, tableName, nRows, rot, tr,
                                         sig, provenance, par );
    delete [] rot;
    delete [] tr;
    return okw;
}

//_____________________________________________________________________________
bool StFttDb::writeSurveyTableRT( const char *fileName, const char *tableName,
                                  int nRows, const double *rot, const double *tr,
                                  const double *sig, const char *provenance,
                                  const double *parForComment )
{
    if ( !rot || !tr ) {
        LOG_ERROR << "StFttDb::writeSurveyTableRT: null rotation or translation" << endm;
        return false;
    }

    // The row count is a property of the TABLE, not of the caller. A table
    // written with the wrong number of rows loads and is then applied to the
    // wrong elements, which is silent, so refuse here rather than warn.
    const int nWant = surveyTableRows( tableName );
    if ( nWant < 0 ) {
        LOG_ERROR << "StFttDb::writeSurveyTableRT: " << tableName
                  << " is not one of stgcOnTpc, stationOnStgc, pentOnStation" << endm;
        return false;
    }
    if ( nRows != nWant ) {
        LOG_ERROR << "StFttDb::writeSurveyTableRT: " << tableName << " has "
                  << nWant << " rows, not " << nRows << " -- nothing written" << endm;
        return false;
    }

    std::ofstream out( fileName );
    if ( !out ) {
        LOG_ERROR << "StFttDb::writeSurveyTableRT: cannot open " << fileName << endm;
        return false;
    }

    TString stamp;
    {   time_t tnow = time( 0 );
        struct tm tmv;
        localtime_r( &tnow, &tmv );
        char buf[64];
        strftime( buf, sizeof(buf), "%Y-%m-%d %H:%M:%S %Z", &tmv );
        stamp = buf;
    }

    out << "// " << tableName << " -- Geometry/ftt Survey table\n"
        << "//\n"
        << "// GENERATED by StFttDb::writeSurveyTableRT() on " << stamp << ".\n"
        << "// Do not hand-edit: regenerate, so the conventions below stay enforced.\n"
        << "//\n"
        << "// Provenance: " << ( (provenance && provenance[0]) ? provenance : "(not stated)" ) << "\n"
        << "//\n"
        << "// CONVENTION. Each row is a small misalignment of the element in its own\n"
        << "// local frame, given as (du, dv, dw) in CENTIMETRES and (alpha, beta,\n"
        << "// gamma) in RADIANS, with alpha and beta tilting the plane out of w and\n"
        << "// gamma rotating it in plane. The rotation written below is the exact\n"
        << "// orthonormal Rz(gamma)Ry(beta)Rx(alpha), which to first order is the\n"
        << "// Survey table's own small-angle form\n"
        << "//     R ~ ( 1 -gamma beta ; gamma 1 -alpha ; -beta alpha 1 )\n"
        << "// and the translation is t = (du, dv, dw). m = R*l + t, local to master.\n"
        << "//\n"
        << "// ROW ORDER IS WHAT PLACES AN ELEMENT. StFttDb reads these tables by row\n"
        << "// POSITION, and AGML's <Misalign row=\"N\"/> indexes the same way, so a\n"
        << "// permuted table is applied to the WRONG elements with no warning\n"
        << "// anywhere. (The FST is the other way round -- its fstSensorOnWedge rows\n"
        << "// are found BY their Id column, so there, order does not matter.)\n"
        << "//\n"
        << "// Id IS STILL READ, and it is ONE-BASED: fttGeometry_db.C uses each row's\n"
        << "// Id as the elementID it stores under, and Geometry_ftt's element lists are\n"
        << "// PentIDs 1-16 and StationIDs 1-4. So Id = row + 1 here, and it must stay\n"
        << "// consistent with the position -- a row in the right place with the wrong\n"
        << "// Id is stored against the wrong element.\n"
        << "//\n";

    if ( TString(tableName) == "pentOnStation" )
        out << "// row = 4*station + pent, station 0-3, pent 0-3 -- and PENT IS NOT QUAD.\n"
            << "// AGML orders the four pentagons A,D,C,B by rotation about z while\n"
            << "// StFttDb numbers its quadrants A,B,C,D, so the permutation {0,3,2,1}\n"
            << "// stands between a fit (per quadrant) and a row (per pentagon). Build\n"
            << "// the row with StFttDb::surveyRow(station, quad) and never by hand.\n"
            << "// " << 4 * (int)nPlane << " rows, one per chamber. The row is ALSO the AGML\n"
            << "// chamber number STFM_<row+1> and the genfit plane index the tracker\n"
            << "// stores, so all three are the same number.\n//\n";
    if ( TString(tableName) == "stationOnStgc" )
        out << "// row = station, 0-3. One row per sTGC station.\n//\n";
    if ( TString(tableName) == "stgcOnTpc" )
        out << "// A single row: the whole sTGC inside the TPC frame.\n//\n";

    if ( !sig )
        out << "// NOTE: no uncertainties were supplied, so sigmaRot*/sigmaTr* are all\n"
            << "// zero. Zero here means UNKNOWN, not perfectly known.\n//\n";

    out << "\n#include \"tables/St_Survey_Table.h\"\n\n"
        << "TDataSet *CreateTable() {\n"
        << "    if (!TClass::GetClass(\"St_Survey\")) return 0;\n"
        << "    Survey_st row;\n"
        << "    St_Survey *tableSet = new St_Survey(\"" << tableName << "\"," << nRows << ");\n\n";

    for ( int ir = 0; ir < nRows; ir++ ) {
        const double *r = rot + 9 * ir;
        const double t0 = tr[ 3 * ir ], t1 = tr[ 3 * ir + 1 ], t2 = tr[ 3 * ir + 2 ];

        // Say which element the row IS, in the numbering a person uses, so the
        // generated file can be read without the permutation in your head.
        TString what;
        if ( nWant == 4 * (int)nPlane ) {
            int st = -1, qd = -1;
            if ( surveyRowToStationQuad( ir, st, qd ) )
                what = TString::Format( "station %d (0-based), pent %d = quadrant %c",
                                        st, ir % 4, (char)('A' + qd) );
        } else if ( nWant == (int)nPlane ) {
            what = TString::Format( "station %d (0-based)", ir );
        } else {
            what = "the whole sTGC on the TPC";
        }

        out << "    // row " << ir << ": " << what.Data() << "\n";
        if ( parForComment ) {
            const double *p = parForComment + 6 * ir;
            out << "    //   du " << p[0] << "  dv " << p[1] << "  dw " << p[2]
                << " cm   alpha " << p[3] << "  beta " << p[4] << "  gamma " << p[5]
                << " rad\n";
        }
        out << "    memset(&row,0,tableSet->GetRowSize());\n";
        out << "    row.r00 = " << r[0] << "; row.r01 = " << r[1] << "; row.r02 = " << r[2] << ";\n";
        out << "    row.r10 = " << r[3] << "; row.r11 = " << r[4] << "; row.r12 = " << r[5] << ";\n";
        out << "    row.r20 = " << r[6] << "; row.r21 = " << r[7] << "; row.r22 = " << r[8] << ";\n";
        out << "    row.t0 = " << t0 << "; row.t1 = " << t1 << "; row.t2 = " << t2 << ";\n";
        if ( sig ) {
            const double *g = sig + 6 * ir;
            out << "    row.sigmaTrX = " << g[0] << "; row.sigmaTrY = " << g[1]
                << "; row.sigmaTrZ = " << g[2] << ";\n";
            out << "    row.sigmaRotX = " << g[3] << "; row.sigmaRotY = " << g[4]
                << "; row.sigmaRotZ = " << g[5] << ";\n";
        }
        // Id IS READ BACK, and it is ONE-BASED. fttGeometry_db.C takes each
        // row's Id as its elementID when storing, and Geometry_ftt's element
        // lists are PentIDs 1-16 and StationIDs 1-4. Writing the 0-based row
        // here would store every row one off -- elementID 0 is invisible to
        // every read and the last element would simply be missing -- and we
        // hold INSERT but not DELETE, so it could not be cleaned up afterwards.
        // Every existing file in macro/Geometry/ftt numbers from 1; match them.
        out << "    row.Id = " << ir + 1 << ";\n";
        out << "    tableSet->AddAt(&row);\n\n";
    }

    out << "    return (TDataSet *)tableSet;\n}\n";
    out.close();

    LOG_INFO << "StFttDb::writeSurveyTableRT: wrote " << nRows << " rows to "
             << fileName << endm;
    return true;
}

//_____________________________________________________________________________
Int_t StFttDb::getStationFromG2TVolumeId( Int_t volumeId )
{
    if ( volumeId < 1 ) return -1;

    const Int_t station = volumeId / 100;

    if ( station < 0 || station >= (Int_t)nPlane ) return -1;

    return station;
}
//_____________________________________________________________________________
Int_t StFttDb::getLayerFromG2TVolumeId( Int_t volumeId )
{
    if ( getStationFromG2TVolumeId( volumeId ) < 0 ) return -1;

    const Int_t layer = volumeId % 10;

    if ( layer < 1 || layer > 2 ) return -1;

    return layer;
}
//_____________________________________________________________________________
// Even volume_id is layer 2, the +z (FRONT, away from the IP) foil; odd is layer
// 1, the -z (BACK) one, in every quadrant -- that parity names the FOIL.
//
// What it returns is the CHAMBER-LOCAL orientation, which is the convention
// StFttFastSimMaker and StFttClusterPointMaker::MakeGeantPoints() use. That is
// NOT the label getOrientation() derives from the cabling on real data: the two
// disagree in quadrants A and C. Which of them describes the physical strip
// direction there is still open, so this deliberately does not try to reconcile
// them -- the foil, which is what the z needs, is carried separately on the raw
// hit and does not depend on the answer.
Int_t StFttDb::getOrientationFromG2TVolumeId( Int_t volumeId )
{
    if ( getLayerFromG2TVolumeId( volumeId ) < 0 ) return -1;

    return ( volumeId % 2 == 0 ) ? kFttVertical : kFttHorizontal;
}
