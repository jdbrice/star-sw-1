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
// cm. StgmGeo1.xml: PENT_hcdz/2 + PENT_dz + PENT_gdz/2 with PENT_dz = 0.1593,
// PENT_gdz = 2*PENT_dz, PENT_hcdz = PENT_dz/0.3. The two gas foils sit at -+this.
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
double StFttDb::X_shift_QuadA[] = {8.09, 8.34, 6.62,7.54 };//mm 
double StFttDb::X_shift_QuadB[] = {112.74, 112.14, 113.30, 113.49};//mm 
double StFttDb::X_shift_QuadC[] = {-107.51, -108.22, -109.87, -108.91};//mm 
double StFttDb::X_shift_QuadD[] = {-3.69, -4.96, -4.36, -3.75};//mm 
double StFttDb::Y_shift_QuadA[] = {95.34, 94.33, 96.03, 95.01};//mm 
double StFttDb::Y_shift_QuadB[] = {84.24, 83.37, 83.61, 83.81};//mm
double StFttDb::Y_shift_QuadC[] = {83.60, 83.42, 84.37, 82.81};//mm
double StFttDb::Y_shift_QuadD[] = {95.70, 94.40, 95.55, 94.16};//mm
double StFttDb::YX_StripGroupEdge[] = {11.49, 172.29, 360.09};//mm 
double StFttDb::D_StripGroupEdge[] = {11.49};//mm 
double StFttDb::X_StripGroupEdge[] = {14.60, 172.29, 216.89, 315.4, 360.09, 410.9, 504.2, 548.7};//mm 
double StFttDb::Y_StripGroupEdge[] = {14.60, 172.29, 216.89, 315.4, 360.09, 410.9, 504.2, 548.7};//mm 


StFttDb::StFttDb(const char *name) : TDataSet(name) { resetGeometryToHardcoded(); }; 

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


// GEANT g2t volume_id -> StFttDb numbering.
//
//   volume_id = 100*station + 10*pentagon + layer
//
// Each station in StarVMC/Geometry/StgmGeo/StgmGeo1.xml places four STFM
// pentagons in turn inside STGM, and each pentagon holds two STMG gas layers, so
// station and pentagon are both 0-based and layer is 1 (front foil) or 2 (back).
// From g2t_stg_volume_id(): station = (numbv(1)-1)/4, plane = MOD(numbv(1)-1,4).
// Mind the names: what g2t calls "plane" is the PENTAGON. StFttDb's "plane" is
// the station, and the pentagon is the quadrant.
//
// AGML places the four pentagons of a station in rotation order A, D, C, B while
// StFttDb numbers quadrants A, B, C, D, so the two differ by a permutation.
// Re-measured on a 2pi electron-gun sample (script/fttQuadMap.C, 4152 hits,
// dev2022sm / sdt20211112.000004): the mean hit position of all 16
// (station, pentagon) cells lands in the quadrant this table gives, with
// A(+,+) B(+,-) C(-,-) D(-,+) -- 16 of 16, no exceptions, on the geometry
// currently generated (iwedgem.ge.6 and the float zplane in libxgeometry).
//
// No -1 before the divides: 10*pentagon + layer <= 32 can never carry into the
// hundreds, so it would change nothing for a real volume_id while hiding a bad
// one -- 400 would decode as station 3 and slip past the range check.
Int_t StFttDb::getStationFromG2TVolumeId( Int_t volumeId ) const
{
   if ( volumeId < 1 ) return -1;

   const Int_t station = volumeId / 100;

   if ( station < 0 || station >= (Int_t)nPlane ) return -1;

   return station;
}
//_____________________________________________________________________________
Int_t StFttDb::getQuadFromG2TVolumeId( Int_t volumeId ) const
{
   if ( getStationFromG2TVolumeId( volumeId ) < 0 ) return -1;

   const Int_t agmlQuad = ( volumeId / 10 ) % 10;

   if ( agmlQuad < 0 || agmlQuad >= (Int_t)nQuadPerPlane ) return -1;

   static const Int_t kAgmlToDbQuadrant[4] = { 0, 3, 2, 1 };   // A, D, C, B

   return kAgmlToDbQuadrant[ agmlQuad ];
}
//_____________________________________________________________________________
Int_t StFttDb::getLayerFromG2TVolumeId( Int_t volumeId ) const
{
   if ( getQuadFromG2TVolumeId( volumeId ) < 0 ) return -1;

   const Int_t layer = volumeId % 10;

   if ( layer < 1 || layer > 2 ) return -1;

   return layer;
}
//_____________________________________________________________________________
// Even volume_id = vertical/X strips, odd = horizontal/Y strips, the same
// convention StFttClusterPointMaker::MakeGeantPoints() and StFttFastSimMaker use.
Int_t StFttDb::getOrientationFromG2TVolumeId( Int_t volumeId ) const
{
   if ( getLayerFromG2TVolumeId( volumeId ) < 0 ) return -1;

   return ( volumeId % 2 == 0 ) ? kFttVertical : kFttHorizontal;
}
//_____________________________________________________________________________
Int_t StFttDb::layerFromOrientation( UChar_t orientation )
{
   // The diagonal strips share a foil with the primary strips of the same sense
   // (StFttSlowSimMaker.cxx: "Vertical+DiagonalV = front foil,
   // Horizontal+DiagonalH = back foil"), so both map to the same layer.
   // Layer 2 is the one getOrientationFromG2TVolumeId() calls Vertical, since
   // an even volume_id is an even layer digit.
   if ( kFttVertical   == orientation || kFttDiagonalV == orientation ) return 2;
   if ( kFttHorizontal == orientation || kFttDiagonalH == orientation ) return 1;
   return -1;
}
//_____________________________________________________________________________
double StFttDb::layerZOffset( int layer )
{
   // Signed, in the pentagon's own frame: layer 1 is the -z foil, layer 2 the +z
   // one, measured over all 16 (station, quadrant) cells with script/zOffsetMap.C.
   if ( 1 == layer ) return -foilZOffset;
   if ( 2 == layer ) return +foilZOffset;
   return 0.0;
}
//_____________________________________________________________________________
double StFttDb::orientationZOffset( UChar_t orientation )
{
   return layerZOffset( layerFromOrientation( orientation ) );
}
//_____________________________________________________________________________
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

    mMap.clear();
    if ( !inf ) {
        LOG_WARN << "sTGC Hardware map file not found" << endm;
        return;
    }

    rMap.clear();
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

//read the strip center file to get the position information
//for the local coordinate, zero point will be the pin hole, that may changed depends on survey result
bool StFttDb::loadStripCenterFromFile( std::string fn ){
    std::ifstream inf;
    if (mDebug)
        {
            printf( "Opening file: %s \n", fn.c_str());
        }
    inf.open( fn.c_str() );
    if ( !inf ) {
        LOG_WARN << "Strip center file not found" << endm;
        return kFALSE;
    }
    std::string st1 = "Row1";
    std::string st2 = "Row4";

    //check the input file, input file should be Row1 or Row4
    //Row1 for H&V; Row4 for Diagonal
    size_t idx1 = fn.find(st1);
    size_t idx2 = fn.find(st2);
    if( idx1 == string::npos && idx2 == string::npos )
    {
        cout<< "Wrong Input Strip Center File !!!!!!!!!!!" << endl;
        return kFALSE;
    }

    if ( idx1 == string::npos ) // load the Row4(Diagonal)
    {
        scMapDiag.clear();

        //File Header
        std::string nStrip;
        std::string StripCenter;
        inf >> nStrip >> StripCenter;
        if (mDebug)
        {
            printf( "File Header: %s, %s", nStrip.c_str(), StripCenter.c_str());
        }

        //read strip Center info
        int n_strip; Float_t pos_strip_center;
        while (inf >> nStrip >> StripCenter)
        {
            n_strip = atoi(nStrip.c_str());
            pos_strip_center = atof(StripCenter.c_str());

            scMapDiag[n_strip] = pos_strip_center;
        }

    }

    if ( idx2 == string::npos ) // load the Row1(H&V)
    {
        scMapXY.clear();

        //File Header
        std::string nStrip, StripCenter;
        inf >> nStrip >> StripCenter;
        if (mDebug)
        {
            printf( "File Header: %s, %s", nStrip.c_str(), StripCenter.c_str());
        }

        //read strip Center info
        int n_strip; Float_t pos_strip_center;
        while (inf >> nStrip >> StripCenter)
        {
            n_strip = atoi(nStrip.c_str());
            pos_strip_center = atof(StripCenter.c_str());

            scMapXY[n_strip] = pos_strip_center;
        }

    }

    inf.close();
    return kTRUE;
}

//read the strip edge file, it will be used for reject ghost hits
//for the local coordinate, zero point will be the pin hole, that may changed depends on survey result
bool StFttDb::loadStripEdgeFromFile( std::string fn ){
    std::ifstream inf;
    if (mDebug)
        {
            printf( "Opening file: %s \n", fn.c_str());
        }
    inf.open( fn.c_str() );
    if ( !inf ) {
        LOG_WARN << "sTGC Strip edge file not found" << endm;
        return kFALSE;
    }
    std::string st1 = "Row4_edge";

    //check the input file, input file should include Row4_edge
    //Row4 for Diagonal
    size_t idx1 = fn.find(st1);
    if( idx1 == string::npos)
    {
        LOG_ERROR << "Wrong Input Strip Edge File !!!!!!!!!!!" << endm;
        return kFALSE;
    }

    if ( idx1 != string::npos ) // load the Row4(Diagonal)
    {
        seMapDiagLeft.clear();
        seMapDiagRight.clear();

        //File Header
        std::string nStrip, StripEdge_L, StripEdge_R;
        inf >> nStrip >> StripEdge_L >> StripEdge_R;
        if (mDebug)
        {
            printf( "File Header: %s, %s, %s", nStrip.c_str(), StripEdge_L.c_str(), StripEdge_R.c_str());
        }

        //read strip Center info
        int n_strip; Float_t pos_strip_edge_L, pos_strip_edge_R;
        while (inf >> nStrip >> StripEdge_L >> StripEdge_R)
        {
            n_strip = atoi(nStrip.c_str());
            pos_strip_edge_L = atof(StripEdge_L.c_str());
            pos_strip_edge_R = atof(StripEdge_R.c_str());

            seMapDiagLeft[n_strip] = pos_strip_edge_L;
            seMapDiagRight[n_strip] = pos_strip_edge_R;
        }

    }

    inf.close();
    LOG_INFO << "sTGC Strip Edges loaded from File: " << fn << endm;
    return kTRUE;
}

//load the strip length information from the files. this will be used to set as the sigma along the strip direction 
bool StFttDb::loadStripLengthFromFile( std::string fn ){
    std::ifstream inf;
    if (mDebug)
        {
            printf( "Opening file: %s \n", fn.c_str());
        }
    inf.open( fn.c_str() );
    if ( !inf ) {
        LOG_WARN << "sTGC Stirp length file not found" << endm;
        return kFALSE;
    }
    std::string st1 = "Row1";
    std::string st2 = "Row2";
    std::string st3 = "Row3";
    std::string st4 = "Row4";
    std::string st5 = "Row5";

    //check the input file, input file should be Row1 or Row4
    //Row1 for H&V; Row4 for Diagonal
    size_t idx1 = fn.find(st1);
    size_t idx2 = fn.find(st2);
    size_t idx3 = fn.find(st3);
    size_t idx4 = fn.find(st4);
    size_t idx5 = fn.find(st5);
    if( idx1 == string::npos && idx2 == string::npos  && idx3 == string::npos  && idx4 == string::npos  && idx5 == string::npos )
    {
        cout<< "Wrong Input Strip Length File !!!!!!!!!!!" << endl;
        return kFALSE;
    }

    if ( idx1 != string::npos ) // load the Row1(H/V with most strips)
    {
        slMapRow1.clear();

        //File Header
        std::string nStrip;
        std::string StripLength;
        inf >> nStrip >> StripLength;
        if (mDebug)
        {
            printf( "File Header: %s, %s", nStrip.c_str(), StripLength.c_str());
        }

        //read strip Center info
        int n_strip; Float_t pos_strip_length;
        while (inf >> nStrip >> StripLength)
        {
            n_strip = atoi(nStrip.c_str());
            pos_strip_length = atof(StripLength.c_str());

            if (mDebug)
            {
                LOG_INFO << "Strip " << n_strip << " with Length" << pos_strip_length << endm;
            }
            slMapRow1[n_strip] = pos_strip_length;
        }
    }

    if ( idx2 != string::npos ) // load the Row2(H/V with second largest strip group)
    {
        slMapRow2.clear();

        //File Header
        std::string nStrip;
        std::string StripLength;
        inf >> nStrip >> StripLength;
        if (mDebug)
        {
            printf( "File Header: %s, %s", nStrip.c_str(), StripLength.c_str());
        }

        //read strip Center info
        int n_strip; Float_t pos_strip_length;
        while (inf >> nStrip >> StripLength)
        {
            n_strip = atoi(nStrip.c_str());
            pos_strip_length = atof(StripLength.c_str());

            if (mDebug)
            {
                LOG_INFO << "Strip " << n_strip << " with Length" << pos_strip_length << endm;
            }
            slMapRow2[n_strip] = pos_strip_length;
        }
    }

    if ( idx3 != string::npos ) // load the Row3(H/V with third largest strip group)
    {
        slMapRow3.clear();

        //File Header
        std::string nStrip;
        std::string StripLength;
        inf >> nStrip >> StripLength;
        if (mDebug)
        {
            printf( "File Header: %s, %s", nStrip.c_str(), StripLength.c_str());
        }

        //read strip Center info
        int n_strip; Float_t pos_strip_length;
        while (inf >> nStrip >> StripLength)
        {
            n_strip = atoi(nStrip.c_str());
            pos_strip_length = atof(StripLength.c_str());

            if (mDebug)
            {
                LOG_INFO << "Strip " << n_strip << " with Length" << pos_strip_length << endm;
            }
            slMapRow3[n_strip] = pos_strip_length;
        }
    }

    if ( idx4 != string::npos ) // load the Row4(digonal with largest strips)
    {
        slMapRow4.clear();

        //File Header
        std::string nStrip;
        std::string StripLength;
        inf >> nStrip >> StripLength;
        if (mDebug)
        {
            printf( "File Header: %s, %s", nStrip.c_str(), StripLength.c_str());
        }

        //read strip Center info
        int n_strip; Float_t pos_strip_length;
        while (inf >> nStrip >> StripLength)
        {
            n_strip = atoi(nStrip.c_str());
            pos_strip_length = atof(StripLength.c_str());

            if (mDebug)
            {
                LOG_INFO << "Strip " << n_strip << " with Length" << pos_strip_length << endm;
            }
            slMapRow4[n_strip] = pos_strip_length;
        }
    }

    if ( idx5 != string::npos ) // load the Row5(digonal with second largest strips)
    {
        slMapRow5.clear();

        //File Header
        std::string nStrip;
        std::string StripLength;
        inf >> nStrip >> StripLength;
        if (mDebug)
        {
            printf( "File Header: %s, %s", nStrip.c_str(), StripLength.c_str());
        }

        //read strip Center info
        int n_strip; Float_t pos_strip_length;
        while (inf >> nStrip >> StripLength)
        {
            n_strip = atoi(nStrip.c_str());
            pos_strip_length = atof(StripLength.c_str());

            if (mDebug)
            {
                LOG_INFO << "Strip " << n_strip << " with Length" << pos_strip_length << endm;
            }
            slMapRow5[n_strip] = pos_strip_length;
        }
    }

    inf.close();
    LOG_INFO << "sTGC Strip Edges loaded from File: " << fn << endm;
    return kTRUE;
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
//
// REVERTED to original (2026-07-22, akio+Claude): a full H<->V swap of this
// formula was tested at big statistics (script/checkAllExcessQuad.C,
// fttgeom/real_data_excess_check.html) and found NOT to produce a clean
// signal relocation -- traced the full chain (StFttClusterMaker's
// hStripsPerRob/vStripsPerRob bucketing -> FindClusters, identical
// algorithm on both streams -> StFttClusterPointMaker::MakeLocalPoints,
// which assigns the SAME orientation-agnostic clu->x() [=strip*3.2-1.6,
// StFttClusterMaker.cxx CalculateClusterInfo] to global X for kFttVertical
// or global Y for kFttHorizontal) -- a clean swap of this formula SHOULD
// have caused the FST-blind diagnostic's V and H populations to trade
// places entirely (same physical hits, relabeled). They didn't -- both
// states show real but somewhat weaker peaks in the SAME slots, not a
// trade. This means either the real bug isn't a clean global parity-based
// mislabeling (this formula may need per-FEB correction, not a blanket
// flip), or something else not yet traced explains the mismatch. See
// script/testXYMirror.C (2026-07-22) for a cleaner, isolated test that
// mirrors X<->Y purely in the FST-blind diagnostic, without touching this
// formula/clustering/real point objects at all.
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

// The chamber centre is exactly the origin getGloablOffset_ClusterPoint hands
// out for that station/quadrant: mXShift/mYShift in MILLIMETRES and mZLoc in
// centimetres, which is why x and y are divided by 10 here and z is not.
// Those are the DB-driven values (AGML nominal + survey), so a plane built from
// this moves with an alignment iteration instead of being pinned to whatever
// fGeom.root happened to be built from.
//
// Deliberately no rotation: the pentagons are placed by rotation about z, but a
// chamber plane's normal is along z either way, so the plane is the same plane.
// The rotation matters for the in-plane strip direction, and that is
// quadToGlobal()'s job, not this one.
bool StFttDb::chamberCentre( int row, TVector3 &o ) const {
    int station = -1, quad = -1;
    if ( !surveyRowToStationQuad( row, station, quad ) ) return false;
    o.SetXYZ( mXShift[quad][station] / 10.0,   // mm -> cm
              mYShift[quad][station] / 10.0,   // mm -> cm
              mZLoc  [quad][station] );        // already cm
    return true;
}

bool StFttDb::surveyRowToStationQuad( int row, int &station, int &quad ) {
    if ( row < 0 || row >= 4 * (int)nPlane ) return false;
    station = row / 4;
    quad    = pentToQuad( row % 4 );
    return quad >= 0;
}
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
    buildQuadMatrices();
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
    Survey_st *glob = fttSurveyRow( stgcOnTpc, 0, "stgcOnTpc" );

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
    buildQuadMatrices();
    mGeoFromDb = true;

    const char *qn[4] = { "A", "B", "C", "D" };
    LOG_INFO << "StFttDb: quadrant offsets built from AGML placeholder + DB survey tables"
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

//_____________________________________________________________________________
// Build the quadrant-local -> global transform for every (quadrant, station).
//
// AGML places pentagon `pent` of a station with a rotation about z, then the
// <Misalign> tags of that placement, then the station placement and its own
// misalignment. quad->pent is {0,3,2,1}, the A,B,C,D vs A,D,C,B ordering
// measured in script/fttQuadConvention.C.
//
// The translation part is mXShift/mYShift/mZLoc, which the loaders have already
// built as "AGML placeholder + survey levels". Composing them as a product with
// the rotation (rather than adding, then reflecting) is what fixes quadrants B
// and D. When a survey row acquires a real rotation, or a level such as
// TpcPosition is added, it multiplies in here and nothing else changes.
void StFttDb::buildQuadMatrices()
{
    // AGML's four pentagon rotations, in pent order, from StgmGeo1.xml
    static const double kPentRot[4][9] = {
        {  1, 0, 0,   0, 1, 0,   0, 0, 1 },   // pent 0 : identity
        {  0,-1, 0,   1, 0, 0,   0, 0, 1 },   // pent 1 : +90 about z
        { -1, 0, 0,   0,-1, 0,   0, 0, 1 },   // pent 2 : 180
        {  0, 1, 0,  -1, 0, 0,   0, 0, 1 }    // pent 3 : -90
    };

    for ( size_t iq = 0; iq < nQuadPerPlane; iq++ ) {
        for ( size_t ip = 0; ip < nPlane; ip++ ) {
            TGeoHMatrix m;
            m.Clear();
            m.SetRotation( const_cast<double*>( kPentRot[ quadToPent( (int)iq ) ] ) );
            // mXShift/mYShift are mm, mZLoc is already cm; TGeo wants cm
            double tr[3] = { mXShift[iq][ip] / 10.0, mYShift[iq][ip] / 10.0, mZLoc[iq][ip] };
            m.SetTranslation( tr );
            mQuadToGlobal[iq][ip] = m;
        }
    }
}

//_____________________________________________________________________________
const TGeoHMatrix& StFttDb::quadToGlobal( int quad, int plane ) const
{
    static TGeoHMatrix unit;
    if ( quad < 0 || quad >= (int)nQuadPerPlane || plane < 0 || plane >= (int)nPlane ) {
        unit.Clear();
        return unit;
    }
    return mQuadToGlobal[quad][plane];
}

//_____________________________________________________________________________
bool StFttDb::localToGlobal( UChar_t plane, UChar_t quad, const double l[3], double g[3] ) const
{
    if ( quad >= nQuadPerPlane || plane >= nPlane ) return false;
    mQuadToGlobal[quad][plane].LocalToMaster( l, g );
    return true;
}

//_____________________________________________________________________________
bool StFttDb::globalToLocal( UChar_t plane, UChar_t quad, const double g[3], double l[3] ) const
{
    if ( quad >= nQuadPerPlane || plane >= nPlane ) return false;
    mQuadToGlobal[quad][plane].MasterToLocal( g, l );
    return true;
}

// See the block comment in StFttDb.h for where the swap comes from.
bool StFttDb::agmlQuadLocalToDbLocal( UChar_t plane, UChar_t quad,
                                      const double a[3], double d[3] ) const
{
    if ( quad >= nQuadPerPlane || plane >= nPlane ) return false;
    if ( !mGeoFromDb ) {
        LOG_WARN << "StFttDb::agmlQuadLocalToDbLocal needs the DB geometry: the two frames "
                 << "share an origin only when both are built from the same survey tables. "
                 << "In hardcoded mode they are 8-48 mm apart, so refusing." << endm;
        return false;
    }
    // quadrants B and D: AGML's +-90 degree rotation against StFttDb's reflection
    const bool swap = ( quad == 1 || quad == 3 );
    const double ax = a[0], ay = a[1];      // alias-safe: a and d may be the same array
    d[0] = swap ? ay : ax;
    d[1] = swap ? ax : ay;
    d[2] = a[2];
    return true;
}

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
        // upper quadrants are not displace
        // there have a issue, for the xy shift, the unit is mm, but for the z, the unit is cm 
        // for Z location, suppose that z at the center of the chamber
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
                                UChar_t orientation ){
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

    // upper quadrants are not displace
    // there have a issue, for the xy shift, the unit is mm, but for the z, the unit is cm 
    if ( quad < nQuadPerPlane && plane < nPlane ) {
        dx = mXShift[quad][plane];
        dy = mYShift[quad][plane];
        dz = mZLoc[quad][plane];
    }

    // Which of the pentagon's two gas foils this measurement was made on. Added
    // to the plane z, which is the pentagon CENTRE, not a foil. Adding it here is
    // correct only because sz is +1 and this path applies no rotation: if the
    // per-quadrant tilts (up to 8.2 mrad, see note_stgc_survey_20261001.txt) are
    // ever adopted, this offset has to move INSIDE the rotation -- it is a
    // displacement along the chamber normal, not along global z.
    dz += orientationZOffset( orientation );

    // these are the reflections of a pentagon into the symmetric shape for quadrants A, B, C, D
    if ( quad == 1 )
        sy = -1.0;
    else if ( quad == 2 ){
        sx = -1.0;
        sy = -1.0;
    } else if ( quad == 3 )
        sx = -1.0;

}