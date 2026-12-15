#ifndef FWD_GEOM_UTILS_H
#define FWD_GEOM_UTILS_H

#include "TGeoVolume.h"
#include "TGeoNode.h"
#include "TGeoMatrix.h"
#include "TGeoShape.h"
#include "TGeoNavigator.h"

class FwdGeomUtils {
    public:



        FwdGeomUtils( TGeoManager * gMan ) {
            if ( gMan != nullptr ){
                _navigator = gMan->AddNavigator();
                _gMan = gMan;
            }
        }

        ~FwdGeomUtils(){
            if ( _gMan != nullptr && _navigator != nullptr){
                _gMan->RemoveNavigator( _navigator );
            }
        }

        bool cd( const char* path ){
            // Change to the specified path
            bool ret = _navigator -> cd(path);
            // If successful, set the node, the volume, and the GLOBAL transformation
            // for the requested node.  Otherwise, invalidate these
            if ( ret ) {
                _matrix = _navigator->GetCurrentMatrix();
                _node   = _navigator->GetCurrentNode();
                _volume = _node->GetVolume();
            } else {
                _matrix = 0; _node = 0; _volume = 0;
            }
            return ret;
        }

        vector<double> fttZ( vector<double> defaultZ ) {
            double z0 = fttZ(0);
            if ( z0 > 1.0 ) { // returns 0 on faiure
                vector<double> z = {z0, fttZ(1), fttZ(2), fttZ(3)};
                return z;
            }
            return defaultZ;
        }
        double fttZ( int index ) {

            // This ftt_z_delta is needed to match the z location of hits (midpint of active volume?) to the z location of the mother volume.
            // NOTE: It may be possible to improve this when the higher precision FTT geometry model is added
            const double ftt_z_delta = -0.5825245;
            stringstream spath;
            spath << "/HALL_1/CAVE_1/STGM_1/STFM_" << (index + 1) * 4 << "/";
            bool can = cd( spath.str().c_str() );
            if ( can && _matrix != nullptr ){
                return _matrix->GetTranslation()[2] + ftt_z_delta;
            }
            return 0.0;
        }




        // ---------------------------------------------------------------------
        // sTGC CHAMBER lookups, straight from the built geometry.
        //
        // These replace getFttQuadrant(), which returned one of the two GAS
        // layers of a pentagon and so implied 32 planes. The tracker wants one
        // plane per chamber, 16 of them, because that is what the FTT point z
        // from StFttDb refers to -- the chamber centre, not a gas layer.
        //
        // The chamber INDEX convention is not here: it is StFttDb::surveyRow(),
        // which owns the quadrant <-> pentagon permutation. These two functions
        // are pure geometry queries and nothing else.
        // ---------------------------------------------------------------------
        TVector3 getFttChamber( int index, TVector3 &u, TVector3 &v ){
            stringstream spath;
            spath << "/HALL_1/CAVE_1/STGM_1/STFM_" << (index + 1) << "/";
            if ( cd( spath.str().c_str() ) && _matrix != nullptr ){
                const double *R = _matrix->GetRotationMatrix();   // row-major
                u.SetXYZ( R[0], R[3], R[6] );                     // column 0 = local x in global
                v.SetXYZ( R[1], R[4], R[7] );                     // column 1 = local y in global
                return TVector3( _matrix->GetTranslation()[0],
                                 _matrix->GetTranslation()[1],
                                 _matrix->GetTranslation()[2] );
            }
            LOG_ERROR << "FwdGeomUtils: no sTGC chamber for index " << index << endm;
            return TVector3(0,0,0);
        }

        // Chamber index of the pentagon containing a global point, or -1.
        // The GEANT loader does not carry a quadrant on the hit, so it asks the
        // geometry instead of decoding volume_id.
        //
        // ASK THE SHAPE. An earlier version of this tested a hardcoded local box
        // (0 < x,y < 61 cm, |z| < 5), and both halves of that were wrong against
        // the geometry as built. Measured on
        // fGeom.dev2022sm.misalign1.sdt20211112.000004.root, every STFM_n is a
        // TGeoShapeAssembly of seven TGeoTubeSeg layers with rmin 0, rmax 85,
        // phi 0-90, giving a local extent of
        //
        //     x in [0, 85]   y in [0, 85]   z in [-0.903, +0.903]
        //
        // so the 61 cm cut sliced off the outer part of every chamber -- local
        // (65,10,0) and (80,10,0) are both inside the real shape and both failed
        // it -- while |z| < 5 was five times looser than the chamber is thick.
        // The caller DROPS a hit that gets -1 back, so that cut was a silent
        // acceptance cut in simulation, with numbers matching neither the gas
        // volume nor the strip coverage.
        //
        // Contains() on the assembly is exact (it is the quarter-disc, not its
        // box) and needs no constants here. Two notes on using it:
        //
        //   the assembly's bounding box is computed lazily and reads (0,0,0)
        //   until ComputeBBox() is called -- so a Contains() test without that
        //   first silently rejects everything;
        //
        //   _matrix points into the navigator's current node and is only valid
        //   until the next cd(), so the cache keeps a COPY by value. The shape
        //   pointers belong to TGeoManager, which outlives the job.
        //
        // The cache also makes this cheap: it is called per GEANT hit, and the
        // previous form did up to 16 string-built cd() navigations each time.
        int fttChamberIndexAt( double x, double y, double z ){
            if ( !mChamberCacheOk ) buildFttChamberCache();

            const double g[3] = {x, y, z};
            for ( int i = 0; i < 16; i++ ){
                if ( mChamberShape[i] == nullptr ) continue;
                double l[3];
                mChamberToLocal[i].MasterToLocal( g, l );
                if ( mChamberShape[i]->Contains( l ) ) return i;
            }
            return -1;
        }

    protected:
        /// Snapshot the 16 sTGC chamber placements and shapes once. See
        /// fttChamberIndexAt() for why this is a copy and not a pointer.
        void buildFttChamberCache(){
            mChamberCacheOk = true;
            int nFound = 0;
            for ( int i = 0; i < 16; i++ ){
                mChamberShape[i] = nullptr;
                stringstream spath;
                spath << "/HALL_1/CAVE_1/STGM_1/STFM_" << (i + 1) << "/";
                if ( !cd( spath.str().c_str() ) || _matrix == nullptr || _volume == nullptr )
                    continue;
                mChamberToLocal[i] = *_matrix;          // by value, on purpose
                TGeoShape *sh = _volume->GetShape();
                if ( sh == nullptr ) continue;
                sh->ComputeBBox();                      // lazy; Contains() needs it
                mChamberShape[i] = sh;
                nFound++;
            }
            if ( nFound != 16 )
                LOG_ERROR << "FwdGeomUtils: found " << nFound << " of 16 sTGC chambers; "
                          << "GEANT FTT hits in the missing ones cannot be assigned a "
                          << "chamber plane and will be dropped" << endm;
        }

    public:

    protected:
    // sTGC chamber cache; see buildFttChamberCache()
    bool           mChamberCacheOk = false;
    TGeoHMatrix    mChamberToLocal[16];
    TGeoShape     *mChamberShape[16] = { nullptr };

    TGeoVolume    *_volume    = nullptr;
    TGeoNode      *_node      = nullptr;
    TGeoHMatrix   *_matrix    = nullptr;
    TGeoIterator  *_iter      = nullptr;
    TGeoNavigator *_navigator = nullptr;
    TGeoManager   *_gMan      = nullptr;
};

#endif
