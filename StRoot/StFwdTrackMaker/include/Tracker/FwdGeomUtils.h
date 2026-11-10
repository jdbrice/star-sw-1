#ifndef FWD_GEOM_UTILS_H
#define FWD_GEOM_UTILS_H

#include "TGeoVolume.h"
#include "TGeoNode.h"
#include "TGeoMatrix.h"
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
        // geometry instead of decoding volume_id.  The four pentagons of a
        // station are disjoint in x-y, so the local bounding box is enough.
        int fttChamberIndexAt( double x, double y, double z ){
            for ( int i = 0; i < 16; i++ ){
                stringstream spath;
                spath << "/HALL_1/CAVE_1/STGM_1/STFM_" << (i + 1) << "/";
                if ( !cd( spath.str().c_str() ) || _matrix == nullptr ) continue;
                double g[3] = {x, y, z}, l[3];
                _matrix->MasterToLocal( g, l );
                if ( l[0] > 0.0 && l[1] > 0.0 && l[0] < 61.0 && l[1] < 61.0 &&
                     fabs( l[2] ) < 5.0 ) return i;
            }
            return -1;
        }

    protected:
    TGeoVolume    *_volume    = nullptr;
    TGeoNode      *_node      = nullptr;
    TGeoHMatrix   *_matrix    = nullptr;
    TGeoIterator  *_iter      = nullptr;
    TGeoNavigator *_navigator = nullptr;
    TGeoManager   *_gMan      = nullptr;
};

#endif
