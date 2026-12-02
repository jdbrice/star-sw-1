#ifndef FWD_GEOM_UTILS_H
#define FWD_GEOM_UTILS_H

#include "TGeoVolume.h"
#include "TGeoNode.h"
#include "TGeoMatrix.h"
#include "TGeoShape.h"   // TGeoShape::Contains, for the sTGC chamber lookup
#include "TGeoNavigator.h"
#include "TGeoManager.h"   // TGeoManager / gGeoManager, used throughout this header
#include "TGeoTube.h"   // TGeoTubeSeg: the FST sensor shapes, used for their phi limits
#include "StEvent/StFstConsts.h"   // kFstNumSensors
#include "StMessMgr.h"             // LOG_INFO / LOG_WARN / LOG_ERROR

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

            // The STGM pentagon mother z, i.e. the CENTRE of the station, midway
            // between its two gas foils. No delta.
            //
            // This used to add a hardcoded ftt_z_delta = -0.5825245, which is the
            // foil half-separation with the sign of layer 1 -- so every station's
            // single z was biased onto one of its two foils. That number is
            // StFttDb's to own and it does:
            //     StFttDb::foilZOffset  = 0.5841 cm  (StgmGeo1.xml: PENT_hcdz/2 +
            //                             PENT_dz + PENT_gdz/2)
            //     StFttDb::layerZOffset( layer 1-2 ) -> -+foilZOffset
            // and since c0433886ee every FTT point is placed on the foil it was
            // measured on, per point, by getGloablOffset_ClusterPoint(). A single
            // number per station therefore has to be the centre, which is what the
            // mother node is; carrying one foil's offset here would double-count
            // for layer 1 and double the error for layer 2. Two values for one
            // quantity (0.5825245 here, 0.5841 there) is also how they drift.
            stringstream spath;
            spath << "/HALL_1/CAVE_1/STGM_1/STFM_" << (index + 1) * 4 << "/";
            bool can = cd( spath.str().c_str() );
            if ( can && _matrix != nullptr ){
                return _matrix->GetTranslation()[2];
            }
            return 0.0;
        }


        vector<double> fstZ( vector<double> defaultZ ) {
            double z0 = fstZ(0);
            if ( z0 > 1.0 ) { // returns 0 on faiure
                vector<double> z = {z0, fstZ(1), fstZ(2)};
                return z;
            }
            return defaultZ;
        }

        double fstZ( int index ) {
            // The disk's z, taken as the MEAN of that disk's 36 silicon nodes.
            //
            // Two things were wrong with reading /HALL_1/CAVE_1/FSTM_1/FSTD_<4+i>
            // and adding a hardcoded z_delta = 1.755:
            //
            //  1. FSTD exists only in FstmGeo.xml / FstmGeoS.xml. Every M variant
            //     -- FstmGeoM and FstmGeoSM, i.e. dev2022m, dev2022sm, dev2026,
            //     y2022c, ft2022c -- places the wedges straight into FSTM, so the
            //     cd() failed and this silently returned 0.0, which fstZ(defaults)
            //     turned into the caller's hardcoded array. The geometry was never
            //     consulted in any lane we run.
            //  2. where it did work (the non-M production tags) the 1.755 is a
            //     ONE-FACE approximation of a +-1.7419 alternation: wedges mount
            //     front or back by parity, so for half of them it is on the wrong
            //     side, 3.5 cm out. See StFstDb::sensorZOffset / wedgeOrientation.
            //
            // The mean over the disk's sensors is the right single number: with 6
            // wedges per face the offsets cancel exactly, so it returns the disk
            // nominal from the geometry itself -- measured on the dev2022sm and
            // y2022c caches as 151.750000 / 165.248001 / 178.781006, the same
            // values the old fallback array carried, now derived rather than
            // asserted. Per-sensor z, which is what a measurement needs, comes
            // from getFstSensorOrigin() below (planar mode uses it) or from
            // StFstDb::sensorZ.
            buildFstSensorMap();
            double sum = 0.0;
            int n = 0;
            for ( int i = 0; i < kFstNumSensors; i++ ){
                if ( i / (kFstNumWedgePerDisk * kFstNumSensorsPerWedge) != index ) continue;
                if ( !_fstSensorOK[i] ) continue;
                sum += _fstSensorMat[i].GetTranslation()[2];
                n++;
            }
            if ( n == 0 ) return 0.0;
            return sum / n;
        }

        TVector3 getFttQuadrant( int index, TVector3 &u, TVector3 &v){
            // 0 - 15 is the front face
            // 16 - 31 is the back face

            int iquad = index % 16 + 1; // geometry is 1 - 16
            int iplane = index / 16 + 1; // geometry is 1 - 2

            stringstream spath;
            spath << "/HALL_1/CAVE_1/STGM_1/STFM_" << (iquad) << "/STMG_" << iplane << "/";
            bool can = cd( spath.str().c_str() );
            if ( can && _matrix != nullptr ){
                double x = _matrix->GetTranslation()[0];
                double y = _matrix->GetTranslation()[1];
                double z = _matrix->GetTranslation()[2];
                // Column 0 of R = local x-axis in global space = u
                // Column 1 of R = local y-axis in global space = v
                // GetRotationMatrix() is row-major: element [i*3+j] = R[i][j]
                // Column j is elements [0*3+j], [1*3+j], [2*3+j]
                u.SetXYZ(_matrix->GetRotationMatrix()[0], _matrix->GetRotationMatrix()[3], _matrix->GetRotationMatrix()[6]);
                v.SetXYZ(_matrix->GetRotationMatrix()[1], _matrix->GetRotationMatrix()[4], _matrix->GetRotationMatrix()[7]);
                return TVector3(x, y, z);
            }
            std ::cerr << "Failed to get FTT quadrant origin for index " << index << std::endl;
            return TVector3(0,0,0);
        }

        // -------------------------------------------------------------------
        // sTGC chamber (pentagon) planes -- what a planar FTT measurement sits on.
        //
        // getFttQuadrant above returns one of the two GAS layers of a pentagon.
        // The FTT point z written into the MuDst comes from
        // StFttDb::getGloablOffset_ClusterPoint, which uses
        // idealPlaneZLocations_Quad*[plane] -- the CHAMBER centre, not a gas
        // layer -- so the plane has to be the STFM node itself.
        //
        // AGML places the four pentagons of a station by pure ROTATIONS about z
        // (0/90/180/270 -> STFM_1..4 of each station), while StFttDb numbers its
        // quadrants A,B,C,D = 0,1,2,3 and maps local->global by REFLECTIONS.
        // Measured from the built geometry (script/fttQuadConvention.C):
        //
        //   STFM_1  +0 deg   -> quadrant A (x>0,y>0)   StFttDb quad 0
        //   STFM_2  +90 deg  -> quadrant D (x<0,y>0)   StFttDb quad 3
        //   STFM_3  +180 deg -> quadrant C (x<0,y<0)   StFttDb quad 2
        //   STFM_4  +270 deg -> quadrant B (x>0,y<0)   StFttDb quad 1
        //
        // so pent = (4 - quad) % 4 and the chamber index is 4*plane + pent.
        // A and C agree between the two conventions (both are proper rotations,
        // det +1); B and D differ by a swap of the pentagon's own local u and v.
        // The pentagon footprint is symmetric under that swap (checked on the
        // gas volume: the only cells that differ lie outside it), so the two
        // conventions cover the same area and the difference is a strip
        // ORIENTATION relabelling, not a displacement. Nothing here has to
        // resolve it: the measurement is projected onto the plane's own axes and
        // its covariance is rotated with them (CovMatPlaneLocal), so the fit is
        // the same either way.
        // -------------------------------------------------------------------
        static int fttChamberIndex( int plane, int quadrant ){
            if ( plane < 0 || plane > 3 || quadrant < 0 || quadrant > 3 ) return -1;
            return 4 * plane + ( (4 - quadrant) % 4 );
        }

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
        // ASK THE SHAPE.  An earlier version of this tested a hardcoded local
        // box (0 < x,y < 61 cm, |z| < 5), and both halves of that were wrong
        // against the geometry as built.  Measured on
        // fGeom.dev2022sm.misalign1.sdt20211112.000004.root, every STFM_n is a
        // TGeoShapeAssembly of seven TGeoTubeSeg layers with rmin 0, rmax 85,
        // phi 0-90, giving a local extent of
        //
        //     x in [0, 85]   y in [0, 85]   z in [-0.903, +0.903]
        //
        // so the 61 cm cut sliced off the outer part of every chamber -- local
        // (65,10,0) and (80,10,0) are both inside the real shape and both
        // failed it -- while |z| < 5 was five times looser than the chamber is
        // thick.  The caller DROPS a hit that gets -1 back, so that cut was a
        // silent acceptance cut in simulation, with numbers matching neither
        // the gas volume nor the strip coverage.
        //
        // Contains() on the assembly is exact (it is the quarter-disc, not its
        // box) and needs no constants here.  Two notes on using it:
        //
        //   the assembly's bounding box is computed lazily and reads (0,0,0)
        //   until ComputeBBox() is called -- so a Contains() test without that
        //   first silently rejects everything;
        //
        //   _matrix points into the navigator's current node and is only valid
        //   until the next cd(), so the cache keeps a COPY by value.  The shape
        //   pointers belong to TGeoManager, which outlives the job.
        //
        // The cache also makes this cheap: it is called per GEANT hit, and the
        // previous form did up to 16 string-built cd() navigations each time.
        int fttChamberIndexAt( double x, double y, double z ){
            if ( !_fttChamberCacheOk ) buildFttChamberCache();

            const double g[3] = {x, y, z};
            for ( int i = 0; i < 16; i++ ){
                if ( _fttChamberShape[i] == nullptr ) continue;
                double l[3];
                _fttChamberToLocal[i].MasterToLocal( g, l );
                if ( _fttChamberShape[i]->Contains( l ) ) return i;
            }
            return -1;
        }

        // ---------------------------------------------------------------------
        // FST sensor lookup, driven by the geometry rather than by a hardcoded
        // volume path.
        //
        // The path differs between FST geometry variants, so a fixed string
        // cannot work for all of them:
        //    FSTMv1  (full, ideal)  HALL/CAVE_1/FSTM_1/FSTD_4/FSTW_1/FTUS_1
        //    FSTMv1sm / v2sm (misaligned)   HALL/CAVE_1/FSTM_1/FTUS_1 .. FTUS_108
        // The misaligned variants drop the FSTD disk mother and lift the sensors
        // out of FSTW up into FSTM, so that each of the 108 can carry its own
        // <Misalign> matrix. The sensor ordering inside a wedge is opposite
        // between the two as well (full: FTUS_1,2 outer and FTUS_3 inner;
        // misaligned: copy 1+3w+36d inner, then the two outer). So neither the
        // path nor the copy number is a safe key.
        //
        // What IS stable is the physics: a sensor is identified by where it is
        // and what shape it has.
        //    disk    from its global z            (~150 / ~165 / ~179)
        //    wedge   from its local +x axis in global, which is the wedge
        //            bisector and sits at 75 - 30*w degrees (unaffected by the
        //            180 deg x-rotation that flips front/back wedges)
        //    sensor  from the shape: rmin 5 -> inner (hit sensor 0), rmin 16.5
        //            with phi1 > 180 -> hit sensor 1, else hit sensor 2
        //            (that assignment was measured from data, script/fstLocalMap.C)
        // This also retires the kElecToGeantWedge translation tables, which only
        // existed because copy numbers under the old hierarchy did not follow phi.
        // ---------------------------------------------------------------------
        void walkFstSensors( TGeoNode* node, TGeoHMatrix mat, int depth ){
            TGeoHMatrix here = mat; here.Multiply( node->GetMatrix() );
            TString vname = node->GetVolume()->GetName();
            if ( vname.BeginsWith("FTUS") ){
                TGeoShape* shape = node->GetVolume()->GetShape();
                if ( !shape || !shape->InheritsFrom("TGeoTubeSeg") ) return;
                TGeoTubeSeg* seg = (TGeoTubeSeg*)shape;
                const double* t = here.GetTranslation();
                const double* r = here.GetRotationMatrix();
                int disk   = ( t[2] < 158.0 ) ? 0 : ( ( t[2] < 172.0 ) ? 1 : 2 );
                double phiW = TMath::ATan2( r[3], r[0] ) * TMath::RadToDeg();
                if ( phiW < 0 ) phiW += 360.0;
                int wedge = (int)TMath::Nint( (75.0 - phiW) / 30.0 );
                wedge = ( (wedge % 12) + 12 ) % 12;
                int sensor = ( seg->GetRmin() < 10.0 ) ? 0
                           : ( ( seg->GetPhi1() > 180.0 ) ? 1 : 2 );
                int idx = disk * 36 + wedge * 3 + sensor;
                if ( idx >= 0 && idx < kFstNumSensors ){
                    if ( _fstSensorOK[idx] ) {
                        LOG_WARN << "FwdGeomUtils: duplicate FST sensor index " << idx
                                 << " (disk " << disk << " wedge " << wedge
                                 << " sensor " << sensor << ")" << endm;
                    }
                    _fstSensorMat[idx]  = here;
                    _fstSensorPhi1[idx] = seg->GetPhi1();
                    _fstSensorPhi2[idx] = seg->GetPhi2();
                    _fstSensorRmin[idx] = seg->GetRmin();
                    _fstSensorRmax[idx] = seg->GetRmax();
                    _fstSensorOK[idx]   = true;
                }
                return;
            }
            if ( depth > 8 ) return;
            for (int i = 0; i < node->GetNdaughters(); i++)
                walkFstSensors( node->GetDaughter(i), here, depth + 1 );
        }

        void buildFstSensorMap(){
            if ( _fstSensorMapped ) return;
            _fstSensorMapped = true;
            for (int i = 0; i < kFstNumSensors; i++) _fstSensorOK[i] = false;
            if ( !gGeoManager || !gGeoManager->GetTopNode() ){
                LOG_ERROR << "FwdGeomUtils: no geometry, cannot map FST sensors" << endm;
                return;
            }
            TGeoHMatrix identity;
            walkFstSensors( gGeoManager->GetTopNode(), identity, 0 );
            int n = 0;
            for (int i = 0; i < kFstNumSensors; i++) if ( _fstSensorOK[i] ) n++;
            LOG_INFO << "FwdGeomUtils: mapped " << n << " / " << kFstNumSensors
                     << " FST sensors from the geometry" << endm;
            if ( n != kFstNumSensors )
                LOG_ERROR << "FwdGeomUtils: incomplete FST sensor map (" << n
                          << "/" << kFstNumSensors << ") -- geometry not understood" << endm;
        }

        // phi1/phi2 (optional, degrees) come back as the SENSOR SHAPE's azimuthal
        // limits in its own local frame -- that is where AGML keeps the 1 deg
        // outer-sensor gap (outer shapes are +-0.5..15.5, inner is a clean +-15).
        // rmin/rmax (optional, cm) are the shape's radial limits, which is where
        // AGML keeps the R segmentation: 4 R strips tile each sensor exactly, so
        // the pitch is (rmax-rmin)/4 and strip i sits at rmin+(i+0.5)*pitch. They
        // are handed out for the same reason as phi1/phi2 -- so a caller can take
        // BOTH coordinates from the geometry instead of taking phi from here and
        // R from kFstrStart, which is what it used to do.
        TVector3 getFstSensorOrigin (int index, TVector3 &u, TVector3 &v,
                                     double *phi1 = 0, double *phi2 = 0,
                                     double *rmin = 0, double *rmax = 0,
                                     int *flip = 0) {
            buildFstSensorMap();
            if ( index < 0 || index >= kFstNumSensors || !_fstSensorOK[index] ){
                std::cerr << "Failed to get FST sensor origin for index " << index << std::endl;
                return TVector3(0,0,0);
            }
            const double* t = _fstSensorMat[index].GetTranslation();
            const double* r = _fstSensorMat[index].GetRotationMatrix();
            // Column 0 of R = local x-axis in global space = u
            // Column 1 of R = local y-axis in global space = v
            // V is deliberately NOT normalised to counterclockwise: the front/back
            // wedge flip is exactly what this rotation encodes, and normalising it
            // away would force the strip decode to re-supply the orientation from
            // hardcoded constants.
            u.SetXYZ( r[0], r[3], r[6] );
            v.SetXYZ( r[1], r[4], r[7] );
            // The front/back mounting of THIS wedge, read from the placement
            // itself rather than from a configuration flag. AGML implements the
            // flip as a 180 deg rotation about the wedge's local x axis, which
            // sends local z -> -z, so r[8] -- the local z axis's global z
            // component -- is +1 for a front wedge and -1 for a back one.
            // Measured to be exactly +-1.000 on both the as-installed and the
            // pre-wedgeflip caches, on all 108 sensors.
            if (flip) *flip = ( r[8] < 0 ) ? -1 : +1;
            if (phi1) *phi1 = _fstSensorPhi1[index];
            if (phi2) *phi2 = _fstSensorPhi2[index];
            if (rmin) *rmin = _fstSensorRmin[index];
            if (rmax) *rmax = _fstSensorRmax[index];
            if ( _verbose ){
                LOG_INFO << "FST Sensor " << index << " origin: " << t[0] << ", " << t[1]
                         << ", " << t[2] << " shapePhi [" << _fstSensorPhi1[index] << ","
                         << _fstSensorPhi2[index] << "]" << endm;
            }
            return TVector3( t[0], t[1], t[2] );
        }

    protected:
    /// Snapshot the 16 sTGC chamber placements and shapes once.  See
    /// fttChamberIndexAt() for why the matrix is a copy and not a pointer,
    /// and why ComputeBBox() is not optional.
    void buildFttChamberCache(){
        _fttChamberCacheOk = true;
        for ( int i = 0; i < 16; i++ ){
            _fttChamberShape[i] = nullptr;
            stringstream spath;
            spath << "/HALL_1/CAVE_1/STGM_1/STFM_" << (i + 1) << "/";
            if ( !cd( spath.str().c_str() ) || _matrix == nullptr || _volume == nullptr ) continue;
            TGeoShape *sh = _volume->GetShape();
            if ( sh == nullptr ) continue;
            // Lazily computed on an assembly, and (0,0,0) until it is done --
            // Contains() would then reject every point.
            sh->ComputeBBox();
            _fttChamberToLocal[i] = *_matrix;   // by value: _matrix dies at the next cd()
            _fttChamberShape[i]   = sh;
        }
    }

    bool        _fttChamberCacheOk = false;
    TGeoHMatrix _fttChamberToLocal[16];
    TGeoShape  *_fttChamberShape[16] = {nullptr};

    // geometry-driven FST sensor map, indexed by disk*36 + wedge*3 + sensor
    TGeoHMatrix _fstSensorMat[kFstNumSensors];
    double      _fstSensorRmin[kFstNumSensors] = {0};
    double      _fstSensorRmax[kFstNumSensors] = {0};
    double      _fstSensorPhi1[kFstNumSensors] = {0};
    double      _fstSensorPhi2[kFstNumSensors] = {0};
    bool        _fstSensorOK[kFstNumSensors]   = {false};
    bool        _fstSensorMapped = false;

    TGeoVolume    *_volume    = nullptr;
    TGeoNode      *_node      = nullptr;
    TGeoHMatrix   *_matrix    = nullptr;
    TGeoIterator  *_iter      = nullptr;
    TGeoNavigator *_navigator = nullptr;
    TGeoManager   *_gMan      = nullptr;

    const int _verbose = 1;
};

#endif
