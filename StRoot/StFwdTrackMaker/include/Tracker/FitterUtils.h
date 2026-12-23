#ifndef FITTERUTILS_H
#define FITTERUTILS_H

#include "StarMagField/StarMagField.h"
#include "GenFit/KalmanFitter.h"
#include "GenFit/KalmanFitterInfo.h"
#include "GenFit/KalmanFitterRefTrack.h"
#include "GenFit/MaterialEffects.h"
#include "GenFit/PlanarMeasurement.h"
#include "GenFit/RKTrackRep.h"
#include "GenFit/SpacepointMeasurement.h"
#include "GenFit/StateOnPlane.h"
#include "GenFit/TGeoMaterialInterface.h"
#include "GenFit/Track.h"
#include "GenFit/TrackPoint.h"
#include "TVector3.h"


class FitSeedMaker {
    public:
        FitSeedMaker() {}
        virtual ~FitSeedMaker() {}    
        virtual void makeSeed(Seed_t seed, TVector3 &posSeed, TVector3 &momSeed, int &q ) = 0;

        // Curvature <-> momentum, for a seed: pt[GeV/c] = kFieldK * B[kGauss] / kappa[1/cm].
        // kNominalB is the field at the nominal full-field setting (5 kGauss = 0.5 T); a
        // seed only needs the scale, the fit itself uses the real map.
        static constexpr double kFieldK   = 0.00029979;
        static constexpr double kNominalB = 5.0;

        // ONE momentum scale for seeding, and the only free number here. It is
        //   - the largest pT a seed maker will hand out,
        //   - the limit TrackFitter::setupTrack() holds seeds to, and
        //   - the pT a seed gets when the hits carry no usable curvature.
        // It has to clear any real forward track and stay finite enough to keep the
        // state well conditioned. The forward acceptance is 2.5 < eta < 4, where
        // pT = p / cosh(eta), so the hardest track RHIC can put in it is 255 GeV/c (the
        // top single-beam energy) at the eta = 2.5 edge: pT = 41.6 GeV/c, falling to
        // 25 GeV/c at eta = 3. 100 GeV/c clears that by a factor 2.4 and is where the
        // Kalman state is still well scaled. It is deliberately NOT a round
        // "obviously huge" number: 10 GeV/c would have been too low -- forward tracks
        // reach that routinely -- and 1000, the value setupTrack() used, is an order of
        // magnitude of headroom nothing needs. Above a few GeV the seed pT barely moves
        // the trajectory GenFit starts from anyway: at 0.5 T the sagitta over the ~2 m
        // FST-to-FTT span is 7.5 mm at 10 GeV/c, 0.75 mm at 100 and 0.075 mm at 1000,
        // all far inside the hit-search windows.
        static constexpr double kMaxSeedPt = 100.0;

        // The floor, and it matters far more than the cap.  MEASURED 2026-12-23 on
        // 2 pi electron guns at eta 2.65-3.85: the FST-only triple hands out a
        // MEDIAN seed pT of 0.0022 GeV/c for a 1.0 GeV/c track, and 92-96% of all
        // seeds come out below 0.05 GeV/c.  That is not a resolution tail, it is
        // the triple having no curvature information at all -- the three FST disks
        // span only ~2.9 cm in xy at this eta, where a 1 GeV/c track's sagitta is
        // ~10 um against a ~0.5 mm transverse point resolution, so the circumcircle
        // radius is set by the strip quantisation and lands near 1.5 cm.
        //
        // The existing kNoCurvature sentinel catches only the EXACTLY collinear
        // triple (area == 0).  Nearly collinear is the normal case here and it
        // sails through as if it were a measurement.
        //
        // WHAT THIS DOES AND DOES NOT BUY, measured the same day by A/B on the same
        // two samples.  It does NOT improve the momentum: raising the median seed
        // from 0.0022 to 0.1 GeV/c (45x) left the fitted q/pT spread unchanged --
        // BLC 15.3 -> 15.6, BLCVtx 13.1 -> 14.5 GeV^-1 at truth pT 1.0.  So
        // KalmanFitterRefTrack is NOT trapped near a too-soft seed; it reaches the
        // same broad distribution from either start, and whatever limits the
        // forward momentum resolution lies elsewhere.  Do not cite this constant
        // as a momentum fix.
        //
        // What it does buy is the hit search.  addFttHits skips any track under
        // kMinPtForHitSearch = 0.05 GeV/c, which a 0.0022 GeV/c seed can never
        // clear, so the FTT was never even searched for most seeds: with the floor
        // in place the reconstructed Global count went 77 -> 82 and BLCVtx 77 -> 76
        // of 100 at truth pT 0.3, with more points per track.
        //
        // It is kept because a seed pT of 2 MeV/c is not a measurement under any
        // reading and nothing downstream benefits from being handed one.  0.1 GeV/c
        // is below any forward track we reconstruct (at eta 3.3 that is still
        // p = 1.35 GeV/c) while being ~45x above the quantisation floor the triple
        // actually returns, so it discards noise and clamps no signal.
        static constexpr double kMinSeedPt = 0.1;

        // "No usable curvature": returned by computeSignedCurvature() for a collinear
        // triple, and by averageCurvature() when no triple survives. It is not a free
        // number -- it is exactly the curvature of a kMaxSeedPt track, so a sentinel
        // that leaks into pt = |kFieldK*kNominalB/qc| yields exactly kMaxSeedPt back --
        // on the limit, not over it -- instead of the 15 TeV the old -1e-7 produced or
        // the 1.5 MeV the old -1 produced. The filter in
        // averageCurvature() used to compare against a different value (-1) from the one
        // this file returned, which is how the sentinel came to be averaged in as if it
        // were a measurement; deriving it here leaves nothing to keep in step by hand.
        static constexpr double kNoCurvature = -( kFieldK * kNominalB ) / kMaxSeedPt;
};
class ConstFitSeeder : public FitSeedMaker {
    public:
        ConstFitSeeder() {}
        virtual ~ConstFitSeeder() {}
        virtual void makeSeed(Seed_t seed, TVector3 &posSeed, TVector3 &momSeed, int &q ) {
            posSeed.SetXYZ(0,0,0);
            momSeed.SetXYZ(0,0,10);
            q = 1;
        }
};
class GenericFitSeeder : public FitSeedMaker {
    bool isValid = false;
    // +1 or -1, never 0: the sign the measured bend is multiplied by. There is no
    // default -- a seeder cannot be built without saying what field it is seeding
    // in, because a seeder that guesses is how the charge came out wrong before.
    int mFieldPolarity;
    double mMinSeedPt = kMinSeedPt;
    public:
        explicit GenericFitSeeder( bool zeroB ) : mFieldPolarity( fieldPolarity( zeroB ) ) {}
        virtual ~GenericFitSeeder() {}

        // ONE place that maps a field CONFIGURATION to the polarity the seed charge
        // has to assume, so the seeder and the fitter cannot disagree. TrackFitter
        // builds its field two ways (TrackFitter.h): zeroB is no field at all,
        // which has no polarity, so the geometric bend is left alone; otherwise
        // the polarity is the sign of the EFFECTIVE field, sampled at the origin
        // exactly as StarFieldAdaptor does for its own constant-Bz cache.
        //
        // Sampled, and not read off GetFactor(), because the factor is the
        // configuration and not the field: under StarMagField::setConstBz(true)
        // the map returns a positive constant whatever sign the factor carries, so
        // a negative factor there gave the seed the opposite charge to the one the
        // fitter went on to measure. Field() is what the fitter sees, so it is
        // what the seed is signed by.
        static int fieldPolarity( bool zeroB ) {
            if ( zeroB ) return 1;
            StarMagField *field = StarMagField::Instance();
            if ( !field ) return 1;
            double origin[3] = { 0., 0., 0. };
            double b[3]      = { 0., 0., 0. };
            field->Field( origin, b );
            return ( b[2] < 0 ) ? -1 : 1;
        }

        // Seed pT floor, settable so the value can be scanned (TrackFitter:minSeedPt).
        // <= 0 restores the old unfloored behaviour exactly, for A/B.
        void setMinSeedPt( double ptMin ) { mMinSeedPt = ptMin; }
        // Sentinel returned by computeSignedCurvature() for collinear (undefined-curvature)
        // point triples. Must be excluded in averageCurvature() -- previously that filter
        // checked "!= -1" instead of this sentinel, so collinear triples (guaranteed for
        // genuinely straight tracks, e.g. B=0) leaked through as a bogus near-zero curvature,
        // blowing up the seed pT estimate (pt = K*B/curvature).
        static constexpr double kCollinearCurvature = -1e-7;
        // Simple function to calculate the determinant of a 2x2 matrix
        inline double determinant(double a, double b, double c, double d) {
            return a * d - b * c;
        }
        struct Point {
            double x, y;
        };
        // Function to compute the curvature of a circle given 3 points
        double computeSignedCurvature(const Point& p1, const Point& p2, const Point& p3) {
            // Calculate the lengths of the sides of the triangle
            double A = std::sqrt(std::pow(p2.x - p1.x, 2) + std::pow(p2.y - p1.y, 2));
            double B = std::sqrt(std::pow(p3.x - p2.x, 2) + std::pow(p3.y - p2.y, 2));
            double C = std::sqrt(std::pow(p1.x - p3.x, 2) + std::pow(p1.y - p3.y, 2));

            // Calculate the determinant of the matrix formed by the points
            double det = determinant(p2.x - p1.x, p2.y - p1.y, p3.x - p1.x, p3.y - p1.y);
            // LOG_INFO << "Det: " << det << endm;
            double charge = det > 0 ? -1 : 1;
            // Area of the triangle formed by the three points
            double area = std::abs(det) / 2.0;

            if (area == 0) {
                // A collinear triple is routine, not exceptional: it is what a
                // straight (low-curvature or zero-field) track looks like. The caller
                // handles it through the sentinel, so it is not logged -- the five lines
                // that used to print here fired once per triple, order 10^5-10^6 lines
                // in a dense sample.
                return kNoCurvature;
            }

            // Calculate the radius of the circumcircle using the formula:
            // R = (A * B * C) / (4 * area)
            double radius = (A * B * C) / (4 * area);
            // LOG_INFO << "Radius: " << radius << endm;
            // Curvature is the inverse of the radius
            return charge / radius;
        }
        // Function to compute the average curvature for all combinations of 3 points
        double averageCurvature( const Seed_t points ) {
            // const std::vector<Point>& points;
            int numPoints = points.size();
            if (numPoints < 3) {
                LOG_DEBUG << "Not enough points to form a circle." << endm;
                return kNoCurvature;
            }

            double totalCurvature = 0.0;
            int validCombinations = 0;

            // Iterate over all combinations of 3 points
            for (int i = 0; i < numPoints - 2; ++i) {
                for (int j = i + 1; j < numPoints - 1; ++j) {
                    for (int k = j + 1; k < numPoints; ++k) {
                        Point p0 = {points[i]->getX(), points[i]->getY()};
                        Point p1 = {points[j]->getX(), points[j]->getY()};
                        Point p2 = {points[k]->getX(), points[k]->getY()};
                        double curvature = computeSignedCurvature(p0, p1, p2);
                        // printf("Curvature for points (%d, %d, %d): %f\n", i, j, k, curvature);
                        if ( i != 0 || k != numPoints - 1 ) { // skip if not using the first and last point
                            // This improves the seed charge estimate substantially for the beamline / primary tracks
                            // momentum resolution also benefits somewhat
                            // printf("Skipping non extreme points \n");
                            continue;
                        }
                        // Exclude the degenerate (collinear) triples. This compared
                        // against -1 before, which computeSignedCurvature never returns,
                        // so the sentinel was averaged in as if it were a measurement.
                        if (curvature != kNoCurvature) {
                            totalCurvature += curvature;
                            ++validCombinations;
                        }
                    }
                }
            }

            if (validCombinations == 0) {
                LOG_DEBUG << "No valid curvature calculations possible." << endm;
                return kNoCurvature;  // No valid triangles were found
            }

            return totalCurvature / validCombinations;
        }

        template <typename T> int sgn(T val) {
            return (T(0) < val) - (val < T(0));
        }
        virtual void makeSeed(Seed_t seed, TVector3 &posSeed, TVector3 &momSeed, int &q ) {
            // Fall back before touching seed[1] or seed[2]. min-hits-on-track is a
            // config value (TrackFitter:...:min-hits-on-track), so a short seed is
            // reachable, and the two index reads below are not bounds-checked. With no
            // baseline there is no direction either, so this one is along +z.
            momSeed.SetXYZ(0, 0, kMaxSeedPt);
            q = 1;
            if ( seed.size() < 2 ) {
                LOG_DEBUG << "GenericFitSeeder::makeSeed: seed has " << seed.size()
                          << " hits, cannot estimate a direction" << endm;
                return;
            }

            const double qc = averageCurvature(seed);
            LOG_DEBUG << "GenericFitSeeder::makeSeed::Curvature: " << qc << endm;
            // posSeed.SetXYZ(seed[0]->getX(), seed[0]->getY(), seed[0]->getZ());

            // qc == kNoCurvature means averageCurvature() found no usable triple: too few
            // points, or every triple collinear, which is what a genuinely straight track
            // gives by construction. qc == 0 means the usable triples cancelled exactly.
            // Neither carries a momentum. The branch is for the charge below -- for pT it
            // only states the intent, since kNoCurvature divides out to kMaxSeedPt and 0
            // is capped to it.
            const bool curvatureKnown = ( qc != kNoCurvature && qc != 0.0 );
            const double ptRaw = curvatureKnown ? fabs( ( kFieldK * kNominalB ) / qc )
                                                : kMaxSeedPt;
            // Cap here rather than leaving it to setupTrack(): any triple flatter than
            // kNoCurvature -- a real measurement, just an implausible one -- would
            // otherwise arrive there over the limit and be discarded wholesale.
            double pt = ( ptRaw > kMaxSeedPt ) ? kMaxSeedPt : ptRaw;
            // Floor it. See kMinSeedPt: below this the triple is reporting strip
            // quantisation, not curvature, and a too-soft seed is the one error the
            // fit cannot recover from.
            if ( mMinSeedPt > 0 && pt < mMinSeedPt ) {
                LOG_DEBUG << "GenericFitSeeder::makeSeed: seed pt " << pt
                          << " below the floor, using " << mMinSeedPt << endm;
                pt = mMinSeedPt;
            }
            LOG_DEBUG << "GenericFitSeeder::makeSeed::pt = " << pt << endm;

            // Direction from the WIDEST baseline the seed offers. Adjacent hits can
            // round to the same strip centre, giving Rxy = 0 and tan(theta) = 0; the
            // outermost pair makes that far less likely and sharpens the eta estimate.
            TVector3 p0 = TVector3(seed[0]->getX(), seed[0]->getY(), seed[0]->getZ());
            const size_t iFar = ( seed.size() > 2 ) ? 2 : 1;
            TVector3 pF = TVector3(seed[iFar]->getX(), seed[iFar]->getY(), seed[iFar]->getZ());
            double dx = (pF.X() - p0.X());
            double dy = (pF.Y() - p0.Y());
            double dz = (pF.Z() - p0.Z());
            double phi = TMath::ATan2(dy, dx);
            double Rxy = sqrt(dx * dx + dy * dy);
            double theta = TMath::ATan2(Rxy, dz);
            if (abs(dx) < 1e-6 || abs(dy) < 1e-6){
                phi = TMath::ATan2( pF.Y(), pF.X() );
            }

            // momSeed.SetPhi(phi);
            // momSeed.SetTheta(theta);
            // Guard the Rxy ~ 0 case that survives the wider baseline: tan(theta) ~ 0
            // makes pt/tan(theta) blow up to +-inf, and a NaN reaches the field map,
            // where StarMagField::Search() asserts. Use a fixed large |pz| instead,
            // signed by the direction of travel in z.
            const double tanTheta = tan(theta);
            const double pz = ( fabs(tanTheta) > 1e-6 ) ? ( pt / tanTheta )
                                                        : ( (dz >= 0) ? kMaxSeedPt : -kMaxSeedPt );
            momSeed.SetXYZ(pt * cos(phi), pt * sin(phi), pz);

            // Charge from the sign of the curvature. sgn(kNoCurvature) is -1, so
            // without the guard every seed with no measurable curvature was declared
            // negative rather than simply unknown.
            q = curvatureKnown ? mFieldPolarity * sgn<double>(qc) : 1;
        }
};

#endif