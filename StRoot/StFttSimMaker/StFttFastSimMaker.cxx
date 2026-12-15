
#include "StFttFastSimMaker.h"

#include "StEvent/StEvent.h"
#include "St_base/StMessMgr.h"

#include "StThreeVectorF.hh"

#include "tables/St_g2t_fts_hit_Table.h"
#include "StEvent/StFttCollection.h"
#include "StEvent/StFttPoint.h"
#include "StFttDbMaker/StFttDb.h"   // the g2t volume_id format lives there

#include "StarGenerator/UTIL/StarRandom.h"


StFttFastSimMaker::StFttFastSimMaker(const Char_t *name)
    : StMaker{name} {}

int StFttFastSimMaker::Init() {
    return StMaker::Init();
}

Int_t StFttFastSimMaker::Make() {
    LOG_DEBUG << "StFttFastSimMaker::Make" << endm;

    // Get the existing StEvent, or add one if it doesn't exist.
    StEvent *event = static_cast<StEvent *>(GetDataSet("StEvent"));
    if (!event) {
        event = new StEvent;
        AddData(event);
        LOG_DEBUG << "Creating StEvent" << endm;
    }

    if ( event->fttCollection() == nullptr ){
        LOG_INFO << "Creating FttCollection" << endm;
        StFttCollection *fttcollection = new StFttCollection();
        event->setFttCollection(fttcollection);
    }

    St_g2t_fts_hit *g2t_stg_hits = (St_g2t_fts_hit *)GetDataSet("geant/g2t_stg_hit");
    // size_t numFwdHitsPrior = mFwdHitsFtt.size();
    if (!g2t_stg_hits){
        LOG_WARN << "geant/g2t_stg_hit is empty" << endm;
        return kStOk;
    }

    const double sigXY = 0.01;
    int nstg = g2t_stg_hits->GetNRows();
    int nBadVolumeId = 0;
    LOG_DEBUG << "This event has " << nstg << " stg hits in geant/g2t_stg_hit " << endm;
    for (int i = 0; i < nstg; i++) {
        g2t_fts_hit_st *git = (g2t_fts_hit_st *)g2t_stg_hits->At(i);
        if (0 == git)
            continue; // geant hit
        int track_id = git->track_p;
        int volume_id = git->volume_id;

        // Was (volume_id - 1) / 100 with no range check at all, so a volume_id the
        // sTGC geometry cannot produce became a plane index that looked fine and
        // went into the point. StFttDb refuses it instead.
        int plane_id = StFttDb::getStationFromG2TVolumeId( volume_id );
        if ( plane_id < 0 ) {
            if ( nBadVolumeId < 10 ) {
                LOG_WARN << "StFttFastSimMaker::Make() - g2t_stg_hit volume_id " << volume_id
                         << " is outside the sTGC geometry; skipping the hit" << endm;
            }
            nBadVolumeId++;
            continue;
        }

        // One foil only: this fast sim writes a point per crossing and never pairs
        // the two orientations, so it keeps the horizontal/Y one. Same hits as the
        // old "volume_id % 2 == 0 -> skip", now said in terms of what it selects.
        if ( StFttDb::getOrientationFromG2TVolumeId( volume_id ) != kFttHorizontal )
            continue;

        float x = git->x[0] + gRandom->Gaus(0, sigXY); // 100 micron blur according to approx sTGC reso
        float y = git->x[1] + gRandom->Gaus(0, sigXY); // 100 micron blur according to approx sTGC reso
        float z = git->x[2];
        
        StFttPoint *point = new StFttPoint();
        point->setPlane(plane_id);
        point->setQuadrant(0); // TODO this could be improved, but it is not used in the current implementation
        StThreeVectorD xyz;
        xyz.set(x, y, z);
        point->setXYZ( xyz );
        point->setIdTruth( track_id );
        event->fttCollection()->addPoint(point);
    } // loop on hits
    return kStOk;
}
