// StFwdJPsiMaker -- J/psi candidates from forward tracks.
//
// Walks the StMuFwdTrack collection and the FCS clusters matched to those
// tracks, pairs the candidates and writes its histograms to
// StFwdJPsiMaker.root (or the file given by setLocalOutputFile).
//
// ANALYSIS/QA maker: not part of BFC, added by hand from a macro.
//
#ifndef ST_FWD_JPSI_MAKER_H
#define ST_FWD_JPSI_MAKER_H

#include <map>

#include "StChain/StMaker.h"


class StFwdJPsiMaker : public StMaker
{
  public:
    StFwdJPsiMaker();
    ~StFwdJPsiMaker(){/* nada */};

    int Init();
    int Finish();
    int Make();
    void Clear(const Option_t *opts = "");
    void ProcessFwdMcTracks();
    void ProcessFwdTracks();
    void ProcessFwdMuTracks();

    // StEvent analyzed by default
    // call this to analyze the MuDst instead
    void setMuDstInput() { mAnalyzeMuDst = true; }

  protected:

    /**
     * @brief Map of <name (TString), histogram>
     * 
     */
    std::map<TString, TH1*> mHists;

    /**
     * @brief Add a histogram to the map
     * 
     * Convenience method to avoid duplicate typing name / possible mismatch
     * @param h1 TH1* histogram object
     * @return TH1* return the same object for ease of use
     */
    TH1 * addHist( TH1 * h1){
      mHists[h1->GetName()] = h1;
      return h1;
    }

    /**
     * @brief Get the Hist object from the map
     *  - Additional check and safety for missing histograms
     * @param n Histogram name
     * @return TH1* histogram if found, otherwise a 'nil' histogram with one bin
     */
    TH1* getHist( TString n ){
      if (mHists.count(n))
        return mHists[n];
      LOG_ERROR << "Attempting to access non-existing histogram" << endm;
      return new TH1F( "NULL", "NULL", 1, 0, 1 ); // returning nullptr can lead to seg fault, this fails softly
    }

    /**
     * @brief Control whether the analysis uses StEvent (default) or MuDst as input
     * 
     */
    bool mAnalyzeMuDst = false;

  ClassDef(StFwdJPsiMaker, 0);
};

#endif
