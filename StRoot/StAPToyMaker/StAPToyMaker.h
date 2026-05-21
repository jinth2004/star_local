#ifndef StAPToyMaker_h
#define StAPToyMaker_h

#include "StMaker.h"
#include "TString.h"
#include "TLorentzVector.h"
#include "../StPicoEvent/StPicoPhysicalHelix.h"

class TFile;
class TH1D;
class TH2D;
class TGenPhaseSpace;

class StAPToyMaker : public StMaker {
public:
    StAPToyMaker(const char *name, const char *inFileName, const char *outFileName);
    virtual ~StAPToyMaker();

    virtual Int_t Init();
    virtual Int_t Make();
    virtual Int_t Finish();
    void SetTotalEvents(Int_t totalEvents);
    /// Same convention as StPicoEvent::bField(): signed magnitude in kG (STAR nominal full field 0.5 T -> 5.0 kG here).
    void SetBField(Double_t bField_kG);
    Double_t bField() const { return mBFieldkG; }
    /// Last event: Lambda -> p pi- helices at decay vertex in the toy B field (curvature for next-step use).
    const StPicoPhysicalHelix& protonHelix() const { return mHelixProton; }
    const StPicoPhysicalHelix& pionHelix() const { return mHelixPion; }

private:
    // Helper physics functions
    Float_t calculate_alpha(TLorentzVector p1, TLorentzVector p2, int charge1);
    Float_t calculate_pt(TLorentzVector p_daughter, TLorentzVector p_parent);
    Float_t calculate_r_lambda(TLorentzVector p_proton_lab, TLorentzVector p_lambda_lab, bool isAntiLambda);

    // I/O handling
    TString mInFileName;
    TString mOutFileName;
    TFile* mInputFile;
    TFile* mOutputFile;

    // Data extraction
    TH1D* mParentMomHist;

    // Output Histograms
    TH2D* mHistAP;
    TH2D* mHistRLambdaVsRapidity;
    TH1D* mHistDecayLength;
    TH2D* mHistDecayXY;
    TH1D* mHistDcaProtonToPV;
    TH1D* mHistDcaPionToPV;
    TH1D* mHistInvMassLambda;

    // Counters for final ratio calculation
    double mBigTPCount;
    double mSmallTPCount;

    // Progress tracking
    Int_t mEventCounter;
    Int_t mTotalEvents;

    /// STAR TPC solenoid (toy): default = literature nominal 0.5 T (see StPicoTrack::helix / Pico bField kG).
    Double_t mBFieldkG;
    StPicoPhysicalHelix mHelixProton;
    StPicoPhysicalHelix mHelixPion;

    ClassDef(StAPToyMaker, 4)
};

#endif