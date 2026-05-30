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
    /// Transverse-plane angle (#Lambda mom vs proton mom): 1 if angle grows after helix step, 0 if it shrinks.
    Int_t compareProtonParentTransverseAngle(const TVector3& parentMom,
                                             const StPicoPhysicalHelix& protonHelix,
                                             Double_t bTesla,
                                             Double_t helixStepCm) const;
    /// Curvature of |#vec r_xy|² at daughter DCA: uses r·a_rel (bending term); 0=sailor, 1=cowboy, -1=undefined.
    Int_t compareDaughterTransverseSeparationConcavity(const StPicoPhysicalHelix& protonHelix,
                                                       const StPicoPhysicalHelix& pionHelix,
                                                       Double_t bTesla,
                                                       Double_t daughterDcaMaxCm = 0.5) const;
    /// Primary concavity classifier with angle-based fallback. Same return codes as above.
    Int_t classifyCowboySailorCase(const TVector3& parentMom, Double_t bTesla);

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
    TH2D* mHistRLambdaVsRapidityBeforeCuts;
    TH2D* mHistRLambdaVsRapidityPtCutOnly;
    TH2D* mHistRLambdaVsRapidityDcaCutOnly;
    TH2D* mHistRLambdaVsRapidity_small_decayLength;
    TH2D* mHistRLambdaVsRapidity_big_decayLength;
    TH2D* mHistRLambdaVsRapiditySailor;
    TH2D* mHistRLambdaVsRapidityCowboy;
    TH1D* mHistDecayLength;
    TH1D* mHistDecayLengthAfterDcaCut;
    TH2D* mHistDecayXY;
    TH1D* mHistDcaProtonToPV;
    TH1D* mHistDcaPionToPV;
    TH1D* mHistDcaProtonToPVSailor;
    TH1D* mHistDcaPionToPVSailor;
    TH1D* mHistDcaProtonToPVCowboy;
    TH1D* mHistDcaPionToPVCowboy;
    TH1D* mHistInvMassLambda;
    TH1D* mHistPtProton;
    TH1D* mHistPtPion;
    TH1D* mHistDaughterCutCategory;

    // Counters for final ratio calculation
    double mBigTPCount;
    double mSmallTPCount;

    // Progress tracking
    Int_t mEventCounter;
    Int_t mTotalEvents;

    /// Path length (cm) along proton helix for post-decay momentum comparison.
    Double_t mHelixStepCm;
    Long64_t mNProtonParentAngleIncreased;
    Long64_t mNProtonParentAngleDecreased;
    Long64_t mNDaughterSepConcaveUp;
    Long64_t mNDaughterSepConcaveDown;
    Long64_t mNCaseTrendAngleBackup;

    /// STAR TPC solenoid (toy): default = literature nominal 0.5 T (see StPicoTrack::helix / Pico bField kG).
    Double_t mBFieldkG;
    StPicoPhysicalHelix mHelixProton;
    StPicoPhysicalHelix mHelixPion;

    ClassDef(StAPToyMaker, 13)
};

#endif