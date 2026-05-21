#include "StAPToyMaker.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMath.h"
#include "TRandom.h"
#include "TGenPhaseSpace.h"
#include "TVector3.h"
#include "StMessMgr.h"
#ifdef _VANILLA_ROOT_
#include "SystemOfUnits.h"
#else
#include "StarClassLibrary/SystemOfUnits.h"
#endif
#include <iostream>

ClassImp(StAPToyMaker)

namespace {
// STAR solenoid at BNL (RHIC): the TPC sits in a solenoid with nominal full field |B| = 0.5 T
// along the beam; operation also uses 0.25 T (and 0) depending on run period — see
// Nucl. Instrum. Meth. A 499 (2003) 659–678 (arXiv:nucl-ex/0301015), Table 1 / text.
// PicoDst stores bField in kG with B[T] = bField_kG * units::kilogauss (0.1 T per kG step).
constexpr Double_t kStarSolenoidFullFieldTesla = 0.5;
constexpr Double_t kStarSolenoidFullFieldkG = kStarSolenoidFullFieldTesla / 0.1; // 5.0 kG  <=>  0.5 T
} // namespace

// Constructor
StAPToyMaker::StAPToyMaker(const char *name, const char *inFileName, const char *outFileName) 
    : StMaker(name), 
      mInFileName(inFileName), 
      mOutFileName(outFileName), 
      mInputFile(0), 
      mOutputFile(0), 
      mParentMomHist(0),
      mHistAP(0),
      mHistRLambdaVsRapidity(0),
      mHistDecayLength(0),
      mHistDecayXY(0),
      mHistDcaProtonToPV(0),
      mHistDcaPionToPV(0),
      mHistInvMassLambda(0),
      mBigTPCount(0),
      mSmallTPCount(0),
      mEventCounter(0),
      mTotalEvents(0),
      mBFieldkG(kStarSolenoidFullFieldkG)
{
}

// Destructor
StAPToyMaker::~StAPToyMaker() {
    // Memory cleanup is handled in Finish()
}

void StAPToyMaker::SetTotalEvents(Int_t totalEvents) {
    mTotalEvents = totalEvents;
}

void StAPToyMaker::SetBField(Double_t bField_kG) {
    mBFieldkG = bField_kG;
}

// Initialization
Int_t StAPToyMaker::Init() {
    LOG_INFO << "StAPToyMaker::Init() - Starting initialization..." << endm;
    LOG_INFO << "Toy TPC B field (Pico bField units, kG): " << mBFieldkG
             << "  |B| = " << (mBFieldkG * units::kilogauss / units::tesla) << " T" << endm;

    // 1. Open Real Data File and Retrieve Momentum Histogram
    mInputFile = TFile::Open(mInFileName.Data(), "READ");
    if (!mInputFile || mInputFile->IsZombie()) {
        LOG_ERROR << "Error: Could not open input file " << mInFileName.Data() << endm;
        return kStErr;
    }

    mParentMomHist = (TH1D*)mInputFile->Get("h_parent_mom");
    if (!mParentMomHist) {
        LOG_ERROR << "Error: Could not find h_parent_mom in " << mInFileName.Data() << endm;
        return kStErr;
    }

    // 2. Setup Output File and Histograms
    mOutputFile = new TFile(mOutFileName.Data(), "RECREATE");
    mOutputFile->cd();
    
    mHistAP = new TH2D("h_AP", "Armenteros-Podolanski (Data Driven);#alpha;p_{T} (GeV/c)", 300, -1.5, 1.5, 300, 0.0, 0.3);
    mHistRLambdaVsRapidity = new TH2D("h_r_lambda_verse_rapidity", "r_{#Lambda} vs Rapidity;Rapidity;r_{#Lambda}", 100, -3, 3, 100, -1.1, 1.1);
    mHistDecayLength = new TH1D("h_decay_length", "Lambda Lab Decay Length (L);L (cm);Counts", 200, 0, 100);
    mHistDecayXY = new TH2D("h_decay_xy", "Transverse Decay Map;X (cm);Y (cm)", 200, -50, 50, 200, -50, 50);
    mHistDcaProtonToPV = new TH1D("h_dca_proton_to_pv", "Proton Track DCA to Primary Vertex;DCA (cm);Counts", 300, 0.0, 30.0);
    mHistDcaPionToPV = new TH1D("h_dca_pion_to_pv", "Pion Track DCA to Primary Vertex;DCA (cm);Counts", 300, 0.0, 30.0);
    mHistInvMassLambda = new TH1D("h_invMass_lambda", "Invariant Mass of #Lambda (from daughters);M_{inv} (GeV/c^{2});Counts", 100, 1.0, 1.5);

    return kStOK;
}

// Event-by-event Generation
Int_t StAPToyMaker::Make() {
    ++mEventCounter;
    if (mEventCounter % 1000 == 0) {
        if (mTotalEvents > 0) {
            LOG_INFO << "Processed events: " << mEventCounter << " / " << mTotalEvents << endm;
        } else {
            LOG_INFO << "Processed events: " << mEventCounter << endm;
        }
    }

    // 1. Define Physics Constants
    Double_t mLambda = 1.11568;
    Double_t mProton = 0.93827;
    Double_t mPion   = 0.13957;
    Double_t tauLambda = 2.632e-10; 
    Double_t cLight = 29.9792458;   
    Double_t cTauLambda = cLight * (tauLambda * 1e9); // c*tau in cm (approx 7.89 cm)
    Double_t masses[2] = {mProton, mPion}; 

    // 2. Sample momentum magnitude from the real data histogram
    double p = mParentMomHist->GetRandom();

    // 3. Randomize 3D Direction
    double px, py, pz;
    gRandom->Sphere(px, py, pz, p); 

    // 4. Construct parent kinematics
    TLorentzVector parent_lambda;
    parent_lambda.SetPxPyPzE(px, py, pz, TMath::Sqrt(p * p + mLambda * mLambda));
    
    // 5. Decay Vertex Simulation
    double decayLength = (p / mLambda) * gRandom->Exp(cTauLambda);
    mHistDecayLength->Fill(decayLength);
    
    TVector3 pUnit = parent_lambda.Vect().Unit();
    TVector3 decayVertex = pUnit * decayLength;
    mHistDecayXY->Fill(decayVertex.X(), decayVertex.Y());

    // 6. Setup Phase Space Decay
    TGenPhaseSpace event;
    if (!event.SetDecay(parent_lambda, 2, masses)) {
        return kStWarn; // Kinematically forbidden decay
    }
    event.Generate();

    // 7. Retrieve Daughters
    TLorentzVector *pProton = event.GetDecay(0); 
    TLorentzVector *pPion   = event.GetDecay(1); 
    const TLorentzVector parentFromDaughters = (*pProton) + (*pPion);
    mHistInvMassLambda->Fill(parentFromDaughters.M());

    // 7b. Helices in STAR solenoid (same convention as StPicoTrack::helix: B_T = bField_kG * kilogauss)
    Double_t bTesla = mBFieldkG * units::kilogauss;
    bTesla = -bTesla; // Tesiting with reversed field

    mHelixProton = StPicoPhysicalHelix(pProton->Vect(), decayVertex, bTesla, 1.);
    mHelixPion   = StPicoPhysicalHelix(pPion->Vect(),   decayVertex, bTesla, -1.);

    // DCA of each helix to primary vertex (toy: production at origin, same as StLambdaMaker::distance(pVtx,true))
    const TVector3 primaryVertex(0., 0., 0.);
    const Double_t dcaProtonToPV = mHelixProton.distance(primaryVertex, true);
    const Double_t dcaPionToPV = mHelixPion.distance(primaryVertex, true);
    mHistDcaProtonToPV->Fill(dcaProtonToPV);
    mHistDcaPionToPV->Fill(dcaPionToPV);

    const StPicoPhysicalHelix parentHelix(parentFromDaughters.Vect(), decayVertex, bTesla, 0.);
    const Double_t dcaParentToPV = parentHelix.distance(primaryVertex, true);

    // 8. Calculate Kinematic Variables
    Float_t alpha    = calculate_alpha(*pProton, *pPion, 1); 
    Float_t pt       = calculate_pt(*pProton, parent_lambda);
    Float_t r_lambda = calculate_r_lambda(*pProton, parent_lambda, false); 

    // 9. Fill Histograms
    mHistAP->Fill(alpha, pt);
    
    if (r_lambda > -900.0 && pProton->Pt() > 0.1 && pPion->Pt() > 0.1
        && dcaParentToPV < 0.5
        && dcaProtonToPV > 1.0 && dcaPionToPV > 1.0) {
        double lambda_rapidity = parent_lambda.Rapidity();
        mHistRLambdaVsRapidity->Fill(lambda_rapidity, r_lambda);
        
        if (lambda_rapidity > -0.5 && lambda_rapidity < 0.5) {
            if (r_lambda > 0.8) mBigTPCount++;
            else if (r_lambda >= 0.0 && r_lambda <= 0.2) mSmallTPCount++;
        }        
    }

    return kStOK;
}

// Cleanup and file saving
Int_t StAPToyMaker::Finish() {
    LOG_INFO << "--- StAPToyMaker Results ---" << endm;
    LOG_INFO << "Number of events with r_lambda > 0.8: " << mBigTPCount << endm;
    LOG_INFO << "Number of events with 0.0 <= r_lambda <= 0.2: " << mSmallTPCount << endm;
    
    double ratio = (mSmallTPCount > 0) ? (mBigTPCount / mSmallTPCount) : 0;
    LOG_INFO << "Ratio TP(>0.8) / TP(0-0.2): " << ratio << endm;

    if (mOutputFile) {
        mOutputFile->cd();
        mHistAP->Write();
        mHistRLambdaVsRapidity->Write();
        mHistDecayLength->Write();
        mHistDecayXY->Write();
        mHistDcaProtonToPV->Write();
        mHistDcaPionToPV->Write();
        mHistInvMassLambda->Write();
        mOutputFile->Close();
    }

    if (mInputFile) {
        mInputFile->Close();
    }

    return kStOK;
}

// Helper: Longitudinal Momentum Asymmetry
Float_t StAPToyMaker::calculate_alpha(TLorentzVector p1, TLorentzVector p2, int charge1) {
    TVector3 p1_vec = p1.Vect();
    TVector3 p2_vec = p2.Vect();
    TVector3 pParent = p1_vec + p2_vec;

    Float_t pl1 = p1_vec.Dot(pParent) / pParent.Mag();
    Float_t pl2 = p2_vec.Dot(pParent) / pParent.Mag();

    Float_t denom = pl1 + pl2;
    if (TMath::Abs(denom) < 1e-7) return -999.0;

    if (charge1 > 0) return (pl1 - pl2) / denom;
    else             return (pl2 - pl1) / denom;
}

// Helper: pT magnitude relative to parent direction
Float_t StAPToyMaker::calculate_pt(TLorentzVector p_daughter, TLorentzVector p_parent) {
    return p_daughter.Vect().Perp(p_parent.Vect());
}

// Helper: Out-of-Plane Decay Momentum (Triple Product)
Float_t StAPToyMaker::calculate_r_lambda(TLorentzVector p_proton_lab, TLorentzVector p_lambda_lab, bool isAntiLambda) {
    TVector3 z_hat(0, 0, 1);
    TVector3 p_L_vec = p_lambda_lab.Vect();
    TVector3 normal = z_hat.Cross(p_L_vec);

    if (normal.Mag() < 1e-9)
        return -999.0;

    TVector3 n_hat = normal.Unit();
    TVector3 beta = p_lambda_lab.BoostVector();
    TLorentzVector p_proton_rest = p_proton_lab;
    p_proton_rest.Boost(-beta); 

    Float_t r = p_proton_rest.Vect().Unit().Dot(n_hat);

    if (isAntiLambda) return -r;
    return r;
}