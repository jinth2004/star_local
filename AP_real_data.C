#include "TLorentzVector.h"
#include "TGenPhaseSpace.h"
#include "TH2D.h"
#include "TH1D.h"
#include "TFile.h"
#include "TVector3.h"
#include "TMath.h"
#include "TRandom.h"
#include <iostream>
#include <ctime>

// Helper functions declarations
Float_t calculate_alpha(TLorentzVector p1, TLorentzVector p2, int charge1);
Float_t calculate_pt(TLorentzVector p_daughter, TLorentzVector p_parent);
Float_t calculate_r_lambda(TLorentzVector p_proton_lab, TLorentzVector p_lambda_lab, bool isAntiLambda);

void AP_real_data()
{
    clock_t start_total = clock();
    std::cout << "--- Starting Macro execution ---" << std::endl;

    // 1. Define Constants
    Double_t mLambda = 1.11568;
    Double_t mProton = 0.93827;
    Double_t mPion   = 0.13957;
    
    // Lifetime Constants
    Double_t tauLambda = 2.632e-10; 
    Double_t cLight = 29.9792458;   
    Double_t cTauLambda = cLight * (tauLambda * 1e9); // c*tau in cm (approx 7.89 cm)

    // 2. Open Real Data File and Retrieve Momentum Histogram
    TFile *inputFile = TFile::Open("output_ana.root", "READ");
    if (!inputFile || inputFile->IsZombie()) {
        std::cerr << "Error: Could not open output_ana.root" << std::endl;
        return;
    }

    TH1D *h_parent_mom = (TH1D*)inputFile->Get("h_parent_mom");
    if (!h_parent_mom) {
        std::cerr << "Error: Could not find h_parent_mom in output_ana.root" << std::endl;
        inputFile->Close();
        return;
    }

    // 3. Setup Output File and Histograms
    TFile *outputFile = new TFile("lambda_AP_real_data_plot.root", "RECREATE");
    outputFile->cd();
    
    TH2D *h_AP = new TH2D("h_AP", "Armenteros-Podolanski (Data Driven);#alpha;p_{T} (GeV/c)", 300, -1.5, 1.5, 300, 0.0, 0.3);
    TH2D *h_r_lambda_verse_rapidity = new TH2D("h_r_lambda_verse_rapidity", "r_{#Lambda} vs Rapidity;Rapidity;r_{#Lambda}", 100, -3, 3, 100, -1.1, 1.1);
    TH1D *h_decay_length = new TH1D("h_decay_length", "Lambda Lab Decay Length (L);L (cm);Counts", 200, 0, 100);
    TH2D *h_decay_xy = new TH2D("h_decay_xy", "Transverse Decay Map;X (cm);Y (cm)", 200, -50, 50, 200, -50, 50);

    // 4. Event Loop Setup
    int nEvents = 10000; 
    Double_t masses[2] = {mProton, mPion}; 
    double big_TP_count = 0;
    double small_TP_count = 0;
    
    // Reuse objects outside the loop for performance
    TGenPhaseSpace event; 
    TLorentzVector parent_lambda;

    std::cout << "Starting loop over " << nEvents << " events..." << std::endl;

    for (int i = 0; i < nEvents; ++i)
    {
        if (i > 0 && i % 1000 == 0) {
            std::cout << "Processed " << i << " events..." << std::endl;
        }

        // Sample momentum magnitude from the real data histogram
        double p = h_parent_mom->GetRandom();

        // Randomize 3D Direction
        double px, py, pz;
        gRandom->Sphere(px, py, pz, p); 

        // Construct kinematics
        parent_lambda.SetPxPyPzE(px, py, pz, TMath::Sqrt(p * p + mLambda * mLambda));
        
        // Decay Vertex Simulation
        double decayLength = (p / mLambda) * gRandom->Exp(cTauLambda);
        h_decay_length->Fill(decayLength);
        
        TVector3 pUnit = parent_lambda.Vect().Unit();
        TVector3 decayVertex = pUnit * decayLength;
        h_decay_xy->Fill(decayVertex.X(), decayVertex.Y());

        // Setup Phase Space Decay
        if (!event.SetDecay(parent_lambda, 2, masses)) {
            continue; 
        }
        event.Generate();

        // Retrieve Daughters
        TLorentzVector *pProton = event.GetDecay(0); 
        TLorentzVector *pPion   = event.GetDecay(1); 

        // Calculate Kinematic Variables
        Float_t alpha    = calculate_alpha(*pProton, *pPion, 1); 
        Float_t pt       = calculate_pt(*pProton, parent_lambda);
        Float_t r_lambda = calculate_r_lambda(*pProton, parent_lambda, false); 

        // Fill Histograms
        h_AP->Fill(alpha, pt);
        
        if (r_lambda > -900.0 && pProton->Pt() > 0.1 && pPion->Pt() > 0.1) {
            double lambda_rapidity = parent_lambda.Rapidity();
            h_r_lambda_verse_rapidity->Fill(lambda_rapidity, r_lambda);
            
            if (lambda_rapidity > -0.5 && lambda_rapidity < 0.5) {
                if (r_lambda > 0.8) big_TP_count++;
                else if (r_lambda >= 0.0 && r_lambda <= 0.2) small_TP_count++;
            }        
        }
    }

    std::cout << "\nResults:" << std::endl;
    std::cout << "Number of events with r_lambda > 0.8: " << big_TP_count << std::endl;
    std::cout << "Number of events with 0.0 <= r_lambda <= 0.2: " << small_TP_count << std::endl;
    std::cout << "Ratio TP(>0.8) / TP(0-0.2): " << (small_TP_count > 0 ? big_TP_count / small_TP_count : 0) << std::endl;

    // 5. Write and Cleanup
    h_AP->Write();
    h_r_lambda_verse_rapidity->Write();
    h_decay_length->Write();
    h_decay_xy->Write();
    
    outputFile->Close();
    inputFile->Close();    
}

// Longitudinal Momentum Asymmetry
Float_t calculate_alpha(TLorentzVector p1, TLorentzVector p2, int charge1)
{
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

// pt magnitude relative to parent direction
Float_t calculate_pt(TLorentzVector p_daughter, TLorentzVector p_parent)
{
    return p_daughter.Vect().Perp(p_parent.Vect());
}

// Out-of-Plane Decay Momentum (Triple Product)
Float_t calculate_r_lambda(TLorentzVector p_proton_lab, TLorentzVector p_lambda_lab, bool isAntiLambda)
{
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