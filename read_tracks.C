#include <iostream>
#include <vector>
#include <cmath>
#include <utility> 

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TClonesArray.h"
#include "TSystem.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TLorentzVector.h"
#include "TVector3.h"
#include "TMath.h"

using namespace std;

// --- Physics Constants ---
const Float_t m_p = 0.938272;     
const Float_t m_pi = 0.13957;     
const TVector3 unit_beam_direction(0, 0, 1); 
const double alpha_center = 0.692; // Expected alpha for Lambda decay

// --- Helper Function for AP Parameters ---
std::pair<double, double> find_AP_parameters(const TVector3& p1, const TVector3& p2) {
    TVector3 pParent = p1 + p2;
    double pl1 = p1.Dot(pParent) / pParent.Mag();
    double pl2 = p2.Dot(pParent) / pParent.Mag();
    double denom = pl1 + pl2;

    if (denom == 0.0)
        return std::make_pair(-999.0, -999.0);

    double alpha = (pl1 - pl2) / denom;
    double pT = p1.Perp(pParent);

    return std::make_pair(alpha, pT);
}

void read_tracks(TString inFileName = "output_tracks_AP_cut.root", TString outFileName = "ana_small_super.root") 
{
    gSystem->Load("libSt_base.so");
    gSystem->Load("StPicoEvent");

    TFile *inFile = TFile::Open(inFileName.Data(), "READ");
    if (!inFile || inFile->IsZombie()) return;
    TTree *tree = (TTree*)inFile->Get("EventTree");
    if (!tree) return;

    // --- Branch Access ---
    StPicoEvent *event = 0; 
    TClonesArray *posDcaMom = 0; 
    TClonesArray *negDcaMom = 0; 
    TClonesArray *posTracks = 0; // Re-activated for nSigma
    TClonesArray *negTracks = 0; // Re-activated for nSigma

    tree->SetBranchAddress("Event", &event);
    tree->SetBranchAddress("PosDcaMom", &posDcaMom);
    tree->SetBranchAddress("NegDcaMom", &negDcaMom);
    tree->SetBranchAddress("PosTracks", &posTracks);
    tree->SetBranchAddress("NegTracks", &negTracks);

    TFile *outFile = new TFile(outFileName.Data(), "RECREATE");
    
    // Original Histograms
    TH1D *h_invMassLambda = new TH1D("h_invMassLambda", "Invariant Mass; M_{inv} (GeV/c^{2})", 100, 1.1, 1.13);
    TH1D *h_parent_mom = new TH1D("h_parent_mom", "Parent Momentum; |p| (GeV/c)", 100, 0, 5);
    TH1D *h_parent_mom_x = new TH1D("h_parent_mom_x", "Parent Momentum (x-axis); |p| (GeV/c)", 100, 0, 5);
    TH1D *h_parent_mom_y = new TH1D("h_parent_mom_y", "Parent Momentum (y-axis); |p| (GeV/c)", 100, 0, 5);
    TH1D *h_parent_mom_z = new TH1D("h_parent_mom_z", "Parent Momentum (z-axis); |p| (GeV/c)", 100, 0, 5);
    TH1D *h_proton_pt = new TH1D("h_proton_pt", "Proton p_{T}; p_{T} (GeV/c)", 100, 0, 5);
    TH1D *h_pion_pt = new TH1D("h_pion_pt", "Pion p_{T}; p_{T} (GeV/c)", 100, 0, 3);
    TH1D *h_rapidity = new TH1D("h_rapidity", "Rapidity; y", 100, -1.5, 1.5);
    TH2D *h_AP = new TH2D("h_AP", "Armenteros-Podolansky; #alpha; p_{T}^{arm}", 100, -1.0, 1.0, 100, 0.0, 0.25);
    TProfile *h_prof_TP_Rap = new TProfile("h_prof_TP_Rap", "Mean TP vs Rapidity; y; Mean TP", 50, -1.5, 1.5);
    TH2D *h_triple_product_verse_rapidity = new TH2D("h_triple_product_verse_rapidity", "Triple Product vs Rapidity; y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);
    TH2D *h_triple_product_verse_rapidity_nSgima_cutted = new TH2D("h_triple_product_verse_rapidity_nSgima_cutted", "Triple Product vs Rapidity (nSigma Cut); y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);
    TH2D *h_triple_product_verse_rapidity_tof_cutted = new TH2D("h_triple_product_verse_rapidity_tof_cutted", "Triple Product vs Rapidity (TOF Cut); y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);

    TH2D *h_triple_product_verse_proton_pt = new TH2D("h_triple_product_verse_proton_pt", "Triple Product vs Proton pT; p_{T}^{proton} (GeV/c); Triple Product", 100, 0, 3, 100, -1.1, 1.1);
    
    TProfile *h_prof_TP_Proton_mom_pos = new TProfile("h_prof_TP_Proton_mom_pos", "Mean |TP| vs Proton Momentum (TP > 0); |p| (GeV/c); Mean |TP|", 100, 0, 5);
    TProfile *h_prof_TP_Proton_mom_neg = new TProfile("h_prof_TP_Proton_mom_neg", "Mean |TP| vs Proton Momentum (TP < 0); |p| (GeV/c); Mean |TP|", 100, 0, 5);
    TProfile *h_prof_TP_Proton_mom_zoomed_pos = new TProfile("h_prof_TP_Proton_mom_zoomed_pos", "Mean |TP| vs Proton Momentum (Zoomed, TP > 0); |p| (GeV/c); Mean |TP|", 50, 0, 1);
    TProfile *h_prof_TP_Proton_mom_zoomed_neg = new TProfile("h_prof_TP_Proton_mom_zoomed_neg", "Mean |TP| vs Proton Momentum (Zoomed, TP < 0); |p| (GeV/c); Mean |TP|", 50, 0, 1);
    TProfile *h_prof_TP_ProtonPt_pos = new TProfile("h_prof_TP_ProtonPt_pos", "Mean |TP| vs Proton pT (TP > 0); p_{T}^{proton} (GeV/c); Mean |TP|", 100, 0, 3);
    TProfile *h_prof_TP_ProtonPt_neg = new TProfile("h_prof_TP_ProtonPt_neg", "Mean |TP| vs Proton pT (TP < 0); p_{T}^{proton} (GeV/c); Mean |TP|", 100, 0, 3);
    TProfile *h_prof_TP_ProtonPt_zoomed_pos = new TProfile("h_prof_TP_ProtonPt_zoomed_pos", "Mean |TP| vs Proton pT (Zoomed, TP > 0); p_{T}^{proton} (GeV/c); Mean |TP|", 50, 0, 0.5);
    TProfile *h_prof_TP_ProtonPt_zoomed_neg = new TProfile("h_prof_TP_ProtonPt_zoomed_neg", "Mean |TP| vs Proton pT (Zoomed, TP < 0); p_{T}^{proton} (GeV/c); Mean |TP|", 50, 0, 0.5);
    TProfile *h_prof_TP_ProtonPz_pos = new TProfile("h_prof_TP_ProtonPz_pos", "Mean |TP| vs Proton Pz (TP > 0); p_{L}^{proton} (GeV/c); Mean |TP|", 100, 0, 3);
    TProfile *h_prof_TP_ProtonPz_neg = new TProfile("h_prof_TP_ProtonPz_neg", "Mean |TP| vs Proton Pz (TP < 0); p_{L}^{proton} (GeV/c); Mean |TP|", 100, 0, 3);
    
    TProfile *h_prof_TP_Lambda_mom_pos = new TProfile("h_prof_TP_Lambda_mom_pos", "Mean |TP| vs Lambda Momentum (TP > 0); |p| (GeV/c); Mean |TP|", 100, 0, 5);
    TProfile *h_prof_TP_Lambda_mom_neg = new TProfile("h_prof_TP_Lambda_mom_neg", "Mean |TP| vs Lambda Momentum (TP < 0); |p| (GeV/c); Mean |TP|", 100, 0, 5);
    TProfile *h_prof_TP_Lambda_mom_zoomed_pos = new TProfile("h_prof_TP_Lambda_mom_zoomed_pos", "Mean |TP| vs Lambda Momentum (Zoomed, TP > 0); |p| (GeV/c); Mean |TP|", 50, 0, 1);
    TProfile *h_prof_TP_Lambda_mom_zoomed_neg = new TProfile("h_prof_TP_Lambda_mom_zoomed_neg", "Mean |TP| vs Lambda Momentum (Zoomed, TP < 0); |p| (GeV/c); Mean |TP|", 50, 0, 1);
    TProfile *h_prof_TP_lambda_Pt_pos = new TProfile("h_prof_TP_lambda_Pt_pos", "Mean |TP| vs Lambda pT (TP > 0); p_{T} (GeV/c); Mean |TP|", 100, 0, 3);
    TProfile *h_prof_TP_lambda_Pt_neg = new TProfile("h_prof_TP_lambda_Pt_neg", "Mean |TP| vs Lambda pT (TP < 0); p_{T} (GeV/c); Mean |TP|", 100, 0, 3);
    TProfile *h_prof_TP_lambda_Pt_zoomed_pos = new TProfile("h_prof_TP_lambda_Pt_zoomed_pos", "Mean |TP| vs Lambda pT (Zoomed, TP > 0); p_{T} (GeV/c); Mean |TP|", 50, 0, 0.5);
    TProfile *h_prof_TP_lambda_Pt_zoomed_neg = new TProfile("h_prof_TP_lambda_Pt_zoomed_neg", "Mean |TP| vs Lambda pT (Zoomed, TP < 0); p_{T} (GeV/c); Mean |TP|", 50, 0, 0.5);
    TProfile *h_prof_TP_lambda_Pz_pos = new TProfile("h_prof_TP_lambda_Pz_pos", "Mean |TP| vs Lambda Pz (TP > 0); p_{L} (GeV/c); Mean |TP|", 100, 0, 5);
    TProfile *h_prof_TP_lambda_Pz_neg = new TProfile("h_prof_TP_lambda_Pz_neg", "Mean |TP| vs Lambda Pz (TP < 0); p_{L} (GeV/c); Mean |TP|", 100, 0, 5);

    //high TP area
    TH1D *h_proton_pt_high_TP = new TH1D("h_proton_pt_high_TP", "Mean Proton pT at High TP; p_{T}^{proton} (GeV/c)", 100, 0, 3);
    TH1D *h_proton_pz_high_TP = new TH1D("h_proton_pz_high_TP", "Mean Proton Pz at High TP; p_{L}^{proton} (GeV/c)", 100, 0, 3);
    TH1D *h_proton_mom_high_TP = new TH1D("h_proton_mom_high_TP", "Mean Proton Momentum at High TP; |p| (GeV/c)", 100, 0, 5);
    //low TP area
    TH1D *h_proton_pt_low_TP = new TH1D("h_proton_pt_low_TP", "Mean Proton pT at Low TP; p_{T}^{proton} (GeV/c)", 100, 0, 3);
    TH1D *h_proton_pz_low_TP = new TH1D("h_proton_pz_low_TP", "Mean Proton Pz at Low TP; p_{L}^{proton} (GeV/c)", 100, 0, 3);
    TH1D *h_proton_mom_low_TP = new TH1D("h_proton_mom_low_TP", "Mean Proton Momentum at Low TP; |p| (GeV/c)", 100, 0, 5);

    //testing histograms
    TH2D *h_TP_verse_rap_low_Lambda_mom = new TH2D("h_TP_verse_rap_low_Lambda_mom", "Triple Product vs Rapidity (Low Lambda Mom); y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);
    TH1D *h_TP_low_lambda_mom = new TH1D("h_TP_low_lambda_mom", "Triple Product (Low Lambda Mom); Triple Product", 100, -1.1, 1.1);
    TH1D *h_TP_low_lambda_pt = new TH1D("h_TP_low_lambda_pt", "Triple Product (Low Lambda pT); Triple Product", 100, -1.1, 1.1);
    TH1D *h_TP_low_proton_mom = new TH1D("h_TP_low_proton_mom", "Triple Product (Low Proton Mom); Triple Product", 100, -1.1, 1.1);
    TH1D *h_TP_low_proton_pt = new TH1D("h_TP_low_proton_pt", "Triple Product (Low Proton pT); Triple Product", 100, -1.1, 1.1);
    TH1D *h_bField = new TH1D("h_bField", "Magnetic Field; B (kG); Events", 100, -6.0, 6.0);
    Long64_t nEntries = tree->GetEntries();
    if (nEntries > 100000) nEntries = 10000; 

    double nEntries_ratio = 0;
    double big_PT_count = 0;
    double small_PT_count = 0;

    for (Long64_t i = 0; i < nEntries; i++) {        
        if (i % 1000 == 0) cout << "Processing entry " << i << " / " << nEntries << endl;

        tree->GetEntry(i);
        // if (!event || !posDcaMom || !negDcaMom || !posTracks || !negTracks) continue;

        if (event) h_bField->Fill(event->bField());

        int nPairs = posDcaMom->GetEntriesFast();
        for (int j = 0; j < nPairs; j++) {
            // 1. PID Check (The nSigma condition)
            StPicoTrack *pTrk = (StPicoTrack*)posTracks->At(j);
            StPicoTrack *nTrk = (StPicoTrack*)negTracks->At(j);
            if (!pTrk || !nTrk) continue;

            // Applying a standard 3-sigma cut for both particles
            if (TMath::Abs(pTrk->nSigmaProton()) > 3.0) continue;
            if (TMath::Abs(nTrk->nSigmaPion()) > 3.0)   continue;

            // 2. Retrieve Kinematics (Already 10e-15 scaled)
            TVector3 *pMomPtr = (TVector3*)posDcaMom->At(j);
            TVector3 *nMomPtr = (TVector3*)negDcaMom->At(j);
            if (!pMomPtr || !nMomPtr) continue;

            TVector3 pos_mom = *pMomPtr;
            TVector3 neg_mom = *nMomPtr;
            TVector3 parent_mom = pos_mom + neg_mom;

            TLorentzVector pos_4mom, neg_4mom;
            pos_4mom.SetVectM(pos_mom, m_p);
            neg_4mom.SetVectM(neg_mom, m_pi);
            TLorentzVector parent_4mom = pos_4mom + neg_4mom;

            // AP Plot
            std::pair<double, double> ap = find_AP_parameters(pos_mom, neg_mom);

            // if (TMath::Abs(ap.first - alpha_center) > 0.05) continue; // Focus on Lambda-like decays
            h_AP->Fill(ap.first, ap.second);

            // 3. Fill Histograms
            h_invMassLambda->Fill(parent_4mom.M());
            h_rapidity->Fill(parent_4mom.Rapidity());
            h_parent_mom->Fill(parent_mom.Mag());
            h_parent_mom_x->Fill(parent_mom.X());
            h_parent_mom_y->Fill(parent_mom.Y());
            h_parent_mom_z->Fill(parent_mom.Z());
            h_proton_pt->Fill(pos_4mom.Pt());
            h_pion_pt->Fill(neg_4mom.Pt());

            // Triple Product (TP)
            TLorentzVector pos_rest = pos_4mom;
            pos_rest.Boost(-parent_4mom.BoostVector());
            TVector3 normal = unit_beam_direction.Cross(parent_mom).Unit();
            double triple_product = normal.Dot(pos_rest.Vect().Unit());

            h_triple_product_verse_rapidity->Fill(parent_4mom.Rapidity(), triple_product);
            h_prof_TP_Rap->Fill(parent_4mom.Rapidity(), TMath::Abs(triple_product));
            h_triple_product_verse_proton_pt->Fill(pos_4mom.Pt(), triple_product);
            double tp_abs = TMath::Abs(triple_product);
            if (triple_product > 0) {
                h_prof_TP_Proton_mom_pos->Fill(pos_4mom.P(), tp_abs);
                h_prof_TP_Proton_mom_zoomed_pos->Fill(pos_4mom.P(), tp_abs);
                h_prof_TP_ProtonPt_pos->Fill(pos_4mom.Pt(), tp_abs);
                h_prof_TP_ProtonPt_zoomed_pos->Fill(pos_4mom.Pt(), tp_abs);
                h_prof_TP_ProtonPz_pos->Fill(pos_4mom.Pz(), tp_abs);

                h_prof_TP_Lambda_mom_pos->Fill(parent_4mom.P(), tp_abs);
                h_prof_TP_Lambda_mom_zoomed_pos->Fill(parent_4mom.P(), tp_abs);
                h_prof_TP_lambda_Pt_pos->Fill(parent_4mom.Pt(), tp_abs);
                h_prof_TP_lambda_Pt_zoomed_pos->Fill(parent_4mom.Pt(), tp_abs);
                h_prof_TP_lambda_Pz_pos->Fill(parent_4mom.Pz(), tp_abs);
            } else if (triple_product < 0) {
                h_prof_TP_Proton_mom_neg->Fill(pos_4mom.P(), tp_abs);
                h_prof_TP_Proton_mom_zoomed_neg->Fill(pos_4mom.P(), tp_abs);
                h_prof_TP_ProtonPt_neg->Fill(pos_4mom.Pt(), tp_abs);
                h_prof_TP_ProtonPt_zoomed_neg->Fill(pos_4mom.Pt(), tp_abs);
                h_prof_TP_ProtonPz_neg->Fill(pos_4mom.Pz(), tp_abs);

                h_prof_TP_Lambda_mom_neg->Fill(parent_4mom.P(), tp_abs);
                h_prof_TP_Lambda_mom_zoomed_neg->Fill(parent_4mom.P(), tp_abs);
                h_prof_TP_lambda_Pt_neg->Fill(parent_4mom.Pt(), tp_abs);
                h_prof_TP_lambda_Pt_zoomed_neg->Fill(parent_4mom.Pt(), tp_abs);
                h_prof_TP_lambda_Pz_neg->Fill(parent_4mom.Pz(), tp_abs);
            }

            if (parent_4mom.Rapidity() > -0.5 && parent_4mom.Rapidity() < 0.5) {
                if (triple_product > 0.8) {
                    h_proton_pt_high_TP->Fill(pos_4mom.Pt());
                    h_proton_pz_high_TP->Fill(TMath::Abs(pos_4mom.Pz()));
                    h_proton_mom_high_TP->Fill(pos_mom.Mag());
                    big_PT_count++;
                } else if (triple_product < 0.2 && triple_product > 0.0) {
                    h_proton_pt_low_TP->Fill(pos_4mom.Pt());
                    h_proton_pz_low_TP->Fill(TMath::Abs(pos_4mom.Pz()));
                    h_proton_mom_low_TP->Fill(pos_mom.Mag());
                    small_PT_count++;
                }
            }

            if (parent_mom.Mag() < 0.3){
                h_TP_verse_rap_low_Lambda_mom->Fill(parent_4mom.Rapidity(), triple_product);
                h_TP_low_lambda_mom->Fill(triple_product);
            }

            if (parent_4mom.Pt() < 0.3){
                h_TP_low_lambda_pt->Fill(triple_product);
            }

            if (pos_mom.Mag() < 0.3) h_TP_low_proton_mom->Fill(triple_product);
            if (pos_4mom.Pt() < 0.3) h_TP_low_proton_pt->Fill(triple_product);
            

            if (TMath::Abs(pTrk->nSigmaProton()) <= 1.0 && TMath::Abs(nTrk->nSigmaPion()) <= 1.0) {
                h_triple_product_verse_rapidity_nSgima_cutted->Fill(parent_4mom.Rapidity(), triple_product);
            }

        } // End of pair loop
    } // End of event loop
    nEntries_ratio = big_PT_count / small_PT_count;
    std::cout << "High TP count: " << big_PT_count << ", Low TP count: " << small_PT_count << ", Ratio (High/Low): " << nEntries_ratio << std::endl;

    outFile->Write();
    outFile->Close();
    inFile->Close();
    
    cout << "Analysis complete. Output written to " << outFileName << endl;
}