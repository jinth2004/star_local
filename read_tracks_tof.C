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

const Float_t m_p = 0.938272;
const Float_t m_pi = 0.13957;
const TVector3 unit_beam_direction(0, 0, 1);

// Helper Function for AP Parameters
std::pair<double, double> find_AP_parameters(const TVector3 &p1, const TVector3 &p2) {
    TVector3 pParent = p1 + p2;
    double pl1 = p1.Dot(pParent) / pParent.Mag();
    double pl2 = p2.Dot(pParent) / pParent.Mag();
    double denom = pl1 + pl2;
    if (denom == 0.0) return std::make_pair(-999.0, -999.0);
    double alpha = (pl1 - pl2) / denom;
    double pT = p1.Perp(pParent);
    return std::make_pair(alpha, pT);
}

void read_tracks_tof(TString inFileName = "output_tracks_tof.root", TString outFileName = "output_ana_tof.root") {
    gSystem->Load("libSt_base.so");
    gSystem->Load("StPicoEvent");

    TFile *inFile = TFile::Open(inFileName.Data(), "READ");
    if (!inFile || inFile->IsZombie()) return;
    TTree *tree = (TTree *)inFile->Get("EventTree");
    if (!tree) return;

    // --- Branch Access (Matched to StLambdaMaker Output) ---
    StPicoEvent *event = 0;
    TClonesArray *posDcaMom = 0;
    TClonesArray *negDcaMom = 0;
    TClonesArray *posTracks = 0;
    TClonesArray *negTracks = 0;
    TClonesArray *posBTofTraits = 0; // Pre-matched TOF traits for protons
    TClonesArray *negBTofTraits = 0; // Pre-matched TOF traits for pions

    tree->SetBranchAddress("Event", &event);
    tree->SetBranchAddress("PosDcaMom", &posDcaMom);
    tree->SetBranchAddress("NegDcaMom", &negDcaMom);
    tree->SetBranchAddress("PosTracks", &posTracks);
    tree->SetBranchAddress("NegTracks", &negTracks);
    tree->SetBranchAddress("PosBTofTraits", &posBTofTraits);
    tree->SetBranchAddress("NegBTofTraits", &negBTofTraits);

    TFile *outFile = new TFile(outFileName.Data(), "RECREATE");

    // Histograms
    TH1D *h_invMassLambda = new TH1D("h_invMassLambda", "Invariant Mass; M_{inv} (GeV/c^{2})", 100, 1.1, 1.3);
    TH1D *h_parent_mom = new TH1D("h_parent_mom", "Parent Momentum; |p| (GeV/c)", 100, 0, 5);
    TH1D *h_proton_pt = new TH1D("h_proton_pt", "Proton p_{T}; p_{T} (GeV/c)", 100, 0, 3);
    TH1D *h_pion_pt = new TH1D("h_pion_pt", "Pion p_{T}; p_{T} (GeV/c)", 100, 0, 3);
    TH1D *h_rapidity = new TH1D("h_rapidity", "Rapidity; y", 100, -1.5, 1.5);
    TH2D *h_AP = new TH2D("h_AP", "Armenteros-Podolansky; #alpha; p_{T}^{arm}", 100, -1.0, 1.0, 100, 0.0, 0.25);
    TProfile *h_prof_TP_Rap = new TProfile("h_prof_TP_Rap", "Mean TP vs Rapidity; y; Mean TP", 50, -1.5, 1.5);
    TH2D *h_triple_product_verse_rapidity = new TH2D("h_triple_product_verse_rapidity", "Triple Product vs Rapidity; y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);
    TH2D *h_triple_product_verse_rapidity_nSgima_cutted = new TH2D("h_triple_product_verse_rapidity_nSgima_cutted", "Triple Product vs Rapidity (nSigma Cut); y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);
    TH2D *h_triple_product_verse_rapidity_tof_cutted = new TH2D("h_triple_product_verse_rapidity_tof_cutted", "Triple Product vs Rapidity (TOF Cut); y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);

    Long64_t nEntries = tree->GetEntries();
    if (nEntries > 50000) nEntries = 50000;

    for (Long64_t i = 0; i < nEntries; i++) {
        if (i % 500 == 0) cout << "Processing entry " << i << " / " << nEntries << endl;
        tree->GetEntry(i);
        if (!event || !posDcaMom || !posTracks || !posBTofTraits) continue;

        int nPairs = posDcaMom->GetEntriesFast();
        for (int j = 0; j < nPairs; j++) {
            StPicoTrack *pTrk = (StPicoTrack *)posTracks->At(j);
            StPicoTrack *nTrk = (StPicoTrack *)negTracks->At(j);
            if (!pTrk || !nTrk) continue;

            // 1. Initial TPC Cut (3-sigma)
            if (TMath::Abs(pTrk->nSigmaProton()) > 3.0 || TMath::Abs(nTrk->nSigmaPion()) > 3.0) continue;

            TVector3 pos_mom = *((TVector3 *)posDcaMom->At(j));
            TVector3 neg_mom = *((TVector3 *)negDcaMom->At(j));
            TVector3 parent_mom = pos_mom + neg_mom;

            TLorentzVector pos_4mom, neg_4mom;
            pos_4mom.SetVectM(pos_mom, m_p);
            neg_4mom.SetVectM(neg_mom, m_pi);
            TLorentzVector parent_4mom = pos_4mom + neg_4mom;

            // --- Fill Original Plots ---
            h_invMassLambda->Fill(parent_4mom.M());
            h_rapidity->Fill(parent_4mom.Rapidity());
            h_parent_mom->Fill(parent_mom.Mag());
            h_proton_pt->Fill(pos_4mom.Pt());
            h_pion_pt->Fill(neg_4mom.Pt());

            TLorentzVector pos_rest = pos_4mom;
            pos_rest.Boost(-parent_4mom.BoostVector());
            TVector3 normal = unit_beam_direction.Cross(parent_mom).Unit();
            double triple_product = normal.Dot(pos_rest.Vect().Unit());

            h_triple_product_verse_rapidity->Fill(parent_4mom.Rapidity(), triple_product);
            h_prof_TP_Rap->Fill(parent_4mom.Rapidity(), triple_product);

            // nSigma Cut Plot (1-sigma)
            if(TMath::Abs(pTrk->nSigmaProton()) <= 1.0 && TMath::Abs(nTrk->nSigmaPion()) <= 1.0) {
                h_triple_product_verse_rapidity_nSgima_cutted->Fill(parent_4mom.Rapidity(), triple_product);
            }

            std::pair<double, double> ap = find_AP_parameters(pos_mom, neg_mom);
            h_AP->Fill(ap.first, ap.second);

            // --- 2. TOF Cut (Using direct trait branches from Maker) ---
            StPicoBTofPidTraits *pTof = (StPicoBTofPidTraits*)posBTofTraits->At(j);
            StPicoBTofPidTraits *nTof = (StPicoBTofPidTraits*)negBTofTraits->At(j);
            
            if (pTof && nTof && pTof->btofBeta() > 0 && nTof->btofBeta() > 0) {
                double m2p = pos_mom.Mag2() * (1.0/pow(pTof->btofBeta(), 2) - 1.0);
                double m2pi = neg_mom.Mag2() * (1.0/pow(nTof->btofBeta(), 2) - 1.0);

                // TOF window: Proton rest mass ~0.88, Pion rest mass ~0.02
                if (m2p > 0.6 && m2p < 1.2 && m2pi > -0.1 && m2pi < 0.15) {
                    h_triple_product_verse_rapidity_tof_cutted->Fill(parent_4mom.Rapidity(), triple_product);
                }
            }
        }
    }

    outFile->Write();
    outFile->Close();
    inFile->Close();
    cout << "Analysis complete. Output written to " << outFileName << endl;
}