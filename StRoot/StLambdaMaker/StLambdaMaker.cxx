#include "TSystem.h"
#include "TClonesArray.h"
#include "TChain.h"
#include "TFile.h"
#include "TH1F.h"
#include "TH2D.h"
#include "TLorentzVector.h"
#include "TProfile.h"
#include "vector"
#include "StLambdaMaker.h"
#include "../StPicoEvent/StPicoEvent.h"
#include "../StPicoEvent/StPicoTrack.h"
#include "../StPicoEvent/StPicoHelix.h"
#include "../StPicoEvent/StPicoPhysicalHelix.h"

#include <iostream>

using namespace std; // Added for robust compilation of cout/endl/vector
using namespace units;

// STAR class forward declaration is not needed if the headers were included
// but since the StPico* classes are loaded via gSystem->Load, we proceed.

Float_t m_p = 0.938272;     // GeV/c^2
Float_t m_pi = 0.13957;     // GeV/c^2
Float_t m_k = 0.49367;      // GeV/c^2
Float_t m_lambda = 1.11568; // GeV/c^2
TVector3 pVtx(0, 0, 0);
TVector3 unit_beam_direction(0, 0, 1); // Assuming beam along z-axis

double mom_to_right_scale = 10e-15; // scale momentum to the realistic range

int testing_variable = 0;

// Function prototypes
int find_particle_mass(Float_t nSigmaPi, Float_t nSigmaK, Float_t nSigmaP);
void fillArmenterosPodolanski(TH2D *hist, const TVector3 p1, const TVector3 p2, int charge1);
pair<double, double> find_AP_parameters(const TVector3 p1, const TVector3 p2); // find parameters for AP plot, positive track first, return <alpha, pt>

int make_ana()
{
    // --- STAR libraries (adjust names as needed on your site) ---
    // gSystem->Load("libStarClassLibrary.so");
    // gSystem->Load("libStarRoot.so");
    // gSystem->Load("St_base"); // This might not be needed for just PicoDst reading
    // gSystem->Load("libStPicoEvent.so");  // provides StPicoEvent/StPicoTrack dictionaries

    // --- Input chain ---
    TChain *chain = new TChain("PicoDst");
    // NOTE: This file must exist in your current directory or be accessible
    chain->Add("st_physics_19083049_raw_1000016.picoDst.root");

    std::cout << "Number of entries: " << chain->GetEntries() << endl;
    chain->SetBranchStatus("*", 0);      // Turn off all branches
    chain->SetBranchStatus("Event*", 1); // Turn on only Event info
    chain->SetBranchStatus("Track*", 1); // Turn on only Track info

    // --- Branches (same structure you used) ---
    TClonesArray *tracks = new TClonesArray("StPicoTrack");
    TClonesArray *picoEvents = new TClonesArray("StPicoEvent");
    chain->SetBranchAddress("Event", &picoEvents);
    chain->SetBranchAddress("Track", &tracks);

    // --- Output ---
    TString outputFileName = "star_output.root";
    TFile *file = new TFile(outputFileName, "RECREATE");
    file->cd();

    // information histograms
    TH1D *h_nTracks = new TH1D("h_nTracks", "Number of Tracks per Event;N_{tracks};Counts", 100, 0, 1000);
    TH1D *h_isPrimary = new TH1D("h_isPrimary", "Is Primary Track;isPrimary;Counts", 2, -0.5, 1.5);
    TH1D *h_pVtx_x = new TH1D("h_pVtx_x", "Primary Vertex X; x (cm); Counts", 100, -1, 1);
    TH1D *h_pVtx_y = new TH1D("h_pVtx_y", "Primary Vertex Y; y (cm); Counts", 100, -1, 1);
    TH1D *h_pVtx_z = new TH1D("h_pVtx_z", "Primary Vertex Z; z (cm); Counts", 100, -100, 100);
    TH2D *h_pVtx_xy = new TH2D("h_pVtx_xy", "Primary Vertex XY; x (cm); y (cm)", 100, -1, 1, 100, -1, 1);
    TH1D *h_momentum = new TH1D("h_momentum", "Track Momentum; p (GeV/c); Counts", 100, 0, 10);
    TH1D *h_momentum_dca = new TH1D("h_momentum_dca", "Momentum at DCA Point; p (GeV/c); Counts", 100, 0, 10);
    TH1D *h_multiplicity = new TH1D("h_multiplicity", "Event Multiplicity; GRefMult; Counts", 100, 0, 1000);
    TH1D *h_invMass_lambda = new TH1D("h_invMass_lambda", "Invariant Mass of Lambda; M_{inv} (GeV/c^2); Counts", 100, 1.0, 1.5);
    TH1D *h_invMass_anti_lambda = new TH1D("h_invMass_anti_lambda", "Invariant Mass of Anti-Lambda; M_{inv} (GeV/c^2); Counts", 100, 1.0, 1.5);
    TH1D *h_rapidity_lambda_lab = new TH1D("h_rapidity_lambda_lab", "Rapidity of Lambda in Lab Frame; y; Counts", 100, -3, 3);
    TH1D *h_rapidity_lambda_lab_side = new TH1D("h_rapidity_lambda_lab_side", "Rapidity of Lambda in Lab Frame; y; Counts", 100, -3, 3);
    TH1D *h_rapidity_anti_lambda_lab = new TH1D("h_rapidity_anti_lambda_lab", "Rapidity of Anti-Lambda in Lab Frame; y; Counts", 100, -3, 3);

    // Triple product histograms
    TH2D *h_triple_product_verse_rapidity = new TH2D("h_triple_product_verse_rapidity", "Triple Product vs Rapidity; y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);
    TH2D *h_triple_product_verse_rapidity_lambda = new TH2D("h_triple_product_verse_rapidity_lambda", "Triple Product vs Rapidity; y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);
    TH2D *h_triple_product_verse_rapidity_anti_lambda = new TH2D("h_triple_product_verse_rapidity_anti_lambda", "Triple Product vs Rapidity; y; Triple Product", 100, -3, 3, 100, -1.1, 1.1);
    TProfile *h_prof_TP_Rap = new TProfile("h_prof_TP_Rap", "Mean Triple Product vs Rapidity; y; Mean Triple Product", 100, -3, 3);
    TProfile *h_prof_TP_Rap_lambda = new TProfile("h_prof_TP_Rap_lambda", "Mean Triple Product vs Rapidity; y; Mean Triple Product", 100, -3, 3);
    TProfile *h_prof_TP_Rap_anti_lambda = new TProfile("h_prof_TP_Rap_anti_lambda", "Mean Triple Product vs Rapidity; y; Mean Triple Product", 100, -3, 3);

    TH2D *h_triple_product_verse_alpha = new TH2D("h_triple_product_verse_alpha", "Triple Product vs #alpha; #alpha; Triple Product", 100, -1.5, 1.5, 100, -1.1, 1.1);
    TH2D *h_triple_product_verse_alpha_lambda = new TH2D("h_triple_product_verse_alpha_lambda", "Triple Product vs #alpha; #alpha; Triple Product", 100, 0.4, 0.9, 100, -1.1, 1.1);
    TH2D *h_triple_product_verse_alpha_anti_lambda = new TH2D("h_triple_product_verse_alpha_anti_lambda", "Triple Product vs #alpha; #alpha; Triple Product", 100, -0.9, -0.4, 100, -1.1, 1.1);

    // DCA statistics histograms
    TH1D *h_Vertx_dca_daughter = new TH1D("h_Vertx_dca_daughter", "DCA to Primary Vertex (Daughter Tracks); DCA (cm); Counts", 100, 0, 10);
    TH1D *h_dca_daughter = new TH1D("h_DCA_daughter", "DCA between Daughter Tracks; DCA (cm); Counts", 100, 0, 10);
    TH1D *h_Vertx_dca_parent = new TH1D("h_Vertx_dca_parent", "DCA to Primary Vertex (Parent Particle); DCA (cm); Counts", 100, 0, 10);
    TH1D *h_Vertx_dca_parent_lambda = new TH1D("h_Vertx_dca_parent_lambda", "DCA to Primary Vertex (Parent #Lambda); DCA (cm); Counts", 100, 0, 1);
    TH1D *h_Vertx_dca_parent_anti_lambda = new TH1D("h_Vertx_dca_parent_anti_lambda", "DCA to Primary Vertex (Parent #bar{#Lambda}); DCA (cm); Counts", 100, 0, 1);
    TH1D *h_Vertx_dca_daughter_pos = new TH1D("h_Vertx_dca_daughter_pos", "DCA to Primary Vertex (Daughter Tracks); DCA (cm); Counts", 100, 0, 10);
    TH1D *h_Vertx_dca_daughter_neg = new TH1D("h_Vertx_dca_daughter_neg", "DCA to Primary Vertex (Daughter Tracks); DCA (cm); Counts", 100, 0, 10);

    // Armenteros-Podolanski histograms
    TH2D *h_AP = new TH2D("h_AP", "Armenteros-Podolanski (All);#alpha;p_{T}^{arm} (GeV/c)", 90, -3, 3, 90, 0.0, 2.0);
    TH2D *h_AP_zoom = new TH2D("h_AP_zoom", "Armenteros-Podolanski (Zoomed);#alpha;p_{T}^{arm} (GeV/c)", 90, -1.5, 1.5, 90, 0.0, 0.3);
    TH2D *h_AP_multiplicity = new TH2D("h_AP_multiplicity", "Armenteros-Podolanski (Multiplicity);#alpha;p_{T}^{arm} (GeV/c)", 90, -1.5, 1.5, 90, 0.0, 0.3);
    TH2D *h_AP_lambda = new TH2D("h_AP_lambda", "Armenteros-Podolanski (#Lambda);#alpha;p_{T}^{arm} (GeV/c)", 90, -1.5, 1.5, 90, 0.0, 0.3);

    // Put OUTSIDE the event loop, make faster
    vector<StPicoPhysicalHelix> pos_helixes;
    vector<StPicoPhysicalHelix> neg_helixes;
    vector<bool> is_proton;
    vector<bool> is_pion;
    pos_helixes.reserve(1000); // To make it even faster, reserve memory space in advance
    neg_helixes.reserve(1000);
    is_proton.reserve(1000);
    is_pion.reserve(1000);

    pair<Double_t, Double_t> ap_point;
    pair<double, double> ap_parameters;

    // --- Event / track loop ---
    Long64_t nEntries = chain->GetEntries();
    if (nEntries > 10000)
        nEntries = 5000; // limit for testing
    for (Long64_t i = 0; i < nEntries; ++i)
    {
        chain->GetEntry(i);
        StPicoEvent *picoEvent = (StPicoEvent *)picoEvents->At(0);

        Double_t bField = picoEvent->bField();      // returns field in kilogauss
        TVector3 pVtx = picoEvent->primaryVertex(); // primary vertex position in cm
        Int_t GMult = picoEvent->grefMult();        // multiplicity estimator
        h_multiplicity->Fill(GMult);
        h_pVtx_x->Fill(pVtx.X());
        h_pVtx_y->Fill(pVtx.Y());
        h_pVtx_z->Fill(pVtx.Z());
        h_pVtx_xy->Fill(pVtx.X(), pVtx.Y());

        // print out important information
        const int n_tracks = tracks->GetEntries();
        std::cout << "number of tracks: " << n_tracks << endl;
        if (i % 10 == 0)
        {
            std::cout << "Processed " << i << " / " << nEntries << " events.\n";
        }

        h_nTracks->Fill(n_tracks);

        if (GMult < 100)
            continue; // multiplicity cut
        // if (std::abs(pVtx.z()) > 20) continue; // vertex z cut

        for (int j = 0; j < n_tracks; ++j)
        {
            // Track
            StPicoTrack *track = (StPicoTrack *)tracks->At(j);
            if (!track)
                continue;

            // check if the track is primary
            if (track->isPrimary())
            {
                h_isPrimary->Fill(1);
            }
            else
            {
                h_isPrimary->Fill(0);
            }
            // if (track->isPrimary())
            //     continue; // only keep non-primary tracks

            // parameters for PID
            Float_t nSigmaPi = track->nSigmaPion();
            Float_t nSigmaK = track->nSigmaKaon();
            Float_t nSigmaP = track->nSigmaProton();
            Float_t pid_index = find_particle_mass(nSigmaPi, nSigmaK, nSigmaP); // pi:1, K:2, p:3

            // Float_t dedx = track->dEdx();
            TVector3 mom = track->gMom();
            double p = mom.Mag();
            h_momentum->Fill(p);

            // DCA cut to primary vertex, only keep the daughter tracks
            Float_t originDca = track->gDCA(pVtx).Mag();
            h_Vertx_dca_daughter->Fill(originDca);
            if (originDca < 1)
                continue;
            // try is primary for the track

            if (track->charge() > 0)
            {
                pos_helixes.push_back(track->helix(bField));
                is_proton.push_back(pid_index == 3); // true if proton
            }
            else if (track->charge() < 0)
            {
                neg_helixes.push_back(track->helix(bField));
                is_pion.push_back(pid_index == 1); // true if pion
            }
        } // end of track loop

        // Armenteros Podolanski Loop
        for (unsigned int p_idx = 0; p_idx < pos_helixes.size(); ++p_idx)
        {
            StPicoPhysicalHelix &pos_helix = pos_helixes[p_idx];

            for (unsigned int n_idx = 0; n_idx < neg_helixes.size(); ++n_idx)
            {
                StPicoPhysicalHelix &neg_helix = neg_helixes[n_idx];

                // Find the DCA point between the two tracks
                // pathLengths returns a pair: first is for pos_helix, second is for neg_helix
                pair<Double_t, Double_t> ap_point = pos_helix.pathLengths(neg_helix);

                // Get the 3D position of each track at the DCA point
                TVector3 pos_dcaPoint = pos_helix.at(ap_point.first);
                TVector3 neg_dcaPoint = neg_helix.at(ap_point.second);

                // Calculate the separation distance at the decay point
                Double_t decay_dca = (pos_dcaPoint - neg_dcaPoint).Mag();
                h_dca_daughter->Fill(decay_dca);
                if (decay_dca > 0.5)
                    continue; // DCA cut: exclude separation > 0.5 cm

                // Reconstruct two daughters
                TVector3 pos_mom_dcaPoint = pos_helix.momentumAt(ap_point.first, bField);
                TVector3 neg_mom_dcaPoint = neg_helix.momentumAt(ap_point.second, bField);
                pos_mom_dcaPoint *= mom_to_right_scale; // scale to the realistic momentum range
                neg_mom_dcaPoint *= mom_to_right_scale;

                TVector3 parent_mom = pos_mom_dcaPoint + neg_mom_dcaPoint;
                TVector3 parent_pos = (pos_dcaPoint + neg_dcaPoint) * 0.5;

                h_momentum_dca->Fill(pos_mom_dcaPoint.Mag());
                h_momentum_dca->Fill(neg_mom_dcaPoint.Mag());

                // get alpha and pt
                ap_parameters = find_AP_parameters(pos_mom_dcaPoint, neg_mom_dcaPoint); // pos go first, return <alpha, pt>

                // Create the parent helix to check where it came from
                StPicoPhysicalHelix parent_Helix(parent_mom, parent_pos, bField, 0);
                Double_t parent_dcaToVtx = parent_Helix.distance(pVtx, true);

                h_Vertx_dca_parent->Fill(parent_dcaToVtx);

                if (parent_dcaToVtx > 0.5)
                    continue; // DCA cut: only keep parents coming from primary vertex

                // parent particle reconstruction
                if (ap_parameters.second > 0.06 && ap_parameters.second < 0.11)
                {
                    if (ap_parameters.first < 0.86 && ap_parameters.first > 0.5)
                    {
                        TLorentzVector pos_4mom;
                        pos_4mom.SetVectM(pos_mom_dcaPoint, m_p);
                        TLorentzVector neg_4mom;
                        neg_4mom.SetVectM(neg_mom_dcaPoint, m_pi);
                        TLorentzVector parent_4mom = pos_4mom + neg_4mom;

                        // Rapidity and invariant mass
                        double parent_rapidity = parent_4mom.Rapidity();
                        if (std::abs(pVtx.z()) < 20)
                        {
                            h_rapidity_lambda_lab->Fill(parent_rapidity);
                        }
                        if (pVtx.z() > 20 && pVtx.z() < 40)
                        {
                            h_rapidity_lambda_lab_side->Fill(parent_rapidity);
                        }
                        double invMass = parent_4mom.M();
                        h_invMass_lambda->Fill(invMass);

                        // triple product
                        TLorentzVector pos_4mom_boost = pos_4mom;                                   // copy before boost
                        pos_4mom_boost.Boost(-parent_4mom.BoostVector());                           // boost to parent rest frame
                        TVector3 unit_pos_mom_dcaPoint = pos_4mom_boost.Vect().Unit();              // unit vector of the positive track momentum at DCA point
                        TVector3 normal_unit_vector = unit_beam_direction.Cross(parent_mom).Unit(); // normal vector to the production plane
                        double triple_product = normal_unit_vector.Dot(unit_pos_mom_dcaPoint);
                        h_triple_product_verse_rapidity_lambda->Fill(parent_rapidity, triple_product);
                        h_triple_product_verse_alpha_lambda->Fill(ap_parameters.first, triple_product);
                        h_prof_TP_Rap_lambda->Fill(parent_rapidity, triple_product);

                        // dca to vertex
                        double dca_to_vtx_pos = pos_helix.distance(pVtx, true);
                        double dca_to_vtx_neg = neg_helix.distance(pVtx, true);
                        h_Vertx_dca_daughter_pos->Fill(dca_to_vtx_pos);
                        h_Vertx_dca_daughter_neg->Fill(dca_to_vtx_neg);
                        h_Vertx_dca_parent_lambda->Fill(parent_dcaToVtx);
                    }
                    if (ap_parameters.first < -0.5 && ap_parameters.first > -0.86)
                    {
                        TLorentzVector pos_4mom;
                        pos_4mom.SetVectM(pos_mom_dcaPoint, m_pi);
                        TLorentzVector neg_4mom;
                        neg_4mom.SetVectM(neg_mom_dcaPoint, m_p);
                        TLorentzVector parent_4mom = pos_4mom + neg_4mom;

                        // Rapidity and invariant mass
                        double parent_rapidity = parent_4mom.Rapidity();
                        h_rapidity_anti_lambda_lab->Fill(parent_rapidity);

                        double invMass = parent_4mom.M();
                        h_invMass_anti_lambda->Fill(invMass);

                        // triple product
                        TLorentzVector pos_4mom_boost = pos_4mom;                                   // copy before boost
                        pos_4mom_boost.Boost(-parent_4mom.BoostVector());                           // boost to parent rest frame
                        TVector3 unit_pos_mom_dcaPoint = pos_4mom_boost.Vect().Unit();              // unit vector of the positive track momentum at DCA point
                        TVector3 normal_unit_vector = unit_beam_direction.Cross(parent_mom).Unit(); // normal vector to the production plane
                        double triple_product = normal_unit_vector.Dot(unit_pos_mom_dcaPoint);
                        h_triple_product_verse_rapidity_anti_lambda->Fill(parent_rapidity, triple_product);
                        h_triple_product_verse_alpha_anti_lambda->Fill(ap_parameters.first, triple_product);
                        h_prof_TP_Rap_anti_lambda->Fill(parent_rapidity, triple_product);

                        // dca to vertex
                        h_Vertx_dca_parent_anti_lambda->Fill(parent_dcaToVtx);
                    }
                }
                // calculate for all
                TLorentzVector pos_4mom;
                pos_4mom.SetVectM(pos_mom_dcaPoint, m_pi);
                TLorentzVector neg_4mom;
                neg_4mom.SetVectM(neg_mom_dcaPoint, m_p);
                TLorentzVector parent_4mom = pos_4mom + neg_4mom;

                // Rapidity and invariant mass
                double parent_rapidity = parent_4mom.Rapidity();

                // triple product
                TLorentzVector pos_4mom_boost = pos_4mom;                                   // copy before boost
                pos_4mom_boost.Boost(-parent_4mom.BoostVector());                           // boost to parent rest frame
                TVector3 unit_pos_mom_dcaPoint = pos_4mom_boost.Vect().Unit();              // unit vector of the positive track momentum at DCA point
                TVector3 normal_unit_vector = unit_beam_direction.Cross(parent_mom).Unit(); // normal vector to the production plane
                double triple_product = normal_unit_vector.Dot(unit_pos_mom_dcaPoint);
                h_triple_product_verse_rapidity->Fill(parent_rapidity, triple_product);
                h_prof_TP_Rap->Fill(parent_rapidity, triple_product);
                h_triple_product_verse_alpha->Fill(ap_parameters.first, triple_product);

                // Fill the AP histograms
                h_AP->Fill(ap_parameters.first, ap_parameters.second);
                h_AP_zoom->Fill(ap_parameters.first, ap_parameters.second);

                // cout << "Event " << i << endl;
                // cout << "Pos track: p = " << pos_mom_dcaPoint.Mag() << " GeV/c, DCA to vertex = " << parent_dcaToVtx << " cm" << endl;
                // cout << "Neg track: p = " << neg_mom_dcaPoint.Mag() << endl;
                // cout << "Decay DCA = " << decay_dca << " cm" << endl << endl;
                if (GMult > 100)
                {
                    h_AP_multiplicity->Fill(ap_parameters.first, ap_parameters.second);
                }

                // If both tracks are identified as proton and pion, fill the lambda histogram
                if (is_proton[p_idx] && is_pion[n_idx])
                {
                    h_AP_lambda->Fill(ap_parameters.first, ap_parameters.second);
                }
            } // end of neg_helixes loop
        } // end of pos_helixes loop

        pos_helixes.clear();
        neg_helixes.clear();
        is_proton.clear();
        is_pion.clear();
    } // end of event loop

    // --- Write & close ---
    file->Write();
    file->Close();

    // Delete pointers to free up memory
    delete file;
    delete tracks;
    delete picoEvents;
    delete chain;

    std::cout << "Wrote histograms to " + outputFileName + "\n";
    return 0;
} // end of make_ana()

int find_particle_mass(Float_t nSigmaPi, Float_t nSigmaK, Float_t nSigmaP)
{
    if (std::abs(nSigmaPi) < 3 && std::abs(nSigmaK) > 3 && std::abs(nSigmaP) > 3)
        return 1;
    else if (std::abs(nSigmaK) < 3 && std::abs(nSigmaP) > 3 && std::abs(nSigmaPi) > 3)
        return 2;
    else if (std::abs(nSigmaP) < 3 && std::abs(nSigmaK) > 3 && std::abs(nSigmaPi) > 3)
        return 3;
    else
        return -1; // unknown particle
}

// function used to fill Armenteros–Podolanski
void fillArmenterosPodolanski(TH2D *hist, const TVector3 p1, const TVector3 p2, int charge1)
{
    TVector3 pParent = p1 + p2;

    double pl1 = p1.Dot(pParent) / pParent.Mag();
    double pl2 = p2.Dot(pParent) / pParent.Mag();
    double denom = pl1 + pl2;
    if (denom == 0.0)
        return;

    double alpha;
    double pT;

    if (charge1 > 0)
    {
        pT = p1.Perp(pParent);
        alpha = (pl1 - pl2) / denom;
    }
    else
    {
        pT = p2.Perp(pParent);
        alpha = (pl2 - pl1) / denom;
    }
    hist->Fill(alpha, pT);
    // if (testing_variable < 20) {
    //     cout << "p1: (" << p1.X() << ", " << p1.Y() << ", " << p1.Z() << ") GeV/c" << endl;
    //     cout << "p2: (" << p2.X() << ", " << p2.Y() << ", " << p2.Z() << ") GeV/c" << endl;
    //     cout << "Parent: (" << pParent.X() << ", " << pParent.Y() << ", " << pParent.Z() << ") GeV/c" << endl;
    //     cout << "pl1 = " << pl1 << ", pl2 = " << pl2 << ", alpha = " << alpha << ", pT = " << pT << endl;
    //     cout << "-----------------------------------" << endl;
    //     testing_variable++;
    // }
}

pair<double, double> find_AP_parameters(const TVector3 p1, const TVector3 p2)
{
    TVector3 pParent = p1 + p2;

    double pl1 = p1.Dot(pParent) / pParent.Mag();
    double pl2 = p2.Dot(pParent) / pParent.Mag();
    double denom = pl1 + pl2;
    if (denom == 0.0)
        return {-999.0, -999.0};

    double alpha;
    double pT;

    alpha = (pl1 - pl2) / denom;
    pT = p1.Perp(pParent);

    return {alpha, pT};
}

ClassImp(StLambdaMaker)

    StLambdaMaker::StLambdaMaker()
{
    // Constructor
}

StLambdaMaker::~StLambdaMaker()
{
    // Destructor
}

void StLambdaMaker::Make()
{
    make_ana();
}