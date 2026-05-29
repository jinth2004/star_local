// Print in-range / total / rest tables for cowboy and sailor (pion, proton, total).
// Reads positive- and negative-field outputs in one run.
#include <cstdio>

void quick_check(const char* posFile = "lambda_AP_real_data_plot_pos_field.root",
                 const char* negFile = "lambda_AP_real_data_plot_neg_field.root",
                 Double_t dcaMin = 0.0,
                 Double_t dcaMax = 1.0)
{
    // ----- positive field -----
    TFile fPos(posFile, "READ");
    if (fPos.IsZombie()) {
        std::cout << "Cannot open file: " << posFile << std::endl;
        return;
    }

    TH1D* hSailorP_pos  = (TH1D*)fPos.Get("h_dca_proton_to_pv_sailor");
    TH1D* hSailorPi_pos = (TH1D*)fPos.Get("h_dca_pion_to_pv_sailor");
    TH1D* hCowboyP_pos  = (TH1D*)fPos.Get("h_dca_proton_to_pv_cowboy");
    TH1D* hCowboyPi_pos = (TH1D*)fPos.Get("h_dca_pion_to_pv_cowboy");
    if (!hSailorP_pos || !hSailorPi_pos || !hCowboyP_pos || !hCowboyPi_pos) {
        std::cout << "pos file: missing sailor/cowboy DCA histogram(s)" << std::endl;
        return;
    }

    Int_t binLo_pos = hSailorP_pos->FindBin(dcaMin);
    Int_t binHi_pos = hSailorP_pos->FindBin(dcaMax);

    Double_t pos_sailor_in_pi   = (Double_t)hSailorPi_pos->Integral(binLo_pos, binHi_pos);
    Double_t pos_sailor_in_p    = (Double_t)hSailorP_pos->Integral(binLo_pos, binHi_pos);
    Double_t pos_sailor_in_tot  = pos_sailor_in_pi + pos_sailor_in_p;
    Double_t pos_sailor_ent_pi  = (Double_t)hSailorPi_pos->GetEntries();
    Double_t pos_sailor_ent_p   = (Double_t)hSailorP_pos->GetEntries();
    Double_t pos_sailor_ent_tot = pos_sailor_ent_pi + pos_sailor_ent_p;

    Double_t pos_cowboy_in_pi   = (Double_t)hCowboyPi_pos->Integral(binLo_pos, binHi_pos);
    Double_t pos_cowboy_in_p    = (Double_t)hCowboyP_pos->Integral(binLo_pos, binHi_pos);
    Double_t pos_cowboy_in_tot  = pos_cowboy_in_pi + pos_cowboy_in_p;
    Double_t pos_cowboy_ent_pi  = (Double_t)hCowboyPi_pos->GetEntries();
    Double_t pos_cowboy_ent_p   = (Double_t)hCowboyP_pos->GetEntries();
    Double_t pos_cowboy_ent_tot = pos_cowboy_ent_pi + pos_cowboy_ent_p;

    std::cout << "\n========================================" << std::endl;
    std::cout << "positive (+B) field: " << posFile << std::endl;
    std::cout << "DCA range: [" << dcaMin << ", " << dcaMax << "] cm" << std::endl;
    std::cout << "----------------------------------------" << std::endl;
    std::cout << "cowboy (angle increased, return 1)" << std::endl;
    printf("%-14s%14s%14s%14s\n", "", "pion", "proton", "total");
    printf("%-14s%14.0f%14.0f%14.0f\n", "in-range",
           pos_cowboy_in_pi, pos_cowboy_in_p, pos_cowboy_in_tot);
    printf("%-14s%14.0f%14.0f%14.0f\n", "total entries",
           pos_cowboy_ent_pi, pos_cowboy_ent_p, pos_cowboy_ent_tot);
    printf("%-14s%14.0f%14.0f%14.0f\n", "rest",
           pos_cowboy_ent_pi - pos_cowboy_in_pi,
           pos_cowboy_ent_p - pos_cowboy_in_p,
           pos_cowboy_ent_tot - pos_cowboy_in_tot);
    std::cout << "----------------------------------------" << std::endl;
    std::cout << "sailor (angle decreased, return 0)" << std::endl;
    printf("%-14s%14s%14s%14s\n", "", "pion", "proton", "total");
    printf("%-14s%14.0f%14.0f%14.0f\n", "in-range",
           pos_sailor_in_pi, pos_sailor_in_p, pos_sailor_in_tot);
    printf("%-14s%14.0f%14.0f%14.0f\n", "total entries",
           pos_sailor_ent_pi, pos_sailor_ent_p, pos_sailor_ent_tot);
    printf("%-14s%14.0f%14.0f%14.0f\n", "rest",
           pos_sailor_ent_pi - pos_sailor_in_pi,
           pos_sailor_ent_p - pos_sailor_in_p,
           pos_sailor_ent_tot - pos_sailor_in_tot);

    // ----- negative field -----
    TFile fNeg(negFile, "READ");
    if (fNeg.IsZombie()) {
        std::cout << "Cannot open file: " << negFile << std::endl;
        return;
    }

    TH1D* hSailorP_neg  = (TH1D*)fNeg.Get("h_dca_proton_to_pv_sailor");
    TH1D* hSailorPi_neg = (TH1D*)fNeg.Get("h_dca_pion_to_pv_sailor");
    TH1D* hCowboyP_neg  = (TH1D*)fNeg.Get("h_dca_proton_to_pv_cowboy");
    TH1D* hCowboyPi_neg = (TH1D*)fNeg.Get("h_dca_pion_to_pv_cowboy");
    if (!hSailorP_neg || !hSailorPi_neg || !hCowboyP_neg || !hCowboyPi_neg) {
        std::cout << "neg file: missing sailor/cowboy DCA histogram(s)" << std::endl;
        return;
    }

    Int_t binLo_neg = hSailorP_neg->FindBin(dcaMin);
    Int_t binHi_neg = hSailorP_neg->FindBin(dcaMax);

    Double_t neg_sailor_in_pi   = (Double_t)hSailorPi_neg->Integral(binLo_neg, binHi_neg);
    Double_t neg_sailor_in_p    = (Double_t)hSailorP_neg->Integral(binLo_neg, binHi_neg);
    Double_t neg_sailor_in_tot  = neg_sailor_in_pi + neg_sailor_in_p;
    Double_t neg_sailor_ent_pi  = (Double_t)hSailorPi_neg->GetEntries();
    Double_t neg_sailor_ent_p   = (Double_t)hSailorP_neg->GetEntries();
    Double_t neg_sailor_ent_tot = neg_sailor_ent_pi + neg_sailor_ent_p;

    Double_t neg_cowboy_in_pi   = (Double_t)hCowboyPi_neg->Integral(binLo_neg, binHi_neg);
    Double_t neg_cowboy_in_p    = (Double_t)hCowboyP_neg->Integral(binLo_neg, binHi_neg);
    Double_t neg_cowboy_in_tot  = neg_cowboy_in_pi + neg_cowboy_in_p;
    Double_t neg_cowboy_ent_pi  = (Double_t)hCowboyPi_neg->GetEntries();
    Double_t neg_cowboy_ent_p   = (Double_t)hCowboyP_neg->GetEntries();
    Double_t neg_cowboy_ent_tot = neg_cowboy_ent_pi + neg_cowboy_ent_p;

    std::cout << "\n========================================" << std::endl;
    std::cout << "negative (-B) field: " << negFile << std::endl;
    std::cout << "DCA range: [" << dcaMin << ", " << dcaMax << "] cm" << std::endl;
    std::cout << "----------------------------------------" << std::endl;
    std::cout << "cowboy (angle increased, return 1)" << std::endl;
    printf("%-14s%14s%14s%14s\n", "", "pion", "proton", "total");
    printf("%-14s%14.0f%14.0f%14.0f\n", "in-range",
           neg_cowboy_in_pi, neg_cowboy_in_p, neg_cowboy_in_tot);
    printf("%-14s%14.0f%14.0f%14.0f\n", "total entries",
           neg_cowboy_ent_pi, neg_cowboy_ent_p, neg_cowboy_ent_tot);
    printf("%-14s%14.0f%14.0f%14.0f\n", "rest",
           neg_cowboy_ent_pi - neg_cowboy_in_pi,
           neg_cowboy_ent_p - neg_cowboy_in_p,
           neg_cowboy_ent_tot - neg_cowboy_in_tot);
    std::cout << "----------------------------------------" << std::endl;
    std::cout << "sailor (angle decreased, return 0)" << std::endl;
    printf("%-14s%14s%14s%14s\n", "", "pion", "proton", "total");
    printf("%-14s%14.0f%14.0f%14.0f\n", "in-range",
           neg_sailor_in_pi, neg_sailor_in_p, neg_sailor_in_tot);
    printf("%-14s%14.0f%14.0f%14.0f\n", "total entries",
           neg_sailor_ent_pi, neg_sailor_ent_p, neg_sailor_ent_tot);
    printf("%-14s%14.0f%14.0f%14.0f\n", "rest",
           neg_sailor_ent_pi - neg_sailor_in_pi,
           neg_sailor_ent_p - neg_sailor_in_p,
           neg_sailor_ent_tot - neg_sailor_in_tot);

    TH2D* hRLambda_pos = (TH2D*)fPos.Get("h_r_lambda_verse_rapidity");
    TH2D* hRLambda_neg = (TH2D*)fNeg.Get("h_r_lambda_verse_rapidity");
    if (!hRLambda_pos || !hRLambda_neg) {
        std::cout << "missing h_r_lambda_verse_rapidity in pos or neg file" << std::endl;
        return;
    }

    TH2D* hRLambda_background_clear =
        (TH2D*)hRLambda_pos->Clone("h_r_lambda_verse_rapidity_background_clear");
    hRLambda_background_clear->SetTitle(
        "Background-cleared r_{#Lambda} vs Rapidity;Rapidity;r_{#Lambda}");
    hRLambda_background_clear->Add(hRLambda_neg);
    hRLambda_background_clear->Scale(0.5);
    hRLambda_background_clear->SetEntries(
        0.5 * (hRLambda_pos->GetEntries() + hRLambda_neg->GetEntries()));

    TFile outFile("output_quick_check.root", "RECREATE");
    hRLambda_background_clear->Write();

    TCanvas* cRLambda_background_clear =
        new TCanvas("c_r_lambda_verse_rapidity_background_clear",
                    "Background-cleared r_lambda vs rapidity", 800, 700);
    hRLambda_background_clear->Draw("COLZ");
    cRLambda_background_clear->Write();
    outFile.Close();

    std::cout << "\nSaved output_quick_check.root with "
              << hRLambda_background_clear->GetName()
              << " and c_r_lambda_verse_rapidity_background_clear"
              << std::endl;
}
