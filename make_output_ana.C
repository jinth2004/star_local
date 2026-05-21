// Minimal input for StAPToyMaker: TH1D h_parent_mom in output_ana.root
void make_output_ana(const char* outFile = "output_ana.root")
{
    TFile f(outFile, "RECREATE");
    TH1D h("h_parent_mom", "parent |p| for toy sampling;|p| (GeV/c);counts", 100, 0., 5.);
    for (int i = 0; i < 10000; ++i) {
        h.Fill(gRandom->Gaus(2., 0.5));
    }
    h.Write();
    f.Close();
    Printf("Wrote %s with histogram h_parent_mom\n", outFile);
}
