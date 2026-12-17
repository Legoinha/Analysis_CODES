#include "aux_nonPrompt.h"

// Use the unpartitioned selection for both prompt leakage and nonprompt efficiency.
void ppRefDisplacement(TString tree, TString path, TString system, double threshold)
{
    TFile fit("fitER/ROOTfiles/ppRef/nominalFitModel_" + tree + "_ppRef.root");
    NonPromptSetup setup;
    auto* cut = fit.Get<TObjString>("mcSelectionCut");
    if (!cut) cut = fit.Get<TObjString>("selectionCut");
    setup.baseCut = cut->GetString();
    setup.mcWeight = fit.Get<TObjString>("mcWeight")->GetString();
    setup.lxyExpr = "BLxy*(Bmass/Bpt)";
    setup.lxyCut = threshold;
    auto* bins = LoadHpt("fitER/ROOTfiles/ppRef/fitResults_" + tree + "_nChargedTracks_ppRef.root", "bins");
    TFile input(path);
    TString name = tree + (system == "ppRef" ? "_prompt" : "_nonPrompt");
    auto* h = LxyPassFraction(input.Get<TTree>(tree), name, bins, "nChargedTracks", setup);
    TFile output("displacement.root", "UPDATE");
    h->Write();
}
