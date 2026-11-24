#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

#include <vector>

#include "aux/plot.h"

// CASES is a list of exact {map dimension, efficiency weight, reading method[, maps]} cases (accXeff_READ.C; maps
// "inclusive" when left out, or "binned"/"integrated", the maps of the bins of an event variable). The raw 2D sPlot
// case is the comparison reference (the binned one when the cases are binned). Cases on the binned or integrated maps
// are read from and written to centMultBinned/output/. SAVE_ROOT=false always writes the comparison PDF but leaves
// systematic ROOT artifacts untouched.
//
// root -l -b -q 'accXeff_COMPARISONS.C("ntmix_PSI2S","PbPb23","Bpt",{{"2D","raw","sPlot"},{"2D","raw","mWindow"},{"2D","raw","sideband"}},"METHODS_comparison",true)'
// root -l -b -q 'accXeff_COMPARISONS.C("ntKp","PbPb24","Bpt",{{"2D","raw","sPlot"},{"2D","Prediction","sPlot"}},"DATA_MC_AGREEMENT_reweight_comparison",true)'
// root -l -b -q 'accXeff_COMPARISONS.C("ntKp","PbPb23","CentBin",{{"2D","raw","sPlot","binned"},{"2D","raw","sPlot","integrated"}},"VARBIN_DEPENDENCE_comparison",true)'
void accXeff_COMPARISONS(
    TString treename = "ntmix_X3872",
    TString SYSTEM = "ppRef",
    TString VAR = "Bpt",
    std::vector<std::vector<TString>> CASES = {
        // {"0D", "raw", "sPlot"},   // out of the systematic: one MC-averaged efficiency per bin, biased by the MC kinematics
        // {"1D", "raw", "sPlot"},
        {"2D", "raw", "sPlot"},
        {"2D", "raw", "mWindow"},
        {"2D", "raw", "sideband"}
    },
    TString TAG = "METHODS_comparison",
    bool SAVE_ROOT = true)
{
    for (auto& c : CASES) {
        if (c.size() == 3) c.push_back("inclusive");
    }
    const bool varMaps = CASES[0][3] != "inclusive";
    bool sameMaps = true;   // the labels name the maps only when the cases differ in them
    for (const auto& c : CASES) sameMaps = sameMaps && c[3] == CASES[0][3];

    const TString outputDir = Form("%s/%s/%s", varMaps ? "centMultBinned/output" : "output", treename.Data(), SYSTEM.Data());
    gSystem->mkdir(outputDir + "/systematicFILES", true);
    gSystem->mkdir(outputDir + "/ROOTs", true);
    gStyle->SetOptStat(0);

    std::vector<EffResult> results;
    std::size_t referenceIndex = 0;
    for (std::size_t index = 0; index < CASES.size(); ++index) {
        const TString dimension = CASES[index][0], weight = CASES[index][1], method = CASES[index][2], maps = CASES[index][3];
        const TString suffix = dimension + "_" + weight + "_" + method + (maps == "inclusive" ? "" : "_" + maps);
        // the raw maps are unnamed, the Prediction-reweighted ones are "weighted-MC"
        TString label = dimension + " " + (method == "sideband" ? "sideband sub" : method) + (weight == "Prediction" ? " weighted-MC" : "");
        if (method == "mWindow") label += Form(" (#pm%g#sigma_{eff})", kSignalNSigma);
        if (!sameMaps) label += maps == "binned" ? ", per-bin maps" : ", integrated map";
        TFile input(Form("%s/ROOTs/%s_%s_%s_%s_CorrectedYields.root", outputDir.Data(), treename.Data(), SYSTEM.Data(),
                         VAR.Data(), suffix.Data()), "READ");
        TH1D* average = static_cast<TH1D*>(input.Get<TH1D>("hAvg_Inv_EffxAcc")->Clone("hAvg_Inv_EffxAcc_" + suffix));
        TH1D* correctedYield = static_cast<TH1D*>(input.Get<TH1D>("hYieldCorr")->Clone("hYieldCorr_" + suffix));
        average->SetDirectory(nullptr);
        correctedYield->SetDirectory(nullptr);
        results.push_back({{suffix, label}, average, correctedYield});
        if (dimension == "2D" && weight == "raw" && method == "sPlot" && maps == CASES[0][3]) referenceIndex = index;
    }

    const TString outputStem = Form("%s_%s_%s_%s", TAG.Data(), treename.Data(), SYSTEM.Data(), VAR.Data());
    if (varMaps) {   // no ratio panel, no "(nominal)": the binned maps are a check of the event-variable dependence
        SaveEffVariationSystematics(results, referenceIndex, "Variation", outputStem, outputStem, outputStem + "_summary",
                                    treename, SYSTEM, VAR, outputDir, !SAVE_ROOT, "", false, "", false);
    } else {
        SaveEffVariationSystematics(results, referenceIndex, "Variation", outputStem, outputStem, outputStem + "_summary",
                                    treename, SYSTEM, VAR, outputDir, !SAVE_ROOT);
    }

    if (SAVE_ROOT) {
        TFile output(Form("%s/ROOTs/%s.root", outputDir.Data(), outputStem.Data()), "UPDATE");
        TNamed("comparisonTag", TAG.Data()).Write();
        TNamed("tree", treename.Data()).Write();
        TNamed("system", SYSTEM.Data()).Write();
        TNamed("analysisVariable", VAR.Data()).Write();
        TNamed("variationObservable", "corrected yield").Write();
        TNamed("referenceCase", results[referenceIndex].method.suffix.Data()).Write();
        for (std::size_t index = 0; index < CASES.size(); ++index) {
            TNamed(Form("case%zu", index), results[index].method.suffix.Data()).Write();
        }
        output.Close();
    }

    for (EffResult& result : results) {
        delete result.hAvg;
        delete result.hYield;
    }
}
