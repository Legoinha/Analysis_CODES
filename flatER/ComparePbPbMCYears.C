#include "CompareSamples.h"

// Run from the repository root with:
// root -l -b -q 'flatER/ComparePbPbMCYears.C()'
//
// Private PbPb23 (HydjetDrum5F), PbPb24 and PbPb25 (HydjetCELLO) MC shapes of X(3872) and Psi(2S), prompt
// and nonprompt: one PDF each, with the variable pages of ComparePbPbDataYears.C. The candidates are
// gen-matched signal, weighted with pThatreweight and normalized to unit area after the common selection
// (default: the pt10y24 region and pre-cut of selectionER/ML_selection/settings.py, as for the data). A second PDF
// each adds the 2018 legacy MC, in the 2018 phase space.
void ComparePbPbMCYears(TString cut = "Bpt > 10 && Bpt < 50 && abs(By) < 2.4 && BQvalue < 0.15 && Btrk2dR < 0.3")
{
    const TString base = "/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872";
    for (const auto &[particle, particleLabel] : {std::pair<TString, TString>{"X3872", "X(3872)"}, {"PSI2S", "#psi(2S)"}})
        for (const TString promptness : {"", "_nonPrompt"}) {
            const TString suffix = particle + promptness + "_private.root";
            const TString tree = "ntmix_" + particle;
            const std::vector<Sample> samples = {
                {base + "/PbPb23/flat_ntmix_PbPb23_MC_" + suffix, tree, "PbPb 2023", kRed + 1},
                {base + "/PbPb24/flat_ntmix_PbPb24_MC_" + suffix, tree, "PbPb 2024", kGreen + 2},
                {base + "/PbPb25/flat_ntmix_PbPb25_MC_" + suffix, tree, "PbPb 2025", kBlue + 1}};
            const TString header = particleLabel + (promptness.IsNull() ? " prompt" : " nonprompt") + " private MC";
            CompareSamples(samples, "1", cut, "pThatreweight", header,
                           "flatER/mc_comparisons/ntmix/PbPb23_vs_PbPb24_vs_PbPb25_private_MC_" + particle + promptness + ".pdf");

            // Run 3 vs the 2018 legacy MC in the 2018 phase space (kCut2018 and kMumuCut2018, CompareSamples.h)
            std::vector<Sample> samples2018 = samples;
            samples2018.push_back({base + "/legacy_run2/REflated_EvtNo/flat_ntmix_PbPb18_MC_" + particle + promptness + ".root",
                                   tree, "PbPb 2018", kBlack});
            CompareSamples(samples2018, kMumuCut2018, kCut2018, "pThatreweight", header + ", |m_{#mu#mu} - m_{J/#psi}| < 0.05 GeV",
                           "flatER/mc_comparisons/ntmix/PbPb18_vs_Run3_MC_" + particle + promptness + "_2018phaseSpace.pdf");
        }
}
