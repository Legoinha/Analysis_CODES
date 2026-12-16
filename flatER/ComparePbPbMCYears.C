#include "CompareSamples.h"

// Run from the repository root with:
// root -l -b -q 'flatER/ComparePbPbMCYears.C()'
//
// The two MC comparisons, for X(3872) and Psi(2S), prompt and nonprompt: (1) all Run 3 private MC, PbPb23
// (HydjetDrum5F), PbPb24, PbPb25 and PbPb26 (HydjetCELLO), and (2) Run 2 + Run 3, the same plus the 2018 legacy
// MC in the 2018 phase space. The candidates are gen-matched signal, weighted with pThatreweight and normalized to
// unit area after the common selection (default for (1): pT 10-50 GeV, |y| < 2.4, Q < 0.15).
void ComparePbPbMCYears(TString cut = "Bpt > 10 && Bpt < 50 && abs(By) < 2.4 && BQvalue < 0.15")
{
    const TString base = "/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872";
    for (const auto &[particle, particleLabel] : {std::pair<TString, TString>{"X3872", "X(3872)"}, {"PSI2S", "#psi(2S)"}})
        for (const TString promptness : {"", "_nonPrompt"}) {
            const TString suffix = particle + promptness + "_private.root";
            const TString tree = "ntmix_" + particle;
            const std::vector<Sample> samples = {
                {base + "/PbPb23/flat_ntmix_PbPb23_MC_" + suffix, tree, "PbPb 2023", kRed + 1},
                {base + "/PbPb24/flat_ntmix_PbPb24_MC_" + suffix, tree, "PbPb 2024", kGreen + 2},
                {base + "/PbPb25/flat_ntmix_PbPb25_MC_" + suffix, tree, "PbPb 2025", kBlue + 1},
                {base + "/PbPb26/flat_ntmix_PbPb26_MC_" + suffix, tree, "PbPb 2026", kMagenta + 1}};
            const TString header = particleLabel + (promptness.IsNull() ? " prompt" : " nonprompt") + " private MC";
            CompareSamples(samples, "1", cut, "pThatreweight", header,
                           "flatER/mc_comparisons/ntmix/PbPb23_vs_PbPb24_vs_PbPb25_vs_PbPb26_private_MC_" + particle + promptness + ".pdf");

            // Run 3 vs the 2018 legacy MC in the 2018 phase space (kCut2018 and kMumuCut2018, CompareSamples.h)
            std::vector<Sample> samples2018 = samples;
            samples2018.push_back({base + "/legacy_run2/REflated_EvtNo/flat_ntmix_PbPb18_MC_" + particle + promptness + ".root",
                                   tree, "PbPb 2018", kBlack});
            CompareSamples(samples2018, kMumuCut2018, kCut2018, "pThatreweight", header + ", |m_{#mu#mu} - m_{J/#psi}| < 0.05 GeV",
                           "flatER/mc_comparisons/ntmix/PbPb18_vs_Run3_MC_" + particle + promptness + "_2018phaseSpace.pdf");
        }
}
