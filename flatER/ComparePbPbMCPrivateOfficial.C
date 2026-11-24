#include "CompareSamples.h"

// Run from the repository root with:
// root -l -b -q 'flatER/ComparePbPbMCPrivateOfficial.C()'
//
// PbPb23 private (HydjetDrum5F) vs official MC shapes of X(3872) and Psi(2S), prompt and nonprompt: one
// PDF each, with the variable pages of ComparePbPbDataYears.C. The candidates are gen-matched signal,
// weighted with pThatreweight and normalized to unit area after the common selection (default: the
// pt10y24 region and pre-cut of selectionER/ML_selection/settings.py, as for the data). nPV and
// nChargedTracks_UNCORR are -1 in the official forests (made before the Bfinder patch): their official
// curves are empty.
void ComparePbPbMCPrivateOfficial(
    TString cut = "Bpt > 10 && Bpt < 50 && abs(By) < 2.4 && BQvalue < 0.15 && Btrk2dR < 0.3")
{
    const TString base = "/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872/PbPb23/flat_ntmix_PbPb23_MC_";
    for (const auto &[particle, particleLabel] : {std::pair<TString, TString>{"X3872", "X(3872)"}, {"PSI2S", "#psi(2S)"}})
        for (const TString promptness : {"", "_nonPrompt"}) {
            const TString tree = "ntmix_" + particle;
            const std::vector<Sample> samples = {
                {base + particle + promptness + "_official.root", tree, "official", kRed + 1},
                {base + particle + promptness + "_private.root", tree, "private", kBlue + 1}};
            const TString header = "PbPb 2023 " + particleLabel + (promptness.IsNull() ? " prompt" : " nonprompt") + " MC";
            CompareSamples(samples, "1", cut, "pThatreweight", header,
                           "flatER/mc_comparisons/ntmix/PbPb23_private_vs_official_MC_" + particle + promptness + ".pdf");
        }
}
