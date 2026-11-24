#include "CompareSamples.h"

// Run from the repository root with:
// root -l -b -q 'flatER/ComparePbPbDataYears.C()'
//
// Run 3 PbPb data years. Unlike the MC comparison, data are not multiplied by pThatreweight. Only the
// X(3872) sideband candidates are used (20-100 MeV from the peak on both sides, hardcoded copy of the
// training_sidebands of selectionER/ML_selection/settings.py). Each distribution is normalized to unit
// area after applying the sidebands and the common selection (default: the pt10y24 region and pre-cut
// of settings.py); the legend gives the mean and standard deviation of each distribution inside the
// plotted range. A second PDF adds the 2018 legacy DATA, in the 2018 phase space.
void ComparePbPbDataYears(TString cut = "Bpt > 10 && Bpt < 50 && abs(By) < 2.4 && BQvalue < 0.15 && Btrk2dR < 0.3")
{
    // X(3872) sidebands: 20 < |Bmass - m_X| < 100 MeV, m_X = 3.87164 GeV.
    const TString sidebands = "abs(Bmass - 3.87164) > 0.020 && abs(Bmass - 3.87164) < 0.100";

    const TString base = "/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872";
    const std::vector<Sample> samples = {
        {base + "/PbPb23/flat_ntmix_PbPb23_DATA.root", "ntmix", "PbPb 2023", kRed + 1},
        {base + "/PbPb24/flat_ntmix_PbPb24_DATA.root", "ntmix", "PbPb 2024", kGreen + 2},
        {base + "/PbPb25/flat_ntmix_PbPb25_DATA.root", "ntmix", "PbPb 2025", kBlue + 1},
        {base + "/PbPb26/flat_ntmix_PbPb26_DATA.root", "ntmix", "PbPb 2026", kOrange + 7}};

    CompareSamples(samples, sidebands, cut, "", "X(3872) sidebands: 20 < |m - m_{X}| < 100 MeV",
                   "flatER/data_year_comparisons/ntmix/PbPb23_vs_PbPb24_vs_PbPb25_vs_PbPb26_DATA_sidebands.pdf");

    // Run 3 vs the 2018 legacy DATA in the 2018 phase space (kCut2018 and kMumuCut2018, CompareSamples.h)
    std::vector<Sample> samples2018 = samples;
    samples2018.push_back({base + "/legacy_run2/REflated_EvtNo/flat_ntmix_PbPb18_DATA.root", "ntmix", "PbPb 2018", kBlack});
    CompareSamples(samples2018, sidebands + " && " + kMumuCut2018, kCut2018, "",
                   "X(3872) sidebands, |m_{#mu#mu} - m_{J/#psi}| < 0.05 GeV",
                   "flatER/data_year_comparisons/ntmix/PbPb18_vs_Run3_DATA_sidebands_2018phaseSpace.pdf");
}
