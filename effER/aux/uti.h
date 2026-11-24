#pragma once

#include "TH1D.h"
#include "TString.h"
#include "../../fitER/aux/uti.h"

#include <map>
#include <vector>

struct EffCase {
    TString suffix;
    TString label;
};

struct EffResult {
    EffCase method;
    TH1D* hAvg;
    TH1D* hYield;
};

// The Acc x Eff settings of one tree in one year. A tree or year that is not here breaks the lookup (std::map::at).
//   particleTag, dataTree  the validation weights, ../plotER/Validation/WEIGHTS/<dataTree>_<year>_<particleTag>_weight.root
//   nTracks                generator tracks in the acceptance (B+ has one)
//   trackPtMin             their pT threshold, the one of the reconstruction (PbPb 0.9 GeV, ppRef 0.5 GeV), |eta| < 2.4
//   map                    the pT-versus-|y| map binning, the same for the maps of every system it serves (each tree and
//                          system makes its own map, from the MC of its fit); the generator cut is the pT range of ptBins
//                          and |y| < absYMax. Its edges hold the pT bins of the Punzi scan of the case, where the working
//                          point of the selection changes: no map cell spans two working points. binnedPtBins and
//                          binnedYBins: the coarser map of every bin of an event variable (centMultBinned/), with the same
//                          pT edges
//   generatorMC            the flat MC of the year holding the generator tree ntGen, in the shared area
//                          (RUN3_Data_MC_sharing), for every tree: the flat file the scored MC of the fit was made from
struct AccEffParticle {
    TString particleTag;
    TString dataTree;
    int nTracks;
};

struct AccEffMap {
    double absYMax;
    std::vector<double> ptBins;
    std::vector<double> yBins;
    std::vector<double> binnedPtBins;
    std::vector<double> binnedYBins;
};

struct AccEffSetup {
    TString particleTag;
    TString dataTree;
    int nTracks;
    double trackPtMin;
    AccEffMap map;
    TString generatorMC;
};

inline AccEffSetup GetAccEffSetup(const TString& tree, const TString& system)
{
    const AccEffParticle p = std::map<TString, AccEffParticle>{
        {"ntmix_X3872", {"X3872", "ntmix", 2}},
        {"ntmix_PSI2S", {"PSI2S", "ntmix", 2}},
        {"ntKp", {"Bp", "ntKp", 1}},
        {"ntKstar", {"B0", "ntKstar", 2}},
        {"ntphi", {"Bs", "ntphi", 2}},
    }.at(tree);
    const double trackPtMin = std::map<TString, double>{{"ppRef", 0.5}, {"PbPb23", 0.9}, {"PbPb24", 0.9},
                                                        {"PbPb25", 0.9}, {"PbPb26", 0.9}}.at(system);
    // The map binning of each case, with the pT bins of its Punzi scan (selectionER/ML_selection/settings.py, pt_bins: where
    // the working point changes) on edges:
    //   ntmix ppRef (pt7p5y24: 7.5, 10, 15, 25, 50), ntmix PbPb (pt10y24_q20: 10, 15, 25, 50; |y| < 2.4), B mesons in every
    //   system (7.5, 12.5, 17.5, 22.5, 50; one 7.5-12.5 GeV bin, then 2.5 GeV bins, 2026-11-18).
    // The binned maps (centMultBinned/): ntmix ppRef 2.5 GeV bins over 10-25 GeV (2 GeV bins left empty cells in the
    // low-multiplicity psi(2S) map, 2026-11-21; finer again with the larger MC), the |y| bins of ntmix merged from the
    // forward end, where the MC is thinnest; ntmix PbPb and B mesons about 2x the main bins.
    const AccEffMap map = std::map<TString, AccEffMap>{
        {"ntmix_pp", {2.4,
                      {7.5, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 32, 34, 36, 38, 40, 42.5, 45, 47.5, 50},
                      {0.0, 0.6, 1.2, 1.6, 2.0, 2.4},
                      {7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25, 27.5, 30, 35, 40, 45, 50},
                      {0.0, 0.6, 1.6, 2.4}}},
        {"ntmix_PbPb", {2.4,
                        {10, 15, 18, 20, 22, 25, 28, 30, 34, 38, 50},
                        {0.0, 0.8, 1.6, 2.4},
                        {10, 15, 20, 25, 30, 38, 50},
                        {0.0, 0.8, 2.4}}},
        {"B", {2.4,
               {7.5, 12.5, 15, 17.5, 20, 22.5, 25, 27.5, 30, 32.5, 35, 37.5, 40, 42.5, 45, 47.5, 50},
               {0.0, 0.6, 1.2, 1.8, 2.4},
               {7.5, 12.5, 17.5, 22.5, 27.5, 32.5, 37.5, 42.5, 47.5, 50},
               {0.0, 0.6, 1.2, 1.8, 2.4}}},
    }.at(tree.BeginsWith("ntmix") ? (system == "ppRef" ? "ntmix_pp" : "ntmix_PbPb") : "B");
    // The flat MC of each year (selectionER/ML_selection/settings.py, CASES files): the B mesons one PbPb MC for now
    // (PbPb23, the one of every PbPb year); X(3872) and psi(2S) the PbPb23 merged one, the private ones of PbPb24, PbPb25
    // (also the one of PbPb26) and ppRef.
    const TString shared = "/eos/user/h/hmarques/RUN3_Data_MC_sharing";
    const TString b = shared + "/Bmesons", x = shared + "/X3872", particle = tree(6, tree.Length());
    const TString generatorMC = tree.BeginsWith("ntmix") ? std::map<TString, TString>{
        {"ppRef", x + "/ppRef24/flat_ntmix_ppRef_MC_" + particle + "_private.root"},
        {"PbPb23", x + "/merged_tmp/flat_ntmix_PbPb23_MC_" + particle + "_merged.root"},
        {"PbPb24", x + "/PbPb24/flat_ntmix_PbPb24_MC_" + particle + "_private.root"},
        {"PbPb25", x + "/PbPb25/flat_ntmix_PbPb25_MC_" + particle + "_private.root"},
        {"PbPb26", x + "/PbPb25/flat_ntmix_PbPb25_MC_" + particle + "_private.root"},
    }.at(system) : std::map<TString, TString>{
        {"ppRef", b + "/ppRef/flat_" + tree + "_ppRef_MC.root"},
        {"PbPb23", b + "/PbPb23/flat_" + tree + "_PbPb23_MC.root"},
        {"PbPb24", b + "/PbPb23/flat_" + tree + "_PbPb23_MC.root"},
        {"PbPb25", b + "/PbPb23/flat_" + tree + "_PbPb23_MC.root"},
        {"PbPb26", b + "/PbPb23/flat_" + tree + "_PbPb23_MC.root"},
    }.at(system);
    return {p.particleTag, p.dataTree, p.nTracks, trackPtMin, map, generatorMC};
}
