#ifndef RESULTER_CMS_HIN_19_011_BSOVERBP_H
#define RESULTER_CMS_HIN_19_011_BSOVERBP_H

#include <vector>

// Run 2 reference for the Bs/B+ production ratio in PbPb: CMS, "Observation of Bs0 mesons and measurement of the Bs0/B+
// yield ratio in PbPb collisions at sqrt(sNN) = 5.02 TeV", Phys. Lett. B 829 (2022) 137062, CMS-HIN-19-011,
// arXiv:2109.01908. Values from HEPData ins1917092 v1 (https://www.hepdata.net/record/ins1917092):
//   Table 5 (Fig. 3 left)   vs pT, |y| < 2.4 (the 7-10 GeV bin: 1.5 < |y| < 2.4), centrality 0-90%
//   Table 6 (Fig. 3 right)  vs centrality, 10 < pT < 50 GeV, |y| < 2.4
// The acceptance- and efficiency-corrected yield ratio, the branching fractions divided out (as our production ratio).
// Not in the errors below: the global uncertainty, 8.05% (branching fractions). The pT bin edges are those of the paper
// (Table 1: 7-10, 10-15, 15-20, 20-50 GeV); x is the HEPData abscissa (mean pT; centrality: the class centre).
struct Run2RatioPoint {
    double low, high;      // bin edges (pT in GeV, centrality in %)
    double x;              // where the point is drawn
    double value;
    double statLow, statHigh;
    double syst;           // symmetric
};

static const std::vector<Run2RatioPoint> kRun2BsOverBpPt = {
    {7.0, 10.0, 8.75, 0.51, 0.26, 0.28, 0.24},
    {10.0, 15.0, 12.6, 0.28, 0.075, 0.064, 0.054},
    {15.0, 20.0, 17.4, 0.394, 0.085, 0.089, 0.036},
    {20.0, 50.0, 27.3, 0.295, 0.051, 0.067, 0.041},
};

static const std::vector<Run2RatioPoint> kRun2BsOverBpCent = {
    {0.0, 30.0, 15.0, 0.365, 0.084, 0.080, 0.063},
    {30.0, 90.0, 60.0, 0.217, 0.046, 0.045, 0.026},
};

static const double kRun2BsOverBpGlobalPercent = 8.05;

#endif
