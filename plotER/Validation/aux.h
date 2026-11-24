#ifndef VALIDATION_AUX_H
#define VALIDATION_AUX_H

#include <regex>
#include <TString.h>
#include <TPRegexp.h>
#include <TObjArray.h>
#include <TH1D.h>
#include <TMath.h>
#include <vector>
#include <algorithm>
#include <cmath>
#include <stdexcept>

struct VarCfgSignal {
    TString expr;
    TString title;
    int nbins;
    double xmin;
    double xmax;
    bool absVal;
    TString tag = "";
};

struct AgreementMetrics {
    double ksDistance = -1.0;
    double ksPValue = -1.0;
    double chi2 = 0.0;
    int ndf = 0;
    double chi2PValue = -1.0;
    int binsUsed = 0;
};

struct ReweightInput {
    TString expr;
    TString tag;
    TH1D* hist = nullptr;
};

static constexpr int kNBins = 10;

// The compared variables: one list for every tree, the ranges of the B mesons, and the ranges the ntmix trees need
// apart (the same for X(3872) and psi(2S)); Btktkmass per particle, in the window of flatER. The mass takes the range
// and binning of the fit, the ML score starts at the lowest score cut of the fit, and the fitted variable comes first,
// over the range of the analysis bin.
static std::vector<VarCfgSignal> getSignalVars(TString treeName, TString fitVariable, double fitVariableMin,
                                                double fitVariableMax, TString fitSelection, double massMin,
                                                double massMax, int nMassBins, TString massAxisTitle)
{
    std::vector<VarCfgSignal> vars = {
        {"Bmass", Form(";%s;", massAxisTitle.Data()), nMassBins, massMin, massMax, false},
        {"Bpt", ";p_{T} [GeV/c];", kNBins, 7.5, 50.0, false},
        {"By", ";|y|;", kNBins, 0.0, 2.4, true},
        {"BLxy*(Bmass/Bpt)", ";l_{xy} [cm];", kNBins, -0.2, 0.5, false, "lxy"},
        {"Bmu1pt", ";#mu_{1} p_{T} [GeV/c];", kNBins, 0.0, 20.0, false},
        {"Bmu1eta", ";#mu_{1} #eta;", kNBins, -2.4, 2.4, false},
        {"Btrk1Eta", ";track_{1} #eta;", kNBins, -2.4, 2.4, false},
        {"Bmu1phi", ";#mu_{1} #phi;", kNBins, -3.2, 3.2, false},
        {"Btrk1Phi", ";track_{1} #phi;", kNBins, -3.2, 3.2, false},
        {"CentBin", ";Centrality (%);", kNBins, 0.0, 100.0, false},
        {"Bchi2Prob", ";B vertex probability;", kNBins, 0.0, 1.0, false},
        {"BtktkvProb", ";track-pair vertex probability;", kNBins, 0.0, 1.0, false},
        {"BujvProb", ";J/#psi vertex probability;", kNBins, 0.0, 1.0, false},
        {"Prediction", ";ML score;", kNBins, 0.0, 1.0, false},
        {"Bujpt", ";J/#psi p_{T} [GeV/c];", kNBins, 0.0, 35.0, false},
        {"Btrk1Dxy1", ";track_{1} d_{xy} [cm];", kNBins, -0.06, 0.06, false},
        {"Btrk1Dz1", ";track_{1} d_{z} [cm];", kNBins, -0.5, 0.5, false},
        {"BsvpvDistance_2D", ";SV-PV distance (2D) [cm];", kNBins, 0.0, 1.0, false},
        {"Btrk1PtErr", ";track_{1} p_{T} error [GeV/c];", kNBins, 0.0, 0.1, false}
    };
    if (treeName.BeginsWith("ntmix")) {
        vars.insert(vars.end(), {
            {"Btrk1Pt", ";track_{1} p_{T} [GeV/c];", kNBins, 0.0, 5.0, false},
            {"BmuMaxdR", ";max #DeltaR(#mu,J/#psi);", kNBins, 0.0, 1.0, false},
            {"Btrk1dR", ";track_{1} #DeltaR;", kNBins, 0.0, 0.5, false},
            {"nChargedTracks", ";N_{trk}^{corr};", kNBins, 0.0, 100.0, false},
            {"Balpha", ";#alpha;", kNBins, 0.0, 3.0, false},
            {"Btktkpt", ";track-pair p_{T} [GeV/c];", kNBins, 0.0, 5.0, false},
            {"Bnorm_svpvDistance_2D", ";SV-PV distance (2D) / #sigma;", kNBins, 0.0, 35.0, false},
            {"BQvalue", ";Q [GeV/c^{2}];", kNBins, 0.0, 0.2, false}
        });
    } else {
        vars.insert(vars.end(), {
            {"Btrk1Pt", ";track_{1} p_{T} [GeV/c];", kNBins, 0.0, 15.0, false},
            {"BmuMaxdR", ";max #DeltaR(#mu,J/#psi);", kNBins, 0.0, 1.5, false},
            {"Btrk1dR", ";track_{1} #DeltaR;", kNBins, 0.0, 1.5, false},
            {"nChargedTracks", ";N_{trk}^{corr};", kNBins, 0.0, 10000.0, false},
            {"Balpha", ";#alpha;", kNBins, 0.0, 0.1, false},
            {"Btktkpt", ";track-pair p_{T} [GeV/c];", kNBins, 0.0, 10.0, false},
            {"Bnorm_svpvDistance_2D", ";SV-PV distance (2D) / #sigma;", kNBins, 0.0, 100.0, false}
        });
    }
    // flatER windows: phi +-15 MeV, K* +-150 MeV
    if (treeName == "ntmix_X3872") vars.push_back({"Btktkmass", ";m_{#pi#pi} [GeV/c^{2}];", kNBins, 0.55, 0.80, false});
    if (treeName == "ntmix_PSI2S") vars.push_back({"Btktkmass", ";m_{#pi#pi} [GeV/c^{2}];", kNBins, 0.42, 0.61, false});
    if (treeName == "ntphi") vars.push_back({"Btktkmass", ";m_{KK} [GeV/c^{2}];", kNBins, 1.0045, 1.0345, false});
    if (treeName == "ntKstar") vars.push_back({"Btktkmass", ";m_{K#pi} [GeV/c^{2}];", kNBins, 0.746, 1.046, false});

    // the tag of the histogram and file names: the expression by default; the ML score from the lowest score cut of the
    // fit ("Prediction > <cut>", the working point of each pT bin)
    const std::string selection = fitSelection.Data();
    const std::regex scoreCut("Prediction\\s*>\\s*([0-9.]+)");
    for (auto& v : vars) {
        if (v.tag.IsNull()) v.tag = v.expr;
        if (v.expr != "Prediction") continue;
        v.xmin = 1.0;
        for (std::sregex_iterator it(selection.begin(), selection.end(), scoreCut), end; it != end; ++it)
            v.xmin = std::min(v.xmin, std::stod((*it)[1].str()));
    }
    // the fitted variable first, over the range of the analysis bin
    const auto fitVar = std::find_if(vars.begin(), vars.end(), [&](const auto& v) { return v.tag == fitVariable; });
    fitVar->xmin = fitVariableMin;
    fitVar->xmax = fitVariableMax;
    std::rotate(vars.begin(), fitVar, fitVar + 1);

    return vars;
}

static TH1D* makeWeightHist(const TH1D* hData, const TH1D* hMC, const TString& name)
{
    TH1D* hWeight = (TH1D*)hData->Clone(name);
    hWeight->Reset("ICES");
    hWeight->SetTitle(hData->GetTitle());
    hWeight->GetXaxis()->SetTitle(hData->GetXaxis()->GetTitle());
    hWeight->GetYaxis()->SetTitle("Data / MC");
    for (int i = 0; i <= hWeight->GetNbinsX() + 1; ++i) {
        const double data = hData->GetBinContent(i);
        const double mc = hMC->GetBinContent(i);
        const double dataErr = hData->GetBinError(i);
        const double mcErr = hMC->GetBinError(i);
        // No MC candidate falls in an empty MC bin, so its weight is never applied: it is 0, whatever the data.
        if (mc == 0.0) {
            if (data != 0.0) {
                std::cerr << "[validation] WARNING: " << name << " bin " << i << ": MC is empty while data is "
                          << data << " +- " << dataErr << "; weight set to 0" << std::endl;
            }
            hWeight->SetBinContent(i, 0.0);
            hWeight->SetBinError(i, 0.0);
            continue;
        }
        const double ratio = data / mc;
        const double ratioErr = std::sqrt(std::pow(dataErr / mc, 2) + std::pow(data * mcErr / (mc * mc), 2));
        hWeight->SetBinContent(i, ratio);
        hWeight->SetBinError(i, ratioErr);
    }
    return hWeight;
}

static AgreementMetrics computeAgreementMetrics1D(const TH1D* hData, const TH1D* hMC)
{
    AgreementMetrics metrics;
    const double dataIntegral = hData->Integral();
    const double mcIntegral = hMC->Integral();
    if (dataIntegral > 0.0 && mcIntegral > 0.0) {
        metrics.ksPValue = hData->KolmogorovTest(hMC);
        metrics.ksDistance = hData->KolmogorovTest(hMC, "M");
    }

    for (int i = 1; i <= hData->GetNbinsX(); ++i) {
        const double data = hData->GetBinContent(i);
        const double mc = hMC->GetBinContent(i);
        const double dataErr = hData->GetBinError(i);
        const double mcErr = hMC->GetBinError(i);
        const double variance = dataErr * dataErr + mcErr * mcErr;
        if (!(variance > 0.0)) continue;

        const double diff = data - mc;
        metrics.chi2 += diff * diff / variance;
        ++metrics.binsUsed;
    }

    metrics.ndf = metrics.binsUsed - 1;
    if (metrics.ndf > 0) metrics.chi2PValue = TMath::Prob(metrics.chi2, metrics.ndf);
    return metrics;
}

#endif
