#pragma once

// Shape comparison of flat ntmix samples, shared by ComparePbPbDataYears.C, ComparePbPbMCYears.C and
// ComparePbPbMCPrivateOfficial.C: the same variable pages, one RDataFrame event loop per sample, every
// distribution normalized to unit area inside the plotted range, legends with mean and standard deviation.

// The 2018 phase space (selectionER/ML_selection/settings.py X_PHASE_SPACE_2018), where Run 3 is compared with the
// 2018 legacy samples: the cuts below plus the dimuon mass cut, |m_mumu - m_J/psi| < 0.05 rebuilt from the muons
// (no flat file stores Bmumumass yet; settings.py MUMU_CUT). The 2018 files already hold Bchi2Prob > 0.10,
// BQvalue < 0.20 and the dimuon mass cut; their DATA also hiBin <= 180, not applied to Run 3.
const TString kCut2018 = "Bpt > 15 && Bpt < 50 && abs(By) < 1.6 && Bchi2Prob > 0.10 && BQvalue < 0.20";
const TString kMumuCut2018 = "abs(sqrt(2*0.011163697 + 2*(sqrt(Bmu1pt*Bmu1pt*cosh(Bmu1eta)*cosh(Bmu1eta) + 0.011163697)"
    "*sqrt(Bmu2pt*Bmu2pt*cosh(Bmu2eta)*cosh(Bmu2eta) + 0.011163697)"
    " - Bmu1pt*Bmu2pt*(cos(Bmu1phi - Bmu2phi) + sinh(Bmu1eta)*sinh(Bmu2eta)))) - 3.096916) < 0.05";

#include <ROOT/RDataFrame.hxx>
#include <TCanvas.h>
#include <TColor.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

struct Variable {
    const char *branch;
    const char *axis;
    int bins;
    double min;
    double max;
};

struct Sample {
    TString fileName;
    TString tree;
    TString label;
    Color_t color;
};

const std::vector<Variable> kKinematicVars = {
    {"Bpt",     "p_{T}(X) [GeV/c]",         50, 10., 30.},
    {"Btrk1Pt", "p_{T}(#pi_{1}) [GeV/c]",   50, 0., 5.},
    {"Btrk2Pt", "p_{T}(#pi_{2}) [GeV/c]",   50, 0., 5.},
    {"Btrk1dR", "#DeltaR(#pi_{1}, J/#psi)", 50, 0., 0.8},
    {"Btrk2dR", "#DeltaR(#pi_{2}, J/#psi)", 50, 0., 0.8},
    {"Bmu1pt",  "p_{T}(#mu_{1}) [GeV/c]",   50, 0., 15.},
    {"Bmu2pt",  "p_{T}(#mu_{2}) [GeV/c]",   50, 0., 15.}
};

// Btrk2DxyError1 is not on the list: ~1e-5 of the DATA candidates have it NaN, which spoils the mean.
const std::vector<Variable> kQualityVars = {
    {"Btrk1PtErr",     "#sigma(p_{T}(#pi_{1})) [GeV/c]", 50, 0., 0.05},
    {"Btrk2PtErr",     "#sigma(p_{T}(#pi_{2})) [GeV/c]", 50, 0., 0.05},
    {"Btrk1DxyError1", "#sigma(d_{xy}(#pi_{1})) [cm]",   50, 0., 0.02},
    {"Bchi2Prob",      "vertex #chi^{2} probability",    50, 0., 1.},
    {"BtrkPtimb",      "track p_{T} imbalance",          50, 0., 1.},
    {"Balpha",         "#alpha [rad]",                   50, 0., 3.1416},
    {"BQvalue",        "Q value [GeV]",                  50, -0.02, 0.15}
};

const std::vector<Variable> kImpactVars = {
    {"Btrk1Dxy1", "d_{xy}(#pi_{1}) [cm]", 50, -0.05, 0.05},
    {"Btrk1Dz1",  "d_{z}(#pi_{1}) [cm]",  50, -0.15, 0.15},
    {"Btrk2Dxy1", "d_{xy}(#pi_{2}) [cm]", 50, -0.05, 0.05},
    {"Btrk2Dz1",  "d_{z}(#pi_{2}) [cm]",  50, -0.15, 0.15}
};

const std::vector<Variable> kEventVars = {
    {"nPV",            "number of primary vertices", 6, -0.5, 5.5},
    {"nChargedTracks",        "charged-track multiplicity",               50, 0., 7000.},
    {"nChargedTracks_UNCORR", "charged-track multiplicity (uncorrected)", 50, 0., 4500.},
    {"CentBin",        "centrality bin (0.5%)",      50, 0., 100.},
    {"PVnchi2",        "PV #chi^{2}/ndf",            50, 0.6, 1.}
};

const std::vector<Variable> kJpsiDipionVars = {
    {"Bujpt",  "p_{T}(J/#psi) [GeV/c]", 50, 0., 30.},
    {"Bujeta", "#eta(J/#psi)",          50, -2.5, 2.5},
    {"Bujlxy", "L_{xy}(J/#psi) [cm]",   50, -0.05, 0.15},
    {"Btktky", "y(#pi#pi)",             50, -2.5, 2.5}
};

// Feature-study pool (selectionER/ML_selection/settings.py POOL), with the subleading muon pT.
const std::vector<Variable> kPoolVars = {
    {"BtrkLeadPt", "leading p_{T}(#pi) [GeV/c]",    50, 0., 3.},
    {"BtrkSubPt",  "subleading p_{T}(#pi) [GeV/c]", 50, 0., 3.},
    {"BtrkMaxdR",  "max #DeltaR(#pi, J/#psi)",      50, 0., 0.8},
    {"BmuLeadPt",  "leading p_{T}(#mu) [GeV/c]",    50, 0., 15.},
    {"BmuSubPt",   "subleading p_{T}(#mu) [GeV/c]", 50, 0., 15.},
    {"BmuMaxdR",   "max #DeltaR(#mu, J/#psi)",      50, 0., 0.9}
};

// Production classifier inputs (selectionER/ML_selection/settings.py FEATURES).
const std::vector<Variable> kProductionVars = {
    {"Btrk1dR",   "#DeltaR(#pi_{1}, J/#psi)", 50, 0., 0.8},
    {"Btrk2Pt",   "p_{T}(#pi_{2}) [GeV/c]",   50, 0., 5.},
    {"Bmu1pt",    "p_{T}(#mu_{1}) [GeV/c]",   50, 0., 15.},
    {"Bmu2pt",    "p_{T}(#mu_{2}) [GeV/c]",   50, 0., 15.},
    {"BtrkPtimb", "track p_{T} imbalance",    50, 0., 1.},
    {"Bmu1eta",   "#eta(#mu_{1})",            50, -2.5, 2.5},
    {"Bmu2eta",   "#eta(#mu_{2})",            50, -2.5, 2.5},
    {"Bujeta",    "#eta(J/#psi)",             50, -2.5, 2.5},
    {"Btktketa",  "#eta(#pi#pi)",             50, -2.5, 2.5}
};

const std::vector<const std::vector<Variable> *> kPages = {
    &kKinematicVars, &kQualityVars, &kImpactVars, &kEventVars, &kJpsiDipionVars, &kPoolVars, &kProductionVars};

// histograms[sample][branch], filled in one event loop per sample.
using Histograms = std::vector<std::map<std::string, ROOT::RDF::RResultPtr<TH1D>>>;

inline void DrawComparison(const std::vector<Sample> &samples, Histograms &histograms, const TString &cut,
                           const TString &header, const TString &outputPath, const std::vector<Variable> &vars)
{
    const int columns = vars.size() <= 4 ? 2 : 3;
    const int rows = (vars.size() + columns - 1) / columns;
    TCanvas canvas("c", "", 500 * columns, 400 * rows);
    canvas.Divide(columns, rows);
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    std::vector<std::unique_ptr<TLegend>> legends;

    for (size_t i = 0; i < vars.size(); ++i) {
        canvas.cd(i + 1);
        gPad->SetTicks();
        gPad->SetTopMargin(0.10);
        const auto &variable = vars[i];
        double maximum = 0.;
        auto legend = std::make_unique<TLegend>(0.40, 0.70 - 0.04 * (int(samples.size()) - 3), 0.89, 0.89);
        legend->SetBorderSize(0);
        legend->SetFillStyle(0);
        legend->SetTextSize(0.033);
        legend->SetHeader(header);

        for (size_t j = 0; j < samples.size(); ++j) {
            TH1D *histogram = histograms[j][variable.branch].GetPtr();
            histogram->GetXaxis()->SetTitle(variable.axis);
            histogram->GetYaxis()->SetTitle("Normalized entries");
            histogram->SetLineColor(samples[j].color);
            histogram->SetLineWidth(2);
            maximum = std::max(maximum, histogram->GetMaximum());
            legend->AddEntry(histogram, Form("%s: #mu = %.4g, #sigma = %.4g", samples[j].label.Data(),
                                             histogram->GetMean(), histogram->GetStdDev()), "l");
        }

        histograms[0][variable.branch]->SetMaximum(1.45 * maximum);
        histograms[0][variable.branch]->Draw("HIST");
        for (size_t j = 1; j < samples.size(); ++j)
            histograms[j][variable.branch]->Draw("HIST SAME");
        legend->Draw();

        TLatex label;
        label.SetNDC();
        label.SetTextSize(0.035);
        label.DrawLatex(gPad->GetLeftMargin(), 1. - gPad->GetTopMargin() + 0.02, cut);
        legends.push_back(std::move(legend));
    }

    canvas.Print(outputPath);
}

// Fills every variable of kPages for each sample after `selection && cut`, weighted by the branch
// `weight` (empty: unweighted), and prints all pages into one PDF.
inline void CompareSamples(const std::vector<Sample> &samples, const TString &selection, const TString &cut,
                           const TString &weight, const TString &header, const TString &output)
{
    ROOT::EnableImplicitMT();
    Histograms histograms(samples.size());
    std::vector<ROOT::RDF::RResultPtr<ULong64_t>> counts;
    for (size_t j = 0; j < samples.size(); ++j) {
        // a branch the sample does not hold (nPV, nChargedTracks_UNCORR in the 2018 legacy files) is set to -1,
        // outside every plotted range: its curve is empty
        ROOT::RDF::RNode input = ROOT::RDataFrame(samples[j].tree.Data(), samples[j].fileName.Data());
        for (const auto *page : kPages)
            for (const auto &variable : *page)
                if (!input.HasColumn(variable.branch)) input = input.Define(variable.branch, "-1.f");
        auto selected = input.Filter(selection.Data()).Filter(cut.Data());
        counts.push_back(selected.Count());
        for (const auto *page : kPages)
            for (const auto &variable : *page) {
                if (histograms[j].count(variable.branch)) continue;
                const ROOT::RDF::TH1DModel model(Form("h_%zu_%s", j, variable.branch), "", variable.bins,
                                                 variable.min, variable.max);
                histograms[j][variable.branch] = weight.IsNull()
                    ? selected.Histo1D(model, variable.branch)
                    : selected.Histo1D(model, variable.branch, weight.Data());
            }
    }
    for (size_t j = 0; j < samples.size(); ++j) {
        std::cout << samples[j].label << ": " << *counts[j] << " candidates after the selection in "
                  << samples[j].fileName << std::endl;
        // a branch can be outside the plotted range for a whole sample (nPV and nChargedTracks_UNCORR
        // are -1 in forests made before the 2026-10-14 Bfinder patch, e.g. the PbPb23 official MC)
        for (auto &[branch, histogram] : histograms[j])
            if (histogram->Integral() > 0.) histogram->Scale(1. / histogram->Integral());
    }

    gSystem->mkdir(gSystem->GetDirName(output), true);
    for (size_t p = 0; p < kPages.size(); ++p)
        DrawComparison(samples, histograms, cut, header, output + (p == 0 ? "(" : p + 1 == kPages.size() ? ")" : ""),
                       *kPages[p]);
    std::cout << "Saved " << output << std::endl;
}
