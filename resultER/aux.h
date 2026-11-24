#ifndef RESULTER_AUX_H
#define RESULTER_AUX_H

#include "TBox.h"
#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TString.h"
#include "TVirtualPad.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

static TString RatioAxisTitle(TString var)
{
    if (var == "Bpt") return "p_{T} [GeV]";
    if (var == "By") return "|y|";
    if (var == "nMult" || var == "nChargedTracks") return "N_{trk}";
    if (var == "CentBin") return "Centrality (%)";
    return var;
}

// The Acc x Eff of the corrected yields, flag ACCEFF of the resultER macros:
//   inclusive  the maps of the main effER chain (effER/output/), integrated over the event variable, for every analysis
//              variable
//   binned     the per-bin maps of effER/centMultBinned/ (case names and files with "_binned"): event variables only
//              (nChargedTracks, CentBin; a pT ratio always takes the inclusive maps), the check of the event-variable
//              dependence of Acc x Eff
// The X(3872)/psi(2S) outputs with the binned maps go to output_ntmix/binnedAccEff/.
struct AccEffInput {
    TString effDir;       // the effER outputs, relative to resultER/
    TString caseSuffix;   // of the effER case names and corrected-yield files
    TString outputDir;    // the X(3872)/psi(2S) outputs
};

static AccEffInput GetAccEffInput(const TString& var, const TString& accEff)
{
    const bool binned = accEff == "binned" && var != "Bpt";
    return {binned ? "../effER/centMultBinned/output" : "../effER/output", binned ? "_binned" : "",
            binned ? "output_ntmix/binnedAccEff" : "output_ntmix"};
}

// The one Acc x Eff method case quoted from METHODS_comparison (the comparison shows every method; the others are not
// propagated): the sideband-subtracted reading (user, 2026-11-23; was 2D_raw_mWindow, background-dominated where the
// signal purity of its window is low).
static const TString kQuotedAccEffMethod = "2D_raw_sideband";

static TH1D* LoadHistFromFile(TString fileName, TString histName, TString cloneName,
                              TString expectedMapCase = "",
                              TString expectedWeightParticle = "",
                              TString expectedWeightVariable = "")
{
    TFile* f = TFile::Open(fileName, "READ");
    if (!f || f->IsZombie()) {
        throw std::runtime_error(Form("[resultER] Cannot open %s", fileName.Data()));
    }
    TH1D* h = nullptr;
    f->GetObject(histName, h);
    if (!h) {
        f->Close();
        delete f;
        throw std::runtime_error(Form("[resultER] Missing %s in %s", histName.Data(), fileName.Data()));
    }
    if (!expectedMapCase.IsNull()) {
        TNamed* mapCase = nullptr;
        TNamed* weightParticle = nullptr;
        TNamed* weightVariable = nullptr;
        f->GetObject("mapCase", mapCase);
        f->GetObject("appliedWeightParticle", weightParticle);
        f->GetObject("appliedWeightVariable", weightVariable);
        if (!mapCase || expectedMapCase != mapCase->GetTitle() ||
            !weightParticle || expectedWeightParticle != weightParticle->GetTitle() ||
            !weightVariable || expectedWeightVariable != weightVariable->GetTitle()) {
            f->Close();
            delete f;
            throw std::runtime_error(Form(
                "[resultER] %s is not a %s/%s/%s corrected-yield artifact; rerun effER",
                fileName.Data(), expectedMapCase.Data(), expectedWeightParticle.Data(),
                expectedWeightVariable.Data()));
        }
    }
    TH1D* out = (TH1D*)h->Clone(cloneName);
    out->SetDirectory(nullptr);
    f->Close();
    delete f;
    return out;
}

static TH1D* LoadRatioTotalUnc(TString system, TString var, const AccEffInput& accEff)
{
    const TString path = Form("%s/systematicFILES/ntmix_ratioUnc_X3872_over_PSI2S_%s_%s.root", accEff.outputDir.Data(),
                              system.Data(), var.Data());
    TFile f(path, "READ");
    TH1D* h = nullptr;
    f.GetObject("hTotalUncPercent", h);
    TH1D* out = (TH1D*)h->Clone(Form("hRatioTotalUncPercent_%s_%s", system.Data(), var.Data()));
    out->SetDirectory(nullptr);
    f.Close();
    return out;
}

static TH1D* BuildNominalRatio(TString system, TString var, const AccEffInput& accEff)
{
    const TString numFile = Form("%s/ntmix_X3872/%s/ROOTs/ntmix_X3872_%s_%s_2D_raw_sPlot%s_CorrectedYields.root",
                                 accEff.effDir.Data(), system.Data(), system.Data(), var.Data(), accEff.caseSuffix.Data());
    const TString denFile = Form("%s/ntmix_PSI2S/%s/ROOTs/ntmix_PSI2S_%s_%s_2D_raw_sPlot%s_CorrectedYields.root",
                                 accEff.effDir.Data(), system.Data(), system.Data(), var.Data(), accEff.caseSuffix.Data());
    TH1D* hNum = LoadHistFromFile(numFile, "hYieldCorr",
                                  Form("hYieldCorr_X3872_%s", var.Data()),
                                  "raw", "X3872", "none");
    TH1D* hDen = LoadHistFromFile(denFile, "hYieldCorr",
                                  Form("hYieldCorr_PSI2S_%s", var.Data()),
                                  "raw", "PSI2S", "none");

    TH1D* hRatio = (TH1D*)hNum->Clone(Form("hRatio_X3872_over_PSI2S_%s_%s", system.Data(), var.Data()));
    hRatio->SetDirectory(nullptr);
    hRatio->SetTitle(Form(";%s;X(3872) / #psi(2S)", RatioAxisTitle(var).Data()));
    hRatio->Divide(hDen);
    delete hNum;
    delete hDen;
    return hRatio;
}

static TH1D* BuildRatioSystematic(TH1D* hRatio, TString system, TString var, const AccEffInput& accEff)
{
    TH1D* hTotal = LoadRatioTotalUnc(system, var, accEff);
    TH1D* hRatioSyst = (TH1D*)hRatio->Clone(Form("hRatioSyst_%s_%s", system.Data(), var.Data()));
    hRatioSyst->SetDirectory(nullptr);
    hRatioSyst->SetTitle(Form(";%s;X(3872) / #psi(2S)", RatioAxisTitle(var).Data()));
    for (int i = 1; i <= hRatioSyst->GetNbinsX(); ++i) {
        const double rel = hTotal->GetBinContent(i) / 100.0;
        hRatioSyst->SetBinContent(i, hRatio->GetBinContent(i));
        hRatioSyst->SetBinError(i, hRatio->GetBinContent(i) * rel);
    }
    delete hTotal;
    return hRatioSyst;
}








static void StyleRatio(TH1D* hRatio, TString system = "ppRef", TH1D* hSyst = nullptr)
{
    hRatio->SetLineColor(kBlack);
    hRatio->SetMarkerColor(kBlack);
    hRatio->SetMarkerStyle(20);
    hRatio->SetLineWidth(2);
    hRatio->SetStats(0);
    hRatio->SetTitle("");

    const bool isMultiplicity = TString(hRatio->GetXaxis()->GetTitle()) == RatioAxisTitle("nChargedTracks");
    const double yMaxRatio = system.Contains("PbPb") ? 7.5 : (isMultiplicity ? 0.16 : 0.4);   //RANGES
    hRatio->GetYaxis()->SetRangeUser(0, yMaxRatio);
    hRatio->GetYaxis()->SetTitleOffset(2.0);
    hRatio->GetYaxis()->SetTitleSize(0.035);
    hRatio->GetYaxis()->SetLabelSize(0.035);
    hRatio->GetYaxis()->SetTitleFont(42);
    hRatio->GetYaxis()->SetLabelFont(42);
    hRatio->GetXaxis()->SetTitleSize(0.030);
    hRatio->GetXaxis()->SetTitleOffset(1.3);
    hRatio->GetXaxis()->CenterTitle();
    hRatio->GetXaxis()->SetTitleFont(42);
    hRatio->GetXaxis()->SetLabelFont(42);
    hRatio->GetXaxis()->SetLabelOffset(0.012);
    hRatio->GetXaxis()->SetLabelSize(0.031);
    hRatio->GetXaxis()->SetTickLength(0.035);
}

// a box from y1 to y2 cut at the vertical range of the frame of the current pad (a TBox is not clipped by ROOT)
static TBox* FrameBox(double x1, double y1, double x2, double y2)
{
    gPad->Update();
    const double yMin = gPad->GetLogy() ? std::pow(10.0, gPad->GetUymin()) : gPad->GetUymin();
    const double yMax = gPad->GetLogy() ? std::pow(10.0, gPad->GetUymax()) : gPad->GetUymax();
    return new TBox(x1, std::max(y1, yMin), x2, std::min(y2, yMax));
}

static void DrawSystBoxes(TH1D* hSyst, Color_t fillColor = kGray + 1, double alpha = 0.25, Color_t lineColor = kGray + 2)
{
    for (int i = 1; i <= hSyst->GetNbinsX(); ++i) {
        const double xLow = hSyst->GetXaxis()->GetBinLowEdge(i);
        const double xHigh = hSyst->GetXaxis()->GetBinUpEdge(i);
        const double y = hSyst->GetBinContent(i);
        const double e = hSyst->GetBinError(i);
        TBox* box = FrameBox(xLow, y - e, xHigh, y + e);
        box->SetFillColorAlpha(fillColor, alpha);
        box->SetLineColor(lineColor);
        box->SetLineWidth(1);
        box->Draw("same");
    }
}

#endif
