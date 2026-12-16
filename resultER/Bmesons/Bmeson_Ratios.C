#include "TCanvas.h"
#include "TFile.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TNamed.h"
#include "TPad.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "../../fitER/aux/uti.h"
#include "../aux.h"
#include "../external/CMS-HIN-19-011_BsOverBp.h"

// B-meson production ratios in PbPb, Bs/B+ and B0/B+, versus pT (VAR Bpt), centrality (VAR CentBin) or multiplicity (VAR
// nChargedTracks, the efficiency-corrected one: PbPb23 and PbPb24 only, fitER/combinedANA/doCombinedRoofit.sh): run from
// resultER/Bmesons/.
//
// Every year is corrected on its own: the nominal corrected yield of a tree in a year is the 2D raw sPlot one of effER,
// its error the statistical one of the sPlot reading (data sWeights and Acc x Eff map):
//   Bpt      effER/output/<TREE>/<YEAR>/ROOTs/<TREE>_<YEAR>_Bpt_2D_raw_sPlot_CorrectedYields.root (inclusive maps)
//   CentBin, nChargedTracks  ACCEFF "inclusive" (default, user 2026-11-24, as X(3872)/psi(2S)): the inclusive maps, as
//            for pT; ACCEFF "binned": the maps of each bin, effER/centMultBinned/output/<TREE>/<YEAR>/ROOTs/
//            <TREE>_<YEAR>_<VAR>_2D_raw_sPlot_binned_CorrectedYields.root (Acc x Eff depends on centrality beyond pT and
//            |y|), outputs *_binnedAccEff (AccEffInput, ../aux.h)
// The Acc x Eff method source quotes one case of METHODS_comparison, kQuotedAccEffMethod (../aux.h).
// The years are then added up, case by case.
//
// Production ratio: R = (Y_num / BR_num) / (Y_den / BR_den), BR the visible branching fraction of each decay (kBR).
//
// Uncertainties, as ntmix_UNCpropagator.C for X(3872)/psi(2S):
//   statistical  per year: the corrected-yield errors of numerator and denominator, independent; summed years: each
//                tree's yearly errors added in quadrature
//   systematic   the two Acc x Eff sources of effER (accXeff_COMPARISONS.C): the reading method (2D sPlot vs 2D mass
//                window) and the data-MC agreement (raw vs Prediction-weighted map). Each case is propagated through
//                the ratio (the same case in numerator and denominator), the source is the largest |R_case/R_nom - 1|;
//                for the summed years each case is summed over the years first (same MC and method in every year:
//                fully correlated). The fit model: the leading fit-model uncertainty of each tree and year
//                (fitER/ROOTfiles/<YEAR>/systematicFILES/fit_totalSystematic_leadingUnc_<TREE>_<YEAR>_<VAR>.root),
//                numerator and denominator in quadrature; for the summed years the yield-weighted mean over the years
//                (the same fit model every year: fully correlated). The sources add in quadrature. The branching
//                fractions only scale the ratio (global, not in the boxes).
//
// Outputs (output/): pbpb_ntphi_over_ntKp_<VAR>.pdf, pbpb_ntKstar_over_ntKp_<VAR>.pdf (years added up), *_years.pdf
// (the ratio of each year on its own, to check the years agree), pbpb_ntphi_over_ntKp_<VAR>_comparison_RUN2.pdf (Bs/B+
// with the Run 2 CMS result, ../external/CMS-HIN-19-011_BsOverBp.h; pT and centrality), root_files/<stem>.root. The
// header of the summed years names them (PbPb2326, PbPb2324).
//
// root -l -b -q 'Bmeson_Ratios.C({"PbPb23","PbPb24","PbPb25","PbPb26"},"Bpt")'
// root -l -b -q 'Bmeson_Ratios.C({"PbPb23","PbPb24","PbPb25","PbPb26"},"CentBin")'
// root -l -b -q 'Bmeson_Ratios.C({"PbPb23","PbPb24"},"nChargedTracks")'

// PDG: B+ -> J/psi K+; Bs -> J/psi phi x phi -> K+K-; B0 -> J/psi K*0 x K*0 -> K+pi- (2/3)
static const std::map<TString, double> kBR = {
    {"ntKp", 1.020e-3}, {"ntphi", 1.04e-3 * 0.491}, {"ntKstar", 1.27e-3 * 2.0 / 3.0}};
static const std::map<TString, TString> kLabel = {{"ntKp", "B^{+}"}, {"ntphi", "B_{s}^{0}"}, {"ntKstar", "B^{0}"}};
static const std::vector<std::pair<TString, TString>> kSources = {
    {"METHODS_comparison", "#alpha#times#varepsilon method"}, {"DATA_MC_AGREEMENT_reweight_comparison", "Data-MC agreement"}};

// The corrected yields of one tree in one year: the nominal (with its statistical error) and every case of each source.
struct TreeYield {
    TH1D* nominal;
    TH1D* fitPercent;  // leading fit-model uncertainty (%)
    std::vector<std::map<TString, TH1D*>> cases;  // per source: case -> corrected yield
};

static TH1D* CloneFrom(const TString& path, const TString& name, const TString& cloneName)
{
    TFile f(path, "READ");
    TH1D* h = static_cast<TH1D*>(f.Get(name)->Clone(cloneName));
    h->SetDirectory(nullptr);
    return h;
}

static TreeYield LoadTreeYield(const TString& tree, const TString& year, const TString& var, const AccEffInput& accEff)
{
    const TString dir = Form("../%s/%s/%s/ROOTs", accEff.effDir.Data(), tree.Data(), year.Data());
    TreeYield y;
    y.nominal = CloneFrom(Form("%s/%s_%s_%s_2D_raw_sPlot%s_CorrectedYields.root", dir.Data(), tree.Data(), year.Data(), var.Data(),
                               accEff.caseSuffix.Data()),
                          "hYieldCorr", Form("hYieldCorr_%s_%s", tree.Data(), year.Data()));
    y.fitPercent = CloneFrom(Form("../../fitER/ROOTfiles/%s/systematicFILES/fit_totalSystematic_leadingUnc_%s_%s_%s.root",
                                  year.Data(), tree.Data(), year.Data(), var.Data()),
                             "hLeadingTotalUncPercent", Form("hFitUnc_%s_%s", tree.Data(), year.Data()));
    for (const auto& source : kSources) {
        const TString path = Form("%s/%s_%s_%s_%s.root", dir.Data(), source.first.Data(), tree.Data(), year.Data(), var.Data());
        std::map<TString, TH1D*> cases;
        TFile f(path, "READ");
        // every case of the comparison; the method source quotes one, kQuotedAccEffMethod
        std::vector<TString> names;
        for (int k = 0; f.Get(Form("case%d", k)); ++k) names.push_back(f.Get<TNamed>(Form("case%d", k))->GetTitle());
        if (source.first == "METHODS_comparison") names = {kQuotedAccEffMethod + accEff.caseSuffix};
        for (const TString& c : names) {
            cases[c] = static_cast<TH1D*>(f.Get(Form("hYieldCorr_%s", c.Data()))->Clone(
                Form("hYieldCorr_%s_%s_%s", tree.Data(), year.Data(), c.Data())));
            cases[c]->SetDirectory(nullptr);
        }
        y.cases.push_back(cases);
    }
    return y;
}

// The years added up: the nominal with the yearly statistical errors in quadrature, each case summed over the years.
static TreeYield SumYears(const std::vector<TreeYield>& years, const TString& tree)
{
    TreeYield sum;
    sum.nominal = static_cast<TH1D*>(years[0].nominal->Clone(Form("hYieldCorr_%s_sum", tree.Data())));
    sum.nominal->SetDirectory(nullptr);
    sum.fitPercent = static_cast<TH1D*>(years[0].fitPercent->Clone(Form("hFitUnc_%s_sum", tree.Data())));
    sum.fitPercent->SetDirectory(nullptr);
    sum.fitPercent->Reset("ICES");
    double yieldSum[64] = {0.0};
    for (const TreeYield& y : years) {
        for (int b = 1; b <= sum.fitPercent->GetNbinsX(); ++b) {
            sum.fitPercent->AddBinContent(b, y.nominal->GetBinContent(b) * y.fitPercent->GetBinContent(b));
            yieldSum[b] += y.nominal->GetBinContent(b);
        }
    }
    for (int b = 1; b <= sum.fitPercent->GetNbinsX(); ++b) sum.fitPercent->SetBinContent(b, sum.fitPercent->GetBinContent(b) / yieldSum[b]);
    sum.cases = years[0].cases;
    for (auto& source : sum.cases) {
        for (auto& c : source) {
            c.second = static_cast<TH1D*>(c.second->Clone(Form("hYieldCorr_%s_sum_%s", tree.Data(), c.first.Data())));
            c.second->SetDirectory(nullptr);
        }
    }
    for (size_t y = 1; y < years.size(); ++y) {
        sum.nominal->Add(years[y].nominal);  // Sumw2 errors: quadrature
        for (size_t s = 0; s < sum.cases.size(); ++s) {
            for (auto& c : sum.cases[s]) c.second->Add(years[y].cases[s].at(c.first));
        }
    }
    return sum;
}

// The ratio with its statistical error, its systematic error (sources in quadrature, as an error on a clone) and the
// percentage of each source.
struct Ratio {
    TH1D* value;
    TH1D* syst;
    std::vector<TH1D*> sourcePercent;
};

static Ratio BuildRatio(const TreeYield& num, const TreeYield& den, const TString& numTree, const TString& denTree,
                        const TString& tag, const TString& var)
{
    const double brScale = kBR.at(denTree) / kBR.at(numTree);
    Ratio r;
    r.value = static_cast<TH1D*>(num.nominal->Clone(Form("hRatio_%s", tag.Data())));
    r.value->SetDirectory(nullptr);
    r.value->Divide(den.nominal);  // independent numerator and denominator
    r.value->Scale(brScale);
    r.value->SetTitle(Form(";%s;#sigma(%s) / #sigma(%s)", RatioAxisTitle(var).Data(), kLabel.at(numTree).Data(),
                           kLabel.at(denTree).Data()));
    r.syst = static_cast<TH1D*>(r.value->Clone(Form("hRatioSyst_%s", tag.Data())));
    r.syst->SetDirectory(nullptr);
    for (size_t s = 0; s < kSources.size(); ++s) {
        TH1D* percent = static_cast<TH1D*>(r.value->Clone(Form("h%sPercent_%s", kSources[s].first.Data(), tag.Data())));
        percent->SetDirectory(nullptr);
        percent->Reset("ICES");
        for (const auto& c : num.cases[s]) {
            for (int b = 1; b <= percent->GetNbinsX(); ++b) {
                const double varied = c.second->GetBinContent(b) / den.cases[s].at(c.first)->GetBinContent(b) * brScale;
                percent->SetBinContent(b, std::max(percent->GetBinContent(b),
                                                   100.0 * std::abs(varied / r.value->GetBinContent(b) - 1.0)));
            }
        }
        r.sourcePercent.push_back(percent);
    }
    TH1D* fit = static_cast<TH1D*>(r.value->Clone(Form("hFitModelPercent_%s", tag.Data())));
    fit->SetDirectory(nullptr);
    for (int b = 1; b <= fit->GetNbinsX(); ++b) {
        fit->SetBinContent(b, std::hypot(num.fitPercent->GetBinContent(b), den.fitPercent->GetBinContent(b)));
        fit->SetBinError(b, 0.0);
    }
    r.sourcePercent.push_back(fit);
    for (int b = 1; b <= r.syst->GetNbinsX(); ++b) {
        double total2 = 0.0;
        for (TH1D* p : r.sourcePercent) total2 += std::pow(p->GetBinContent(b) / 100.0, 2);
        r.syst->SetBinError(b, r.value->GetBinContent(b) * std::sqrt(total2));
    }
    return r;
}

// the reference at R = 1, thin and dashed, where the vertical range reaches it
static void UnityLine(double xMin, double xMax, double yMax)
{
    if (yMax < 1.0) return;
    TLine* line = new TLine(xMin, 1.0, xMax, 1.0);
    line->SetLineStyle(2);
    line->SetLineWidth(1);
    line->SetLineColor(kGray + 2);
    line->Draw();
}

static TPad* RatioPad(TCanvas* c)
{
    c->cd();
    TPad* pad = new TPad(Form("p_%s", c->GetName()), "", 0., 0., 1., 1.);
    pad->SetBorderMode(1);
    pad->SetFrameBorderMode(0);
    pad->SetBorderSize(2);
    pad->SetTopMargin(0.08);
    pad->SetBottomMargin(0.16);
    pad->SetLeftMargin(0.14);
    pad->SetRightMargin(0.04);
    pad->Draw();
    pad->cd();
    return pad;
}

static void StyleFrame(TH1D* frame, double yMax)
{
    frame->SetStats(0);
    frame->GetYaxis()->SetRangeUser(0.0, yMax);
    frame->GetYaxis()->SetTitleOffset(1.6);
    frame->GetYaxis()->SetTitleSize(0.040);
    frame->GetYaxis()->SetLabelSize(0.035);
    frame->GetXaxis()->SetTitleSize(0.040);
    frame->GetXaxis()->SetTitleOffset(1.3);
    frame->GetXaxis()->SetLabelSize(0.035);
}

// The years added up: points with statistical errors, systematic boxes; the ratio named in the legend, one entry for the
// point and its box.
static void SaveSummedRatio(const Ratio& r, const TString& stem, const TString& header)
{
    TCanvas c(Form("c_%s", stem.Data()), "", 700, 700);
    TPad* pad = RatioPad(&c);
    double yMax = 0.0;
    for (int b = 1; b <= r.value->GetNbinsX(); ++b) {
        yMax = std::max(yMax, r.value->GetBinContent(b) + std::max(r.value->GetBinError(b), r.syst->GetBinError(b)));
    }
    TH1D* frame = static_cast<TH1D*>(r.value->Clone(Form("hFrame_%s", stem.Data())));
    frame->SetDirectory(nullptr);
    frame->GetYaxis()->SetTitle("Ratio");
    StyleFrame(frame, 1.5 * yMax);
    frame->Draw("AXIS");
    r.value->SetLineColor(kBlack);
    r.value->SetMarkerColor(kBlack);
    r.value->SetMarkerStyle(20);
    r.value->SetLineWidth(2);
    UnityLine(r.value->GetXaxis()->GetXmin(), r.value->GetXaxis()->GetXmax(), 1.5 * yMax);
    DrawSystBoxes(r.syst);
    r.value->Draw("E1 SAME");
    TLegend leg(0.50, 0.80, 0.92, 0.88);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextFont(42);
    leg.SetTextSize(0.040);
    TH1D entry(*r.value);
    entry.SetDirectory(nullptr);
    entry.SetFillColorAlpha(kGray + 1, 0.25);
    leg.AddEntry(&entry, r.value->GetYaxis()->GetTitle(), "lepf");
    leg.Draw();
    pad->RedrawAxis();
    DrawCmsHeader(&c, header);
    c.SaveAs(Form("output/%s.pdf", stem.Data()));
    delete frame;
}

// Bs/B+ of Run 3 (years added up) with the Run 2 CMS result (PbPb 5.02 TeV, CMS-HIN-19-011): points with statistical
// errors, systematic boxes, the frame over both binnings.
static void SaveRun2Comparison(const Ratio& r, const TString& var, const TString& stem, const TString& header)
{
    const std::vector<Run2RatioPoint>& run2 = var == "CentBin" ? kRun2BsOverBpCent : kRun2BsOverBpPt;
    const TAxis* bins = r.value->GetXaxis();
    double yMax = 0.0;
    for (int b = 1; b <= r.value->GetNbinsX(); ++b) {
        yMax = std::max(yMax, r.value->GetBinContent(b) + std::max(r.value->GetBinError(b), r.syst->GetBinError(b)));
    }
    for (const Run2RatioPoint& p : run2) yMax = std::max(yMax, p.value + std::max(p.statHigh, p.syst));

    TCanvas c(Form("c_%s", stem.Data()), "", 700, 700);
    TPad* pad = RatioPad(&c);
    TH1D* frame = new TH1D(Form("hFrame_%s", stem.Data()), "", 1, std::min(bins->GetXmin(), run2.front().low),
                           std::max(bins->GetXmax(), run2.back().high));
    frame->SetDirectory(nullptr);
    frame->GetXaxis()->SetTitle(bins->GetTitle());
    frame->GetYaxis()->SetTitle(r.value->GetYaxis()->GetTitle());
    StyleFrame(frame, 1.9 * yMax);   // the headroom keeps the legend above the points and the line at 1
    frame->Draw("AXIS");
    UnityLine(frame->GetXaxis()->GetXmin(), frame->GetXaxis()->GetXmax(), 1.9 * yMax);

    DrawSystBoxes(r.syst);
    TGraphAsymmErrors* g2 = new TGraphAsymmErrors(run2.size());
    for (size_t i = 0; i < run2.size(); ++i) {
        const Run2RatioPoint& p = run2[i];
        TBox* box = FrameBox(p.low, p.value - p.syst, p.high, p.value + p.syst);
        box->SetFillColorAlpha(kAzure - 9, 0.30);
        if (var == "Bpt" && i == 0) box->SetFillStyle(0);   // the first Run 2 pT bin: open box
        box->SetLineColor(kAzure - 6);
        box->Draw("same");
        g2->SetPoint(i, p.x, p.value);
        g2->SetPointError(i, p.x - p.low, p.high - p.x, p.statLow, p.statHigh);
    }
    g2->SetLineColor(kAzure + 2);
    g2->SetMarkerColor(kAzure + 2);
    g2->SetMarkerStyle(21);
    g2->SetLineWidth(2);
    g2->Draw("P SAME");
    r.value->SetLineColor(kBlack);
    r.value->SetMarkerColor(kBlack);
    r.value->SetMarkerStyle(20);
    r.value->SetLineWidth(2);
    r.value->Draw("E1 SAME");

    TLegend leg(0.22, 0.76, 0.94, 0.88);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextFont(42);
    leg.SetTextSize(0.031);
    leg.AddEntry(r.value, var == "CentBin" ? "Run 3 CMS, 5.36 TeV (p_{T} 7.5-50 GeV)" : "Run 3 CMS, 5.36 TeV (|y|<2.4)", "lep");
    leg.AddEntry(g2, var == "CentBin" ? "Run 2 CMS, 5.02 TeV (p_{T} 10-50 GeV)" : "Run 2 CMS, 5.02 TeV (|y|<2.4)", "lep");
    leg.Draw();
    pad->RedrawAxis();
    DrawCmsHeader(&c, header);
    c.SaveAs(Form("output/%s.pdf", stem.Data()));
}

// The ratio of each year on its own: points with statistical errors, systematic boxes. The horizontal axis is one
// category per analysis bin, labelled with its range, the years side by side inside it.
static void SaveYearRatios(const std::vector<Ratio>& ratios, const std::vector<TString>& years, const TString& stem,
                           const TString& header)
{
    const int colors[] = {kBlack, kBlue + 1, kRed + 1, kGreen + 2};
    const int markers[] = {20, 21, 22, 33};
    TCanvas c(Form("c_%s", stem.Data()), "", 700, 700);
    TPad* pad = RatioPad(&c);
    const TAxis* bins = ratios[0].value->GetXaxis();
    TH1D* frame = new TH1D(Form("hFrame_%s", stem.Data()), ratios[0].value->GetTitle(), bins->GetNbins(), 0, bins->GetNbins());
    frame->SetDirectory(nullptr);
    for (int b = 1; b <= bins->GetNbins(); ++b) {
        frame->GetXaxis()->SetBinLabel(b, Form("%g-%g", bins->GetBinLowEdge(b), bins->GetBinUpEdge(b)));
    }
    frame->GetXaxis()->SetTitle(Form("%s bin", bins->GetTitle()));
    frame->GetYaxis()->SetTitle(ratios[0].value->GetYaxis()->GetTitle());
    double yMax = 0.0;
    for (const Ratio& r : ratios) {
        for (int b = 1; b <= r.value->GetNbinsX(); ++b) {
            yMax = std::max(yMax, r.value->GetBinContent(b) + std::max(r.value->GetBinError(b), r.syst->GetBinError(b)));
        }
    }
    StyleFrame(frame, 1.5 * yMax);
    frame->GetXaxis()->SetLabelSize(0.050);
    frame->GetXaxis()->SetTickLength(0.0);
    frame->Draw("AXIS");
    UnityLine(0.0, frame->GetNbinsX(), 1.5 * yMax);
    TLegend leg(0.62, 0.88 - 0.05 * years.size(), 0.92, 0.88);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextFont(42);
    leg.SetTextSize(0.035);
    const int nBins = frame->GetNbinsX();
    for (size_t y = 0; y < ratios.size(); ++y) {
        TGraphErrors* g = new TGraphErrors(nBins);
        for (int b = 1; b <= nBins; ++b) {
            const double x = b - 0.5 + (y - 0.5 * (ratios.size() - 1)) * 0.18;
            const double v = ratios[y].value->GetBinContent(b);
            const double s = ratios[y].syst->GetBinError(b);
            TBox* box = FrameBox(x - 0.05, v - s, x + 0.05, v + s);
            box->SetFillColorAlpha(colors[y % 4], 0.20);
            box->SetLineColor(colors[y % 4]);
            box->Draw("same");
            g->SetPoint(b - 1, x, v);
            g->SetPointError(b - 1, 0.0, ratios[y].value->GetBinError(b));
        }
        g->SetLineColor(colors[y % 4]);
        g->SetMarkerColor(colors[y % 4]);
        g->SetMarkerStyle(markers[y % 4]);
        g->SetLineWidth(2);
        g->Draw("P SAME");
        leg.AddEntry(g, years[y], "lep");
    }
    leg.Draw();
    pad->RedrawAxis();
    DrawCmsHeader(&c, header);
    c.SaveAs(Form("output/%s.pdf", stem.Data()));
}

void Bmeson_Ratios(std::vector<TString> YEARS = {"PbPb23", "PbPb24", "PbPb25", "PbPb26"}, TString VAR = "Bpt",
                   TString ACCEFF = "inclusive")
{
    const AccEffInput accEff = GetAccEffInput(VAR, ACCEFF);
    const TString varTag = VAR + (VAR != "Bpt" && ACCEFF == "binned" ? "_binnedAccEff" : "");
    const TString header = YEARS.front() + TString(YEARS.back()).ReplaceAll("PbPb", "");   // PbPb2326, PbPb2324
    gStyle->SetOptStat(0);
    gSystem->mkdir("output/root_files", true);
    std::map<TString, std::vector<TreeYield>> perYear;
    std::map<TString, TreeYield> summed;
    for (const TString tree : {"ntKp", "ntphi", "ntKstar"}) {
        for (const TString& year : YEARS) perYear[tree].push_back(LoadTreeYield(tree, year, VAR, accEff));
        summed[tree] = SumYears(perYear[tree], tree);
    }

    for (const TString num : {"ntphi", "ntKstar"}) {
        const TString stem = Form("pbpb_%s_over_ntKp_%s", num.Data(), varTag.Data());
        Ratio sum = BuildRatio(summed[num], summed["ntKp"], num, "ntKp", stem, VAR);
        std::vector<Ratio> years;
        for (size_t y = 0; y < YEARS.size(); ++y) {
            years.push_back(BuildRatio(perYear[num][y], perYear["ntKp"][y], num, "ntKp", stem + "_" + YEARS[y], VAR));
        }
        SaveSummedRatio(sum, stem, header);
        SaveYearRatios(years, YEARS, stem + "_years", header);
        if (num == "ntphi" && VAR != "nChargedTracks") SaveRun2Comparison(sum, VAR, stem + "_comparison_RUN2", header);   // no Run 2 multiplicity result

        std::cout << "[Bmeson_Ratios] " << stem << " (production ratio, BR " << kBR.at(num) << " / " << kBR.at("ntKp") << ")" << std::endl;
        for (int b = 1; b <= sum.value->GetNbinsX(); ++b) {
            std::cout << Form("  [%g,%g):", sum.value->GetXaxis()->GetBinLowEdge(b), sum.value->GetXaxis()->GetBinUpEdge(b));
            for (size_t y = 0; y < YEARS.size(); ++y) {
                std::cout << Form("  %s %.3f +- %.3f +- %.3f", YEARS[y].Data(), years[y].value->GetBinContent(b),
                                  years[y].value->GetBinError(b), years[y].syst->GetBinError(b));
            }
            std::cout << Form("  | sum %.3f +- %.3f (stat) +- %.3f (syst: method %.1f%%, data-MC %.1f%%, fit %.1f%%)", sum.value->GetBinContent(b),
                              sum.value->GetBinError(b), sum.syst->GetBinError(b), sum.sourcePercent[0]->GetBinContent(b),
                              sum.sourcePercent[1]->GetBinContent(b), sum.sourcePercent[2]->GetBinContent(b))
                      << std::endl;
        }

        TFile out(Form("output/root_files/%s.root", stem.Data()), "RECREATE");
        sum.value->Write("hRatio");
        sum.syst->Write("hRatioSyst");
        for (size_t s = 0; s < kSources.size(); ++s) sum.sourcePercent[s]->Write(Form("h%sUncPercent", kSources[s].first.Data()));
        sum.sourcePercent[2]->Write("hFitModelUncPercent");
        for (size_t y = 0; y < YEARS.size(); ++y) {
            years[y].value->Write(Form("hRatio_%s", YEARS[y].Data()));
            years[y].syst->Write(Form("hRatioSyst_%s", YEARS[y].Data()));
            perYear[num][y].nominal->Write();
            perYear["ntKp"][y].nominal->Write();
        }
        summed[num].nominal->Write();
        summed["ntKp"].nominal->Write();
        TNamed("observable", Form("production ratio (Y_%s/BR_%s)/(Y_ntKp/BR_ntKp), 2D raw sPlot corrected yields", num.Data(), num.Data())).Write();
        TNamed("branchingFractions", Form("%s %g, ntKp %g", num.Data(), kBR.at(num), kBR.at("ntKp"))).Write();
        TNamed("statistical", "corrected-yield errors; years in quadrature; numerator and denominator independent").Write();
        TNamed("systematic", "Acc x Eff method and data-MC cases paired in the ratio, summed over years per case (fully correlated); fit model: leading per tree and year, numerator and denominator in quadrature, yield-weighted over years; sources in quadrature").Write();
        out.Close();
    }
}
