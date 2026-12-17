#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <vector>

#include "TCanvas.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TBox.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TObjString.h"
#include "TParameter.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

// The cases and their mass windows, pT bins and Punzi settings, written from ML_selection/settings.py.
#include "ML_selection/methods/ML_common/ml_settings.h"
#include "../fitER/aux/uti.h"   // FitParticleLabel: the particle label of the fits

// Punzi optimization of the classifier threshold of one case ("<tree>/<year>": ntmix/PbPb2326_10pt_y24_5chi2P_Q015,
// ...) on the scored samples given by path, wherever they are (the framework's scored_samples/ or
// scored outside it): the DATA, the signal MC, and their pre-cut (the selection before the classifier).
// The trees, Punzi window and sidebands and pT bins are those of the case in ML_selection/settings.py (ml_settings.h); the
// score branch is Prediction, the MC weight MC_WEIGHT_BRANCH; the thresholds follow the adaptive grid (LEVELS, ZOOMS).
//
// The working point of a bin is the first threshold whose FOM reaches the statistical band of the maximum
// (FOM + sigma >= FOM_max - sigma_max; sigma: the weighted binomial uncertainty of the MC efficiency and the Poisson one of
// the sideband count): the loosest cut statistically compatible with the best one. Its selection is the one of the record.
//
// Outputs go to optimalCUT/<tree>/<year>/<tag>/ (tag: the classifier, e.g. xgb_set0plus, cwola_nn_set0):
//   punzi_scan_<bin>.pdf   FOM versus 1 - threshold (log axis, every scanned threshold) with its uncertainty, the band of
//                          the maximum and the working point
//   punzi_summary.tex      table of the optimal thresholds
//   punzi_summary.root     metadata/ (the input files, trees, pre-cut, score, weight, window, sidebands and grid)
//                          and the punziResults tree, one entry per bin with its full selection: the
//                          record the fits read (fitER/fit_inputs.sh, read_record)
//
// to run, from selectionER/:
//   root -l -b -q 'optimalCUT_X_punzi.C("ntmix/PbPb2326_10pt_y24_5chi2P_Q015", "<DATA file>", "<MC file>", "<pre-cut>", "xgb_set0plus")'

static const TString SCORE_BRANCH = "Prediction";

struct PunziBin {
    double low;
    double high;
    bool inclusive;
    TString cut;
    TString plotLabel;
    TString fileTag;
};

struct PunziResult {
    PunziBin bin;
    TString preCut;
    TString selection;        // with the working point
    double bestThreshold = 0.0;
    double bestRatio = -1.0;
    double bestRatioError = 0.0;
    double bestSignalEff = 0.0;
    double bestBkg = 0.0;
    double workingPoint = 0.0;
    double workingPointRatio = 0.0;
    double workingPointSignalEff = 0.0;
};

// The adaptive threshold grid, in units of FINE_STEP: 0.01 steps over 0.01-0.99, then 0.001 steps over 0.990-0.999 and
// 0.0001 steps over 0.9990-0.9999 while the maximum sits at the top of the previous level; the working-point candidates add
// the zoom below the last level reached (0.980-0.990 in 0.001 steps after two levels, 0.998-0.999 in 0.0001 after three).
static const double FINE_STEP = 0.0001;
static const int N_FINE = 10000;   // score bins of FINE_STEP over 0-1: every threshold is a bin edge
struct GridLevel {
    int first;
    int step;
    int points;
};
static const std::vector<GridLevel> LEVELS = {{100, 100, 99}, {9900, 10, 10}, {9990, 1, 10}};
static const std::vector<GridLevel> ZOOMS = {{9800, 10, 11}, {9980, 1, 11}};

// The inputs shared by every pT bin.
struct PunziInputs {
    TString system;
    MLSettings::Case settings;
    TString tag;
    TString dataPath;
    TString mcPath;
    TTree* data;
    TTree* mc;
    TString preCut;
    TString sidebandCut;
};

// Weighted count of the candidates passing `selection` with a score above every multiple k of FINE_STEP
// (k = 0 .. N_FINE), and their total over all scores (the efficiency denominator), from one pass over the tree.
struct ThresholdCounts {
    std::vector<double> above;
    double total;
};

ThresholdCounts countsAboveThresholds(TTree* tree, const TString& weight, const TString& selection)
{
    TH1D histogram("punziScoreHistogram", "", N_FINE, 0.0, 1.0);
    tree->Project("punziScoreHistogram", SCORE_BRANCH, Form("(%s) * (%s)", weight.Data(), selection.Data()));
    ThresholdCounts counts{std::vector<double>(N_FINE + 1), histogram.Integral(0, N_FINE + 1)};
    counts.above[N_FINE] = histogram.GetBinContent(N_FINE + 1);
    for (int k = N_FINE - 1; k >= 0; --k) counts.above[k] = counts.above[k + 1] + histogram.GetBinContent(k + 1);
    return counts;
}

struct ScanPoint {
    double threshold;
    double fom;
    double fomError;
    double eff;
    double bkg;
};

// The Punzi FOM on the adaptive grid with its statistical uncertainty (the weighted binomial one of the MC efficiency and
// the Poisson one of the sideband count, propagated through FOM = eff / S_min(B)), its maximum and the working point: the
// first threshold whose FOM reaches the statistical band of the maximum (FOM + sigma >= FOM_max - sigma_max), the loosest
// cut statistically compatible with the best one.
PunziResult optimizeBin(const PunziInputs& in, const PunziBin& bin, const TString& outDir, double a, double b)
{
    PunziResult result;
    result.bin = bin;
    result.preCut = Form("(%s) && (%s)", in.preCut.Data(), bin.cut.Data());

    const TString weight = MLSettings::MC_WEIGHT_BRANCH;
    const ThresholdCounts signal = countsAboveThresholds(in.mc, weight, result.preCut);
    const ThresholdCounts signalW2 = countsAboveThresholds(in.mc, weight + "*" + weight, result.preCut);
    const ThresholdCounts sideband = countsAboveThresholds(
        in.data, "1", Form("(%s) && (%s)", result.preCut.Data(), in.sidebandCut.Data()));
    const double sidebandToSignalWindow = in.settings.punziHalfWidth / in.settings.punziSidebandWidth * 2 / in.settings.punziSides.size();

    // the points of the thresholds k of a grid level with at least PUNZI_MIN_BACKGROUND sideband candidates
    auto scan = [&](const GridLevel& level, std::map<int, ScanPoint>& points) {
        for (int i = 0; i < level.points; ++i) {
            const int k = level.first + i * level.step;
            const double eff = signal.above[k] / signal.total;
            if (sideband.above[k] < MLSettings::PUNZI_MIN_BACKGROUND || !(eff > 0.0)) continue;
            const double effError = TMath::Sqrt(signalW2.above[k] * (1.0 - eff) * (1.0 - eff)
                                                + (signalW2.total - signalW2.above[k]) * eff * eff) / signal.total;
            const double bkg = sideband.above[k] * sidebandToSignalWindow;
            const double bkgError = TMath::Sqrt(sideband.above[k]) * sidebandToSignalWindow;
            const double sqrtB = TMath::Sqrt(bkg);
            const double root = TMath::Sqrt(b * b + 4.0 * a * sqrtB + 4.0 * bkg);
            const double sMin = b * b / 2.0 + a * sqrtB + b / 2.0 * root;
            const double dSMin = a / (2.0 * sqrtB) + b * (a / sqrtB + 2.0) / (2.0 * root);
            points[k] = {k * FINE_STEP, eff / sMin, std::hypot(effError / sMin, eff * dSMin * bkgError / (sMin * sMin)), eff, bkg};
        }
    };
    // the maximum on the main levels (ties: the smallest threshold), refined while it sits at the top of a level
    std::map<int, ScanPoint> main;
    int best = 0;
    size_t levels = 0;
    for (const GridLevel& level : LEVELS) {
        scan(level, main);
        ++levels;
        for (const auto& [k, point] : main) if (!main.count(best) || point.fom > main.at(best).fom) best = k;
        if (best != level.first + (level.points - 1) * level.step) break;
    }
    std::map<int, ScanPoint> candidates = main;
    if (levels > 1) scan(ZOOMS[levels - 2], candidates);
    const ScanPoint& max = main.at(best);
    const double bandLow = max.fom - max.fomError;
    const double bandHigh = max.fom + max.fomError;
    const ScanPoint* wp = nullptr;
    for (const auto& [k, point] : candidates) {
        if (point.fom + point.fomError >= bandLow) {
            wp = &point;
            break;
        }
    }
    result.bestThreshold = max.threshold;
    result.bestRatio = max.fom;
    result.bestRatioError = max.fomError;
    result.bestSignalEff = max.eff;
    result.bestBkg = max.bkg;
    result.workingPoint = wp->threshold;
    result.workingPointRatio = wp->fom;
    result.workingPointSignalEff = wp->eff;
    result.selection = Form("(%s) && (%s > %g)", result.preCut.Data(), SCORE_BRANCH.Data(), result.workingPoint);

    // every scanned threshold, at x = 1 - threshold on a log axis: each grid level (0.01 / 0.001 / 0.0001) one decade
    std::vector<double> thresholds, foms, fomErrors;
    for (const auto& [k, point] : candidates) {
        thresholds.push_back(1.0 - point.threshold);
        foms.push_back(point.fom);
        fomErrors.push_back(point.fomError);
    }

    // the points with their uncertainties (no line), the band of the maximum and the working point
    double yLow = bandLow, yHigh = bandHigh;
    for (size_t i = 0; i < foms.size(); ++i) {
        yLow = std::min(yLow, foms[i] - fomErrors[i]);
        yHigh = std::max(yHigh, foms[i] + fomErrors[i]);
    }
    const double yMin = std::max(0.0, yLow - 0.05 * (yHigh - yLow));
    const double yMax = yHigh + 0.60 * (yHigh - yLow);
    TCanvas c(Form("c_%s", bin.fileTag.Data()), "", 800, 600);
    c.SetLeftMargin(0.14);
    const double xMin = 0.5 * *std::min_element(thresholds.begin(), thresholds.end());
    c.SetLogx();
    TH1F* frame = c.DrawFrame(xMin, yMin, 1.0, yMax);
    frame->SetTitle(" ; 1 #minus ML score; Punzi FOM");
    TBox band(xMin, bandLow, 1.0, bandHigh);
    band.SetFillColorAlpha(kAzure - 9, 0.5);
    band.SetLineWidth(0);
    band.Draw();
    TGraphErrors graph(foms.size(), thresholds.data(), foms.data(), nullptr, fomErrors.data());
    graph.SetMarkerStyle(20);
    graph.SetMarkerSize(0.8);
    graph.SetMarkerColor(kAzure + 2);
    graph.SetLineColor(kAzure + 2);
    graph.Draw("P SAME");
    TLine wpLine(1.0 - result.workingPoint, yMin, 1.0 - result.workingPoint, yMax);
    wpLine.SetLineStyle(2);
    wpLine.SetLineWidth(2);
    wpLine.SetLineColor(kOrange + 1);
    wpLine.Draw();

    TLegend legend(0.55, 0.70, 0.84, 0.88);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(0.032);
    legend.AddEntry(&graph, "Punzi FOM", "pe");
    legend.AddEntry(&band, "Max FOM Stat. Unc.", "f");
    legend.AddEntry(&wpLine, "Working point", "l");
    legend.Draw();

    TLatex label;
    label.SetNDC();
    label.SetTextFont(42);
    label.SetTextSize(0.035);
    label.DrawLatex(0.16, 0.86, FitParticleLabel(in.settings.inputs.at("signal").tree) + " " + in.settings.year);
    label.DrawLatex(0.16, 0.81, bin.plotLabel);
    label.DrawLatex(0.16, 0.76, Form("Maximum %g", result.bestThreshold));
    label.DrawLatex(0.16, 0.71, Form("Working point %g", result.workingPoint));

    c.SaveAs(Form("%s/punzi_scan_%s.pdf", outDir.Data(), bin.fileTag.Data()));
    std::cout << Form("%s %s %s: maximum %g (FOM %.6f +- %.6f, signal eff. %.4f, bkg %.1f), working point %g "
                      "(FOM %.6f, signal eff. %.4f)",
                      in.system.Data(), in.tag.Data(), bin.plotLabel.Data(), result.bestThreshold, result.bestRatio,
                      result.bestRatioError, result.bestSignalEff, result.bestBkg, result.workingPoint,
                      result.workingPointRatio, result.workingPointSignalEff)
              << std::endl;

    return result;
}

void writeSummaryTable(const TString& outDir, const PunziInputs& in, const std::vector<PunziResult>& results)
{
    std::ofstream out(Form("%s/punzi_summary.tex", outDir.Data()));
    out << std::fixed << std::setprecision(5);
    out << "\\documentclass{article}\n";
    out << "\\usepackage{geometry}\n";
    out << "\\usepackage{booktabs}\n";
    out << "\\geometry{a4paper, total={170mm,257mm}, left=20mm, top=20mm}\n";
    out << "\\begin{document}\n";
    out << "\\begin{center}\n";
    out << "\\small\n";
    out << in.system << ", " << in.tag << "\\\\[4pt]\n";
    out << "\\begin{tabular}{c|c|c|c|c|c}\n";
    out << "\\toprule\n";
    out << "Bin ($p_{T}$ [GeV/c]) & Maximum & Punzi FOM & Working point & WP signal eff. & WP FOM \\\\ \\midrule\n";
    for (const auto& result : results) {
        out << Form("%.1f--%.1f%s", result.bin.low, result.bin.high, result.bin.inclusive ? " (incl.)" : "") << " & "
            << result.bestThreshold << " & "
            << result.bestRatio << " $\\pm$ " << result.bestRatioError << " & "
            << result.workingPoint << " & "
            << result.workingPointSignalEff << " & " << result.workingPointRatio << " \\\\\n";
    }
    out << "\\bottomrule\n";
    out << "\\end{tabular}\n";
    out << "\\end{center}\n";
    out << "\\end{document}\n";
}

void writeRootSummary(const TString& outDir, const PunziInputs& in,
                      const std::vector<PunziResult>& results, double a, double b)
{
    TFile output(Form("%s/punzi_summary.root", outDir.Data()), "RECREATE");

    TDirectory* meta = output.mkdir("metadata");
    auto put = [meta](const char* key, const TString& value) {
        TObjString text(value);
        meta->WriteTObject(&text, key);
    };
    put("sample", in.settings.tree + "/" + in.settings.year);
    put("tag", in.tag);
    put("data_file", in.dataPath);
    put("mc_file", in.mcPath);
    put("data_tree", in.data->GetName());
    put("mc_tree", in.mc->GetName());
    put("score_branch", SCORE_BRANCH);
    put("mc_weight", MLSettings::MC_WEIGHT_BRANCH);
    put("pre_cut", in.preCut);
    put("sideband_cut", in.sidebandCut);
    put("signal_window", Form("|Bmass - %.5f| < %.4f", in.settings.peak, in.settings.punziHalfWidth));
    put("threshold_grid", "adaptive: 0.01 steps over 0.01-0.99, 0.001 over 0.990-0.999 and 0.0001 over 0.9990-0.9999 while "
                          "the maximum sits at the top of the previous level; working-point candidates add the zoom "
                          "0.980-0.990 (0.001) or 0.998-0.999 (0.0001)");
    put("working_point", "the first threshold whose FOM + sigma reaches FOM_max - sigma_max (sigma: MC efficiency "
                         "binomial and sideband Poisson); selection uses it");
    TParameter<double> aParameter("a", a);
    TParameter<double> bParameter("b", b);
    meta->WriteTObject(&aParameter);
    meta->WriteTObject(&bParameter);

    output.cd();
    TTree summary("punziResults", "Per-bin Punzi cut-optimization results");

    TString binCut;
    TString preCut;
    TString selection;
    double ptLow = 0.0;
    double ptHigh = 0.0;
    Bool_t inclusive = false;
    double optimalThreshold = 0.0;
    double punziFOM = 0.0;
    double punziFOMError = 0.0;
    double signalEfficiency = 0.0;
    double backgroundEstimate = 0.0;
    double workingPoint = 0.0;
    double workingPointFOM = 0.0;
    double workingPointSignalEfficiency = 0.0;

    summary.Branch("binCut", &binCut);
    summary.Branch("preCut", &preCut);
    summary.Branch("selection", &selection);
    summary.Branch("ptLow", &ptLow);
    summary.Branch("ptHigh", &ptHigh);
    summary.Branch("inclusive", &inclusive);
    summary.Branch("optimalThreshold", &optimalThreshold);
    summary.Branch("punziFOM", &punziFOM);
    summary.Branch("punziFOMError", &punziFOMError);
    summary.Branch("signalEfficiency", &signalEfficiency);
    summary.Branch("backgroundEstimate", &backgroundEstimate);
    summary.Branch("workingPoint", &workingPoint);
    summary.Branch("workingPointFOM", &workingPointFOM);
    summary.Branch("workingPointSignalEfficiency", &workingPointSignalEfficiency);

    for (const auto& result : results) {
        binCut = result.bin.cut;
        preCut = result.preCut;
        selection = result.selection;
        ptLow = result.bin.low;
        ptHigh = result.bin.high;
        inclusive = result.bin.inclusive;
        optimalThreshold = result.bestThreshold;
        punziFOM = result.bestRatio;
        punziFOMError = result.bestRatioError;
        signalEfficiency = result.bestSignalEff;
        backgroundEstimate = result.bestBkg;
        workingPoint = result.workingPoint;
        workingPointFOM = result.workingPointRatio;
        workingPointSignalEfficiency = result.workingPointSignalEff;
        summary.Fill();
    }

    summary.Write();
    output.Close();
}

// a is the discovery Z-score; b is the power/exclusion Z-score (settings.py PUNZI_A and PUNZI_B:
// 5-sigma discovery with the approximate 2-sigma exclusion convention).
void optimalCUT_X_punzi(TString caseName, TString dataFile, TString mcFile, TString preCut, TString tag,
                        double a = MLSettings::PUNZI_A, double b = MLSettings::PUNZI_B)
{
    gStyle->SetOptStat(0);

    const TString macroDir = gSystem->DirName(__FILE__);

    PunziInputs in;
    in.settings = MLSettings::CASES.at(caseName);
    const MLSettings::Case &c = in.settings;
    in.system = c.tree + " " + c.year;
    in.tag = tag;
    in.dataPath = dataFile;
    in.mcPath = mcFile;
    in.preCut = preCut;
    TFile* fileData = TFile::Open(dataFile);
    TFile* fileMC = TFile::Open(mcFile);
    in.data = fileData->Get<TTree>(c.inputs.at("data").tree);
    in.mc = fileMC->Get<TTree>(c.inputs.at("signal").tree);
    std::cout << "Reading " << in.system << " data sample: " << in.dataPath << std::endl;
    std::cout << "Reading " << c.inputs.at("signal").label << " sample: " << in.mcPath << std::endl;

    const double mass = c.peak;
    const double start = c.punziSidebandStart;
    const double width = c.punziSidebandWidth;
    for (int side : c.punziSides)
        in.sidebandCut += Form("%s(Bmass > %.6f && Bmass < %.6f)", in.sidebandCut.IsNull() ? "" : " || ",
                               side < 0 ? mass - start - width : mass + start, side < 0 ? mass - start : mass + start + width);

    const std::vector<double>& ptBins = c.ptBins;
    std::vector<PunziBin> bins;
    const double pMin = ptBins.front();
    const double pMax = ptBins.back();
    TString inclusiveFileTag = Form("Bpt_%.1f_%.1f_inclusive", pMin, pMax);
    inclusiveFileTag.ReplaceAll(".", "p");
    bins.push_back({pMin, pMax, true,
                    Form("Bpt > %.8f && Bpt < %.8f", pMin, pMax),
                    Form("%.1f < p_{T} [GeV/c] < %.1f (incl.)", pMin, pMax),
                    inclusiveFileTag});

    for (size_t i = 0; i + 1 < ptBins.size(); ++i) {
        const double low = ptBins[i];
        const double high = ptBins[i + 1];
        const char* lowerCut = (i == 0) ? ">" : ">=";
        const char* lowerLabel = (i == 0) ? "<" : "#leq";
        TString fileTag = Form("Bpt_%.1f_%.1f", low, high);
        fileTag.ReplaceAll(".", "p");
        bins.push_back({low, high, false,
                Form("Bpt %s %.8f && Bpt < %.8f", lowerCut, low, high),
                Form("%.1f %s p_{T} [GeV/c] < %.1f", low, lowerLabel, high),
                fileTag});
    }

    const TString outDir = Form("%s/optimalCUT/%s/%s/%s", macroDir.Data(), c.tree.Data(), c.year.Data(), tag.Data());
    gSystem->mkdir(outDir, true);

    std::cout << Form("Using Punzi FOM = signal_eff / S_min(B), with a = %.1f and b = %.1f", a, b) << std::endl;
    std::cout << "Signal efficiency is weighted with " << MLSettings::MC_WEIGHT_BRANCH << std::endl;
    std::cout << "Scanning " << SCORE_BRANCH << " on the adaptive grid (0.01 / 0.001 / 0.0001)" << std::endl;
    std::cout << Form("Using peak mass = %.5f GeV, signal window = +-%.1f MeV, sidebands: %s",
                      mass, 1000 * c.punziHalfWidth, in.sidebandCut.Data()) << std::endl;
    std::cout << "Using pre-cut: " << in.preCut << std::endl;

    std::vector<PunziResult> results;
    for (const auto& bin : bins) {
        results.push_back(optimizeBin(in, bin, outDir, a, b));
    }
    writeSummaryTable(outDir, in, results);
    writeRootSummary(outDir, in, results, a, b);

    fileData->Close();
    fileMC->Close();
}
