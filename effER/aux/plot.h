#pragma once

#include "TCanvas.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TPad.h"
#include "TString.h"
#include "TSystem.h"

#include "uti.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

inline void WriteEffVariationTable(
    const TString& stem,
    const std::vector<std::string>& columnNames,
    const std::vector<std::string>& rowLabels,
    const std::vector<std::vector<double>>& numbers)
{
    const TString texPath = stem + ".tex";
    std::ofstream file(texPath.Data());
    file << std::fixed << std::setprecision(2);
    file << "\\documentclass{article}\n"
         << "\\usepackage{geometry}\n"
         << "\\usepackage{booktabs}\n"
         << "\\geometry{a4paper, total={170mm,257mm}, left=20mm, top=20mm,}\n"
         << "\\begin{document}\n" << "\\begin{center}\n" << "\\small\n" << "\\begin{tabular}{c";
    for (std::size_t column = 1; column < columnNames.size(); ++column) {
        file << "|c";
    }
    file << "}\n\\toprule\n";
    for (std::size_t column = 0; column < columnNames.size(); ++column) {
        if (column != 0) file << " & ";
        file << columnNames[column];
    }
    file << " \\\\ \\midrule\n";
    for (std::size_t row = 0; row < rowLabels.size(); ++row) {
        file << rowLabels[row];
        for (std::size_t bin = 0; bin < numbers.size(); ++bin) {
            file << " & " << numbers[bin][row] << " \\%";
        }
        file << " \\\\\n";
    }
    file << "\\bottomrule\n" << "\\end{tabular}\n" << "\\end{center}\n" << "\\end{document}\n";
    file.close();

    const TString outputDir = gSystem->DirName(stem);
    gSystem->Exec(Form(
        "pdflatex -interaction=batchmode -halt-on-error "
        "-output-directory=%s %s > /dev/null 2>&1",
        outputDir.Data(), texPath.Data()));
    gSystem->Unlink(stem + ".aux");
    gSystem->Unlink(stem + ".log");
}

inline void SaveEffVariationSystematics(const std::vector<EffResult>& results,
                                        std::size_t nominalIndex,
                                        const TString& firstColumnTitle,
                                        const TString& leadingStem,
                                        const TString& comparisonStem,
                                        const TString& summaryStem,
                                        const TString& treename,
                                        const TString& system,
                                        const TString& var,
                                        const TString& caseDir,   // output/<TREE>/<YEAR> (centMultBinned/output/... binned)
                                        bool comparisonOnly = false,
                                        const TString& targetDir = "",
                                        bool drawRatioPanel = true,
                                        const TString& legendHeader = "",
                                        bool markNominal = true)   // " (nominal)" after the label of the reference case
{
    const TString outputDir = targetDir == "" ? caseDir + "/systematicFILES" : targetDir;
    const TString rootOutputDir = caseDir + "/ROOTs";
    gSystem->mkdir(outputDir, true);
    gSystem->mkdir(rootOutputDir, true);

    const EffResult& nominal = results[nominalIndex];
    TString axisTitle;
    if (var == "Bpt") axisTitle = "p_{T} [GeV]";
    if (var == "By") axisTitle = "|y|";
    if (var == "nChargedTracks") axisTitle = "N_{trk}";
    if (var == "CentBin") axisTitle = "Centrality (%)";
    const int markers[] = {21, 22, 20, 33, 34, 29};
    const int altStyles[] = {0, 1, 3, 4, 5};

    std::vector<int> styleIndices(results.size());
    std::vector<std::size_t> drawOrder;   // the order of the cases, in the plot and in the legend
    int altIndex = 0;
    for (std::size_t i = 0; i < results.size(); ++i) {
        drawOrder.push_back(i);
        styleIndices[i] = i == nominalIndex ? 2 : altStyles[(altIndex++) % 5];
    }
    // the colour of each case by its method, as in the validation: sPlot red, sideband-subtracted blue, all the MC (the
    // closure truth) orange, mass window green, 0D magenta, 1D cyan; a method already coloured (two sPlot cases) takes
    // the next free colour of the rest
    std::vector<int> caseColors(results.size());
    std::vector<int> usedColors;
    for (const std::size_t index : drawOrder) {
        const TString& suffix = results[index].method.suffix;
        int color = suffix.Contains("sideband") ? kBlue + 1 : suffix.Contains("sPlot") ? kRed + 1
                  : suffix.BeginsWith("2D_all") ? kOrange + 7 : suffix.Contains("mWindow") ? kGreen + 2
                  : suffix.BeginsWith("0D") ? kMagenta + 1 : suffix.BeginsWith("1D") ? kCyan + 2 : kBlack;
        for (const int other : {int(kBlack), kMagenta + 1, kCyan + 2, kGray + 2, kViolet + 1}) {
            if (std::find(usedColors.begin(), usedColors.end(), color) == usedColors.end()) break;
            color = other;
        }
        usedColors.push_back(color);
        caseColors[index] = color;
    }

    TH1D* hFrameTop = static_cast<TH1D*>(nominal.hAvg->Clone(Form("hFrameTop_%s", leadingStem.Data())));
    hFrameTop->SetDirectory(nullptr);
    hFrameTop->Reset("ICES");
    hFrameTop->SetTitle(Form(";%s;<#frac{1}{#alpha#times#varepsilon}>", axisTitle.Data()));
    hFrameTop->SetStats(0);
    double maxCorrection = 0.0, minCorrection = 1e30;
    for (const auto& result : results) {
        for (int bin = 1; bin <= result.hAvg->GetNbinsX(); ++bin) {
            maxCorrection = std::max(maxCorrection, result.hAvg->GetBinContent(bin) + result.hAvg->GetBinError(bin));
            if (result.hAvg->GetBinContent(bin) > 0.0) minCorrection = std::min(minCorrection, result.hAvg->GetBinContent(bin));
        }
    }
    // averages spanning more than a factor 10 (the steep low-pT Acc x Eff): log scale, every bin visible
    const bool logScale = maxCorrection > 10.0 * minCorrection;
    hFrameTop->SetMinimum(logScale ? 0.5 * minCorrection : 0.0);
    hFrameTop->SetMaximum(logScale ? 10.0 * maxCorrection : 1.5 * maxCorrection);   // room for the labels above the points
    // the x axis is drawn on the ratio panel when there is one, otherwise on the top panel itself
    hFrameTop->GetXaxis()->SetLabelSize(drawRatioPanel ? 0.0 : 0.038);
    hFrameTop->GetXaxis()->SetTitleSize(drawRatioPanel ? 0.0 : 0.040);
    hFrameTop->GetYaxis()->SetTitleOffset(1.55);
    hFrameTop->GetYaxis()->SetTitleSize(0.040);
    hFrameTop->GetYaxis()->SetLabelSize(0.038);

    TH1D* hFrameRatio = static_cast<TH1D*>(nominal.hAvg->Clone(Form("hFrameRatio_%s", leadingStem.Data())));
    hFrameRatio->SetDirectory(nullptr);
    hFrameRatio->Reset("ICES");
    hFrameRatio->SetTitle(Form(";%s;Ratio", axisTitle.Data()));
    hFrameRatio->SetStats(0);
    hFrameRatio->GetXaxis()->SetTitleSize(0.12);
    hFrameRatio->GetXaxis()->SetTitleOffset(1.05);
    hFrameRatio->GetXaxis()->SetLabelSize(0.10);
    hFrameRatio->GetYaxis()->SetTitleSize(0.10);
    hFrameRatio->GetYaxis()->SetTitleOffset(0.55);
    hFrameRatio->GetYaxis()->CenterTitle();
    hFrameRatio->GetYaxis()->SetLabelSize(0.09);
    hFrameRatio->GetYaxis()->SetNdivisions(505);

    std::vector<TH1D*> ratios;
    double spread = 0.0;
    for (const auto& result : results) {
        TH1D* ratio = static_cast<TH1D*>(result.hAvg->Clone(
            Form("hRatio_%s_%s", leadingStem.Data(), result.method.suffix.Data())));
        ratio->SetDirectory(nullptr);
        ratio->Divide(nominal.hAvg);
        for (int bin = 1; bin <= ratio->GetNbinsX(); ++bin) {
            ratio->SetBinError(bin, 0.0);
            const double extent = std::abs(ratio->GetBinContent(bin) - 1.0);
            spread = std::max(spread, extent);
        }
        ratios.push_back(ratio);
    }
    spread = std::max(0.15, 1.20 * spread);
    hFrameRatio->SetMinimum(1.0 - spread);
    hFrameRatio->SetMaximum(1.0 + spread);


    TCanvas* canvas = new TCanvas(Form("c_%s", leadingStem.Data()), "eff systematic comparison", 760, 720);
    TPad* topPad = new TPad("p1", "p1", 0., drawRatioPanel ? 0.30 : 0.0, 1., 1.);
    topPad->SetBorderMode(1);
    topPad->SetFrameBorderMode(0);
    topPad->SetBorderSize(2);
    topPad->SetBottomMargin(drawRatioPanel ? 0.015 : 0.10);
    topPad->SetLeftMargin(0.14);
    topPad->SetRightMargin(0.04);
    topPad->Draw();
    TPad* ratioPad = nullptr;
    if (drawRatioPanel) {
        ratioPad = new TPad("p2", "p2", 0., 0., 1., 0.30);
        ratioPad->SetTopMargin(0.0);
        ratioPad->SetBottomMargin(0.34);
        ratioPad->SetLeftMargin(0.14);
        ratioPad->SetRightMargin(0.04);
        ratioPad->SetBorderMode(0);
        ratioPad->SetBorderSize(2);
        ratioPad->SetFrameBorderMode(0);
        ratioPad->SetTicks(1, 1);
        ratioPad->Draw();
    }

    topPad->cd();
    topPad->SetLogy(logScale);
    hFrameTop->Draw("AXIS");
    // the box starts further left for long labels (~0.0095 of the pad width per character), so they stay in the frame
    std::size_t longestLabel = 0;
    for (const auto& result : results) longestLabel = std::max<std::size_t>(longestLabel, result.method.label.Length() + 10);
    TLegend* legend = new TLegend(std::min(0.62, 0.83 - 0.0095 * longestLabel), 0.66, 0.90, 0.88);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.040);
    if (legendHeader != "") legend->SetHeader(system + " " + legendHeader, "C");   // the system before the title
    for (const std::size_t index : drawOrder) {
        const int style = styleIndices[index];
        results[index].hAvg->SetLineColor(caseColors[index]);
        results[index].hAvg->SetMarkerColor(caseColors[index]);
        results[index].hAvg->SetMarkerStyle(markers[style]);
        results[index].hAvg->SetMarkerSize(1.0);
        results[index].hAvg->SetLineWidth(2);
        results[index].hAvg->Draw("E1 SAME");
        legend->AddEntry(results[index].hAvg, index == nominalIndex && markNominal ? results[index].method.label + " (nominal)" : results[index].method.label, "lep");
    }
    legend->Draw();

    TLatex label;
    label.SetNDC();
    label.SetTextFont(42);
    label.SetTextSize(0.052);
    label.SetTextAlign(13);   // the particle in the top-left corner; the system under it when the legend has no title
    label.DrawLatex(0.18, 0.88, FitParticleLabel(treename, true));
    label.SetTextSize(0.035);
    if (legendHeader == "") label.DrawLatex(0.18, 0.81, system);

    TLine* line = nullptr;
    if (drawRatioPanel) {
        ratioPad->cd();
        hFrameRatio->Draw("AXIS");
        line = new TLine(hFrameRatio->GetXaxis()->GetXmin(), 1.0, hFrameRatio->GetXaxis()->GetXmax(), 1.0);
        line->SetLineColor(caseColors[nominalIndex]);   // the reference line in the colour of the reference case
        line->SetLineStyle(1);
        line->SetLineWidth(2);
        line->Draw("same");
        for (const std::size_t index : drawOrder) {
            if (index == nominalIndex) continue;
            const int style = styleIndices[index];
            // points with the bin-width bars of the main panel; no vertical error (every case uses the same data and MC)
            TGraphErrors* ratioPoints = new TGraphErrors(ratios[index]);
            ratioPoints->SetLineColor(caseColors[index]);
            ratioPoints->SetMarkerColor(caseColors[index]);
            ratioPoints->SetMarkerStyle(markers[style]);
            ratioPoints->SetMarkerSize(0.9);
            ratioPoints->SetLineWidth(2);
            ratioPoints->Draw("P SAME");
        }
        hFrameRatio->Draw("AXIS SAME");
    }
    canvas->SaveAs(Form("%s/%s.pdf", outputDir.Data(), comparisonStem.Data()));

    if (!comparisonOnly) {
        TH1D* hLeading = static_cast<TH1D*>(nominal.hAvg->Clone(Form("hLeadingUncPercent_%s", leadingStem.Data())));
        hLeading->SetDirectory(nullptr);
        hLeading->Reset("ICES");
        hLeading->SetTitle(Form(";%s;Leading variation (%%)", axisTitle.Data()));

        std::vector<std::vector<double>> tableNumbers(nominal.hAvg->GetNbinsX());
        for (int bin = 1; bin <= nominal.hAvg->GetNbinsX(); ++bin) {
            const double nominalValue = nominal.hAvg->GetBinContent(bin);
            double leading = 0.0;
            for (std::size_t i = 0; i < results.size(); ++i) {
                const double deviation = std::abs(
                    (results[i].hAvg->GetBinContent(bin) - nominalValue) / nominalValue) * 100.0;
                if (i != nominalIndex) tableNumbers[bin - 1].push_back(deviation);
                leading = std::max(leading, deviation);
            }
            hLeading->SetBinContent(bin, leading);
        }

        std::vector<std::string> columnNames = {firstColumnTitle.Data()};
        std::vector<std::string> rowLabels;
        for (int bin = 1; bin <= nominal.hAvg->GetNbinsX(); ++bin) {
            const double low = nominal.hAvg->GetXaxis()->GetBinLowEdge(bin);
            const double high = nominal.hAvg->GetXaxis()->GetBinUpEdge(bin);
            TString columnLabel;
            if (var == "Bpt") columnLabel = Form("%g$\\leq p_T<$%g", low, high);
            if (var == "By") columnLabel = Form("%g$\\leq |y|<$%g", low, high);
            if (var == "nChargedTracks") {
                columnLabel = Form("%g$\\leq nTrks<$%g", low, high);
            }
            if (var == "CentBin") {
                columnLabel = Form("%g$\\leq Centrality<$%g", low, high);
            }
            columnNames.emplace_back(columnLabel.Data());
        }
        for (std::size_t i = 0; i < results.size(); ++i) {
            if (i != nominalIndex) rowLabels.push_back(results[i].method.label.Data());
        }
        WriteEffVariationTable(
            Form("%s/%s_table", rootOutputDir.Data(), summaryStem.Data()),
            columnNames, rowLabels, tableNumbers);

        TFile output(Form("%s/%s.root", rootOutputDir.Data(), leadingStem.Data()), "RECREATE");
        hLeading->Write("hLeadingUncPercent");
        for (const auto& result : results) {
            result.hAvg->Write();
            if (result.hYield) result.hYield->Write();
        }
        output.Close();
        delete hLeading;
    }

    for (TH1D* ratio : ratios) delete ratio;
    delete hFrameTop;
    delete hFrameRatio;
    delete line;
    delete legend;
    delete topPad;
    delete ratioPad;
    delete canvas;
}

// One page of the 1/(alpha x epsilon) projection of the sideband reading (accXeff_READ.C on DATA, Closure_methods.C on
// MC), appended to the multi-page PDF <pdf>: the signal region (black dashed), the sidebands (each candidate with the
// w_SB of its bin; DATA only, grey: the background), their difference (blue), the sPlot (red) and, in MC, every candidate
// (the truth, orange), the colours of the validation. Every distribution to unit area (the readings keep different
// candidates); the averages in the legend (averages = true) are those of every candidate.
struct ProjectionValues {
    std::vector<std::array<double, 2>> signal, sideband, sPlot, all;   // {1/(alpha x epsilon), weight}
};

inline void PrintProjectionPage(const ProjectionValues& v, const MassRegions& regions, const TString& title, const TString& pdf,
                                bool averages = true)
{
    auto average = [](const std::vector<std::array<double, 2>>& values) {
        std::array<double, 2> sums{};
        for (const auto& x : values) {
            sums[0] += x[1] * x[0];
            sums[1] += x[1];
        }
        return sums;
    };
    const std::array<double, 2> signal = average(v.signal), sideband = average(v.sideband), sPlot = average(v.sPlot),
                                all = average(v.all);
    const bool truth = !v.all.empty();
    // the full range of 1/(alpha x epsilon): the low-acceptance cells (central |y| at low pT, 1/(alpha x epsilon) of
    // hundreds) carry the largest weights in the averages
    double xMax = 0.0;
    for (const auto* values : {&v.signal, &v.sideband, &v.sPlot, &v.all}) {
        for (const auto& x : *values) xMax = std::max(xMax, x[0]);
    }
    xMax *= 1.05;
    const int nBins = 20;
    TH1D hAll("hProjectionAll", "", nBins, 0.0, xMax), hSignal("hProjectionSignal", "", nBins, 0.0, xMax);
    TH1D hSideband("hProjectionSideband", "", nBins, 0.0, xMax), hSPlot("hProjectionSPlot", "", nBins, 0.0, xMax);
    for (TH1D* h : {&hAll, &hSignal, &hSideband, &hSPlot}) {
        h->SetDirectory(nullptr);
        h->Sumw2();
    }
    for (const auto& x : v.all) hAll.Fill(x[0], x[1]);
    for (const auto& x : v.signal) hSignal.Fill(x[0], x[1]);
    for (const auto& x : v.sideband) hSideband.Fill(x[0], x[1]);
    for (const auto& x : v.sPlot) hSPlot.Fill(x[0], x[1]);
    TH1D hSubtracted(hSignal);
    hSubtracted.SetName("hProjectionSubtracted");
    hSubtracted.Add(&hSideband, -1.0);
    std::vector<TH1D*> drawn = {&hSignal, &hSPlot, &hSubtracted};
    drawn.push_back(truth ? &hAll : &hSideband);
    double maximum = 0.0, minimum = 0.0;
    for (TH1D* h : drawn) {
        h->Scale(1.0 / h->Integral(0, h->GetNbinsX() + 1));
        maximum = std::max(maximum, h->GetMaximum());
        minimum = std::min(minimum, h->GetMinimum());
    }
    hAll.SetLineColor(kOrange + 7);
    hAll.SetLineWidth(2);
    hAll.SetFillColorAlpha(kOrange + 7, 0.30);
    hSignal.SetLineColor(kBlack);
    hSignal.SetLineStyle(2);   // black, dashed and thick: visible on top of the all-MC line
    hSignal.SetLineWidth(3);
    hSideband.SetLineColor(kGray + 1);
    hSideband.SetFillColorAlpha(kGray + 1, 0.35);
    hSubtracted.SetLineColor(kBlue + 1);
    hSubtracted.SetMarkerColor(kBlue + 1);
    hSubtracted.SetMarkerStyle(20);
    hSPlot.SetLineColor(kRed + 1);
    hSPlot.SetMarkerColor(kRed + 1);
    hSPlot.SetMarkerStyle(24);
    TH1D frame("hProjectionFrame", ";1/(#alpha#times#varepsilon);Normalized entries", nBins, 0.0, xMax);
    frame.SetDirectory(nullptr);
    frame.SetMaximum(1.4 * maximum);
    frame.SetMinimum(1.2 * minimum);
    frame.GetYaxis()->SetTitleOffset(1.4);

    TCanvas canvas("cProjection", "", 700, 600);
    canvas.SetLeftMargin(0.14);
    frame.Draw("AXIS");
    if (truth) hAll.Draw("HIST SAME");
    else hSideband.Draw("HIST SAME");
    hSignal.Draw("HIST SAME");
    hSubtracted.Draw("E1 SAME");
    hSPlot.Draw("E1 SAME");
    frame.Draw("AXIS SAME");
    auto entry = [&](const TString& text, double sum, double weight) {
        return averages ? Form("%s, Avg. = %.3g", text.Data(), sum / weight) : text;
    };
    TLegend legend(0.40, 0.64, 0.89, 0.89);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(0.033);
    if (truth) legend.AddEntry(&hAll, entry("all MC (truth)", all[0], all[1]), "lf");
    legend.AddEntry(&hSignal, entry(Form("signal region (#pm%g#sigma_{eff})", regions.signalNSigma), signal[0], signal[1]), "l");
    if (!truth) {
        legend.AddEntry(&hSideband, entry(Form("sidebands (%s%g-%g#sigma_{eff})", regions.sidebands.size() == 2 ? "#pm" : "+",
                                               regions.sidebandInNSigma, regions.sidebandOutNSigma), sideband[0], sideband[1]), "f");
    }
    legend.AddEntry(&hSubtracted, entry("sideband sub", signal[0] - sideband[0], signal[1] - sideband[1]), "lep");
    legend.AddEntry(&hSPlot, entry("sPlot", sPlot[0], sPlot[1]), "lep");
    legend.Draw();
    TLatex label;
    label.SetNDC();
    label.SetTextSize(0.035);
    label.DrawLatex(0.15, 0.92, title);
    canvas.Print(pdf);
}
