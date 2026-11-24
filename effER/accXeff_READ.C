#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TNamed.h"
#include "TObjString.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "RooArgSet.h"
#include "RooDataSet.h"
#include "RooRealVar.h"
#include "RooWorkspace.h"
#include "TTree.h"
#include "TTreeFormula.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "aux/binned.h"

// One call reads one exact (dimension, efficiency-weight, reading-method, maps) case of one tree in one year, with the
// binned fit of VAR of the year (../fitER/ROOTfiles/<YEAR>/).
//   METHOD  sPlot     the signal sWeights of every analysis bin from the validation of the bin
//                     (../plotER/Validation/Compare_<YEAR>/<tree>/sPlot/, run_DataSIGNAL_VS_MC.sh first), not refitted
//           mWindow   <1/(Acc x Eff)> of every candidate of the signal region of the fit of the bin (+-2 sigma_eff,
//                     GetMassRegions; signal and background), times the fitted yield
//           sideband  <1/(Acc x Eff)> of the signal region minus w_SB times the one of the sidebands (GetMassRegions,
//                     fitER/aux/uti.h: the regions in units of the effective width of the fit of the bin, w_SB from its
//                     fitted background), times the fitted yield; the 1/(Acc x Eff) distributions of the regions and of
//                     the sPlot over the full range of VAR in ACCxEFF_plots/<stem>_projection.pdf
//   MAPS    inclusive  the map of accXeff_MAPS.C for every candidate (output/<TREE>/<YEAR>/)
//           binned     the map of the VAR bin of each candidate, accXeff_MAPS_binned.C (an event variable, CentBin or
//                      nChargedTracks; centMultBinned/output/<TREE>/<YEAR>/, file and case names with "_binned")
//           integrated the map of every event of the binned maps file (centMultBinned/output/, "_integrated")
// The error of <1/(Acc x Eff)>: the map uncertainty and the statistical one of the candidates averaged.
//
// root -l -b -q 'accXeff_READ.C("ntmix_PSI2S","PbPb23","Bpt","sPlot","2D","raw")'
// root -l -b -q 'accXeff_READ.C("ntmix_PSI2S","PbPb23","Bpt","sideband","2D","raw")'
// root -l -b -q 'accXeff_READ.C("ntKp","PbPb23","CentBin","sideband","2D","raw","binned")'
void accXeff_READ(TString treename = "ntmix_X3872", TString SYSTEM = "ppRef", TString VAR = "Bpt", TString METHOD = "sPlot",
                  TString DIMENSION = "2D", TString WEIGHT = "raw", TString MAPS = "inclusive")
{
    const bool varMaps = MAPS != "inclusive";
    const TString outputDir = Form("%s/%s/%s", varMaps ? "centMultBinned/output" : "output", treename.Data(), SYSTEM.Data());
    gSystem->mkdir(outputDir + "/ROOTs", true);
    gSystem->mkdir(outputDir + "/ACCxEFF_plots", true);
    gStyle->SetOptStat(0);

    const AccEffSetup setup = GetAccEffSetup(treename, SYSTEM);
    const TString axisTitle = FitVarLabel(VAR);

    const TString fitPath = Form("../fitER/ROOTfiles/%s/fitResults_%s_%s_%s.root", SYSTEM.Data(), treename.Data(),
                                 VAR.Data(), SYSTEM.Data());
    std::unique_ptr<TFile> fitFile(TFile::Open(fitPath, "READ"));
    TH1D* rawYield = fitFile->Get<TH1D>("hPt");
    RooWorkspace* workspace = fitFile->Get<RooWorkspace>("ws_nominal");
    RooDataSet* source = static_cast<RooDataSet*>(workspace->data("data"));
    const TString fitSelection = fitFile->Get<TObjString>("selectionCut")->GetString();
    const std::vector<double> bins = AnalysisBins(fitFile.get());
    const int nBins = static_cast<int>(bins.size()) - 1;

    const TString mapPath = varMaps ? Form("%s/ROOTs/%s_%s_%s_%smap_ACCxEFF_%s.root", outputDir.Data(), treename.Data(),
                                           SYSTEM.Data(), VAR.Data(), DIMENSION.Data(), WEIGHT.Data())
                                    : Form("%s/ROOTs/%s_%s_%smap_ACCxEFF_%s.root", outputDir.Data(), treename.Data(),
                                           SYSTEM.Data(), DIMENSION.Data(), WEIGHT.Data());
    std::unique_ptr<TFile> mapFile(TFile::Open(mapPath, "READ"));
    if (varMaps && AnalysisBins(mapFile.get()) != bins) {
        throw std::runtime_error("[accXeff_READ] the VAR bins of " + std::string(mapPath.Data()) + " are not those of "
                                 + std::string(fitPath.Data()) + ": rerun accXeff_MAPS_binned.C");
    }
    std::vector<TH1*> maps(nBins);
    for (int bin = 0; bin < nBins; ++bin) {
        maps[bin] = mapFile->Get<TH1>(std::map<TString, TString>{{"inclusive", "hACCxEFF"}, {"integrated", "hACCxEFF_all"},
                                                                 {"binned", Form("hACCxEFF_bin%d", bin + 1)}}.at(MAPS));
    }
    const TString mapSelection = mapFile->Get<TNamed>("selectionCut")->GetTitle();

    std::vector<double> inverseSum(nBins, 0.0);
    std::vector<double> signalWeightSum(nBins, 0.0);
    std::vector<double> eventVariance(nBins, 0.0);
    std::vector<std::map<int, double>> mapDerivatives(nBins);
    std::vector<double> statVariance(nBins, 0.0);   // the statistical variance of <1/(Acc x Eff)>

    // the map cell of a candidate of analysis bin <bin> (0..n-1), its 1/(Acc x Eff) and the map uncertainty of it; a
    // candidate in a cell without selected MC has no efficiency (1/0): stop, the map binning is too fine
    auto mapCell = [&](int bin, double pt, double absY) {
        TH1* map = maps[bin];
        const int mapBin = DIMENSION == "2D"
                               ? map->GetBin(map->GetXaxis()->FindFixBin(pt), map->GetYaxis()->FindFixBin(absY))
                               : map->GetXaxis()->FindFixBin(pt);
        const double efficiency = map->GetBinContent(mapBin);
        if (efficiency <= 0.0) {
            throw std::runtime_error(Form("[accXeff_READ] %s: a candidate at pT %.2f GeV, |y| %.2f falls in a map cell "
                                          "without selected MC (%s)", BinLabel(VAR, bins[bin], bins[bin + 1]).Data(),
                                          pt, absY, mapPath.Data()));
        }
        return std::make_tuple(mapBin, 1.0 / efficiency, map->GetBinError(mapBin) / (efficiency * efficiency));
    };
    // every candidate of analysis bin <tag> (AnalysisBinTag) with its signal sWeight: the sPlot the validation built from
    // the model of the bin (plotER/Validation/run_DataSIGNAL_VS_MC.sh), every candidate of the bin with its DATA branches
    auto forEachSPlotCandidate = [&](const TString& tag, const std::function<void(double pt, double absY, double weight)>& use) {
        const TString sPlotPath = Form("../plotER/Validation/Compare_%s/%s/sPlot/sPlot_%s_%s_%s.root", SYSTEM.Data(),
                                       treename.Data(), treename.Data(), SYSTEM.Data(), tag.Data());
        std::unique_ptr<TFile> sPlotFile(TFile::Open(sPlotPath, "READ"));
        TTree* sPlotData = sPlotFile->Get<TTree>("sPlotData");
        TTreeFormula pt("sPlotPt", "Bpt", sPlotData);
        TTreeFormula rapidity("sPlotY", "abs(By)", sPlotData);
        TTreeFormula signalWeight("sPlotSignalWeight", "sw_sig", sPlotData);
        for (Long64_t entry = 0; entry < sPlotData->GetEntries(); ++entry) {
            sPlotData->LoadTree(entry);
            for (TTreeFormula* f : {&pt, &rapidity, &signalWeight}) f->GetNdata();
            use(pt.EvalInstance(), rapidity.EvalInstance(), signalWeight.EvalInstance());
        }
        std::cout << "[accXeff_READ] sPlot " << sPlotPath << ", entries=" << sPlotData->GetEntries() << std::endl;
    };
    auto binTag = [&](int bin) { return AnalysisBinTag(VAR, bins[bin - 1], bins[bin]); };

    // the signal region and sidebands of every bin (mWindow: the signal region; sideband: both)
    std::vector<MassRegions> regions;
    for (int bin = 1; bin <= nBins; ++bin) regions.push_back(GetMassRegions(workspace, bin, treename));

    if (METHOD == "mWindow") {
        int selected = 0;
        for (int entry = 0; entry < source->numEntries(); ++entry) {
            const RooArgSet* row = source->get(entry);
            const int bin = AnalysisBin(bins, row->getRealValue(VAR.Data()));
            if (bin < 0 || !regions[bin].InSignal(row->getRealValue("Bmass"))) continue;
            const auto [mapBin, inverse, inverseError] = mapCell(bin, row->getRealValue("Bpt"), std::abs(row->getRealValue("By")));
            inverseSum[bin] += inverse;
            signalWeightSum[bin] += 1.0;
            statVariance[bin] += inverse * inverse;
            mapDerivatives[bin][mapBin] += inverseError;
            ++selected;
        }
        for (int bin = 0; bin < nBins; ++bin) {
            const double mean = inverseSum[bin] / signalWeightSum[bin];
            statVariance[bin] = (statVariance[bin] / signalWeightSum[bin] - mean * mean) / signalWeightSum[bin];
        }
        std::cout << "[accXeff_READ][mWindow] used " << selected << " candidates in the signal regions (+-" << kSignalNSigma
                  << " sigma_eff)" << std::endl;
    }

    if (METHOD == "sPlot") {
        for (int bin = 1; bin <= nBins; ++bin) {
            double weightSquareSum = 0.0, weightSquareInverseSum = 0.0;
            forEachSPlotCandidate(binTag(bin), [&](double pt, double absY, double weight) {
                const auto [mapBin, inverse, inverseError] = mapCell(bin - 1, pt, absY);
                inverseSum[bin - 1] += weight * inverse;
                signalWeightSum[bin - 1] += weight;
                eventVariance[bin - 1] += weight * weight * inverse * inverse;
                weightSquareInverseSum += weight * weight * inverse;
                weightSquareSum += weight * weight;
                mapDerivatives[bin - 1][mapBin] += weight * inverseError;
            });
            // sum_i w_i^2 (f_i - <f>)^2 / (sum_i w_i)^2
            const double mean = inverseSum[bin - 1] / signalWeightSum[bin - 1];
            statVariance[bin - 1] = (eventVariance[bin - 1] - 2.0 * mean * weightSquareInverseSum
                                     + mean * mean * weightSquareSum) / std::pow(signalWeightSum[bin - 1], 2);
            const double fittedYield = rawYield->GetBinContent(bin) * rawYield->GetXaxis()->GetBinWidth(bin);
            std::cout << "[accXeff_READ][sPlot] bin " << bin << ": binned-fit yield=" << fittedYield
                      << ", sum(sWeights)=" << signalWeightSum[bin - 1] << std::endl;
        }
    }

    const TString caseTag = DIMENSION + "_" + WEIGHT + "_" + METHOD + (varMaps ? "_" + MAPS : "");
    const TString stem = Form("%s_%s_%s_%s", treename.Data(), SYSTEM.Data(), VAR.Data(), caseTag.Data());

    if (METHOD == "sideband") {
        // per bin the sums over the signal region (n, sum f, sum f^2) and over the sidebands, and the 1/(alpha x epsilon)
        // values of both regions and of the sPlot for the projection of the bin
        std::vector<std::array<double, 3>> signalSums(nBins, {0.0, 0.0, 0.0}), sidebandSums(nBins, {0.0, 0.0, 0.0});
        std::vector<ProjectionValues> projections(nBins);
        for (int entry = 0; entry < source->numEntries(); ++entry) {
            const RooArgSet* row = source->get(entry);
            const int bin = AnalysisBin(bins, row->getRealValue(VAR.Data()));
            if (bin < 0) continue;
            const MassRegions& r = regions[bin];
            const double mass = row->getRealValue("Bmass");
            const bool inSignal = r.InSignal(mass);
            if (!inSignal && !r.InSideband(mass)) continue;
            const auto [mapBin, inverse, inverseError] = mapCell(bin, row->getRealValue("Bpt"), std::abs(row->getRealValue("By")));
            const double sign = inSignal ? 1.0 : -r.sidebandScale;
            inverseSum[bin] += sign * inverse;
            signalWeightSum[bin] += sign;
            mapDerivatives[bin][mapBin] += sign * inverseError;
            std::array<double, 3>& sums = inSignal ? signalSums[bin] : sidebandSums[bin];
            sums[0] += 1.0;
            sums[1] += inverse;
            sums[2] += inverse * inverse;
            (inSignal ? projections[bin].signal : projections[bin].sideband).push_back({inverse, inSignal ? 1.0 : r.sidebandScale});
        }
        for (int bin = 0; bin < nBins; ++bin) {
            // sum over the signal region of (f - <f>)^2 plus w_SB^2 times the one over the sidebands, over
            // (n_SR - w_SB n_SB)^2
            const MassRegions& r = regions[bin];
            const double mean = inverseSum[bin] / signalWeightSum[bin];
            const std::array<double, 3>& sr = signalSums[bin];
            const std::array<double, 3>& sb = sidebandSums[bin];
            const double w = r.sidebandScale;
            statVariance[bin] = (sr[2] - 2.0 * mean * sr[1] + mean * mean * sr[0]
                                 + w * w * (sb[2] - 2.0 * mean * sb[1] + mean * mean * sb[0])) / std::pow(signalWeightSum[bin], 2);
            std::cout << "[accXeff_READ][sideband] " << BinLabel(VAR, bins[bin], bins[bin + 1]) << ": mean=" << r.mean
                      << ", sigma_eff=" << r.sigma << ", signal region [" << r.signalLow << ", " << r.signalHigh
                      << "] n=" << sr[0] << ", sidebands";
            for (const auto& s : r.sidebands) std::cout << " [" << s.first << ", " << s.second << "]";
            std::cout << " n=" << sb[0] << ", w_SB=" << w << ", subtracted n=" << signalWeightSum[bin] << std::endl;
            forEachSPlotCandidate(binTag(bin + 1), [&](double pt, double absY, double weight) {
                projections[bin].sPlot.push_back({std::get<1>(mapCell(bin, pt, absY)), weight});
            });
        }

        // the projection: first the sum of the analysis bins (each with its own regions and sPlot), then every bin
        ProjectionValues sum;
        for (const ProjectionValues& p : projections) {
            sum.signal.insert(sum.signal.end(), p.signal.begin(), p.signal.end());
            sum.sideband.insert(sum.sideband.end(), p.sideband.begin(), p.sideband.end());
            sum.sPlot.insert(sum.sPlot.end(), p.sPlot.begin(), p.sPlot.end());
        }
        const TString particle = FitParticleLabel(treename) + " " + SYSTEM;
        const TString mapsText = varMaps ? ", " + MAPS + " maps" : "";
        const TString projectionPath = Form("%s/ACCxEFF_plots/%s_projection.pdf", outputDir.Data(), stem.Data());
        TCanvas opener("cProjectionPDF", "", 700, 600);
        opener.Print(projectionPath + "[");
        PrintProjectionPage(sum, regions.front(), particle + ", sum of the " + BinsName(VAR) + " bins" + mapsText, projectionPath,
                            false);
        for (int bin = 0; bin < nBins; ++bin) {
            PrintProjectionPage(projections[bin], regions[bin], particle + ", " + BinLabel(VAR, bins[bin], bins[bin + 1]) + mapsText,
                                projectionPath);
        }
        opener.Print(projectionPath + "]");
    }

    TH1D average(Form("hAvg_Inv_EffxAcc_%s", caseTag.Data()), Form(";%s;<1/(#alpha#times#varepsilon)>", axisTitle.Data()), nBins,
                 bins.data());
    TH1D corrected(Form("hYieldCorr_%s", caseTag.Data()), Form(";%s;Corrected yield", axisTitle.Data()), nBins,
                   bins.data());
    average.SetDirectory(nullptr);
    corrected.SetDirectory(nullptr);
    average.SetStats(0);
    corrected.SetStats(0);
    for (int bin = 0; bin < nBins; ++bin) {
        double mapVariance = 0.0;
        for (const auto& derivative : mapDerivatives[bin]) mapVariance += derivative.second * derivative.second;
        const double meanInverse = inverseSum[bin] / signalWeightSum[bin];
        const double meanInverseError = std::sqrt(mapVariance / std::pow(signalWeightSum[bin], 2) + statVariance[bin]);
        const double width = bins[bin + 1] - bins[bin];
        const double fittedYield = rawYield->GetBinContent(bin + 1) * width;
        const double fittedYieldError = rawYield->GetBinError(bin + 1) * width;
        double correctedYield = fittedYield * meanInverse;
        double correctedYieldError = std::hypot(fittedYieldError * meanInverse, fittedYield * meanInverseError);
        if (METHOD == "sPlot") {
            correctedYield = inverseSum[bin];
            correctedYieldError = std::sqrt(eventVariance[bin] + mapVariance);
        }
        average.SetBinContent(bin + 1, meanInverse);
        average.SetBinError(bin + 1, meanInverseError);
        corrected.SetBinContent(bin + 1, correctedYield);
        corrected.SetBinError(bin + 1, correctedYieldError);
        std::cout << "[accXeff_READ][" << caseTag << "] " << BinLabel(VAR, bins[bin], bins[bin + 1])
                  << ": signal weight=" << signalWeightSum[bin] << ", <1/(Acc*Eff)>=" << meanInverse
                  << ", corrected=" << correctedYield << std::endl;
    }

    TFile output(Form("%s/ROOTs/%s_CorrectedYields.root", outputDir.Data(), stem.Data()), "RECREATE");
    average.Write();
    corrected.Write();
    average.Write("hAvg_Inv_EffxAcc");
    corrected.Write("hYieldCorr");
    rawYield->Write("hYieldRaw");
    TNamed("method", METHOD.Data()).Write();
    TNamed("system", SYSTEM.Data()).Write();
    TNamed("analysisVariable", VAR.Data()).Write();
    TNamed("mapDimension", DIMENSION.Data()).Write();
    TNamed("mapCase", WEIGHT.Data()).Write();
    TNamed("mapBinning", std::map<TString, TString>{{"inclusive", "the map of every candidate (accXeff_MAPS.C)"},
                                                     {"binned", "the map of the VAR bin of each candidate"},
                                                     {"integrated", "the integrated map of the binned maps file"}}.at(MAPS).Data()).Write();
    TNamed("mapFile", mapPath.Data()).Write();
    TNamed("fitFile", fitPath.Data()).Write();
    TNamed("appliedWeightParticle", setup.particleTag.Data()).Write();
    TNamed("appliedWeightVariable", WEIGHT == "raw" ? "none" : WEIGHT.Data()).Write();
    TNamed("selectionCut", fitSelection.Data()).Write();
    TNamed("mapSelectionCut", mapSelection.Data()).Write();
    TNamed("massWindow", std::map<TString, TString>{
        {"sPlot", "full fitted mass range (validation sPlot of each bin)"},
        {"mWindow", Form("signal region of the fit of each bin, mean +- %g sigma_eff (GetMassRegions)", kSignalNSigma)},
        {"sideband", Form("signal region mean +- 2 sigma_eff, sidebands 4-8 sigma_eff%s, w_SB from the fitted "
                          "background (GetMassRegions)", treename == "ntKp" ? " above the peak" : "")}}.at(METHOD).Data()).Write();
    TNamed("correctedYieldEstimator", std::map<TString, TString>{
        {"sPlot", "sum(signal sWeight/(AccxEff))"},
        {"mWindow", "binned fitted signal yield times mass-window average inverse AccxEff"},
        {"sideband", "binned fitted signal yield times sideband-subtracted signal-region average inverse AccxEff"}
    }.at(METHOD).Data()).Write();
    output.Close();

    TCanvas canvas(Form("c_%s", stem.Data()), "", 700, 600);
    canvas.SetLeftMargin(0.15);
    average.SetMinimum(0.0);
    average.SetMaximum(1.25 * average.GetMaximum());
    average.GetYaxis()->SetTitleOffset(1.6);
    average.SetLineColor(kBlack);
    average.SetMarkerColor(kBlack);
    average.SetMarkerStyle(20);
    average.Draw("E1");
    TLatex label;
    label.SetNDC();
    label.SetTextSize(0.045);
    label.SetTextAlign(31);
    label.DrawLatex(0.88, 0.86, FitParticleLabel(treename));
    label.SetTextSize(0.035);
    if (varMaps) label.DrawLatex(0.88, 0.80, SYSTEM + (MAPS == "binned" ? ", per-bin maps" : ", integrated map"));
    canvas.SaveAs(Form("%s/ACCxEFF_plots/%s_AvgInvEffxAcc.pdf", outputDir.Data(), stem.Data()));
}
