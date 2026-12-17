#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TIterator.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TNamed.h"
#include "TObjString.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "RooAbsPdf.h"
#include "RooArgList.h"
#include "RooArgSet.h"
#include "RooDataSet.h"
#include "RooRealVar.h"
#include "RooWorkspace.h"
#include "RooStats/SPlot.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <vector>

#include "aux/binned.h"

// MC closure of the readings of accXeff_READ.C: the selected, generator-matched MC of each analysis bin of the binned fit
// of VAR (mcFitResults, the MC weight of the fit) read with the raw maps (MAPS "inclusive": accXeff_MAPS.C, output/;
// "binned": the map of each VAR bin, accXeff_MAPS_binned.C, centMultBinned/output/) in every way of the data:
//   0D, 1D, 2D        all the selected MC (0D: the reference, one MC-averaged efficiency per bin, the cheapest
//                     correction and exact on the signal-only MC; the other readings must not deviate from it)
//   2D mWindow        the signal region of the DATA fit of each bin (GetMassRegions, fitER/aux/uti.h)
//   2D sPlot          the saved MC model and sPlot
//   2D sideband sub   the signal region minus w_SB x sidebands, the regions and w_SB of the DATA fit of each bin
//                     (GetMassRegions, fitER/aux/uti.h): the MC sidebands hold only the signal tails, so the case tests
//                     the signal region and the subtraction of the tails
// Outputs in <outputs>/<TREE>/<YEAR>/: closure/closure_<TREE>_<YEAR>_<VAR>.pdf (<1/(Acc x Eff)> and the corrected signal
// of every case in every bin), closure/projection_<TREE>_<YEAR>_<VAR>.pdf (the 1/(Acc x Eff) distributions over the full
// range of VAR: all MC, signal region, w_SB x sidebands, their difference, sPlot), ROOTs/closure_<TREE>_<YEAR>_<VAR>.root.
// The closure never opens DATA (the DATA fit model only gives the regions).
//
// root -l -b -q 'Closure_methods.C("ntmix_PSI2S","ppRef","Bpt")'
// root -l -b -q 'Closure_methods.C("ntKp","PbPb23","CentBin","binned")'
void Closure_methods(TString treename = "ntmix_X3872", TString SYSTEM = "ppRef", TString VAR = "Bpt", TString MAPS = "inclusive", bool strict = false)
{
    const bool varMaps = MAPS == "binned";
    const TString outputDir = Form("%s/%s/%s", varMaps ? "centMultBinned/output" : "output", treename.Data(), SYSTEM.Data());
    const TString closureDir = outputDir + "/closure";
    const TString rootDir = outputDir + "/ROOTs";
    gSystem->mkdir(closureDir, true);
    gSystem->mkdir(rootDir, true);
    gStyle->SetOptStat(0);
    const TString axisTitle = FitVarLabel(VAR);

    auto mapFile = [&](const TString& dimension) {
        const TString varTag = varMaps ? "_" + VAR : "";
        return std::unique_ptr<TFile>(TFile::Open(Form("%s/%s_%s%s_%smap_ACCxEFF_raw.root", rootDir.Data(), treename.Data(),
                                                       SYSTEM.Data(), varTag.Data(), dimension.Data()), "READ"));
    };
    std::unique_ptr<TFile> map0DFile = mapFile("0D"), map1DFile = mapFile("1D"), map2DFile = mapFile("2D");

    const TString mcFitPath = Form("../fitER/ROOTfiles/%s/mcFitResults_%s_%s_%s.root", SYSTEM.Data(), treename.Data(),
                                   VAR.Data(), SYSTEM.Data());
    std::unique_ptr<TFile> mcFitFile(TFile::Open(mcFitPath, "READ"));
    RooWorkspace* mcWorkspace = mcFitFile->Get<RooWorkspace>("ws_mc");
    const TString mcPath = mcFitFile->Get<TObjString>("inputMC")->GetString();
    const TString recoSelection = mcFitFile->Get<TObjString>("selectionCut")->GetString();
    const std::vector<double> bins = AnalysisBins(mcFitFile.get());
    const int nBins = static_cast<int>(bins.size()) - 1;
    // the signal region, sidebands and w_SB of every bin: those of the DATA fit
    std::unique_ptr<TFile> dataFitFile(TFile::Open(Form("../fitER/ROOTfiles/%s/fitResults_%s_%s_%s.root", SYSTEM.Data(),
                                                        treename.Data(), VAR.Data(), SYSTEM.Data()), "READ"));
    RooWorkspace* dataWorkspace = dataFitFile->Get<RooWorkspace>("ws_nominal");

    struct Case {
        TString suffix, label;
        TH1D *average, *corrected;
        double inverse = 0.0, weight = 0.0, eventVariance = 0.0;
        std::map<int, double> derivatives;
    };
    auto newCase = [&](const TString& suffix, const TString& label, const TString& name) {
        Case c{suffix, label,
               new TH1D("hClosure" + name + "Average", Form(";%s;<1/(#alpha#times#varepsilon)>", axisTitle.Data()), nBins, bins.data()),
               new TH1D("hClosure" + name + "Corrected", Form(";%s;Corrected signal", axisTitle.Data()), nBins, bins.data())};
        c.average->SetDirectory(nullptr);
        c.corrected->SetDirectory(nullptr);
        return c;
    };
    std::vector<Case> cases;
    std::vector<TString> caseNames = {"All0D", "All1D", "All2D", "Window2D", "SPlot2D", "Sideband2D"};
    cases.push_back(newCase("0D_all", "0D", caseNames[0]));
    cases.push_back(newCase("1D_all", "1D", caseNames[1]));
    cases.push_back(newCase("2D_all", "2D", caseNames[2]));
    cases.push_back(newCase("2D_mWindow", Form("2D mWindow (#pm%g#sigma_{eff})", kSignalNSigma), caseNames[3]));
    cases.push_back(newCase("2D_sPlot", "2D sPlot", caseNames[4]));
    cases.push_back(newCase("2D_sideband", "2D sideband sub", caseNames[5]));
    enum { k0D, k1D, k2D, kWindow, kSPlot, kSideband };

    TH1D selectedSignal("hClosureSelectedSignalWeight", Form(";%s;Selected MC weight", axisTitle.Data()), nBins, bins.data());
    TH1D fittedSignal("hClosureFittedSignal", Form(";%s;Fitted MC signal", axisTitle.Data()), nBins, bins.data());
    TH1D signalSWeight("hClosureSignalSWeight", Form(";%s;Sum of MC weight#times signal sWeight", axisTitle.Data()),
                       nBins, bins.data());
    TH1D generatedSignal("hClosureGenerated", Form(";%s;Generated (map denominator)", axisTitle.Data()), nBins, bins.data());
    for (TH1D* h : {&selectedSignal, &fittedSignal, &signalSWeight, &generatedSignal}) h->SetDirectory(nullptr);

    auto add = [](Case& c, TH1* map, int mapBin, double weight) {
        const double efficiency = map->GetBinContent(mapBin);
        const double inverse = 1.0 / efficiency;
        c.inverse += weight * inverse;
        c.weight += weight;
        c.eventVariance += weight * weight * inverse * inverse;
        c.derivatives[mapBin] += weight * map->GetBinError(mapBin) / (efficiency * efficiency);
    };
    auto bin2D = [](TH2D* map, const RooArgSet* row) {
        return map->GetBin(map->GetXaxis()->FindFixBin(row->getRealValue("Bpt")),
                           map->GetYaxis()->FindFixBin(std::abs(row->getRealValue("By"))));
    };

    // the selected MC of bin <bin> of a binned MC fit (workspace ws_mc): every candidate {pT, |y|, mass, MC weight, MC
    // weight x signal sWeight}, the sWeights from the saved MC model (frozen shape, floated signal yield), and the fit
    struct McCandidate {
        double pt, absY, mass, weight, signalWeight;
    };
    struct McBin {
        std::vector<McCandidate> candidates;
        double yield, yieldError;
    };
    auto readMcBin = [strict](RooWorkspace* ws, int bin) {
        RooDataSet* selectedMC = static_cast<RooDataSet*>(ws->data(Form("mc%d", bin)));
        ws->loadSnapshot(Form("mcFitPars_bin%d", bin));
        McBin m;
        // the MC weights before the sPlot (it rewrites the weights of the dataset)
        for (int entry = 0; entry < selectedMC->numEntries(); ++entry) {
            const RooArgSet* row = selectedMC->get(entry);
            m.candidates.push_back({row->getRealValue("Bpt"), std::abs(row->getRealValue("By")), row->getRealValue("Bmass"),
                                    selectedMC->weight(), 0.0});
        }
        RooAbsPdf* model = ws->pdf(Form("modelMC%d_", bin));
        RooRealVar* signalYield = ws->var(Form("nsigMC%d_", bin));
        std::unique_ptr<RooArgSet> parameters(model->getParameters(*selectedMC));
        std::unique_ptr<TIterator> iterator(parameters->createIterator());
        while (TObject* object = iterator->Next()) static_cast<RooRealVar*>(object)->setConstant(true);
        signalYield->setRange(0.0, 2.0 * selectedMC->sumEntries());
        signalYield->setConstant(false);
        RooArgList yields(*signalYield);
        if (strict) {
            auto fit = model->fitTo(*selectedMC, RooFit::Extended(true), RooFit::Save(true), RooFit::PrintLevel(-1));
            checkFit(fit, "MC closure", bin);
        }
        RooStats::SPlot sPlot(Form("closureSPlot_bin%d", bin), "", *selectedMC, model, yields);
        const TString signalWeightName = Form("%s_sw", signalYield->GetName());
        m.yield = signalYield->getVal();
        m.yieldError = signalYield->getError();
        for (int entry = 0; entry < selectedMC->numEntries(); ++entry) {
            const RooArgSet* row = selectedMC->get(entry);
            if (strict && (!row->find(signalWeightName.Data()) || !std::isfinite(row->getRealValue(signalWeightName))))
                throw std::runtime_error("Invalid MC signal weight");
            m.candidates[entry].signalWeight = selectedMC->weight() * row->getRealValue(signalWeightName);
        }
        return m;
    };
    // the projection of a set of candidates with the 2D map of each and the regions of the DATA fit
    auto project = [](const std::vector<std::pair<const McCandidate*, TH2D*>>& candidates, const MassRegions& regions) {
        ProjectionValues v;
        for (const auto& [c, map] : candidates) {
            const double inverse = 1.0 / map->GetBinContent(map->GetBin(map->GetXaxis()->FindFixBin(c->pt),
                                                                         map->GetYaxis()->FindFixBin(c->absY)));
            v.all.push_back({inverse, c->weight});
            v.sPlot.push_back({inverse, c->signalWeight});
            if (regions.InSignal(c->mass)) v.signal.push_back({inverse, c->weight});
            else if (regions.InSideband(c->mass)) v.sideband.push_back({inverse, regions.sidebandScale * c->weight});
        }
        return v;
    };

    std::vector<McBin> mcBins;
    std::vector<MassRegions> binRegions;
    std::vector<TH2D*> binMaps;
    for (int bin = 1; bin <= nBins; ++bin) {
        const TString mapName = varMaps ? Form("hACCxEFF_bin%d", bin) : "hACCxEFF";
        TH1D* map0D = map0DFile->Get<TH1D>(mapName);
        TH1D* map1D = map1DFile->Get<TH1D>(mapName);
        TH2D* map2D = map2DFile->Get<TH2D>(mapName);
        binMaps.push_back(map2D);
        if (varMaps) {
            TH2D* denominator = map2DFile->Get<TH2D>(Form("hDen_ACC_bin%d", bin));
            double generatedError = 0.0;
            generatedSignal.SetBinContent(bin, denominator->IntegralAndError(1, denominator->GetNbinsX(), 1,
                                                                             denominator->GetNbinsY(), generatedError));
            generatedSignal.SetBinError(bin, generatedError);
        }
        for (Case& c : cases) {
            c.inverse = c.weight = c.eventVariance = 0.0;
            c.derivatives.clear();
        }
        binRegions.push_back(GetMassRegions(dataWorkspace, bin, treename));
        const MassRegions& regions = binRegions.back();
        mcBins.push_back(readMcBin(mcWorkspace, bin));
        const McBin& mc = mcBins.back();

        double selectedWeight = 0.0, selectedWeightVariance = 0.0, signalWeight = 0.0, sidebandWeight = 0.0;
        for (const McCandidate& c : mc.candidates) {
            const double w = c.weight;
            selectedWeight += w;
            selectedWeightVariance += w * w;
            add(cases[k0D], map0D, map0D->GetXaxis()->FindFixBin(c.pt), w);
            add(cases[k1D], map1D, map1D->GetXaxis()->FindFixBin(c.pt), w);
            const int mapBin = map2D->GetBin(map2D->GetXaxis()->FindFixBin(c.pt), map2D->GetYaxis()->FindFixBin(c.absY));
            add(cases[k2D], map2D, mapBin, w);
            add(cases[kSPlot], map2D, mapBin, c.signalWeight);
            if (regions.InSignal(c.mass)) {
                add(cases[kWindow], map2D, mapBin, w);
                add(cases[kSideband], map2D, mapBin, w);
                signalWeight += w;
            } else if (regions.InSideband(c.mass)) {
                add(cases[kSideband], map2D, mapBin, -regions.sidebandScale * w);
                sidebandWeight += w;
            }
        }

        for (std::size_t k = 0; k < cases.size(); ++k) {
            Case& c = cases[k];
            double mapVariance = 0.0;
            for (const auto& derivative : c.derivatives) mapVariance += derivative.second * derivative.second;
            const double mean = c.inverse / c.weight;
            const double meanError = std::sqrt(mapVariance) / std::abs(c.weight);
            c.average->SetBinContent(bin, mean);
            c.average->SetBinError(bin, meanError);
            if (k == kWindow || k == kSideband) {   // the region average times all the selected MC, as on DATA
                c.corrected->SetBinContent(bin, selectedWeight * mean);
                c.corrected->SetBinError(bin, std::hypot(std::sqrt(selectedWeightVariance) * mean, selectedWeight * meanError));
            } else {
                c.corrected->SetBinContent(bin, c.inverse);
                c.corrected->SetBinError(bin, std::sqrt(c.eventVariance + mapVariance));
            }
        }
        selectedSignal.SetBinContent(bin, selectedWeight);
        selectedSignal.SetBinError(bin, std::sqrt(selectedWeightVariance));
        fittedSignal.SetBinContent(bin, mc.yield);
        fittedSignal.SetBinError(bin, mc.yieldError);
        signalSWeight.SetBinContent(bin, cases[kSPlot].weight);

        const double reference = cases[k0D].corrected->GetBinContent(bin);
        std::cout << "[Closure_methods] " << BinLabel(VAR, bins[bin - 1], bins[bin])
                  << ": selected MC=" << mc.candidates.size() << ", sum(w)=" << selectedWeight
                  << " | over 0D: 2D " << cases[k2D].corrected->GetBinContent(bin) / reference
                  << ", 1D " << cases[k1D].corrected->GetBinContent(bin) / reference
                  << ", 2D window " << cases[kWindow].corrected->GetBinContent(bin) / reference
                  << ", 2D sPlot " << cases[kSPlot].corrected->GetBinContent(bin) / reference
                  << ", 2D sideband " << cases[kSideband].corrected->GetBinContent(bin) / reference
                  << " (signal region " << signalWeight << ", sidebands " << sidebandWeight << ", w_SB "
                  << regions.sidebandScale << ")" << std::endl;
    }

    std::vector<EffResult> results;
    for (Case& c : cases) results.push_back({{c.suffix, c.label}, c.average, c.corrected});
    const TString comparisonStem = Form("closure_%s_%s_%s", treename.Data(), SYSTEM.Data(), VAR.Data());
    SaveEffVariationSystematics(results, k0D, "Closure", comparisonStem, comparisonStem, comparisonStem + "_summary",
                                treename, SYSTEM, VAR, outputDir, true, closureDir, true, "MC closure test of:", false);

    // the projection: first the sum of the analysis bins (each with its own regions and map), then every bin
    std::vector<ProjectionValues> projections;
    ProjectionValues sum;
    for (int bin = 0; bin < nBins; ++bin) {
        std::vector<std::pair<const McCandidate*, TH2D*>> candidates;
        for (const McCandidate& c : mcBins[bin].candidates) candidates.push_back({&c, binMaps[bin]});
        projections.push_back(project(candidates, binRegions[bin]));
        const ProjectionValues& p = projections.back();
        for (auto [to, from] : {std::make_pair(&sum.all, &p.all), std::make_pair(&sum.signal, &p.signal),
                                std::make_pair(&sum.sideband, &p.sideband), std::make_pair(&sum.sPlot, &p.sPlot)}) {
            to->insert(to->end(), from->begin(), from->end());
        }
    }
    const TString particle = "MC closure: " + FitParticleLabel(treename) + " " + SYSTEM;
    const TString mapsText = varMaps ? ", per-bin maps" : "";
    const TString projectionPath = Form("%s/projection_%s_%s_%s.pdf", closureDir.Data(), treename.Data(), SYSTEM.Data(), VAR.Data());
    TCanvas opener("cClosureProjectionPDF", "", 700, 600);
    opener.Print(projectionPath + "[");
    PrintProjectionPage(sum, binRegions.front(), particle + ", sum of the " + BinsName(VAR) + " bins" + mapsText, projectionPath,
                        false);
    for (int bin = 0; bin < nBins; ++bin) {
        PrintProjectionPage(projections[bin], binRegions[bin], particle + ", " + BinLabel(VAR, bins[bin], bins[bin + 1]) + mapsText,
                            projectionPath);
    }
    opener.Print(projectionPath + "]");

    TFile output(Form("%s/%s.root", rootDir.Data(), comparisonStem.Data()), "RECREATE");
    for (std::size_t k = 0; k < cases.size(); ++k) {
        cases[k].average->Write();
        cases[k].corrected->Write();
        if (k == k0D) continue;
        TH1D ratio(*cases[k].corrected);
        ratio.SetName("hClosure" + caseNames[k] + "ToAll0D");
        ratio.Divide(cases[k0D].corrected);
        ratio.Write();
    }
    selectedSignal.Write();
    fittedSignal.Write();
    signalSWeight.Write();
    if (varMaps) generatedSignal.Write();
    TNamed("closureDefinition", "MC only: selected generator-matched signal candidates of each analysis bin").Write();
    TNamed("genMatchingDefinition", "implicit in the signal MC trees; no additional matching cut").Write();
    TNamed("analysisVariable", VAR.Data()).Write();
    TNamed("selectionCut", recoSelection.Data()).Write();
    TNamed("inputMC", mcPath.Data()).Write();
    TNamed("mcFitFile", mcFitPath.Data()).Write();
    TNamed("weightDefinition", "the MC weight of the fit (mcWeight) in every case; no validation-variable reweight").Write();
    TNamed("mapCase", varMaps ? "raw; the maps of each VAR bin" : "raw").Write();
    TNamed("massWindow", "the signal region of the DATA fit of each bin (GetMassRegions)").Write();
    TNamed("sidebandRegions", "signal region mean +- 2 sigma_eff, sidebands 4-8 sigma_eff (B+ above the peak), w_SB: "
                              "those of the DATA fit of each bin (GetMassRegions)").Write();
    TNamed("sPlotShapeFit", "fitER MC-only model and saved MC snapshot; frozen shape and floated signal yield").Write();
    output.Close();
}
