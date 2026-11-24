#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TNamed.h"
#include "TObjString.h"
#include "TROOT.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"
#include "TTreeFormula.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

#include "aux/binned.h"

// The maps of accXeff_MAPS.C in every bin of an event variable VAR (CentBin or nChargedTracks), and integrated over
// every event (no VAR restriction: 0-100% in PbPb): one call writes one exact (dimension, efficiency-weight) case of one
// tree in one year, for VAR, into centMultBinned/output/<TREE>/<YEAR>/ (centMultBinned/README.md). They are read by
// accXeff_READ.C with MAPS = "binned" (the map of the VAR bin of each candidate) or "integrated".
// The binned fit of VAR of the year (../fitER/ROOTfiles/<YEAR>/fitResults_<TREE>_<VAR>_<YEAR>.root) provides the input
// MC, the reconstructed selection, the MC weight (mcWeight; its event weights from flatER/weights/) and the VAR bins. A
// generated B takes VAR of its event (ntEvent, GenEventRows); the generated and accepted counts use pThatreweight times
// the event weight of mcWeight (EventWeight), the selected ones mcWeight (times the validation weight of WEIGHT, the
// selected numerator only, as the main chain).
// The pT and |y| bins are the binned ones of the case (GetAccEffSetup: binnedPtBins, binnedYBins), coarser than the main
// map, with the pT bins of the Punzi record of the case on edges.
//
// root -l -b -q 'accXeff_MAPS_binned.C("ntKp","PbPb23","CentBin","2D","raw")'
// root -l -b -q 'accXeff_MAPS_binned.C("ntmix_X3872","ppRef","nChargedTracks","2D","Prediction")'
void accXeff_MAPS_binned(TString treename = "ntKp", TString SYSTEM = "PbPb23", TString VAR = "CentBin",
                         TString DIMENSION = "2D", TString WEIGHT = "raw")
{
    const AccEffSetup setup = GetAccEffSetup(treename, SYSTEM);
    const TString particleLabel = FitParticleLabel(treename);
    const std::vector<double>& ptBins = setup.map.binnedPtBins;
    const std::vector<double>& yBins = setup.map.binnedYBins;
    const double ptMin = ptBins.front();
    const double ptMax = ptBins.back();

    const TString outputDir = Form("centMultBinned/output/%s/%s", treename.Data(), SYSTEM.Data());
    gSystem->mkdir(outputDir + "/2Dmaps", true);
    gSystem->mkdir(outputDir + "/ROOTs", true);
    gStyle->SetOptStat(0);
    gROOT->ForceStyle();

    const TString fitPath = Form("../fitER/ROOTfiles/%s/fitResults_%s_%s_%s.root",
                                 SYSTEM.Data(), treename.Data(), VAR.Data(), SYSTEM.Data());
    std::unique_ptr<TFile> fitFile(TFile::Open(fitPath, "READ"));
    const TString mcPath = fitFile->Get<TObjString>("inputMC")->GetString();
    const TString recoSelection = fitFile->Get<TObjString>("selectionCut")->GetString();
    const TString mcWeight = fitFile->Get<TObjString>("mcWeight")->GetString();
    const std::vector<double> bins = AnalysisBins(fitFile.get());
    const int nBins = static_cast<int>(bins.size()) - 1;
    const int nSets = nBins + 1;   // the VAR bins, then the integrated map: every event, also outside the VAR bins

    std::unique_ptr<TFile> input(TFile::Open(mcPath, "READ"));
    TTree* recoTree = input->Get<TTree>(treename);
    const TString genPath = setup.generatorMC;
    std::unique_ptr<TFile> genInput(TFile::Open(genPath, "READ"));
    TTree* genTree = genInput->Get<TTree>("ntGen");
    TTree* eventTree = genInput->Get<TTree>("ntEvent");
    const EventWeight eventWeight = LoadEventWeight(mcWeight, treename, SYSTEM);
    const std::vector<Long64_t> genEvent = GenEventRows(genTree, eventTree);
    const std::vector<double> eventVar = EventValues(eventTree, VAR);
    const std::vector<double> eventWeightVar =
        eventWeight.variable != "" ? EventValues(eventTree, eventWeight.variable) : std::vector<double>();

    TString weightPath = "none";
    TString recoWeightExpression = "none";
    std::unique_ptr<TFile> weightFile;
    TH1D* validationWeight = nullptr;
    if (WEIGHT != "raw") {
        weightPath = Form("../plotER/Validation/WEIGHTS/%s_%s_%s_weight.root",
                          setup.dataTree.Data(), SYSTEM.Data(), setup.particleTag.Data());
        weightFile.reset(TFile::Open(weightPath, "READ"));
        validationWeight = weightFile->Get<TH1D>(Form("hWeight_%s", WEIGHT.Data()));
        recoWeightExpression = weightFile->Get<TNamed>(Form("weightExpression_%s", WEIGHT.Data()))->GetTitle();
    }

    const TString muonAcceptance = "(((Gmu1pt >= 3.5 && abs(Gmu1eta) < 1.2) || "
        "(Gmu1pt >= 5.47 - 1.89*abs(Gmu1eta) && abs(Gmu1eta) >= 1.2 && abs(Gmu1eta) < 2.1) || "
        "(Gmu1pt >= 1.5 && abs(Gmu1eta) >= 2.1 && abs(Gmu1eta) < 2.4)) && "
        "((Gmu2pt >= 3.5 && abs(Gmu2eta) < 1.2) || "
        "(Gmu2pt >= 5.47 - 1.89*abs(Gmu2eta) && abs(Gmu2eta) >= 1.2 && abs(Gmu2eta) < 2.1) || "
        "(Gmu2pt >= 1.5 && abs(Gmu2eta) >= 2.1 && abs(Gmu2eta) < 2.4)))";
    const TString trackAcceptance = setup.nTracks == 1
        ? Form("(Gtk1pt > %g && abs(Gtk1eta) < 2.4)", setup.trackPtMin)
        : Form("(Gtk1pt > %g && abs(Gtk1eta) < 2.4 && Gtk2pt > %g && abs(Gtk2eta) < 2.4)",
               setup.trackPtMin, setup.trackPtMin);
    const TString genCut = Form("(Gpt > %g && Gpt < %g && abs(Gy) < %g)", ptMin, ptMax, setup.map.absYMax);
    const TString accCut = "(" + genCut + " && " + muonAcceptance + " && " + trackAcceptance + ")";

    // the histograms of every set: index 0..nBins-1 the VAR bins, nBins the integrated map (no VAR restriction)
    const TString integratedLabel = VAR == "CentBin" ? TString("0-100%") : "all " + VAR;
    auto setTag = [&](int s) { return s < nBins ? TString(Form("bin%d", s + 1)) : TString("all"); };
    auto setLabel = [&](int s) { return s < nBins ? BinLabel(VAR, bins[s], bins[s + 1]) : integratedLabel; };
    auto setFileTag = [&](int s) { return s < nBins ? TString(Form("%s_%g_%g", VAR.Data(), bins[s], bins[s + 1])) : VAR + "_all"; };
    auto book = [&](const TString& name, const TString& title) -> TH1* {
        TH1* h = nullptr;
        const std::vector<double> onePtBin = {ptMin, ptMax};
        if (DIMENSION == "0D") h = new TH1D(name, title, 1, onePtBin.data());
        if (DIMENSION == "1D") h = new TH1D(name, title, ptBins.size() - 1, ptBins.data());
        if (DIMENSION == "2D") h = new TH2D(name, title, ptBins.size() - 1, ptBins.data(), yBins.size() - 1, yBins.data());
        h->SetDirectory(nullptr);
        h->Sumw2();
        return h;
    };
    const TString axes = DIMENSION == "2D" ? ";p_{T} [GeV];|y|" : ";p_{T} [GeV]";
    std::vector<TH1*> hDenAcc(nSets), hNumAcc(nSets), hNumEff(nSets);
    for (int s = 0; s < nSets; ++s) {
        hDenAcc[s] = book("hDen_ACC_" + setTag(s), axes + ";Generated");
        hNumAcc[s] = book("hNum_ACC_" + setTag(s), axes + ";Accepted");
        hNumEff[s] = book("hNum_EFF_" + setTag(s), axes + ";Selected");
    }
    auto fill = [&](TH1* h, double pt, double absY, double w) {
        if (DIMENSION == "2D") static_cast<TH2D*>(h)->Fill(pt, absY, w);
        else h->Fill(pt, w);
    };

    TTreeFormula genCutFormula("mapGenCut", genCut, genTree);
    TTreeFormula accCutFormula("mapAccCut", accCut, genTree);
    TTreeFormula genPtFormula("mapGenPt", "Gpt", genTree);
    TTreeFormula genYFormula("mapGenY", "Gy", genTree);
    TTreeFormula genWeightFormula("mapGenWeight", "pThatreweight", genTree);
    std::vector<Long64_t> generated(nSets, 0), accepted(nSets, 0), selected(nSets, 0);
    for (Long64_t entry = 0; entry < genTree->GetEntries(); ++entry) {
        genTree->GetEntry(entry);
        genCutFormula.GetNdata();
        if (genCutFormula.EvalInstance() == 0.0) continue;
        const Long64_t event = genEvent[entry];
        const int varBin = AnalysisBin(bins, eventVar[event]);   // -1 outside the VAR bins: the integrated map only
        genPtFormula.GetNdata();
        genYFormula.GetNdata();
        genWeightFormula.GetNdata();
        const double pt = genPtFormula.EvalInstance();
        const double absY = std::abs(genYFormula.EvalInstance());
        const double weight = genWeightFormula.EvalInstance()
            * (eventWeight.variable != "" ? eventWeight(eventWeightVar[event]) : 1.0);
        accCutFormula.GetNdata();
        const bool isAccepted = accCutFormula.EvalInstance() != 0.0;
        for (const int s : {varBin, nBins}) {
            if (s < 0) continue;
            fill(hDenAcc[s], pt, absY, weight);
            ++generated[s];
            if (!isAccepted) continue;
            fill(hNumAcc[s], pt, absY, weight);
            ++accepted[s];
        }
    }

    // the selected MC in memory, with the MC weight of the fit as the branch mcWeight: pThatreweight times the same event
    // weight as the generated counts (flatER/EventWeight.h)
    gROOT->cd();
    recoTree = recoTree->CopyTree(recoSelection);
    AddMCWeightBranch(recoTree, mcWeight, treename, SYSTEM);
    TTreeFormula recoPtFormula("mapRecoPt", "Bpt", recoTree);
    TTreeFormula recoYFormula("mapRecoY", "By", recoTree);
    TTreeFormula recoVarFormula("mapRecoVar", VAR, recoTree);
    TTreeFormula recoMCWeightFormula("mapRecoMCWeight", "mcWeight", recoTree);
    std::unique_ptr<TTreeFormula> variableWeightFormula;
    if (validationWeight) variableWeightFormula.reset(new TTreeFormula("mapVariableWeight", recoWeightExpression, recoTree));
    for (Long64_t entry = 0; entry < recoTree->GetEntries(); ++entry) {
        recoTree->LoadTree(entry);
        recoVarFormula.GetNdata();
        const int varBin = AnalysisBin(bins, recoVarFormula.EvalInstance());   // -1: the integrated map only
        recoPtFormula.GetNdata();
        recoYFormula.GetNdata();
        recoMCWeightFormula.GetNdata();
        const double recoPt = recoPtFormula.EvalInstance();
        const double recoAbsY = std::abs(recoYFormula.EvalInstance());
        if (recoAbsY >= setup.map.absYMax) continue;
        double weight = recoMCWeightFormula.EvalInstance();
        if (variableWeightFormula) {
            variableWeightFormula->GetNdata();
            const int weightBin = validationWeight->GetXaxis()->FindFixBin(variableWeightFormula->EvalInstance());
            if (weightBin >= 1 && weightBin <= validationWeight->GetNbinsX()) {
                weight *= validationWeight->GetBinContent(weightBin);
            }
        }
        for (const int s : {varBin, nBins}) {
            if (s < 0) continue;
            fill(hNumEff[s], recoPt, recoAbsY, weight);
            ++selected[s];
        }
    }

    const TString stem = Form("%s_%s_%s", treename.Data(), SYSTEM.Data(), VAR.Data());
    TFile acceptanceOutput(Form("%s/ROOTs/%s_%smap_ACC.root", outputDir.Data(), stem.Data(), DIMENSION.Data()), "RECREATE");
    TFile output(Form("%s/ROOTs/%s_%smap_ACCxEFF_%s.root", outputDir.Data(), stem.Data(), DIMENSION.Data(), WEIGHT.Data()),
                 "RECREATE");
    std::vector<TH1*> hAccEff(nSets);
    for (int s = 0; s < nSets; ++s) {
        TH1* hAcc = static_cast<TH1*>(hNumAcc[s]->Clone("hACC_" + setTag(s)));
        TH1* hEff = static_cast<TH1*>(hNumEff[s]->Clone("hEFF_" + setTag(s)));
        hAccEff[s] = static_cast<TH1*>(hNumEff[s]->Clone("hACCxEFF_" + setTag(s)));
        for (TH1* h : {hAcc, hEff, hAccEff[s]}) h->SetDirectory(nullptr);
        hAcc->Divide(hNumAcc[s], hDenAcc[s], 1.0, 1.0, "B");
        hEff->Divide(hNumEff[s], hNumAcc[s]);
        hAccEff[s]->Divide(hNumEff[s], hDenAcc[s]);
        const TString binLabel = setLabel(s);
        hAcc->SetTitle("Acceptance, " + binLabel + axes);
        hEff->SetTitle("Efficiency, " + binLabel + axes);
        hAccEff[s]->SetTitle(Form("%s acceptance #times efficiency, %s", particleLabel.Data(), binLabel.Data()) + axes);
        hAcc->GetZaxis()->SetTitle(DIMENSION == "2D" ? "Acceptance" : "");
        hEff->GetZaxis()->SetTitle(DIMENSION == "2D" ? "Efficiency" : "");
        hAccEff[s]->GetZaxis()->SetTitle(DIMENSION == "2D" ? "#alpha#times#varepsilon" : "");
        if (DIMENSION != "2D") {
            hAcc->GetYaxis()->SetTitle("Acceptance");
            hEff->GetYaxis()->SetTitle("Efficiency");
            hAccEff[s]->GetYaxis()->SetTitle("#alpha#times#varepsilon");
        }

        if (DIMENSION == "2D") {
            const TString tag = setFileTag(s);
            for (const auto& [h, name] : std::vector<std::pair<TH1*, TString>>{
                     {hAcc, "ACC"}, {hEff, "EFF_" + WEIGHT}, {hAccEff[s], "ACCxEFF_" + WEIGHT}}) {
                TCanvas canvas("c_" + name, "", 900, 700);
                canvas.SetRightMargin(0.15);
                static_cast<TH2D*>(h)->SetMinimum(0.0);
                static_cast<TH2D*>(h)->SetMaximum(std::max(1.0, 1.05 * h->GetMaximum()));
                static_cast<TH2D*>(h)->SetContour(50);
                h->Draw("COLZ");
                canvas.SaveAs(Form("%s/2Dmaps/%s_%s_%s_%s.pdf", outputDir.Data(), treename.Data(), SYSTEM.Data(),
                                   tag.Data(), name.Data()));
            }
        }

        acceptanceOutput.cd();
        hAcc->Write();
        hDenAcc[s]->Write();
        hNumAcc[s]->Write();
        output.cd();
        hAccEff[s]->Write();
        hAcc->Write();
        hEff->Write();
        hDenAcc[s]->Write();
        hNumAcc[s]->Write();
        hNumEff[s]->Write();
    }
    // the dependence on VAR at fixed (pT, |y|): the map of every bin over the integrated one
    if (DIMENSION == "2D") {
        for (int s = 0; s < nBins; ++s) {
            TH2D* ratio = static_cast<TH2D*>(hAccEff[s]->Clone(Form("hACCxEFF_%s_over_all", setTag(s).Data())));
            ratio->SetDirectory(nullptr);
            ratio->Divide(hAccEff[nBins]);
            ratio->SetTitle(Form("#alpha#times#varepsilon(%s) / #alpha#times#varepsilon(%s)", setLabel(s).Data(), integratedLabel.Data()) + axes);
            TCanvas canvas("c_ratio", "", 900, 700);
            canvas.SetRightMargin(0.15);
            ratio->GetZaxis()->SetTitle("Ratio to the integrated map");
            ratio->SetMinimum(0.0);   // every cell painted (ROOT leaves the cells below the minimum white)
            ratio->SetMaximum(2.0);
            ratio->SetContour(50);
            ratio->SetMarkerSize(std::min(1.6, 12.0 / ratio->GetNbinsX()));   // the cell text, smaller for many pT columns
            gStyle->SetPaintTextFormat(".2f");
            ratio->Draw("COLZ TEXT");
            canvas.SaveAs(Form("%s/2Dmaps/%s_%s_%s_ACCxEFF_%s_over_integrated.pdf", outputDir.Data(), treename.Data(),
                               SYSTEM.Data(), setFileTag(s).Data(), WEIGHT.Data()));
            output.cd();
            ratio->Write();
            delete ratio;
        }
    }

    TH1D varBins("analysisVarBins", Form(";%s;", VAR.Data()), nBins, bins.data());
    for (TFile* f : {&acceptanceOutput, &output}) {
        f->cd();
        varBins.Write();
        TNamed("analysisVariable", VAR.Data()).Write();
        TNamed("mapDimension", DIMENSION.Data()).Write();
        TNamed("mapSets", "bin1..binN: the VAR bins (analysisVarBins); all: every event, no VAR restriction (the main-chain map)").Write();
        TNamed("mapPtBins", "the binned pT bins of the case (GetAccEffSetup binnedPtBins)").Write();
        TNamed("mapYBins", "the binned |y| bins of the case (GetAccEffSetup binnedYBins)").Write();
        TNamed("system", SYSTEM.Data()).Write();
        TNamed("inputMC", mcPath.Data()).Write();
        TNamed("generatorInputMC", genPath.Data()).Write();
        TNamed("generatorEventLink", "ntGen row -> ntEvent row: event order, pthat and pThats (GenEventRows)").Write();
        TNamed("generatorCut", genCut.Data()).Write();
        TNamed("acceptanceCut", accCut.Data()).Write();
        TNamed("generatedWeight", eventWeight.variable == ""
            ? "pThatreweight" : Form("pThatreweight x w(%s) of %s", eventWeight.variable.Data(), EventWeightsFile(treename, SYSTEM).Data())).Write();
    }
    output.cd();
    TNamed("mapCase", WEIGHT.Data()).Write();
    TNamed("selectionCut", recoSelection.Data()).Write();
    TNamed("selectedWeight", mcWeight.Data()).Write();
    TNamed("fitMetadataFile", fitPath.Data()).Write();
    TNamed("appliedWeightParticle", setup.particleTag.Data()).Write();
    TNamed("appliedWeightVariable", WEIGHT == "raw" ? "none" : WEIGHT.Data()).Write();
    TNamed("recoWeightExpression", recoWeightExpression.Data()).Write();
    TNamed("validationWeightScope", WEIGHT == "raw" ? "none" : "selected reconstructed numerator only").Write();
    TNamed("validationWeightFile", weightPath.Data()).Write();
    if (validationWeight) validationWeight->Write("hAppliedWeight");
    output.Close();
    acceptanceOutput.Close();

    std::cout << "[accXeff_MAPS] " << treename << " " << SYSTEM << " " << VAR << " " << DIMENSION << " " << WEIGHT
              << ": selected weight " << mcWeight << ", generated weight "
              << (eventWeight.variable == "" ? TString("pThatreweight") : "pThatreweight x w(" + eventWeight.variable + ")")
              << std::endl;
    for (int s = 0; s < nSets; ++s) {
        int emptyCells = 0;   // generated in the map range but nothing selected: no efficiency there
        for (int cell = 0; cell < hNumEff[s]->GetNcells(); ++cell) {
            if (hDenAcc[s]->GetBinContent(cell) > 0 && hNumEff[s]->GetBinContent(cell) <= 0 && !hNumEff[s]->IsBinOverflow(cell)
                && !hNumEff[s]->IsBinUnderflow(cell)) ++emptyCells;
        }
        std::cout << "[accXeff_MAPS]   " << setLabel(s) << ": generated=" << generated[s]
                  << ", accepted=" << accepted[s] << ", selected=" << selected[s]
                  << ", map cells without selected MC=" << emptyCells << std::endl;
    }
}
