#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TBox.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeFormula.h>
#include <TParameter.h>
#include <TNamed.h>
#include <TObjString.h>
#include <TLatex.h>

#include <RooRealVar.h>
#include <RooArgSet.h>
#include <RooArgList.h>
#include <RooDataSet.h>
#include <RooFormulaVar.h>
#include <RooWorkspace.h>
#include <RooAbsPdf.h>
#include <RooFitResult.h>
#include <RooPlot.h>
#include <RooStats/SPlot.h>

#include <iostream>
#include <vector>
#include <cmath>
#include <memory>
#include <algorithm>
#include <stdexcept>

#include "aux.h"
#include "../../fitER/aux/uti.h"
#include "../../flatER/EventWeight.h"

using namespace RooFit;

struct ValidationHist {
    VarCfgSignal var;
    TString tag;
    TString baseVar;
    TH1D* backgroundSideband;
    TH1D* backgroundSplot;
    TH1D* sideband;
    TH1D* splot;
    TH1D* mc;
    TH1D* nonPromptMC;
};

static double sumMCWeights(TTree* tree, const TString& cut, const TString& weight)
{
    TTreeFormula cutFormula("sumCutFormula", cut.Data(), tree);
    TTreeFormula pThatFormula("sumPThatFormula", weight, tree);
    double sumWeights = 0.;
    Int_t currentTree = -1;
    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
        tree->LoadTree(i);
        tree->GetEntry(i);
        if (tree->GetTreeNumber() != currentTree) {
            currentTree = tree->GetTreeNumber();
            cutFormula.UpdateFormulaLeaves();
            pThatFormula.UpdateFormulaLeaves();
        }
        cutFormula.GetNdata();
        pThatFormula.GetNdata();
        if (cutFormula.EvalInstance() == 0.0) continue;
        sumWeights += pThatFormula.EvalInstance();
    }
    return sumWeights;
}

static void fillMCHistFromTree(TTree* tree, TH1D* hist, const TString& expr, const TString& cut, const TString& weight,
                               const ReweightInput* reweightInput)
{
    TTreeFormula exprFormula("exprFormula", expr.Data(), tree);
    TTreeFormula cutFormula("cutFormula", cut.Data(), tree);
    TTreeFormula pThatFormula("pThatFormula", weight, tree);
    std::unique_ptr<TTreeFormula> reweightFormula;
    if (reweightInput) { reweightFormula.reset(new TTreeFormula("reweightFormula", reweightInput->expr.Data(), tree)); }

    Int_t currentTree = -1;
    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
        tree->LoadTree(i);
        tree->GetEntry(i);
        if (tree->GetTreeNumber() != currentTree) {
            currentTree = tree->GetTreeNumber();
            exprFormula.UpdateFormulaLeaves();
            cutFormula.UpdateFormulaLeaves();
            pThatFormula.UpdateFormulaLeaves();
            if (reweightFormula) reweightFormula->UpdateFormulaLeaves();
        }

        exprFormula.GetNdata();
        cutFormula.GetNdata();
        pThatFormula.GetNdata();
        if (reweightFormula) reweightFormula->GetNdata();
        if (cutFormula.EvalInstance() == 0.0) continue;

        double weight = pThatFormula.EvalInstance();
        if (reweightFormula) { weight *= reweightInput->hist->GetBinContent(reweightInput->hist->FindBin(reweightFormula->EvalInstance())); }
        hist->Fill(exprFormula.EvalInstance(), weight);
    }
}

// modelPath: the inclusive fit (nominalFitModel_*, analysisBin 1) or a binned fit (fitResults_<TREE>_<VAR>_*): the
// validation of analysis bin analysisBin, with its own sPlot from the model of the bin, written next to the other bins
// and the inclusive one in Compare_<system>/<tree>/sPlot/ (read by Acc x Eff), plots in Compare_<system>/<tree>/<VAR>/<bin>/.
// The MC carries the MC weight of the fit (mcWeight of its metadata, the weights file of its tree and system;
// flatER/EventWeight.h).
void DataSIGNAL_VS_MC(
    TString modelPath,
    int analysisBin,
    TString treeName,
    TString dataTree,
    TString massAxisTitle,
    TString weightPath,
    TString weightToApply,
    TString selectedWeightParticleTag,
    TString systemTag,
    bool showBackgroundProjections = true,
    TString outputDirectory = "",
    TString signalHeader = "",
    TString mcLegendLabel = "",
    bool showComparisonLabel = true,
    TString lxyRegion = "",
    TString nonPromptFractionPath = "",
    TString mixtureModelPath = "",
    TString mixtureFractionHist = "",
    bool writePayload = true)
{
    std::cout << "[validation] Fit model: " << modelPath << std::endl;
    const bool REWEIGHT_MC = !weightToApply.IsNull();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    const bool isNtKp = (treeName == "ntKp");

    TString treeOutDir = outputDirectory;
    if (treeOutDir.IsNull()) {
        const TString compareBaseDir = Form("Compare_%s", systemTag.Data());
        treeOutDir = Form("%s/%s", compareBaseDir.Data(), treeName.Data());
        gSystem->mkdir(compareBaseDir, true);
    }
    gSystem->mkdir(treeOutDir, true);

    TFile* fModel = TFile::Open(modelPath.Data(), "READ");
    const TString dataPath     = static_cast<TObjString*>(fModel->Get("inputData"))->GetString();
    const TString mcPath       = static_cast<TObjString*>(fModel->Get("inputMC"))->GetString();
    auto* mcCut = fModel->Get<TObjString>("mcSelectionCut");
    auto* dataExtra = fModel->Get<TObjString>("dataOnlyCut");
    const TString fitSelection = (mcCut ? mcCut : fModel->Get<TObjString>("selectionCut"))->GetString();
    const TString fitVariable  = static_cast<TObjString*>(fModel->Get("variableName"))->GetString();
    // the MC weight of the fit: every MC count below uses it (the nonprompt mixture MC the one of its own fit), as the
    // branch mcWeight of the in-memory MC
    const TString mcWeight = static_cast<TObjString*>(fModel->Get("mcWeight"))->GetString();
    const TString fitTree = static_cast<TObjString*>(fModel->Get("treeName"))->GetString();
    const TString fitSystem = static_cast<TObjString*>(fModel->Get("systemName"))->GetString();
    TH1D* analysisVarBins = static_cast<TH1D*>(fModel->Get("analysisVarBins"));
    const double fitVariableMin = analysisVarBins->GetXaxis()->GetBinLowEdge(analysisBin);
    const double fitVariableMax = analysisVarBins->GetXaxis()->GetBinUpEdge(analysisBin);
    // the analysis bin: "inclusive" for the inclusive fit; nameTag goes into every file name
    const bool binned = static_cast<TObjString*>(fModel->Get("fitMode"))->GetString() == "binned";
    const TString binTag = binned ? AnalysisBinTag(fitVariable, fitVariableMin, fitVariableMax) : TString("inclusive");
    const TString nameTag = binned ? systemTag + "_" + binTag : systemTag;
    const TString binLabel = binned ? Form(", %g #leq %s < %g", fitVariableMin, FitVarLabel(fitVariable).Data(), fitVariableMax) : "";
    const TString binDir = binned ? Form("%s/%s/%s", treeOutDir.Data(), fitVariable.Data(), binTag.Data()) : treeOutDir;
    TString outDir = REWEIGHT_MC ? Form("%s/reweightMC_comparison", treeOutDir.Data()) : binDir;
    gSystem->mkdir(binDir, true);
    gSystem->mkdir(outDir, true);
    TString baseCut = Form(
        "(%s) && (abs(%s)>=%0.17g && abs(%s)<%0.17g)",
        fitSelection.Data(), fitVariable.Data(), fitVariableMin,
        fitVariable.Data(), fitVariableMax);
    const TString baseCutBeforeLxy = baseCut;

    TString lxyExpression;
    double lxyCut = 0.;
    double lxyPromptMin = 0.;
    double lxyPromptMax = 0.;
    double lxyNonPromptMin = 0.;
    double lxyNonPromptMax = 0.;
    double nonPromptFraction = 0.;
    if (!nonPromptFractionPath.IsNull()) {
        TFile fractionFile(nonPromptFractionPath, "READ");
        lxyExpression = static_cast<TObjString*>(fractionFile.Get("lxyExpression"))->GetString();
        lxyCut = static_cast<TParameter<double>*>(fractionFile.Get("lxyCut_cm"))->GetVal();
        lxyPromptMin = static_cast<TParameter<double>*>(fractionFile.Get("lxyPromptMin_cm"))->GetVal();
        lxyPromptMax = static_cast<TParameter<double>*>(fractionFile.Get("lxyPromptMax_cm"))->GetVal();
        lxyNonPromptMin = static_cast<TParameter<double>*>(fractionFile.Get("lxyNonPromptMin_cm"))->GetVal();
        lxyNonPromptMax = static_cast<TParameter<double>*>(fractionFile.Get("lxyNonPromptMax_cm"))->GetVal();
        if (lxyRegion == "prompt") {
            baseCut = Form("(%s) && (%s < %.17g)", baseCut.Data(), lxyExpression.Data(), lxyCut);
        } else if (lxyRegion == "nonprompt") {
            baseCut = Form("(%s) && (%s > %.17g)", baseCut.Data(), lxyExpression.Data(), lxyCut);
        }
        if (!mixtureFractionHist.IsNull()) {
            nonPromptFraction = static_cast<TH1D*>(fractionFile.Get(mixtureFractionHist))->GetBinContent(1);
        }
    }

    std::cout << "[validation] Fit metadata input DATA: " << dataPath << std::endl;
    std::cout << "[validation] Fit metadata input MC:   " << mcPath << std::endl;
    std::cout << "[validation] Fit metadata selection: " << baseCut << std::endl;
    std::cout << "[validation] Fit variable range: " << fitVariable << " in ["
              << fitVariableMin << ", " << fitVariableMax << ")" << std::endl;

    TFile* fData = TFile::Open(dataPath.Data(), "READ");
    TFile* fMC = TFile::Open(mcPath.Data(), "READ");
    TFile* fMixtureModel = nullptr;
    TFile* fMixtureMC = nullptr;
    TTree* tMixtureMC = nullptr;
    TString mixtureWeight;
    if (!mixtureModelPath.IsNull()) {
        fMixtureModel = TFile::Open(mixtureModelPath.Data(), "READ");
        mixtureWeight = static_cast<TObjString*>(fMixtureModel->Get("mcWeight"))->GetString();
        const TString mixtureMCPath = static_cast<TObjString*>(fMixtureModel->Get("inputMC"))->GetString();
        fMixtureMC = TFile::Open(mixtureMCPath.Data(), "READ");
        fMixtureMC->GetObject(treeName.Data(), tMixtureMC);
        gROOT->cd();
        tMixtureMC = tMixtureMC->CopyTree(baseCutBeforeLxy);   // in memory, with the MC weight of its fit as mcWeight
        AddMCWeightBranch(tMixtureMC, mixtureWeight, static_cast<TObjString*>(fMixtureModel->Get("treeName"))->GetString(),
                          static_cast<TObjString*>(fMixtureModel->Get("systemName"))->GetString());
        std::cout << "[validation] Mixture nonprompt MC: " << mixtureMCPath
                  << ", f_nonprompt = " << nonPromptFraction << std::endl;
    }
    auto closeInputFiles = [&]() {
        fData->Close(); delete fData; fData = nullptr;
        fMC->Close(); delete fMC; fMC = nullptr;
        if (fMixtureMC) { fMixtureMC->Close(); delete fMixtureMC; fMixtureMC = nullptr; }
        if (fMixtureModel) { fMixtureModel->Close(); delete fMixtureModel; fMixtureModel = nullptr; }
        fModel->Close(); delete fModel; fModel = nullptr;
    };


    TTree* tData = nullptr;
    TTree* tMC = nullptr;
    fData->GetObject(dataTree.Data(), tData);
    fMC->GetObject(treeName.Data(), tMC);
    gROOT->cd();
    tMC = tMC->CopyTree(baseCutBeforeLxy);   // in memory, with the MC weight of the fit as mcWeight
    AddMCWeightBranch(tMC, mcWeight, fitTree, fitSystem);
    // an event weight can be 0 (an MC event where the data has none), never negative
    const Long64_t invalidWeights = tMC->Draw("mcWeight", "mcWeight < 0 || !TMath::Finite(mcWeight)", "goff");
    if (invalidWeights > 0) {
        throw std::runtime_error(Form("[validation] Found %lld non-finite or negative %s weights in %s",
                                      invalidWeights, mcWeight.Data(), mcPath.Data()));
    }
    std::cout << "[validation] Applying the fit MC weight " << mcWeight << " (event weights " << EventWeightsFile(fitTree, fitSystem)
              << ") to every selected MC entry; range = [" << tMC->GetMinimum("mcWeight") << ", "
              << tMC->GetMaximum("mcWeight") << "]" << std::endl;
    if (tMixtureMC) {
        std::cout << "[validation] Applying " << mixtureWeight << " to every selected nonprompt-mixture MC entry; range = ["
                  << tMixtureMC->GetMinimum("mcWeight") << ", "
                  << tMixtureMC->GetMaximum("mcWeight") << "]" << std::endl;
        if (!lxyRegion.IsNull()) {
            const double promptEfficiency = sumMCWeights(tMC, baseCut, "mcWeight") /
                                            sumMCWeights(tMC, baseCutBeforeLxy, "mcWeight");
            const double nonPromptEfficiency = sumMCWeights(tMixtureMC, baseCut, "mcWeight") /
                                               sumMCWeights(tMixtureMC, baseCutBeforeLxy, "mcWeight");
            nonPromptFraction = nonPromptFraction * nonPromptEfficiency /
                ((1. - nonPromptFraction) * promptEfficiency + nonPromptFraction * nonPromptEfficiency);
            std::cout << "[validation] MC efficiencies after " << lxyExpression << " "
                      << (lxyRegion == "prompt" ? "< " : "> ") << lxyCut
                      << ": prompt=" << promptEfficiency
                      << ", nonprompt=" << nonPromptEfficiency
                      << ", selected f_nonprompt=" << nonPromptFraction << std::endl;
        }
    }

    // From here on, every histogram, the mass windows and the sPlot dataset read only the candidates of the fit
    // selection: copied once into memory instead of one pass over the whole DATA and MC trees per variable (a PbPb
    // DATA tree holds ~13M candidates).
    gROOT->cd();
    TString dataSelection = baseCut;
    if (dataExtra && !dataExtra->GetString().IsNull())
        dataSelection += " && (" + dataExtra->GetString() + ")";
    tData = tData->CopyTree(dataSelection);
    tMC = tMC->CopyTree(baseCut);
    std::cout << "[validation] Selected candidates: " << tData->GetEntries() << " DATA, " << tMC->GetEntries() << " MC"
              << std::endl;

    // the model of the analysis bin, at the parameters of its fit (shared parameters such as scale hold the last bin)
    RooWorkspace* ws = nullptr;
    fModel->GetObject("ws_nominal", ws);
    ws->loadSnapshot(Form("nominalPars_bin%d", analysisBin));

    RooAbsPdf* model = ws->pdf(Form("model%d_", analysisBin));
    RooRealVar* nsig = ws->var(Form("nsig%d_", analysisBin));
    RooRealVar* nbkg = ws->var(Form("nbkg%d_", analysisBin));
    RooRealVar* nbkgPartR = isNtKp ? ws->var(Form("nbkg_part_r%d_", analysisBin)) : nullptr;

    TParameter<int>* nMassBinsPar = nullptr;
    TParameter<double>* massMinPar = nullptr;
    TParameter<double>* massMaxPar = nullptr;
    fModel->GetObject("nMassBins", nMassBinsPar);
    fModel->GetObject("massMin", massMinPar);
    fModel->GetObject("massMax", massMaxPar);

    const int nMassBins = nMassBinsPar->GetVal();
    const double massMin = massMinPar->GetVal();
    const double massMax = massMaxPar->GetVal();
    double massPlotMin = massMin;
    double massPlotMax = massMax;
    if (treeName == "ntphi") {
        massPlotMin = 5.20;
        massPlotMax = 5.55;
    } else if (treeName == "ntKp" || treeName == "ntKstar") {
        massPlotMin = 5.05;
        massPlotMax = 5.55;
    }

    ReweightInput reweightInput;
    TString reweightTag = "";
    if (!REWEIGHT_MC && writePayload) {
        std::cout << "Running nominal validation; every available comparison weight will be saved to "
                  << weightPath << std::endl;
    }

    // the signal region and sidebands of the bin and w_SB, the scale of the sideband count to the background in the
    // signal region (GetMassRegions, fitER/aux/uti.h: the regions of the Acc x Eff sideband reading too)
    const MassRegions regions = GetMassRegions(ws, analysisBin, treeName);
    const double sigLo = regions.signalLow, sigHi = regions.signalHigh;
    const double sbLLo = regions.sidebands.front().first, sbLHi = regions.sidebands.front().second;   // ntKp: the high one
    const double sbRLo = regions.sidebands.back().first, sbRHi = regions.sidebands.back().second;
    const double sidebandScale = regions.sidebandScale;

    std::cout << "[sideband] " << treeName << ": mean=" << regions.mean << ", effSigma=" << regions.sigma << std::endl;
    std::cout << "  Signal region (+/-" << regions.signalNSigma << "sigma): [" << sigLo << ", " << sigHi << "]" << std::endl;
    std::cout << "  Sideband region (" << regions.sidebandInNSigma << "-" << regions.sidebandOutNSigma << "sigma): ["
              << sbLLo << ", " << sbLHi << "] U [" << sbRLo << ", " << sbRHi << "], w_SB = " << sidebandScale << std::endl;

    TH1D* hMassWin = new TH1D("hMassWin_tmp", Form(";%s;", massAxisTitle.Data()), nMassBins, massMin, massMax);
    const double massBinWidthMeV = 1000.0 * (massMax - massMin) / nMassBins;
    hMassWin->GetYaxis()->SetTitle(Form("Entries / %.4g MeV/c^{2}", massBinWidthMeV));
    hMassWin->GetXaxis()->SetRangeUser(massPlotMin, massPlotMax);
    tData->Draw("Bmass>>hMassWin_tmp", baseCut, "goff");

    TCanvas* cWin = new TCanvas(Form("cWin_%s", treeName.Data()), "", 760, 650);
    cWin->SetLeftMargin(0.14);
    hMassWin->SetLineColor(kBlack);
    hMassWin->SetMarkerStyle(20);
    hMassWin->SetMarkerSize(0.7);
    hMassWin->Draw("E");

    const double yMaxWin = hMassWin->GetMaximum() * 1.15;
    hMassWin->SetMinimum(0.0);
    hMassWin->SetMaximum(yMaxWin);

    TBox* bSig = new TBox(sigLo, 0.0, sigHi, yMaxWin);
    bSig->SetFillColorAlpha(kRed + 1, 0.20);
    bSig->SetLineColor(kRed + 1);
    bSig->Draw("SAME");

    TBox* bSBL = nullptr;
    if (!isNtKp) {
        bSBL = new TBox(sbLLo, 0.0, sbLHi, yMaxWin);
        bSBL->SetFillColorAlpha(kBlue + 1, 0.18);
        bSBL->SetLineColor(kBlue + 1);
        bSBL->Draw("SAME");
    }

    TBox* bSBR = new TBox(sbRLo, 0.0, sbRHi, yMaxWin);
    bSBR->SetFillColorAlpha(kBlue + 1, 0.18);
    bSBR->SetLineColor(kBlue + 1);
    bSBR->Draw("SAME");
    hMassWin->Draw("E SAME");

    TLegend* legWin = new TLegend(0.62, 0.70, 0.90, 0.90);
    legWin->SetBorderSize(0);
    legWin->SetFillStyle(0);
    legWin->AddEntry(hMassWin, "Data", "lep");
    legWin->AddEntry(bSig, Form("Signal region (#pm%g#sigma)", regions.signalNSigma), "f");
    legWin->AddEntry(isNtKp ? bSBR : bSBL, Form("Sideband region (%g-%g#sigma)", regions.sidebandInNSigma,
                                                regions.sidebandOutNSigma), "f");
    TLatex winLabel;
    winLabel.SetNDC();
    winLabel.SetTextFont(42);
    winLabel.SetTextSize(0.060);
    winLabel.DrawLatex(0.18, 0.84, FitParticleLabel(treeName, true));
    legWin->Draw();
    DrawCmsHeader(cWin, systemTag);
    cWin->SaveAs(Form("%s/mass_windows_%s_%s.pdf", binDir.Data(), treeName.Data(), nameTag.Data()));

    delete legWin;
    delete bSig;
    delete bSBL;
    delete bSBR;
    delete cWin;
    delete hMassWin;

    auto vars = getSignalVars(treeName, fitVariable, fitVariableMin, fitVariableMax, fitSelection, massMin, massMax,
                              nMassBins, massAxisTitle);
    if (!nonPromptFractionPath.IsNull()) {
        for (auto& var : vars) {
            if (var.tag != "lxy") continue;
            if (lxyRegion == "prompt") {
                var.xmin = lxyPromptMin;
                var.xmax = std::min(lxyPromptMax, lxyCut);
            } else if (lxyRegion == "nonprompt") {
                var.xmin = std::max(lxyNonPromptMin, lxyCut);
                var.xmax = lxyNonPromptMax;
            } else {
                var.xmin = lxyNonPromptMin;
                var.xmax = lxyNonPromptMax;
            }
        }
    }

    if (REWEIGHT_MC) {
        const auto reweightCfg = std::find_if(vars.begin(), vars.end(), [&](const VarCfgSignal& var) {
            return weightToApply == var.tag;
        });
        reweightTag = reweightCfg->tag;
        const TString reweightFolderTag = Form("%s__weight%s", reweightTag.Data(), selectedWeightParticleTag.Data());
        outDir = Form("%s/reweightMC_comparison/%s", treeOutDir.Data(), reweightFolderTag.Data());
        gSystem->mkdir(outDir, true);

        std::cout << "Using hWeight_" << reweightTag << " from the "
                  << selectedWeightParticleTag << " all-comparisons weight file" << std::endl;
        std::unique_ptr<TFile> fWeight(TFile::Open(Form("file:%s", weightPath.Data()), "READ"));
        const TString histName = Form("hWeight_%s", reweightTag.Data());
        TH1D* sourceWeight = nullptr;
        fWeight->GetObject(histName.Data(), sourceWeight);
        TH1D* clonedWeight = (TH1D*)sourceWeight->Clone(Form("hWeight_runtime_%s", reweightTag.Data()));
        clonedWeight->SetDirectory(nullptr);
        reweightInput.expr = reweightCfg->absVal ? Form("abs(%s)", reweightCfg->expr.Data()) : reweightCfg->expr;
        reweightInput.tag = reweightTag;
        reweightInput.hist = clonedWeight;
        std::cout << "Running validation with " << histName << " from " << weightPath << std::endl;
    }

    std::vector<ValidationHist> hists;
    TString cutSig = Form("(%s) && (Bmass>%f && Bmass<%f)", baseCut.Data(), sigLo, sigHi);
    TString cutSB = isNtKp ? Form("(%s) && (Bmass>%f && Bmass<%f)", baseCut.Data(), sbRLo, sbRHi)
                           : Form("(%s) && ((Bmass>%f && Bmass<%f) || (Bmass>%f && Bmass<%f))", baseCut.Data(), sbLLo, sbLHi, sbRLo, sbRHi);
    TString cutMC = Form("(%s)", baseCut.Data());

    for (const auto& v : vars) {
        TString expr = v.absVal ? Form("abs(%s)", v.expr.Data()) : v.expr;
        TString tag = v.tag;

        TH1D* hDataSR = new TH1D(Form("hDataSR_%s_%s", tag.Data(), treeName.Data()), v.title, v.nbins, v.xmin, v.xmax);
        TH1D* hDataSB = new TH1D(Form("hDataSB_%s_%s", tag.Data(), treeName.Data()), v.title, v.nbins, v.xmin, v.xmax);
        TH1D* hSideband = new TH1D(Form("hSideband_%s_%s", tag.Data(), treeName.Data()), v.title, v.nbins, v.xmin, v.xmax);
        TH1D* hSPlot = new TH1D(Form("hSPlot_%s_%s", tag.Data(), treeName.Data()), v.title, v.nbins, v.xmin, v.xmax);
        TH1D* hBackgroundSplot = new TH1D(Form("hBackgroundSplot_%s_%s", tag.Data(), treeName.Data()), v.title, v.nbins, v.xmin, v.xmax);
        TH1D* hMC = new TH1D(Form("hMC_%s_%s", tag.Data(), treeName.Data()), v.title, v.nbins, v.xmin, v.xmax);
        hDataSR->Sumw2();
        hDataSB->Sumw2();
        hSideband->Sumw2();
        hSPlot->Sumw2();
        hBackgroundSplot->Sumw2();
        hMC->Sumw2();

        tData->Draw(Form("%s>>%s", expr.Data(), hDataSR->GetName()), cutSig, "goff");
        tData->Draw(Form("%s>>%s", expr.Data(), hDataSB->GetName()), cutSB, "goff");
        TH1D* hBackgroundSideband = (TH1D*)hDataSB->Clone(Form("hBackgroundSideband_%s_%s", tag.Data(), treeName.Data()));
        hSideband->Add(hDataSR);
        hSideband->Add(hDataSB, -sidebandScale);

        fillMCHistFromTree(tMC, hMC, expr, cutMC, "mcWeight", REWEIGHT_MC ? &reweightInput : nullptr);
        if (hMC->Integral() > 0) hMC->Scale(1.0 / hMC->Integral());
        TH1D* hNonPromptMC = nullptr;
        if (tMixtureMC) {
            hNonPromptMC = (TH1D*)hMC->Clone(Form("hNonPromptMC_%s_%s", tag.Data(), treeName.Data()));
            hNonPromptMC->Reset("ICES");
            fillMCHistFromTree(tMixtureMC, hNonPromptMC, expr, cutMC, "mcWeight",
                               REWEIGHT_MC ? &reweightInput : nullptr);
            if (hNonPromptMC->Integral() > 0) {
                hNonPromptMC->Scale(nonPromptFraction / hNonPromptMC->Integral());
            }
            hMC->Scale(1.0 - nonPromptFraction);
            hMC->Add(hNonPromptMC);
        }

        if (hBackgroundSideband->Integral() > 0) hBackgroundSideband->Scale(1.0 / hBackgroundSideband->Integral());
        if (hSideband->Integral() > 0) hSideband->Scale(1.0 / hSideband->Integral());

        hists.push_back({v, tag, tag, hBackgroundSideband, hBackgroundSplot, hSideband, hSPlot, hMC, hNonPromptMC});
        delete hDataSR;
        delete hDataSB;
    }

    RooRealVar Bmass("Bmass", "Bmass", massMin, massMax);
    RooArgSet obs(Bmass);
    std::vector<std::unique_ptr<RooRealVar>> extraObs;
    auto addObsIfAvailable = [&](const TString& name) {
        if (name != "Bmass" && !obs.find(name.Data())) {
            extraObs.emplace_back(new RooRealVar(name, name, -1e6, 1e6));
            obs.add(*extraObs.back());
        }
    };
    for (const auto& h : hists) {
        if (h.tag == h.var.expr) {
            addObsIfAvailable(h.baseVar);
            continue;
        }

        TTreeFormula variableFormula(Form("validationVariableFormula_%s", h.tag.Data()), h.var.expr.Data(), tData);
        for (int i = 0; i < variableFormula.GetNcodes(); ++i) {
            addObsIfAvailable(variableFormula.GetLeaf(i)->GetBranch()->GetName());
        }
    }

    // Every DATA branch the selection reads (pre-cut, score) joins the observables: the RooDataSet applies the cut on them.
    TTreeFormula selectionFormula("selectionFormula", baseCut, tData);
    for (int i = 0; i < selectionFormula.GetNcodes(); ++i) {
        addObsIfAvailable(selectionFormula.GetLeaf(i)->GetBranch()->GetName());
    }
    TString dataCut = Form("(%s) && (Bmass>%f && Bmass<%f)", baseCut.Data(), massMin, massMax);
    RooDataSet data("data", "data", tData, obs, dataCut.Data());
    for (const auto& h : hists) {
        if (h.tag == h.var.expr) continue;
        RooFormulaVar derivedVariable(h.tag.Data(), h.tag.Data(), h.var.expr.Data(), RooArgList(*data.get()));
        data.addColumn(derivedVariable);
    }
    std::vector<RooRealVar*> fitYields = {nsig, nbkg};
    if (isNtKp) fitYields.push_back(nbkgPartR);
    const double yieldMax = std::max(1.0, static_cast<double>(data.numEntries()));
    for (RooRealVar* y : fitYields) y->setRange(0.0, yieldMax);

    RooArgSet* allPars = model->getParameters(data);
    std::unique_ptr<TIterator> it(allPars->createIterator());
    TObject* obj = nullptr;
    while ((obj = it->Next())) {
        RooRealVar* v = dynamic_cast<RooRealVar*>(obj);
        v->setConstant(true);
    }
    nsig->setConstant(false);
    nbkg->setConstant(false);
    if (isNtKp) nbkgPartR->setConstant(false);

    RooFitResult* fitRes = model->fitTo(data, Extended(true), Save(true), PrintLevel(-1));
    std::cout << "[sPlot] yield-only fit: status=" << fitRes->status()
              << ", covQual=" << fitRes->covQual() << ", edm=" << fitRes->edm() << std::endl;
    // a warning, not a stop (user, 2026-11-22): the fit of the bin already passed in fitER, and one weak bin must not
    // block the sPlots of the other bins and Acc x Eff
    if (fitRes->status() != 0 || fitRes->covQual() < 2)
        std::cerr << "[sPlot] WARNING " << nameTag << ": yield-only fit status=" << fitRes->status()
                  << ", covQual=" << fitRes->covQual() << "; sWeights built anyway" << std::endl;
    RooArgList splotYields;
    splotYields.add(*nsig);
    if (isNtKp) splotYields.add(*nbkgPartR);
    splotYields.add(*nbkg);
    RooStats::SPlot sData("sData", "An SPlot", data, model, splotYields);

    double swMin = 1e9, swMax = -1e9, swMean = 0.0;
    int negWeights = 0, totalWeights = 0;
    TString swVarName = Form("%s_sw", nsig->GetName());
    TString backgroundSwVarName = Form("%s_sw", nbkg->GetName());
    TString partialRecoSwVarName = isNtKp ? Form("%s_sw", nbkgPartR->GetName()) : "";
    for (int i = 0; i < data.numEntries(); ++i) {
        const RooArgSet* row = data.get(i);
        double w = row->getRealValue(swVarName.Data());
        if (w < 0) negWeights++;
        swMin = std::min(swMin, w);
        swMax = std::max(swMax, w);
        swMean += w;
        totalWeights++;
    }
    if (totalWeights > 0) swMean /= totalWeights;
    std::cout << "[sPlot] sWeight stats: min=" << swMin << ", max=" << swMax << ", mean=" << swMean
              << ", negative=" << negWeights << "/" << totalWeights << std::endl;

    // sPlot model: every candidate of the sPlot dataset with ALL its DATA branches plus its sWeights, the yield-fit
    // model and its result, so any variable is projected later without rerunning the fit:
    //   sPlotData->Draw("Bdr5_mult", "sw_sig")   signal      sPlotData->Draw("Bdr5_mult", "sw_bkg")   background
    // (ntKp: sw_bkg is the combinatorial background only, sw_partReco the partially reconstructed one). Written by the
    // nominal run only (the reweighted-MC runs redo the same sPlot).
    if (!REWEIGHT_MC) {
        const TString sPlotDir = treeOutDir + "/sPlot";
        gSystem->mkdir(sPlotDir, true);
        const TString sPlotPath = Form("%s/sPlot_%s_%s_%s.root", sPlotDir.Data(), treeName.Data(), systemTag.Data(),
                                       binTag.Data());
        TFile fSPlot(sPlotPath, "RECREATE");
        TTree* sPlotTree = tData->CopyTree(dataCut);  // same entries, same order as the RooDataSet built from it
        if (sPlotTree->GetEntries() != data.numEntries()) {
            throw std::runtime_error(Form("[sPlot] %lld tree entries vs %d sPlot entries", sPlotTree->GetEntries(),
                                          data.numEntries()));
        }
        sPlotTree->SetName("sPlotData");
        Double_t swSig, swBkg, swPart;
        TBranch* bSig = sPlotTree->Branch("sw_sig", &swSig, "sw_sig/D");
        TBranch* bBkg = sPlotTree->Branch("sw_bkg", &swBkg, "sw_bkg/D");
        TBranch* bPart = isNtKp ? sPlotTree->Branch("sw_partReco", &swPart, "sw_partReco/D") : nullptr;
        for (int i = 0; i < data.numEntries(); ++i) {
            const RooArgSet* row = data.get(i);
            swSig = row->getRealValue(swVarName.Data());
            swBkg = row->getRealValue(backgroundSwVarName.Data());
            bSig->Fill();
            bBkg->Fill();
            if (isNtKp) {
                swPart = row->getRealValue(partialRecoSwVarName.Data());
                bPart->Fill();
            }
        }
        sPlotTree->Write();
        RooWorkspace wsSPlot("ws_sPlot");
        wsSPlot.import(*model);  // the yields at their sPlot-fit values, every other parameter as in the fit model
        wsSPlot.Write();
        fitRes->Write("yieldFitResult");
        TNamed("fitModel", modelPath.Data()).Write();
        TNamed("inputData", dataPath.Data()).Write();
        TNamed("selection", dataCut.Data()).Write();
        TNamed("analysisBin", binTag.Data()).Write();
        std::cout << "[sPlot] model and sWeighted DATA written to " << sPlotPath << std::endl;
    }

    TCanvas* cMass = new TCanvas(Form("cMass_%s", treeName.Data()), "", 760, 680);
    cMass->SetLeftMargin(0.14);
    cMass->SetRightMargin(0.04);
    cMass->SetBottomMargin(0.13);
    Bmass.setBins(nMassBins);
    RooPlot* frame = Bmass.frame(Range(massPlotMin, massPlotMax));
    frame->SetTitle("");
    frame->SetStats(0);
    frame->GetXaxis()->SetTitle(massAxisTitle);
    frame->GetXaxis()->SetTitleSize(0.030);
    frame->GetXaxis()->SetTitleOffset(1.25);
    frame->GetXaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleFont(42);
    frame->GetXaxis()->SetLabelFont(42);
    frame->GetXaxis()->SetLabelOffset(0.012);
    frame->GetXaxis()->SetLabelSize(0.031);
    frame->GetXaxis()->SetTickLength(0.035);
    frame->GetYaxis()->SetTitle("Events");
    frame->GetYaxis()->SetTitleOffset(1.65);
    frame->GetYaxis()->SetTitleSize(0.035);
    frame->GetYaxis()->SetTitleFont(42);
    frame->GetYaxis()->SetLabelFont(42);
    frame->GetYaxis()->SetLabelSize(0.035);
    frame->SetMinimum(0.0);
    const int signalColor = (treeName == "ntmix_PSI2S") ? kOrange - 2 : kOrange - 3;
    data.plotOn(frame, Name("data_splot_fit"), Binning(nMassBins), MarkerSize(0.5), MarkerStyle(8), MarkerColor(kBlack), LineColor(kBlack), LineWidth(1));
    std::unique_ptr<RooArgSet> components(model->getComponents());
    RooAbsPdf* bkgPdf = dynamic_cast<RooAbsPdf*>(components->find(Form("bkg%d_", analysisBin)));
    RooAbsPdf* partPdf = nullptr;
    if (isNtKp) partPdf = dynamic_cast<RooAbsPdf*>(components->find(Form("erfc%d", analysisBin)));

    // every signal of the model: the right tag and, B0 only, the wrong tag (K and pi swapped), one signal in nsig
    const TString signalComponents = Form("sig_doubleG%d_,sig_WT%d_", analysisBin, analysisBin);
    model->plotOn(frame, Name("signal_splot_fit"), Components(signalComponents.Data()), DrawOption("LF"), FillStyle(3002), FillColor(signalColor), LineStyle(7), LineColor(signalColor), LineWidth(1), Precision(1e-6));
    if (isNtKp) model->plotOn(frame, Name("partial_reco_splot_fit"), Components(*partPdf), DrawOption("L"), LineStyle(9), LineColor(kGreen + 3), LineWidth(2), Precision(1e-6));
    model->plotOn(frame, Name("model_splot_fit"), Precision(1e-6), DrawOption("L"), LineColor(kRed), LineWidth(1));
    model->plotOn(frame, Name("background_splot_fit"), Components(*bkgPdf), Precision(1e-6), DrawOption("L"), LineStyle(7), LineColor(kBlue + 1), LineWidth(2));
    frame->getAttFill()->SetFillStyle(0);
    frame->Draw();

    TLegend* legMass = new TLegend(0.62, 0.66, 0.91, 0.90);
    legMass->SetBorderSize(0);
    legMass->SetFillStyle(0);
    legMass->SetTextFont(42);
    legMass->SetTextSize(0.035);
    legMass->AddEntry(frame->findObject("data_splot_fit"), "Data", "lep");
    legMass->AddEntry(frame->findObject("model_splot_fit"), "Fit Model", "l");
    legMass->AddEntry(frame->findObject("background_splot_fit"), "Comb. Bkg.", "l");
    legMass->AddEntry(frame->findObject("signal_splot_fit"), FitParticleLabel(treeName, true), "f");
    if (isNtKp) legMass->AddEntry(frame->findObject("partial_reco_splot_fit"), "Partial reco.", "l");
    legMass->Draw();

    TLatex label;
    label.SetNDC();
    label.SetTextFont(42);
    label.SetTextSize(0.036);
    label.DrawLatex(0.16, 0.86, FitParticleLabel(treeName, true));
    label.SetTextSize(0.030);
    label.DrawLatex(0.16, 0.80, Form("N_{sig} = %.1f #pm %.1f", nsig->getVal(), nsig->getError()));
    label.DrawLatex(0.16, 0.75, Form("N_{bkg} = %.1f #pm %.1f", nbkg->getVal(), nbkg->getError()));
    if (isNtKp) label.DrawLatex(0.16, 0.70, Form("N_{part} = %.1f #pm %.1f", nbkgPartR->getVal(), nbkgPartR->getError()));

    DrawCmsHeader(cMass, systemTag);
    cMass->SaveAs(Form("%s/massFit_splot_%s_%s.pdf", binDir.Data(), treeName.Data(), nameTag.Data()));
    delete legMass;
    delete frame;
    delete cMass;

    for (auto& h : hists) {
        for (int i = 0; i < data.numEntries(); ++i) {
            const RooArgSet* row = data.get(i);
            double val = row->getRealValue(h.baseVar.Data());
            if (h.var.absVal) val = std::abs(val);
            double w = row->getRealValue(swVarName.Data());
            h.splot->Fill(val, w);
            double backgroundWeight = row->getRealValue(backgroundSwVarName.Data());
            if (isNtKp) backgroundWeight += row->getRealValue(partialRecoSwVarName.Data());
            h.backgroundSplot->Fill(val, backgroundWeight);
        }
        if (h.splot->Integral() > 0) h.splot->Scale(1.0 / h.splot->Integral());
        if (h.backgroundSplot->Integral() > 0) h.backgroundSplot->Scale(1.0 / h.backgroundSplot->Integral());
    }

    TFile* fWeights = nullptr;
    TString weightOutputPath = weightPath;
    if (!REWEIGHT_MC && writePayload) {
        gSystem->mkdir("WEIGHTS", true);
        fWeights = TFile::Open(Form("file:%s", weightOutputPath.Data()), "RECREATE");
        TString weightVariables;
        for (const auto& h : hists) {
            if (!weightVariables.IsNull()) weightVariables += ",";
            weightVariables += h.tag;
        }
        fWeights->cd();
        TNamed("weightFileContract", "Nominal normalized data-sPlot and prompt-MC shapes plus hWeight_<variable> comparison weights").Write();
        TNamed("weightVariables", weightVariables.Data()).Write();
        TNamed("fitModel", modelPath.Data()).Write();
    }

    for (auto& h : hists) {

        const bool standaloneNonPromptMC = (lxyRegion == "nonprompt" && !h.nonPromptMC);
        h.mc->SetLineColor(standaloneNonPromptMC ? kGray + 1 : kOrange + 7);
        h.mc->SetLineWidth(2);
        if (standaloneNonPromptMC) {
            h.mc->SetFillColorAlpha(kGray + 1, 0.35);
            h.mc->SetFillStyle(1001);
        }
        if (h.nonPromptMC) {
            h.nonPromptMC->SetLineColor(kGray + 1);
            h.nonPromptMC->SetLineWidth(1);
            h.nonPromptMC->SetFillColorAlpha(kGray + 1, 0.35);
            h.nonPromptMC->SetFillStyle(1001);
        }
        h.sideband->SetLineColor(kBlue + 1);
        h.sideband->SetMarkerColor(kBlue + 1);
        h.sideband->SetMarkerStyle(20);
        h.sideband->SetLineWidth(2);
        h.splot->SetLineColor(kRed + 1);
        h.splot->SetMarkerColor(kRed + 1);
        h.splot->SetMarkerStyle(24);
        h.splot->SetLineWidth(2);
        h.backgroundSideband->SetLineColor(kGray + 1);
        h.backgroundSideband->SetMarkerColor(kGray + 1);
        h.backgroundSideband->SetMarkerStyle(25);
        h.backgroundSideband->SetLineStyle(1);
        h.backgroundSideband->SetLineWidth(2);
        h.backgroundSplot->SetLineColor(kGray + 1);
        h.backgroundSplot->SetMarkerColor(kGray + 1);
        h.backgroundSplot->SetMarkerStyle(26);
        h.backgroundSplot->SetLineStyle(2);
        h.backgroundSplot->SetLineWidth(2);

        TH1D* hWeight = nullptr;
        if (!REWEIGHT_MC && writePayload) {
            hWeight = makeWeightHist(h.splot, h.mc, Form("hWeight_%s", h.tag.Data()));
            fWeights->cd();
            h.sideband->Write(Form("hDataSideband_%s", h.tag.Data()));
            h.splot->Write(Form("hDataSPlot_%s", h.tag.Data()));
            h.mc->Write(Form("hPromptMC_%s", h.tag.Data()));
            hWeight->Write();
            TNamed(Form("weightExpression_%s", h.tag.Data()), (h.var.absVal ? Form("abs(%s)", h.var.expr.Data()) : h.var.expr.Data())).Write();
        }

        TH1D* hMCBand = (TH1D*)h.mc->Clone(Form("hMCBand_cmp_%s", h.tag.Data()));
        const Color_t mcColor = standaloneNonPromptMC ? kGray + 1 : kOrange + 7;
        hMCBand->SetFillColorAlpha(mcColor, 0.30);
        hMCBand->SetFillStyle(1001);
        hMCBand->SetLineColor(mcColor);
        hMCBand->SetLineWidth(1);
        hMCBand->SetMarkerSize(0);

        const AgreementMetrics agreement = computeAgreementMetrics1D(h.splot, h.mc);
        const double reducedChi2 = (agreement.ndf > 0) ? agreement.chi2 / agreement.ndf : -1.0;

        TH1D* hRatioSP = makeWeightHist(h.splot, h.mc, Form("hDataOverMCSP_%s", h.tag.Data()));
        hRatioSP->SetLineColor(kRed + 1);
        hRatioSP->SetMarkerColor(kRed + 1);
        hRatioSP->SetMarkerStyle(20);
        hRatioSP->SetMarkerSize(0.9);
        hRatioSP->SetLineWidth(2);

        double ymax = std::max(h.mc->GetMaximum(), std::max(h.sideband->GetMaximum(), h.splot->GetMaximum()));
        if (showBackgroundProjections) {
            ymax = std::max(ymax, h.backgroundSideband->GetMaximum());
            ymax = std::max(ymax, h.backgroundSplot->GetMaximum());
        }
        h.sideband->SetMaximum(1.35 * ymax);
        h.sideband->SetMinimum(0.0);

        double rMin = hRatioSP->GetMinimum();
        double rMax = hRatioSP->GetMaximum();
        if (!(rMax > rMin)) {
            rMin = 0.0;
            rMax = 2.0;
        }
        const double ratioYmin = (rMin < 0.0) ? 1.2 * rMin : 0.0;
        const double ratioYmax = std::max(2.0, 1.2 * rMax);

        TCanvas* c = new TCanvas(Form("c_cmp_%s", h.tag.Data()), "", 760, 650);
        TPad* pTop = new TPad(Form("pTop_%s", h.tag.Data()), "", 0.0, 0.30, 1.0, 1.0);
        TPad* pBot = new TPad(Form("pBot_%s", h.tag.Data()), "", 0.0, 0.00, 1.0, 0.30);
        pTop->SetBottomMargin(0.01);
        pTop->SetLeftMargin(0.14);
        pTop->SetRightMargin(0.04);
        pBot->SetTopMargin(0.01);
        pBot->SetBottomMargin(0.33);
        pBot->SetLeftMargin(0.14);
        pBot->SetRightMargin(0.04);
        pTop->Draw();
        pBot->Draw();

        pTop->cd();
        h.sideband->GetXaxis()->SetLabelSize(0.0);
        h.sideband->GetXaxis()->SetTitleSize(0.0);
        h.sideband->GetXaxis()->SetTickLength(0.0);
        h.sideband->Draw("E");
        if (showBackgroundProjections) {
            h.backgroundSideband->Draw("E SAME");
            h.backgroundSplot->Draw("E SAME");
        }
        h.splot->Draw("E SAME");
        hMCBand->Draw("E2 SAME");
        if (h.nonPromptMC) h.nonPromptMC->Draw("HIST SAME");
        h.mc->Draw("HIST SAME");
        if (showBackgroundProjections) {
            h.backgroundSideband->Draw("E SAME");
            h.backgroundSplot->Draw("E SAME");
        }
        h.sideband->Draw("E SAME");
        h.splot->Draw("E SAME");

        TString resolvedSignalHeader = signalHeader;
        if (!resolvedSignalHeader.IsNull()) resolvedSignalHeader += ":";
        const TString lxyHeader = lxyRegion.IsNull()
            ? TString("")
            : Form("l_{xy} %s %g cm", lxyRegion == "prompt" ? "<" : ">", lxyCut);
        const bool customSignalHeader = !resolvedSignalHeader.IsNull();
        const int signalLegendRows = 4 + (!lxyHeader.IsNull() ? 1 : 0) + (h.nonPromptMC ? 1 : 0);
        const double signalLegendY2 = customSignalHeader ? 0.83 : 0.85;
        const double signalLegendY1 = signalLegendY2 - 0.055 * signalLegendRows;
        TLegend* signalLeg = new TLegend(0.60, signalLegendY1, 0.95, signalLegendY2);
        signalLeg->SetBorderSize(0);
        signalLeg->SetFillStyle(0);
        signalLeg->SetTextFont(42);
        signalLeg->SetTextSize(0.045);
        signalLeg->SetHeader(customSignalHeader ? Form("#bf{%s}", resolvedSignalHeader.Data()) : "#bf{Signal}", "L");
        if (!lxyHeader.IsNull()) {
            signalLeg->AddEntry((TObject*)nullptr, Form("#bf{%s}", lxyHeader.Data()), "h");
        }
        const TString resolvedMCLabel = !mcLegendLabel.IsNull()
            ? mcLegendLabel : TString(REWEIGHT_MC ? "Reweighted MC" : "MC");
        signalLeg->AddEntry(h.mc, resolvedMCLabel, standaloneNonPromptMC ? "f" : "l");
        if (h.nonPromptMC) signalLeg->AddEntry(h.nonPromptMC, "MC np", "f");
        signalLeg->AddEntry(h.sideband, "Sideband sub.", "lep");
        signalLeg->AddEntry(h.splot, "sPlot", "lep");
        TLegend* backgroundLeg = nullptr;
        if (showBackgroundProjections) {
            backgroundLeg = new TLegend(0.62, 0.40, 0.95, 0.57);
            backgroundLeg->SetBorderSize(0);
            backgroundLeg->SetFillStyle(0);
            backgroundLeg->SetTextFont(42);
            backgroundLeg->SetTextSize(0.045);
            backgroundLeg->SetHeader("#bf{Background}", "L");
            backgroundLeg->AddEntry(h.backgroundSideband, "Sideband", "lep");
            backgroundLeg->AddEntry(h.backgroundSplot, "sPlot", "lep");
        }

        TLatex cmpLabel;
        cmpLabel.SetNDC();
        cmpLabel.SetTextFont(42);
        cmpLabel.SetTextSize(0.060);
        cmpLabel.DrawLatex(0.18, 0.84, FitParticleLabel(treeName, true));
        const TString mcAgreementLabel = REWEIGHT_MC ? "Rew. MC" : "MC";
        cmpLabel.SetTextSize(0.040);
        if (showComparisonLabel) {
            cmpLabel.DrawLatex(0.18, 0.76,
                               Form("#bf{sPlot-%s (%s%s)}", mcAgreementLabel.Data(),
                                    systemTag.Data(), binLabel.Data()));
        }
        const double agreementY = showComparisonLabel ? 0.70 : 0.76;
        if (agreement.ksPValue >= 0.0) {
            cmpLabel.DrawLatex(0.18, agreementY, Form("#bf{KS=%.3f, p=%.3g}",
                                                      agreement.ksDistance, agreement.ksPValue));
        } else {
            cmpLabel.DrawLatex(0.18, agreementY, "#bf{KS=n/a}");
        }
        if (agreement.ndf > 0) {
            cmpLabel.DrawLatex(0.18, agreementY - 0.06,
                               Form("#bf{#chi^{2}/ndf=%.2f, p=%.3g (ndf=%d)}",
                                    reducedChi2, agreement.chi2PValue, agreement.ndf));
        } else {
            cmpLabel.DrawLatex(0.18, agreementY - 0.06, "#bf{#chi^{2}/ndf=n/a}");
        }
        signalLeg->Draw();
        if (backgroundLeg) backgroundLeg->Draw();

        pBot->cd();
        hRatioSP->SetTitle("");
        hRatioSP->GetYaxis()->SetTitle("sPlot / MC");
        hRatioSP->GetYaxis()->SetTitleSize(0.09);
        hRatioSP->GetYaxis()->SetLabelSize(0.08);
        hRatioSP->GetYaxis()->SetTitleOffset(0.7);
        hRatioSP->GetYaxis()->SetNdivisions(304);
        hRatioSP->GetXaxis()->SetTitleSize(0.11);
        hRatioSP->GetXaxis()->SetLabelSize(0.10);
        hRatioSP->GetXaxis()->SetTitleOffset(1.1);
        hRatioSP->GetYaxis()->SetRangeUser(ratioYmin, ratioYmax);
        hRatioSP->Draw("E1 P");

        TLine* l0 = new TLine(hRatioSP->GetXaxis()->GetXmin(), 1.0, hRatioSP->GetXaxis()->GetXmax(), 1.0);
        l0->SetLineStyle(2);
        l0->SetLineWidth(2);
        l0->SetLineColor(kOrange + 7);
        l0->Draw("SAME");

        c->SaveAs(Form("%s/%s_%s_%s_compare%s.pdf", outDir.Data(), treeName.Data(), nameTag.Data(), h.tag.Data(),
                       REWEIGHT_MC ? Form("_reweighted_%s__weight%s", reweightTag.Data(), selectedWeightParticleTag.Data()) : ""));

        delete l0;
        delete signalLeg;
        delete backgroundLeg;
        delete pTop;
        delete pBot;
        delete c;
        delete hRatioSP;
        delete hWeight;
        delete hMCBand;
    }

    if (!REWEIGHT_MC && writePayload) {
        fWeights->Close();
        delete fWeights;
    }
    for (auto& h : hists) {
        delete h.backgroundSideband;
        delete h.backgroundSplot;
        delete h.sideband;
        delete h.splot;
        delete h.mc;
        delete h.nonPromptMC;
    }
    delete reweightInput.hist;
    delete fitRes;
    delete allPars;

    closeInputFiles();

    if (REWEIGHT_MC) {
        std::cout << "Done. Outputs: " << outDir << "/*.pdf" << std::endl;
    } else if (writePayload) {
        std::cout << "Done. Outputs: " << treeOutDir << "/*.pdf, "
                  << weightOutputPath << std::endl;
    } else {
        std::cout << "Done. Outputs: " << treeOutDir << "/*.pdf" << std::endl;
    }
}
