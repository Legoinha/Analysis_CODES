#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TObjString.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <TTreeFormula.h>

#include <iostream>
#include <vector>

#include "../../fitER/aux/uti.h"
#include "../../flatER/EventWeight.h"

// The classifier score (Prediction) of the MC in the selection of the inclusive fit, under pThatreweight (the ML training)
// and the event weight of the system (flatER/EventWeight.h): PbPb pThatXncoll (every PbPb fit), ppRef pThatXmult (the
// multiplicity fit), with the event weights of the tree and system of the fit. Run by run_DataSIGNAL_VS_MC.sh with the nominal validation:
//   Compare_<system>/<tree>/<tree>_<system>_Prediction_eventWeights.pdf
void MLScore_EventWeights(TString modelPath, TString treeName, TString systemTag)
{
    gStyle->SetOptStat(0);
    TFile model(modelPath, "READ");
    const TString mcPath = model.Get<TObjString>("inputMC")->GetString();
    const TString fitTree = model.Get<TObjString>("treeName")->GetString();
    const TString fitSystem = model.Get<TObjString>("systemName")->GetString();
    const TString fitVariable = model.Get<TObjString>("variableName")->GetString();
    const TH1* bins = model.Get<TH1>("analysisVarBins");
    const TString selection = Form("(%s) && (abs(%s)>=%0.17g && abs(%s)<%0.17g)",
                                   model.Get<TObjString>("selectionCut")->GetString().Data(), fitVariable.Data(),
                                   bins->GetXaxis()->GetXmin(), fitVariable.Data(), bins->GetXaxis()->GetXmax());

    TFile mcFile(mcPath, "READ");
    gROOT->cd();
    TTree* mc = mcFile.Get<TTree>(treeName)->CopyTree(selection);
    std::cout << "[MLScore_EventWeights] " << mc->GetEntries() << " MC candidates of " << mcPath << std::endl;

    const std::vector<TString> schemes = {"pThatreweight", fitSystem.BeginsWith("PbPb") ? "pThatXncoll" : "pThatXmult"};
    const int colors[] = {kBlack, kRed + 1};
    std::vector<EventWeight> weights;
    std::vector<TH1D*> hists;
    for (const TString& scheme : schemes) {
        weights.push_back(LoadEventWeight(scheme, fitTree, fitSystem));
        hists.push_back(new TH1D("hScore_" + scheme, ";Classifier score;Normalized", 50, mc->GetMinimum("Prediction"), 1.0));
        hists.back()->Sumw2();
    }
    TTreeFormula score("score", "Prediction", mc);
    TTreeFormula pThat("pThat", "pThatreweight", mc);
    TTreeFormula eventVariable("eventVariable", weights[1].variable, mc);  // CentBin (Ncoll) or nChargedTracks (mult)
    for (Long64_t entry = 0; entry < mc->GetEntries(); ++entry) {
        mc->LoadTree(entry);
        for (TTreeFormula* f : {&score, &pThat, &eventVariable}) f->GetNdata();
        hists[0]->Fill(score.EvalInstance(), pThat.EvalInstance());
        hists[1]->Fill(score.EvalInstance(), pThat.EvalInstance() * weights[1](eventVariable.EvalInstance()));
    }

    TCanvas c("c_score", "", 760, 720);
    TPad top("top", "", 0, 0.30, 1, 1), bottom("bottom", "", 0, 0, 1, 0.30);
    top.SetBottomMargin(0.015);
    top.SetLeftMargin(0.14);
    top.SetRightMargin(0.04);
    bottom.SetTopMargin(0.0);
    bottom.SetBottomMargin(0.34);
    bottom.SetLeftMargin(0.14);
    bottom.SetRightMargin(0.04);
    top.Draw();
    bottom.Draw();
    top.cd();
    TLegend leg(0.18, 0.62, 0.62, 0.86);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextSize(0.040);
    leg.SetHeader(FitParticleLabel(treeName, true) + ", MC", "L");
    double yMax = 0.0;
    for (TH1D* h : hists) {
        h->Scale(1.0 / h->Integral());
        yMax = std::max(yMax, h->GetMaximum());
    }
    std::vector<TH1D*> ratios;
    for (size_t s = 0; s < schemes.size(); ++s) {
        hists[s]->SetLineColor(colors[s]);
        hists[s]->SetMarkerColor(colors[s]);
        hists[s]->SetLineWidth(2);
        hists[s]->SetMaximum(1.4 * yMax);
        hists[s]->SetMinimum(0.0);
        hists[s]->GetXaxis()->SetLabelSize(0.0);
        hists[s]->Draw(s == 0 ? "HIST" : "HIST SAME");
        leg.AddEntry(hists[s], Form("%s (mean %.5f)", schemes[s].Data(), hists[s]->GetMean()), "l");
        ratios.push_back(static_cast<TH1D*>(hists[s]->Clone("ratio_" + schemes[s])));
        ratios.back()->Divide(hists[0]);
    }
    leg.Draw();
    DrawCmsHeader(&top, systemTag);
    bottom.cd();
    ratios[1]->SetTitle(";Classifier score;Weight / pThat");
    ratios[1]->GetYaxis()->SetRangeUser(0.5, 1.5);
    ratios[1]->GetYaxis()->SetTitleSize(0.10);
    ratios[1]->GetYaxis()->SetTitleOffset(0.55);
    ratios[1]->GetYaxis()->SetLabelSize(0.09);
    ratios[1]->GetYaxis()->SetNdivisions(505);
    ratios[1]->GetXaxis()->SetTitleSize(0.12);
    ratios[1]->GetXaxis()->SetLabelSize(0.10);
    ratios[1]->Draw("E");
    TLine one(ratios[1]->GetXaxis()->GetXmin(), 1.0, ratios[1]->GetXaxis()->GetXmax(), 1.0);
    one.SetLineStyle(2);
    one.Draw();
    const TString outDir = Form("Compare_%s/%s", systemTag.Data(), treeName.Data());
    gSystem->mkdir(outDir, true);
    c.SaveAs(Form("%s/%s_%s_Prediction_eventWeights.pdf", outDir.Data(), treeName.Data(), systemTag.Data()));
}
