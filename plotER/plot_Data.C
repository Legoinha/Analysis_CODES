#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TH1F.h>
#include <TBox.h>
#include <TLine.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TObjString.h>
#include <TSystem.h>
#include <TStyle.h>
#include <iostream>
#include <vector>
#include <algorithm>

#include "aux/parameters.h"
#include "aux/masses.h"

// The DATA mass spectrum of one tree under the selection of the fits: one Punzi record per sample (selectionER/optimalCUT/
// <record tree>/<case>/<tag>/punzi_summary.root, the one fitER/fit_inputs.sh read_record finds for a tree and system),
// its scored DATA file (metadata data_file) cut at the pre-cut and pT range of the inclusive bin with the working point of
// each pT bin of the scan in that bin; several records (the PbPb years) add up. systemNAME labels the plot.
//   root -l -b -q 'plot_Data.C("ntKp", "PbPb23", {"/eos/user/h/hmarques/Analysis_CODES/selectionER/optimalCUT/ntKp/PbPb23/xgb_external/punzi_summary.root"})'
void plot_Data(TString TREE, TString systemNAME, std::vector<TString> RECORDS){
    gStyle->SetOptStat(0);

    struct Sample { TString file; TString cut; };
    std::vector<Sample> samples;
    for (const TString& record : RECORDS) {
        TFile f(record);
        TTree* rows = f.Get<TTree>("punziResults");
        TString* preCut = nullptr;
        TString* binCut = nullptr;
        Bool_t inclusive;
        double workingPoint;
        rows->SetBranchAddress("preCut", &preCut);
        rows->SetBranchAddress("binCut", &binCut);
        rows->SetBranchAddress("inclusive", &inclusive);
        rows->SetBranchAddress("workingPoint", &workingPoint);
        TString inclusiveCut, bins;
        for (Long64_t e = 0; e < rows->GetEntries(); ++e) {
            rows->GetEntry(e);
            if (inclusive) inclusiveCut = *preCut;
            else bins += Form("%s((%s) && (Prediction > %g))", bins.IsNull() ? "" : " || ", binCut->Data(), workingPoint);
        }
        samples.push_back({f.Get<TObjString>("metadata/data_file")->GetString(), Form("(%s) && (%s)", inclusiveCut.Data(), bins.Data())});
    }
    const TString dataTree = TREE.BeginsWith("ntmix") ? "ntmix" : TREE;

    // Create a canvas to draw the histogram
    TCanvas *canvas = new TCanvas("canvas", "Bmass Distribution", 600, 600);
    canvas->SetLeftMargin(0.15); // or try 0.18 for more space

    // Define histogram parameters
    double hist_Xlow = 5;     // Minimum Bmass
    double hist_Xhigh = 6;  // Maximum Bmass
    if (TREE.BeginsWith("ntmix")){hist_Xlow = 3.6; hist_Xhigh = 4.0;}
    int nbinsmasshisto = 40;    
    double bin_length_MEV = (hist_Xhigh - hist_Xlow)*1000 / nbinsmasshisto;

    TString Xlabel;
    if (TREE.BeginsWith("ntmix")) {Xlabel = "m_{J/#Psi #pi^{+} #pi^{-}} (GeV)";} 
    else if (TREE == "ntphi")  {Xlabel = "m_{J/#Psi K^{+} K^{-}} (GeV)";    }
    else if (TREE == "ntKp")   {Xlabel = "m_{J/#Psi K^{+}} (GeV)";          }
    else if (TREE == "ntKstar"){Xlabel = "m_{J/#Psi K^{+} #pi^{-}} (GeV)";  }

    // Create an histogram for Bmass
    TH1F *hist_Bmass = new TH1F("hist_Bmass", Form("; %s ; Entries / %.1f MeV", Xlabel.Data(), bin_length_MEV), nbinsmasshisto, hist_Xlow, hist_Xhigh);

    for (const Sample& sample : samples) {
        TFile scored(sample.file);
        scored.Get<TTree>(dataTree)->Draw(Form("Bmass >> h_file(%d, %g, %g)", nbinsmasshisto, hist_Xlow, hist_Xhigh), sample.cut, "goff");
        TH1* h_file = scored.Get<TH1>("h_file");
        cout << sample.file << "\n  cut: " << sample.cut << "\n  entries: " << h_file->GetEntries() << std::endl;
        hist_Bmass->Add(h_file);
    }
    // Customize the histogram
    hist_Bmass->SetLineColor(kBlack);
    hist_Bmass->SetLineWidth(1);
    hist_Bmass->SetFillColor(kBlack);    
    hist_Bmass->SetFillStyle(3017); 
    hist_Bmass->SetMinimum(0.0);
    hist_Bmass->Draw("");

    // Print system and number of entries in top right corner
    int nentries = hist_Bmass->GetEntries();
    TLatex* sys_entries = new TLatex(0.2, 0.88, Form("%s, N = %d", systemNAME.Data(), nentries));
	sys_entries->SetNDC();
	sys_entries->SetTextAlign(13);
	sys_entries->SetTextFont(42);
	sys_entries->SetTextSize(0.035);
	sys_entries->SetLineWidth(2);
	sys_entries->Draw();

    if (TREE.BeginsWith("ntmix")) {
        const double yMin = 0.0;
        const double yMax = hist_Bmass->GetMaximum() * 1.02;

        TLine *lineX = new TLine(X3872_MASS, yMin, X3872_MASS, yMax);
        lineX->SetLineStyle(2);
        lineX->SetLineColor(kOrange-3);
        lineX->SetLineWidth(2);
        lineX->Draw("same");

        TLine *linePSI = new TLine(PSI2S_MASS, yMin, PSI2S_MASS, yMax);
        linePSI->SetLineStyle(2);
        linePSI->SetLineColor(kOrange-2);
        linePSI->SetLineWidth(2);
        linePSI->Draw("same");
    }

    gPad->Update();

    // Save the canvas as an image
    canvas->SaveAs(Form("DATA_%s_%s_Bmass.pdf", systemNAME.Data(), TREE.Data()));

    // Clean up
    delete hist_Bmass;
    delete canvas;
}
