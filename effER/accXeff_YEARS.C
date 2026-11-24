#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TPad.h"
#include "TString.h"
#include "TStyle.h"

#include <algorithm>
#include <vector>

#include "aux/plot.h"

// The nominal Acc x Eff correction (2D raw sPlot, <1/(Acc x Eff)>) of every year of one tree in one plot, with the
// styling of the comparison plots (accXeff_COMPARISONS.C) and no ratio panel:
//   output/<TREE>/run3_Acc_Eff_comp_<VAR>.pdf
// Each year must have run accXeff_READ.C(TREE, YEAR, VAR, "sPlot", "2D", "raw"). MAPS = "binned": the same with the maps of
// each VAR bin (centMultBinned/, its accXeff_READ.C with MAPS "binned"), centMultBinned/output/<TREE>/run3_Acc_Eff_comp_<VAR>.pdf
// root -l -b -q 'accXeff_YEARS.C("ntKp","CentBin",{"PbPb23","PbPb24","PbPb25","PbPb26"},"binned")'
//
// root -l -b -q 'accXeff_YEARS.C("ntKp")'
// root -l -b -q 'accXeff_YEARS.C("ntmix_X3872","Bpt",{"PbPb23","PbPb24","PbPb25"})'
void accXeff_YEARS(TString treename = "ntKp",
                   TString VAR = "Bpt",
                   std::vector<TString> YEARS = {"PbPb23", "PbPb24", "PbPb25", "PbPb26"},
                   TString MAPS = "")
{
    gStyle->SetOptStat(0);
    const TString outputDir = MAPS == "binned" ? "centMultBinned/output" : "output";
    const TString mapsTag = MAPS == "binned" ? "_binned" : "";
    TString axisTitle;
    if (VAR == "Bpt") axisTitle = "p_{T} [GeV]";
    if (VAR == "By") axisTitle = "|y|";
    if (VAR == "nChargedTracks") axisTitle = "N_{trk}";
    if (VAR == "CentBin") axisTitle = "Centrality (%)";
    const int colors[] = {kBlack, kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1};
    const int markers[] = {20, 21, 22, 33, 34};

    std::vector<TH1D*> averages;
    double maxCorrection = 0.0;
    for (const TString& year : YEARS) {
        TFile input(Form("%s/%s/%s/ROOTs/%s_%s_%s_2D_raw_sPlot%s_CorrectedYields.root", outputDir.Data(),
                         treename.Data(), year.Data(), treename.Data(), year.Data(), VAR.Data(), mapsTag.Data()), "READ");
        TH1D* average = static_cast<TH1D*>(input.Get("hAvg_Inv_EffxAcc")->Clone(Form("hAvg_%s", year.Data())));
        average->SetDirectory(nullptr);
        averages.push_back(average);
        for (int bin = 1; bin <= average->GetNbinsX(); ++bin) {
            maxCorrection = std::max(maxCorrection, average->GetBinContent(bin) + average->GetBinError(bin));
        }
    }

    TH1D* frame = static_cast<TH1D*>(averages[0]->Clone("hFrameYears"));
    frame->SetDirectory(nullptr);
    frame->Reset("ICES");
    frame->SetTitle(Form(";%s;<#frac{1}{#alpha#times#varepsilon}>", axisTitle.Data()));
    frame->SetMinimum(0.0);
    frame->SetMaximum(1.6 * maxCorrection);   // the points stay below the legend
    frame->GetXaxis()->SetLabelSize(0.038);
    frame->GetXaxis()->SetTitleSize(0.040);
    frame->GetYaxis()->SetTitleOffset(1.55);
    frame->GetYaxis()->SetTitleSize(0.040);
    frame->GetYaxis()->SetLabelSize(0.038);

    TCanvas canvas("c_run3_Acc_Eff_comp", "", 760, 720);
    TPad pad("p1", "p1", 0., 0., 1., 1.);
    pad.SetBorderMode(1);
    pad.SetFrameBorderMode(0);
    pad.SetBorderSize(2);
    pad.SetBottomMargin(0.10);
    pad.SetLeftMargin(0.14);
    pad.SetRightMargin(0.04);
    pad.Draw();
    pad.cd();
    frame->Draw("AXIS");
    TLegend legend(0.62, 0.88 - 0.055 * YEARS.size(), 0.90, 0.88);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextFont(42);
    legend.SetTextSize(0.040);
    legend.SetHeader(MAPS == "binned" ? "2D sPlot, maps per bin" : "2D sPlot (nominal)", "C");
    for (size_t k = 0; k < YEARS.size(); ++k) {
        averages[k]->SetLineColor(colors[k % 5]);
        averages[k]->SetMarkerColor(colors[k % 5]);
        averages[k]->SetMarkerStyle(markers[k % 5]);
        averages[k]->SetMarkerSize(1.0);
        averages[k]->SetLineWidth(2);
        averages[k]->Draw("E1 SAME");
        legend.AddEntry(averages[k], YEARS[k], "lep");
    }
    legend.Draw();
    TLatex label;
    label.SetNDC();
    label.SetTextFont(42);
    label.SetTextSize(0.052);
    label.DrawLatex(0.18, 0.84, FitParticleLabel(treename, true));   // top left
    canvas.SaveAs(Form("%s/%s/run3_Acc_Eff_comp_%s.pdf", outputDir.Data(), treename.Data(), VAR.Data()));

    for (TH1D* average : averages) delete average;
    delete frame;
}
