#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <vector>

#include "../fitER/aux/uti.h"
#include "../plotER/aux/masses.h"
#include "EventWeight.h"

// Event-level weights of the MC, run after flatER on the flat files of one year: the DATA of the year and one MC sample,
// both read before any candidate selection (ntEvent: every event). The MC distributions carry pThatreweight, so a weight
// here multiplies it. The weights of one fit tree and system, in the one place the fit, validation and Acc x Eff read
// them from (EventWeight.h, EventWeightsFile):
//
// One event weight per system, the one of its fits (fitER/fit_inputs.sh, mc_weight):
//   PbPb   weights/<TREE>_<SYSTEM>_eventWeights.root  hWeight_ncoll (pThatXncoll)
//       w(CentBin) = <Ncoll>(CentBin) / <Ncoll> of the MC: the MC, flat in centrality, takes the centrality of a hard
//       process. <Ncoll> from the Glauber table NCOLL_TABLE (glauber/README.md), divided by its pThat-weighted mean over
//       the MC events, so that the weight averages to 1
//   ppRef  weights/<TREE>_<SYSTEM>_eventWeights.root  hWeight_mult (pThatXmult, the multiplicity fit)
//       w(nChargedTracks), data/MC of the normalized distributions (hData_mult, hMC_mult), in bins of at least
//       MIN_MC_EFFECTIVE MC events (pThat-weighted effective count: the bins of the tails are merged)
//   reweighting_comparisons/eventWeights/<TREE>_<SYSTEM>/   the test of the schemes below
//
// The test plots: the MC unweighted ("raw"), with pThatreweight ("pThat") and with pThatreweight times the event weight of
// the system (PbPb pThat X Ncoll, ppRef pThat X mult). The DATA here are every event of the year, mostly background: the
// Ncoll weight is not meant to match them (the signal comparison is the validation, plotER/Validation):
//   event_CentBin          data vs MC raw, pThat, pThat X Ncoll (PbPb only; chi2/ndf of the normalized shapes)
//   event_nChargedTracks   data vs MC raw, pThat, pThat X the event weight
//   candidate_Bpt          MC raw, pThat, pThat X the event weight (no data: its candidates are mostly background; the
//                          log gives the shift of every scheme relative to pThat)
//   candidate_Bmass        the same, in the window of the MC signal-shape fit (MC_MASS_WINDOW): does the weight change
//                          the signal shape the fit takes from the MC (log: mean and RMS of every scheme)
//   candidate_Bchi2Prob    the same, for the vertex probability
//
// root -l -b -q 'EventWeights.C("ntKp","PbPb25","/eos/user/h/hmarques/RUN3_Data_MC_sharing/Bmesons/PbPb25/flat_ntKp_PbPb25_DATA.root","/eos/user/h/hmarques/RUN3_Data_MC_sharing/Bmesons/PbPb23/flat_ntKp_PbPb23_MC.root")'

// <Ncoll> per 1% centrality class (hNcoll_cent), the Run 3 Glauber table (glauber/README.md)
static const TString NCOLL_TABLE = "/eos/user/h/hmarques/Analysis_CODES/flatER/glauber/Ncoll_PbPb_5p36TeV.root";

// the smallest effective MC statistics of a multiplicity bin of the weight: ~10% statistical precision of each weight
static const double MIN_MC_EFFECTIVE = 100.0;

// candidate_Bmass: the window of the MC signal-shape fit of every tree, {peak, half width}
// (fitER/combinedANA/roofitCombined.h, TreeSetup peak and signalHalfWidth)
static const std::map<TString, std::pair<double, double>> MC_MASS_WINDOW = {
    {"ntmix_X3872", {X3872_MASS, 0.035}}, {"ntmix_PSI2S", {PSI2S_MASS, 0.03}}, {"ntKp", {Bu_MASS, 0.1}},
    {"ntKstar", {Bd_MASS, 0.07}}, {"ntphi", {Bs_MASS, 0.07}},
};

struct EventVar {
    TString name;
    TString title;
    int nbins;
    double min, max;
};

// data/MC of the normalized histograms, bin by bin (under- and overflow included); 0 where the MC is empty (no MC
// event takes the weight there)
static TH1* RatioWeight(const TH1* data, const TH1* mc, const TString& name)
{
    TH1* w = static_cast<TH1*>(data->Clone(name));
    w->SetDirectory(nullptr);
    w->Reset("ICES");
    for (int b = 0; b < data->GetNcells(); ++b) {
        if (mc->GetBinContent(b) <= 0.0) continue;
        w->SetBinContent(b, data->GetBinContent(b) / mc->GetBinContent(b));
    }
    return w;
}

static double Chi2Ndf(const TH1* a, const TH1* b)
{
    double chi2 = 0.0;
    int n = 0;
    for (int i = 1; i <= a->GetNbinsX(); ++i) {
        const double var = a->GetBinError(i) * a->GetBinError(i) + b->GetBinError(i) * b->GetBinError(i);
        if (var <= 0.0) continue;
        chi2 += std::pow(a->GetBinContent(i) - b->GetBinContent(i), 2) / var;
        ++n;
    }
    return n > 1 ? chi2 / (n - 1) : -1.0;
}

void EventWeights(TString TREE, TString SYSTEM, TString DATA, TString MC)
{
    gStyle->SetOptStat(0);
    const TString stem = TREE + "_" + SYSTEM;
    const TString plotDir = "reweighting_comparisons/eventWeights/" + stem;
    gSystem->mkdir(plotDir, true);

    TFile* fData = TFile::Open(DATA);
    TFile* fMC = TFile::Open(MC);
    TTree* evData = fData->Get<TTree>("ntEvent");
    TTree* evMC = fMC->Get<TTree>("ntEvent");
    TTree* candMC = fMC->Get<TTree>(TREE);

    // binning: nChargedTracks up to the largest value of data and MC (PbPb ~10^4, ppRef ~10^2)
    const double multMax = 1.001 * std::max(evData->GetMaximum("nChargedTracks"), evMC->GetMaximum("nChargedTracks"));
    TH1D hDataMultFine("hData_mult_fine", ";N_{trk}^{corr};Normalized", 200, 0, multMax);
    TH1D hMCMultFine("hMC_mult_fine", ";N_{trk}^{corr};Normalized", 200, 0, multMax);
    for (TH1* h : std::vector<TH1*>{&hDataMultFine, &hMCMultFine}) {
        h->SetDirectory(nullptr);
        h->Sumw2();
    }

    // the event variables of the test: data histograms filled in the same loop
    const std::vector<EventVar> eventVars = {
        {"CentBin", "Centrality (%)", 50, 0, 100},
        {"nChargedTracks", "N_{trk}^{corr}", 50, 0, multMax},
    };
    const bool hasCentrality = evData->GetMaximum("CentBin") > 0;  // ppRef: CentBin = 0 for every event
    const std::vector<TString> schemes = {"raw", "pThat", hasCentrality ? "pThat X Ncoll" : "pThat X mult"};
    const int colors[] = {kGray + 1, kBlue + 1, hasCentrality ? kGreen + 2 : kRed + 1};

    std::vector<TH1D*> dataVar;
    for (const EventVar& v : eventVars) {
        dataVar.push_back(new TH1D("hDataVar_" + v.name, ";" + v.title + ";Normalized", v.nbins, v.min, v.max));
        dataVar.back()->SetDirectory(nullptr);
        dataVar.back()->Sumw2();
    }

    // DATA: every event
    {
        Int_t cent;
        Float_t mult;
        evData->SetBranchStatus("*", 0);
        for (const char* b : {"CentBin", "nChargedTracks"}) evData->SetBranchStatus(b, 1);
        evData->SetBranchAddress("CentBin", &cent);
        evData->SetBranchAddress("nChargedTracks", &mult);
        for (Long64_t i = 0; i < evData->GetEntries(); ++i) {
            evData->GetEntry(i);
            hDataMultFine.Fill(mult);
            const double values[] = {double(cent), mult};
            for (size_t k = 0; k < eventVars.size(); ++k) dataVar[k]->Fill(values[k]);
        }
    }

    // the Glauber table: <Ncoll> of every 1% class, i.e. of every CentBin
    std::unique_ptr<TH1> wNcoll;
    if (hasCentrality) {
        std::unique_ptr<TFile> fNcoll(TFile::Open(NCOLL_TABLE));
        wNcoll.reset(static_cast<TH1*>(fNcoll->Get("hNcoll_cent")->Clone("hWeight_ncoll")));
        wNcoll->SetDirectory(nullptr);
    }

    // MC: every event, weighted by pThatreweight
    struct McEvent { Int_t cent; Float_t mult; Double_t pthatW; };
    double sumPThat = 0.0, sumPThatNcoll = 0.0;
    std::vector<McEvent> mcEvents(evMC->GetEntries());
    {
        McEvent e;
        evMC->SetBranchStatus("*", 0);
        for (const char* b : {"CentBin", "nChargedTracks", "pThatreweight"}) evMC->SetBranchStatus(b, 1);
        evMC->SetBranchAddress("CentBin", &e.cent);
        evMC->SetBranchAddress("nChargedTracks", &e.mult);
        evMC->SetBranchAddress("pThatreweight", &e.pthatW);
        for (Long64_t i = 0; i < evMC->GetEntries(); ++i) {
            evMC->GetEntry(i);
            mcEvents[i] = e;
            hMCMultFine.Fill(e.mult, e.pthatW);
            sumPThat += e.pthatW;
            if (hasCentrality) sumPThatNcoll += e.pthatW * wNcoll->GetBinContent(wNcoll->FindFixBin(e.cent));
        }
    }
    // the Ncoll weight averages to 1 over the MC events
    if (hasCentrality) {
        wNcoll->Scale(sumPThat / sumPThatNcoll);
        wNcoll->SetTitle(";Centrality (%);<N_{coll}> / <N_{coll}>_{MC}");
        std::cout << "[EventWeights] <Ncoll> of the MC events " << sumPThatNcoll / sumPThat << " (" << NCOLL_TABLE << ")" << std::endl;
    }

    // multiplicity bins: the fine bins merged from low to high until each holds MIN_MC_EFFECTIVE effective MC events
    // ((sum w)^2 / sum w^2); a last bin short of it joins the previous one
    std::vector<double> multEdges = {hMCMultFine.GetXaxis()->GetXmin()};
    double sumW = 0.0, sumW2 = 0.0;
    for (int b = 1; b <= hMCMultFine.GetNbinsX(); ++b) {
        sumW += hMCMultFine.GetBinContent(b);
        sumW2 += std::pow(hMCMultFine.GetBinError(b), 2);
        if (sumW2 > 0.0 && sumW * sumW / sumW2 >= MIN_MC_EFFECTIVE) {
            multEdges.push_back(hMCMultFine.GetXaxis()->GetBinUpEdge(b));
            sumW = sumW2 = 0.0;
        }
    }
    if (multEdges.back() < hMCMultFine.GetXaxis()->GetXmax()) {
        if (multEdges.size() > 2) multEdges.pop_back();
        multEdges.push_back(hMCMultFine.GetXaxis()->GetXmax());
    }
    TH1* hDataMult = hDataMultFine.Rebin(multEdges.size() - 1, "hData_mult", multEdges.data());
    TH1* hMCMult = hMCMultFine.Rebin(multEdges.size() - 1, "hMC_mult", multEdges.data());
    hDataMult->SetDirectory(nullptr);
    hMCMult->SetDirectory(nullptr);
    std::cout << "[EventWeights] multiplicity weight in " << multEdges.size() - 1 << " bins (fine: 200)" << std::endl;

    for (TH1* h : std::vector<TH1*>{hDataMult, hMCMult}) h->Scale(1.0 / h->Integral(0, -1));
    TH1* wMult = RatioWeight(hDataMult, hMCMult, "hWeight_mult");

    // the full MC weight of a scheme: 1 (raw), pThatreweight, pThatreweight x the event weight of the system
    auto schemeWeight = [&](int s, double pthatW, int cent, double mult) {
        if (s == 0) return 1.0;
        if (s == 2) return pthatW * (hasCentrality ? wNcoll->GetBinContent(wNcoll->FindFixBin(cent))
                                                   : wMult->GetBinContent(wMult->FindFixBin(mult)));
        return pthatW;
    };

    // the cost of every event weight: the largest weight and the effective MC statistics, N_eff/N = (sum w)^2 / (N sum w^2)
    std::cout << "[EventWeights] " << stem << ": event weights (times pThatreweight, not included here)" << std::endl;
    for (size_t s = 2; s < schemes.size(); ++s) {
        double sum = 0.0, sum2 = 0.0, wMax = 0.0;
        for (const McEvent& e : mcEvents) {
            const double w = schemeWeight(s, 1.0, e.cent, e.mult);
            sum += w;
            sum2 += w * w;
            wMax = std::max(wMax, w);
        }
        std::cout << Form("  %-13s max %8.1f  N_eff/N %.3f", schemes[s].Data(), wMax, sum * sum / sum2 / mcEvents.size()) << std::endl;
    }

    // event variables: MC of every scheme against data
    std::vector<std::vector<TH1D*>> mcVar(schemes.size());
    for (size_t s = 0; s < schemes.size(); ++s) {
        for (size_t k = 0; k < eventVars.size(); ++k) {
            mcVar[s].push_back(static_cast<TH1D*>(dataVar[k]->Clone(Form("hMCVar_%s_%zu", eventVars[k].name.Data(), s))));
            mcVar[s].back()->SetDirectory(nullptr);
            mcVar[s].back()->Reset("ICES");
        }
        for (const McEvent& e : mcEvents) {
            const double w = schemeWeight(s, e.pthatW, e.cent, e.mult);
            const double values[] = {double(e.cent), e.mult};
            for (size_t k = 0; k < eventVars.size(); ++k) mcVar[s][k]->Fill(values[k], w);
        }
    }
    for (TH1D* h : dataVar) h->Scale(1.0 / h->Integral());
    for (auto& v : mcVar) for (TH1D* h : v) h->Scale(1.0 / h->Integral());

    // candidate pT, mass and vertex probability of the MC: the shift of every scheme relative to pThat alone
    const std::vector<EventVar> candVars = {
        {"Bpt", "p_{T} [GeV]", 43, 7, 50},
        {"Bmass", "m [GeV]", 70, MC_MASS_WINDOW.at(TREE).first - MC_MASS_WINDOW.at(TREE).second,
         MC_MASS_WINDOW.at(TREE).first + MC_MASS_WINDOW.at(TREE).second},
        {"Bchi2Prob", "Vertex #chi^{2} probability", 50, 0, 1},
    };
    std::vector<std::vector<TH1D*>> candHist(schemes.size());
    {
        Int_t cent;
        Float_t mult;
        Double_t pthatW;
        std::vector<Float_t> values(candVars.size());
        candMC->SetBranchStatus("*", 0);
        for (const char* b : {"CentBin", "nChargedTracks", "pThatreweight", "Bpt", "Bmass", "Bchi2Prob"}) candMC->SetBranchStatus(b, 1);
        candMC->SetBranchAddress("CentBin", &cent);
        candMC->SetBranchAddress("nChargedTracks", &mult);
        candMC->SetBranchAddress("pThatreweight", &pthatW);
        candMC->SetBranchAddress("Bpt", &values[0]);
        candMC->SetBranchAddress("Bmass", &values[1]);
        candMC->SetBranchAddress("Bchi2Prob", &values[2]);
        for (size_t s = 0; s < schemes.size(); ++s) {
            for (const EventVar& v : candVars) {
                candHist[s].push_back(new TH1D(Form("hCand_%zu_%zu", s, candHist[s].size()), ";" + v.title + ";Normalized", v.nbins, v.min, v.max));
                candHist[s].back()->SetDirectory(nullptr);
                candHist[s].back()->Sumw2();
            }
        }
        for (Long64_t i = 0; i < candMC->GetEntries(); ++i) {
            candMC->GetEntry(i);
            for (size_t s = 0; s < schemes.size(); ++s) {
                const double w = schemeWeight(s, pthatW, cent, mult);
                for (size_t k = 0; k < candVars.size(); ++k) candHist[s][k]->Fill(values[k], w);
            }
        }
        for (auto& v : candHist) for (TH1D* h : v) h->Scale(1.0 / h->Integral());
    }

    // plots: the MC of every scheme (raw, pThat, pThat X the event weight), over the data for the event variables
    auto drawSet = [&](const TString& name, TH1D* data, const std::vector<TH1D*>& curves) {
        TCanvas c("c_" + name, "", 760, 650);
        c.SetLeftMargin(0.14);
        c.SetRightMargin(0.04);
        double yMax = data ? data->GetMaximum() : 0.0;
        for (TH1D* h : curves) yMax = std::max(yMax, h->GetMaximum());
        TLegend leg(0.50, 0.68, 0.94, 0.90);
        leg.SetBorderSize(0);
        leg.SetFillStyle(0);
        leg.SetTextSize(0.034);
        if (data) {
            data->SetMarkerStyle(20);
            data->SetMarkerSize(0.7);
            data->SetLineColor(kBlack);
            leg.AddEntry(data, "Data", "lep");
        }
        for (size_t s = 0; s < curves.size(); ++s) {
            curves[s]->SetLineColor(colors[s]);
            curves[s]->SetLineWidth(2);
            if (s == 0) curves[s]->SetLineStyle(2);
            curves[s]->SetMaximum(1.5 * yMax);   // a centred peak stays below the legend
            curves[s]->SetMinimum(0.0);
            curves[s]->Draw(s == 0 ? "HIST" : "HIST SAME");
            leg.AddEntry(curves[s], "MC " + schemes[s], "l");
        }
        if (data) data->Draw("E SAME");
        leg.Draw();
        TLatex label;  // top left: the particle and the system
        label.SetNDC();
        label.SetTextFont(42);
        label.SetTextSize(0.050);
        label.DrawLatex(0.18, 0.84, FitParticleLabel(TREE, true));
        label.SetTextSize(0.036);
        label.DrawLatex(0.18, 0.78, TString(SYSTEM).ReplaceAll("_nonPrompt", " non-prompt"));
        c.SaveAs(plotDir + "/" + name + ".pdf");
    };

    std::cout << "[EventWeights] " << stem << ": chi2/ndf of the event variables, data vs MC" << std::endl;
    for (size_t k = 0; k < eventVars.size(); ++k) {
        const bool isCent = eventVars[k].name == "CentBin";
        if (isCent && !hasCentrality) continue;
        std::vector<TH1D*> curves;
        TString line = Form("  %-22s", eventVars[k].name.Data());
        for (size_t s = 0; s < schemes.size(); ++s) {
            curves.push_back(mcVar[s][k]);
            line += Form("  %s %8.1f", schemes[s].Data(), Chi2Ndf(dataVar[k], mcVar[s][k]));
        }
        std::cout << line << std::endl;
        drawSet("event_" + eventVars[k].name, dataVar[k], curves);
    }
    std::cout << "[EventWeights] " << stem << ": largest shift of the MC candidate variables relative to pThat alone" << std::endl;
    for (size_t k = 0; k < candVars.size(); ++k) {
        const TH1D* ref = candHist[1][k];
        TString line = Form("  %-8s pThat mean %.4f RMS %.4f |", candVars[k].name.Data(), ref->GetMean(), ref->GetRMS());
        for (int s : {0, 2}) {  // raw, pThat X the event weight, relative to pThat
            double shift = 0.0;
            for (int b = 1; b <= candHist[1][k]->GetNbinsX(); ++b) {
                if (candHist[1][k]->GetBinContent(b) > 0.01 * candHist[1][k]->GetMaximum())
                    shift = std::max(shift, std::abs(candHist[s][k]->GetBinContent(b) / candHist[1][k]->GetBinContent(b) - 1.0));
            }
            line += Form("  %s: max bin %5.1f%%, mean %+.4f, RMS %+.2f%% |", schemes[s].Data(), 100.0 * shift,
                         candHist[s][k]->GetMean() - ref->GetMean(), 100.0 * (candHist[s][k]->GetRMS() / ref->GetRMS() - 1.0));
        }
        std::cout << line << std::endl;
        TString name = candVars[k].name;
        name.ReplaceAll("abs(", "").ReplaceAll(")", "");
        drawSet("candidate_" + name, nullptr, {candHist[0][k], candHist[1][k], candHist[2][k]});
    }

    TFile out(EventWeightsFile(TREE, SYSTEM), "RECREATE");
    if (hasCentrality) {
        wNcoll->Write();
        TNamed("ncollTable", NCOLL_TABLE.Data()).Write();
    } else {
        for (TH1* h : {wMult, hDataMult, hMCMult}) h->Write();
    }
    TNamed("inputData", DATA.Data()).Write();
    TNamed("inputMC", MC.Data()).Write();
    TNamed("mcBaseWeight", "pThatreweight").Write();
    TNamed("variables", "CentBin, nChargedTracks (event level, ntEvent, before any candidate selection)").Write();
    out.Close();
    std::cout << "[EventWeights] wrote " << EventWeightsFile(TREE, SYSTEM) << " and " << plotDir << "/" << std::endl;
}
