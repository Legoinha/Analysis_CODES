#pragma once

#include "TFile.h"
#include "TH1.h"
#include "TNamed.h"
#include "TObjString.h"
#include "TString.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

#include "plot.h"   // EffCase/EffResult, SaveEffVariationSystematics, GetAccEffSetup, FitParticleLabel
#include "../../flatER/EventWeight.h"

// The Acc x Eff in the bins of an event variable (CentBin or nChargedTracks): the analysis bins and the generator-event
// link of the binned maps (accXeff_MAPS_binned.C; centMultBinned/README.md).

// The bins of the analysis variable: the binned fit of the variable (analysisVarBins).
inline std::vector<double> AnalysisBins(TFile* fit)
{
    TH1* h = fit->Get<TH1>("analysisVarBins");
    std::vector<double> bins;
    for (int b = 1; b <= h->GetNbinsX(); ++b) bins.push_back(h->GetXaxis()->GetBinLowEdge(b));
    bins.push_back(h->GetXaxis()->GetBinUpEdge(h->GetNbinsX()));
    return bins;
}

// The analysis bin (0..n-1) of |value|, as the fit cut abs(VAR) >= low && abs(VAR) < high; -1 outside.
inline int AnalysisBin(const std::vector<double>& bins, double value)
{
    const double v = std::abs(value);
    if (v < bins.front() || v >= bins.back()) return -1;
    return static_cast<int>(std::upper_bound(bins.begin(), bins.end(), v) - bins.begin()) - 1;
}

// The name of the bins of an analysis variable in a title: "sum of the p_{T} bins"
inline TString BinsName(const TString& var)
{
    return std::map<TString, TString>{{"Bpt", "p_{T}"}, {"nChargedTracks", "N_{trk}"}, {"CentBin", "centrality"}}.at(var);
}

inline TString BinLabel(const TString& var, double low, double high)
{
    if (var == "CentBin") return Form("%g-%g%%", low, high);
    if (var == "nChargedTracks") return Form("%g #leq N_{trk} < %g", low, high);
    if (var == "Bpt") return Form("%g #leq p_{T} < %g GeV", low, high);
    return Form("%g #leq %s < %g", low, var.Data(), high);
}

// The ntEvent row of every ntGen row of a flat MC. Flat_TREEs.C fills ntGen in the order of the input events and ntEvent
// with one row per input event (eventIndex = row); both carry the pthat and pThat campaign (pThats) of the event, so row g
// of ntGen belongs to the first event, at or after the event of row g-1, with its pthat and pThats. Checked 2026-11-20 on
// the PbPb23 B MC and the ppRef X(3872)/psi(2S) MC: every row matched, the event of every reconstructed candidate holds a
// generated B within 10% of its pT (>= 99.99%); consecutive events with the same pthat: at most 1 pair in 2.5M events.
inline std::vector<Long64_t> GenEventRows(TTree* genTree, TTree* eventTree)
{
    Float_t genPthat, eventPthat;
    Int_t genCampaign, eventCampaign;
    TBranch* genPthatBranch = genTree->GetBranch("pthat");
    TBranch* genCampaignBranch = genTree->GetBranch("pThats");
    TBranch* eventPthatBranch = eventTree->GetBranch("pthat");
    TBranch* eventCampaignBranch = eventTree->GetBranch("pThats");
    genPthatBranch->SetAddress(&genPthat);
    genCampaignBranch->SetAddress(&genCampaign);
    eventPthatBranch->SetAddress(&eventPthat);
    eventCampaignBranch->SetAddress(&eventCampaign);

    const Long64_t nGen = genTree->GetEntries(), nEvents = eventTree->GetEntries();
    std::vector<Long64_t> rows(nGen);
    Long64_t event = 0;
    eventPthatBranch->GetEntry(0);
    eventCampaignBranch->GetEntry(0);
    for (Long64_t g = 0; g < nGen; ++g) {
        genPthatBranch->GetEntry(g);
        genCampaignBranch->GetEntry(g);
        while (eventPthat != genPthat || eventCampaign != genCampaign) {
            if (++event == nEvents) throw std::runtime_error(Form("[GenEventRows] ntGen row %lld has no event", g));
            eventPthatBranch->GetEntry(event);
            eventCampaignBranch->GetEntry(event);
        }
        rows[g] = event;
    }
    genTree->ResetBranchAddresses();
    eventTree->ResetBranchAddresses();
    return rows;
}

// One event variable of every ntEvent row (CentBin: Int_t, nChargedTracks: Float_t).
inline std::vector<double> EventValues(TTree* eventTree, const TString& var)
{
    std::vector<double> values(eventTree->GetEntries());
    TBranch* branch = eventTree->GetBranch(var);
    Int_t intValue;
    Float_t floatValue;
    const bool isInt = TString(branch->GetLeaf(var)->GetTypeName()) == "Int_t";
    if (isInt) branch->SetAddress(&intValue);
    else branch->SetAddress(&floatValue);
    for (Long64_t e = 0; e < eventTree->GetEntries(); ++e) {
        branch->GetEntry(e);
        values[e] = isInt ? intValue : floatValue;
    }
    eventTree->ResetBranchAddresses();
    return values;
}

