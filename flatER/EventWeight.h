#ifndef FLATER_EVENT_WEIGHT_H
#define FLATER_EVENT_WEIGHT_H

#include <TBranch.h>
#include <TFile.h>
#include <TH1.h>
#include <TString.h>
#include <TTree.h>
#include <TTreeFormula.h>

#include <cstdlib>
#include <map>
#include <memory>
#include <utility>

// The MC weight of the analysis: pThatreweight times the event weight its name stands for, read from the weights file of
// the tree and system (flatER/EventWeights.C):
//   pThatreweight   x 1
//   pThatXncoll     x w(CentBin)          hWeight_ncoll   <Ncoll>(CentBin) of the Glauber table, mean 1 over the MC
//   pThatXmult      x w(nChargedTracks)   hWeight_mult
// The fit chooses the weight (its call names it, recorded in its metadata as mcWeight); the fit, validation and Acc x Eff
// read the weights file of the tree and system of the fit (metadata treeName, systemName).

// The weights file of the MC of TREE reweighted to the DATA of SYSTEM (the tree and system of the fit: ntKp PbPb25,
// ntmix_X3872 ppRef_nonPrompt, ...), always in flatER/weights/.
inline TString EventWeightsFile(const TString& tree, const TString& system)
{
    if (system.BeginsWith("ppRef")) {
        if (const char* dir = std::getenv("PPREF_WEIGHTS"))
            return Form("%s/%s_%s_eventWeights.root", dir, tree.Data(), system.Data());
    }
    return Form("/eos/user/h/hmarques/Analysis_CODES/flatER/weights/%s_%s_eventWeights.root", tree.Data(), system.Data());
}

struct EventWeight {
    TString variable;               // the event variable, "" for pThatreweight
    std::unique_ptr<TH1> histogram;

    double operator()(double value) const
    {
        return variable == "" ? 1.0 : histogram->GetBinContent(histogram->FindFixBin(value));
    }
};

inline EventWeight LoadEventWeight(const TString& mcWeight, const TString& tree, const TString& system)
{
    EventWeight w;
    if (mcWeight == "pThatreweight") return w;
    const std::pair<TString, TString> source = std::map<TString, std::pair<TString, TString>>{
        {"pThatXncoll", {"CentBin", "hWeight_ncoll"}}, {"pThatXmult", {"nChargedTracks", "hWeight_mult"}}}.at(mcWeight);
    w.variable = source.first;
    std::unique_ptr<TFile> file(TFile::Open(EventWeightsFile(tree, system), "READ"));
    w.histogram.reset(static_cast<TH1*>(file->Get(source.second)->Clone()));
    w.histogram->SetDirectory(nullptr);
    return w;
}

// Adds to TREE, an in-memory copy of selected MC candidates, the column mcWeight = pThatreweight x the event weight of
// the MC of FITTREE to the DATA of SYSTEM (nothing is written to the MC file).
inline void AddMCWeightBranch(TTree* tree, const TString& mcWeight, const TString& fitTree, const TString& system)
{
    const EventWeight eventWeight = LoadEventWeight(mcWeight, fitTree, system);
    TTreeFormula pThat("mcWeightPThat", "pThatreweight", tree);
    TTreeFormula variable("mcWeightEventVariable", eventWeight.variable == "" ? TString("0") : eventWeight.variable, tree);
    double weight = 0.0;
    TBranch* branch = tree->Branch("mcWeight", &weight, "mcWeight/D");
    for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
        tree->LoadTree(entry);
        pThat.GetNdata();
        variable.GetNdata();
        weight = pThat.EvalInstance() * eventWeight(variable.EvalInstance());
        branch->Fill();
    }
    branch->ResetAddress();
}

#endif
