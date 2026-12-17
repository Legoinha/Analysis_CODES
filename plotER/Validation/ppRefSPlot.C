#include "../../fitER/aux/uti.h"
#include "RooStats/SPlot.h"
#include "TTree.h"

// Write only the columns needed by accXeff_READ, using the exact fitted DATA sample.
void ppRefSPlot(TString tree)
{
    const TString var = "nChargedTracks";
    TFile input("ROOTfiles/ppRef/fitResults_" + tree + "_" + var + "_ppRef.root");
    auto* ws = input.Get<RooWorkspace>("ws_nominal");
    auto* bins = input.Get<TH1D>("analysisVarBins");
    if (!ws || !bins || !ws->data("data")) throw std::runtime_error("Missing ppRef fit");
    const TString dir = "../plotER/Validation/Compare_ppRef/" + tree + "/sPlot/";
    gSystem->mkdir(dir, true);

    for (int i = 1; i <= bins->GetNbinsX(); ++i) {
        const double lo = bins->GetXaxis()->GetBinLowEdge(i);
        const double hi = bins->GetXaxis()->GetBinUpEdge(i);
        const TString tag = AnalysisBinTag(var, lo, hi);
        std::cout << tree << " " << tag << std::endl;
        if (!ws->loadSnapshot(Form("nominalPars_bin%d", i))) throw std::runtime_error("Missing snapshot");
        auto* model = ws->pdf(Form("model%d_", i));
        auto* signal = ws->var(Form("nsig%d_", i));
        auto* background = ws->var(Form("nbkg%d_", i));
        auto cut = Form("abs(nChargedTracks)>=%g && abs(nChargedTracks)<%g", lo, hi);
        std::unique_ptr<RooDataSet> data(static_cast<RooDataSet*>(ws->data("data")->reduce(cut)));
        if (!data->numEntries()) throw std::runtime_error("Empty DATA bin");

        std::unique_ptr<RooArgSet> pars(model->getParameters(*data));
        for (auto* p : *pars) static_cast<RooRealVar*>(p)->setConstant(true);
        for (auto* yield : {signal, background}) {
            yield->setRange(0., data->numEntries());
            yield->setConstant(false);
        }
        auto fit = model->fitTo(*data, RooFit::Extended(true), RooFit::Save(true), RooFit::PrintLevel(-1));
        checkFit(fit, "sPlot", i);
        RooStats::SPlot weights("weights", "", *data, model, RooArgList(*signal, *background));
        TFile output(dir + "sPlot_" + tree + "_ppRef_" + tag + ".root", "RECREATE");
        TTree events("sPlotData", "sPlotData");
        double pt, y, weight, sum = 0;
        events.Branch("Bpt", &pt);
        events.Branch("By", &y);
        events.Branch("sw_sig", &weight);
        for (int j = 0; j < data->numEntries(); ++j) {
            const auto* row = data->get(j);
            pt = row->getRealValue("Bpt");
            y = row->getRealValue("By");
            weight = weights.GetSWeight(j, signal->GetName());
            sum += weight;
            events.Fill();
        }
        std::cout << "Signal yield " << signal->getVal() << ", sum of weights " << sum << std::endl;
        if (!std::isfinite(sum) || std::abs(sum - signal->getVal()) > 1e-4 * std::max(1., signal->getVal()))
            throw std::runtime_error("Inconsistent signal weights");
        events.Write();
        fit->Write("yieldFit");
    }
}
