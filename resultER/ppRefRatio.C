#include "../plotER/nonPrompt_STUDY_lxy/aux_nonPrompt.h"
#include <TNamed.h>
#include <cmath>
#include <fstream>
#include <iomanip>

// Work in the category directory. The full-sample efficiencies are shared.
void ppRefRatio()
{
    TFile pass("../all/displacement.root");
    TFile output("ratios.root", "RECREATE");
    TH1D* corrected[2];
    TH1D* fraction[2];
    const TString trees[] = {"ntmix_X3872", "ntmix_PSI2S"};
    for (int i = 0; i < 2; ++i) {
        const TString tree = trees[i];
        const TString stem = "fitResults_" + tree + "_nChargedTracks_";
        auto* total = LoadHpt("fitER/ROOTfiles/ppRef/" + stem + "ppRef.root", tree + "_total");
        auto* displaced = LoadHpt("fitER/ROOTfiles/ppRef_nonPrompt/" + stem + "ppRef_nonPrompt.root", tree + "_displaced");
        auto* efficiency = pass.Get<TH1D>(tree + "_nonPrompt");
        TFile yields("effER/output/" + tree + "/ppRef/ROOTs/" + tree +
                     "_ppRef_nChargedTracks_2D_raw_sPlot_CorrectedYields.root");
        auto* h = yields.Get<TH1D>("hYieldCorr");
        if (!efficiency || !h) throw std::runtime_error("Missing efficiency or corrected yield");
        h->SetDirectory(nullptr);
        corrected[i] = h;
        fraction[i] = EmptyLike(total, tree + "_fraction", "Nonprompt fraction");
        for (int bin = 1; bin <= total->GetNbinsX(); ++bin) {
            if (total->GetBinContent(bin) <= 0 || efficiency->GetBinContent(bin) <= 0)
                throw std::runtime_error("Undefined nonprompt fraction");
        }
        FillNonPromptFraction(*fraction[i], total, displaced, efficiency);
        output.cd();
        h->Write(tree + "_corrected");
        fraction[i]->Write();
    }

    // Propagate the statistical errors as in Ratio_CorrectedYields.C.
    auto* ratio = static_cast<TH1D*>(corrected[0]->Clone("inclusive"));
    ratio->Divide(corrected[1]);
    ratio->Write();
    std::ofstream table("ratios.csv");
    table << "source,low,high,ratio,stat\n" << std::setprecision(12);
    TCanvas canvas("components", "", 960, 450);
    canvas.Divide(2, 1);
    for (int source = 0; source < 2; ++source) {
        TString name = source == 0 ? "prompt" : "nonprompt";
        auto* result = static_cast<TH1D*>(ratio->Clone(name));
        result->SetDirectory(nullptr);
        result->SetTitle(name + ";nChargedTracks;X(3872) / #psi(2S)");
        for (int bin = 1; bin <= result->GetNbinsX(); ++bin) {
            double x = fraction[0]->GetBinContent(bin);
            double psi = fraction[1]->GetBinContent(bin);
            if (source == 0) { x = 1. - x; psi = 1. - psi; }
            if (psi == 0 || corrected[1]->GetBinContent(bin) == 0)
                throw std::runtime_error("Zero denominator in ratio");
            const double scale = x / psi;
            const double scaleErr = std::hypot(fraction[0]->GetBinError(bin),
                                               scale * fraction[1]->GetBinError(bin)) / std::abs(psi);
            const double value = ratio->GetBinContent(bin) * scale;
            const double error = std::hypot(ratio->GetBinError(bin) * scale, ratio->GetBinContent(bin) * scaleErr);
            if (!std::isfinite(value) || !std::isfinite(error)) throw std::runtime_error("Invalid ratio");
            result->SetBinContent(bin, value);
            result->SetBinError(bin, error);
            table << name << ',' << result->GetBinLowEdge(bin) << ',' << result->GetBinLowEdge(bin+1)
                  << ',' << value << ',' << error << '\n';
        }
        result->Write();
        canvas.cd(source + 1);
        result->SetStats(false);
        result->SetMarkerStyle(20);
        result->Draw("E1");
    }
    canvas.SaveAs("ratios.pdf");
}
