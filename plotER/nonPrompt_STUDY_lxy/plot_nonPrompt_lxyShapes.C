// Prompt and nonprompt lxy shapes from MC only; the selection comes from the inclusive-fit metadata.
//
// inclusiveOnly = true  -> lxy_{prompt,nonPrompt}_X_PSI2S.pdf, the analysis window inclusively
// inclusiveOnly = false -> adds lxy_binned_X_PSI2S.pdf, every Bpt and nChargedTracks bin on one page with the
//                          inclusive lxy cut; the bin edges are read from the binned prompt fits
//
//   root -b -q 'plot_nonPrompt_lxyShapes.C("ppRef", false)'
//   root -b -q 'plot_nonPrompt_lxyShapes.C("PbPb2325", true)'

#include <TCanvas.h>
#include <TFile.h>
#include <TH1F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVirtualPad.h>

#include <vector>

#include "aux_nonPrompt.h"

void plot_nonPrompt_lxyShapes(TString systemNAME = "ppRef", bool inclusiveOnly = false)
{
	gStyle->SetOptStat(0);
	const NonPromptSetup s = NonPromptSetupFor(systemNAME);
	gSystem->mkdir(s.outDir, true);

	// the boolean selection must sit inside the parentheses, otherwise "*" binds
	// tighter than "&&" and the pThat weight is silently dropped
	const TString plotCut = Form("(%s) * %s", s.baseCut.Data(), s.mcWeight.Data());

	TFile fPromptPsi(s.promptPsi);
	TFile fPromptX(s.promptX);
	TFile fNonPromptPsi(s.nonPromptPsi);
	TFile fNonPromptX(s.nonPromptX);
	TTree* tPromptPsi    = (TTree*) fPromptPsi.Get("ntmix_PSI2S");
	TTree* tPromptX      = (TTree*) fPromptX.Get("ntmix_X3872");
	TTree* tNonPromptPsi = (TTree*) fNonPromptPsi.Get("ntmix_PSI2S");
	TTree* tNonPromptX   = (TTree*) fNonPromptX.Get("ntmix_X3872");

	TH1F hPromptPsi("hPromptPsi", Form(";%s [cm];Events", s.lxyLabel.Data()), 50, s.lxyPromptMin, s.lxyPromptMax);
	TH1F hPromptX("hPromptX", Form(";%s [cm];Events", s.lxyLabel.Data()), 50, s.lxyPromptMin, s.lxyPromptMax);
	TH1F hNonPromptPsi("hNonPromptPsi", Form(";%s [cm];Events", s.lxyLabel.Data()), 50, s.lxyNonPromptMin, s.lxyNonPromptMax);
	TH1F hNonPromptX("hNonPromptX", Form(";%s [cm];Events", s.lxyLabel.Data()), 50, s.lxyNonPromptMin, s.lxyNonPromptMax);

	tPromptPsi   ->Draw(Form("%s >> hPromptPsi", s.lxyExpr.Data()), plotCut, "goff");
	tPromptX     ->Draw(Form("%s >> hPromptX", s.lxyExpr.Data()), plotCut, "goff");
	tNonPromptPsi->Draw(Form("%s >> hNonPromptPsi", s.lxyExpr.Data()), plotCut, "goff");
	tNonPromptX  ->Draw(Form("%s >> hNonPromptX", s.lxyExpr.Data()), plotCut, "goff");

	hPromptPsi.Scale(1. / hPromptPsi.Integral());
	hPromptX.Scale(1. / hPromptX.Integral());
	hNonPromptPsi.Scale(1. / hNonPromptPsi.Integral());
	hNonPromptX.Scale(1. / hNonPromptX.Integral());

	auto lxyPassPercentage = [&](TTree* tree, double cut) {
		const WeightedCount total = WeightedEntries(tree, s.baseCut, s.mcWeight);
		const TString retainedCut = Form("(%s) && (%s > %.8f)", s.baseCut.Data(), s.lxyExpr.Data(), cut);
		const WeightedCount retained = WeightedEntries(tree, retainedCut, s.mcWeight);
		return 100. * retained.sumW / total.sumW;
	};
	const double promptPsiRetained = 100. - lxyPassPercentage(tPromptPsi, s.lxyCut);
	const double promptXRetained = 100. - lxyPassPercentage(tPromptX, s.lxyCut);
	const double nonPromptPsiRetained = lxyPassPercentage(tNonPromptPsi, s.lxyCut);
	const double nonPromptXRetained = lxyPassPercentage(tNonPromptX, s.lxyCut);

	hPromptPsi.SetLineColor(kOrange - 2);     hPromptPsi.SetLineWidth(3);     hPromptPsi.SetFillStyle(0);
	hNonPromptPsi.SetLineColor(kOrange - 2);  hNonPromptPsi.SetLineWidth(3);  hNonPromptPsi.SetFillStyle(0);
	hPromptX.SetLineColor(kOrange - 3);       hPromptX.SetLineWidth(3);       hPromptX.SetFillStyle(0);
	hNonPromptX.SetLineColor(kOrange - 3);    hNonPromptX.SetLineWidth(3);    hNonPromptX.SetFillStyle(0);

	// One panel per production mechanism. The common lxy working point is shown
	// by the black dashed line.
	for (int isNonPrompt = 0; isNonPrompt < 2; ++isNonPrompt) {
		TH1F& hPsi = isNonPrompt ? hNonPromptPsi : hPromptPsi;
		TH1F& hX   = isNonPrompt ? hNonPromptX : hPromptX;
		const double yMin = 1.e-5;
		const double yMax = 5. * TMath::Max(hPsi.GetMaximum(), hX.GetMaximum());
		hPsi.SetMinimum(yMin);
		hPsi.SetMaximum(yMax);
		hPsi.GetXaxis()->SetTitleSize(0.045);
		hPsi.GetYaxis()->SetTitleSize(0.050);
		hPsi.GetYaxis()->SetTitleOffset(1.15);

		TCanvas c("c", "", 700, 700);
		c.SetLogy();
		c.SetLeftMargin(0.15);
		c.SetRightMargin(0.05);
		c.SetTopMargin(0.07);
		c.SetBottomMargin(0.12);
		hPsi.Draw("HIST");
		hX.Draw("HIST SAME");

		TH1F hPsiShaded(hPsi);
		TH1F hXShaded(hX);
		hPsiShaded.SetName(Form("hPsiShaded_%d", isNonPrompt));
		hXShaded.SetName(Form("hXShaded_%d", isNonPrompt));
		for (int i = 1; i <= hPsiShaded.GetNbinsX(); ++i) {
			const bool outsideRetainedRegion = isNonPrompt
			    ? hPsiShaded.GetBinCenter(i) < s.lxyCut
			    : hPsiShaded.GetBinCenter(i) >= s.lxyCut;
			if (outsideRetainedRegion) {
				hPsiShaded.SetBinContent(i, 0.);
				hXShaded.SetBinContent(i, 0.);
			}
		}
		hPsiShaded.SetFillColor(kOrange - 2);
		hPsiShaded.SetFillStyle(3002);
		hPsiShaded.SetLineWidth(0);
		hXShaded.SetFillColor(kOrange - 3);
		hXShaded.SetFillStyle(3002);
		hXShaded.SetLineWidth(0);
		hPsiShaded.Draw("HIST SAME");
		hXShaded.Draw("HIST SAME");
		hPsi.Draw("HIST SAME");
		hX.Draw("HIST SAME");

		TLine lxyCut(s.lxyCut, yMin, s.lxyCut, yMax);
		lxyCut.SetLineColor(kBlack);
		lxyCut.SetLineStyle(2);
		lxyCut.SetLineWidth(2);
		lxyCut.Draw("SAME");

		const double legendX1 = isNonPrompt ? 0.48 : 0.18;
		const double legendX2 = isNonPrompt ? 0.93 : 0.62;
		TLegend leg(legendX1, 0.61, legendX2, 0.87);
		leg.SetBorderSize(0);
		leg.SetFillStyle(0);
		leg.SetTextFont(42);
		leg.SetTextSize(0.028);
		const double psiRetained = isNonPrompt ? nonPromptPsiRetained : promptPsiRetained;
		const double xRetained = isNonPrompt ? nonPromptXRetained : promptXRetained;
		// prompt: the share kept out of the B-enriched sample (lxy < cut); nonprompt: the share in it (lxy > cut)
		const TString word = isNonPrompt ? "retained" : "excluded";
		const TString psiLabel = Form("#psi(2S), %s %.2f%%", word.Data(), psiRetained);
		const TString xLabel = Form("X(3872), %s %.2f%%", word.Data(), xRetained);
		leg.SetHeader(Form("#bf{MC %s, %s}", isNonPrompt ? "non Prompt" : "Prompt", s.ptLabel.Data()), "L");
		leg.AddEntry(&hPsi, psiLabel, "l");
		leg.AddEntry(&hX, xLabel, "l");
		leg.AddEntry(&lxyCut, Form("%s %s %g cm", s.lxyLabel.Data(), isNonPrompt ? ">" : "<", s.lxyCut), "l");
		leg.Draw();

		TLatex text;
		text.SetNDC();
		text.SetTextFont(42);
		text.SetTextSize(0.042);
		text.SetTextAlign(11);
		text.DrawLatex(0.16, 0.95, "#bf{CMS} #it{Simulation}");
		c.SaveAs(Form("%s/lxy_%s_X_PSI2S.pdf", s.outDir.Data(), isNonPrompt ? "nonPrompt" : "prompt"));
	}

	// ------------------------------------------------------- binned page
	// rows: Bpt prompt, Bpt nonprompt, nChargedTracks prompt, nChargedTracks nonprompt; columns: the bins
	std::vector<TH1F*> binnedHists;
	if (!inclusiveOnly) {
		const std::vector<TString> vars = {"Bpt", "nChargedTracks"};
		const std::vector<TString> varLabels = {"p_{T}", "N_{trk}"};
		std::vector<TH1D*> binning;
		int nColumns = 0;
		for (const TString& var : vars) {
			binning.push_back(LoadHpt(Form("%s/fitResults_ntmix_PSI2S_%s_%s.root", s.fitDir.Data(), var.Data(), s.system.Data()),
			                          "hBins_" + var));
			nColumns = TMath::Max(nColumns, binning.back()->GetNbinsX());
		}

		TCanvas cb("cb", "", 300 * nColumns, 300 * 2 * vars.size());
		cb.Divide(nColumns, 2 * vars.size(), 0.001, 0.001);
		for (size_t v = 0; v < vars.size(); ++v) {
			for (int i = 1; i <= binning[v]->GetNbinsX(); ++i) {
				const double lo = binning[v]->GetXaxis()->GetBinLowEdge(i);
				const double hi = binning[v]->GetXaxis()->GetBinUpEdge(i);
				const TString binCut = Form("(%s) && (%s >= %.8f && %s < %.8f)",
				                            s.baseCut.Data(), vars[v].Data(), lo, vars[v].Data(), hi);
				for (int isNonPrompt = 0; isNonPrompt < 2; ++isNonPrompt) {
					TTree* trees[2] = {isNonPrompt ? tNonPromptPsi : tPromptPsi, isNonPrompt ? tNonPromptX : tPromptX};
					const double lxyMin = isNonPrompt ? s.lxyNonPromptMin : s.lxyPromptMin;
					const double lxyMax = isNonPrompt ? s.lxyNonPromptMax : s.lxyPromptMax;
					TH1F* h[2];
					double share[2];
					for (int p = 0; p < 2; ++p) {
						const TString name = Form("h%s%s_%s_bin%d", isNonPrompt ? "NonPrompt" : "Prompt",
						                          p ? "X" : "Psi", vars[v].Data(), i);
						h[p] = new TH1F(name, Form(";%s [cm];Events", s.lxyLabel.Data()), 50, lxyMin, lxyMax);
						trees[p]->Draw(Form("%s >> %s", s.lxyExpr.Data(), name.Data()), Form("(%s) * %s", binCut.Data(), s.mcWeight.Data()), "goff");
						h[p]->Scale(1. / h[p]->Integral());
						h[p]->SetDirectory(nullptr);
						binnedHists.push_back(h[p]);
						const WeightedCount total = WeightedEntries(trees[p], binCut, s.mcWeight);
						const WeightedCount passed = WeightedEntries(trees[p], Form("(%s) && (%s > %.8f)", binCut.Data(), s.lxyExpr.Data(), s.lxyCut), s.mcWeight);
						share[p] = isNonPrompt ? 100. * passed.sumW / total.sumW : 100. - 100. * passed.sumW / total.sumW;
					}
					h[0]->SetLineColor(kOrange - 2); h[0]->SetLineWidth(2);
					h[1]->SetLineColor(kOrange - 3); h[1]->SetLineWidth(2); h[1]->SetLineStyle(7);
					const double yMin = 1.e-5;
					const double yMax = 3000. * TMath::Max(h[0]->GetMaximum(), h[1]->GetMaximum());
					h[0]->SetMinimum(yMin);
					h[0]->SetMaximum(yMax);
					h[0]->GetXaxis()->SetTitleSize(0.05);
					h[0]->GetXaxis()->SetLabelSize(0.045);
					h[0]->GetXaxis()->SetNdivisions(505);
					h[0]->GetYaxis()->SetTitleSize(0.05);
					h[0]->GetYaxis()->SetLabelSize(0.045);
					h[0]->GetYaxis()->SetTitleOffset(1.3);

					TVirtualPad* pad = cb.cd((2 * v + isNonPrompt) * nColumns + i);
					pad->SetLogy();
					pad->SetLeftMargin(0.15);
					pad->SetRightMargin(0.04);
					pad->SetTopMargin(0.04);
					pad->SetBottomMargin(0.12);
					h[0]->Draw("HIST");
					h[1]->Draw("HIST SAME");
					TLine* line = new TLine(s.lxyCut, yMin, s.lxyCut, yMax);
					line->SetLineColor(kBlack);
					line->SetLineStyle(2);
					line->SetLineWidth(2);
					line->Draw();

					const TString word = isNonPrompt ? "retained" : "excluded";
					TLegend* leg = new TLegend(0.18, 0.72, 0.95, 0.95);
					leg->SetBorderSize(0);
					leg->SetFillStyle(0);
					leg->SetTextFont(42);
					leg->SetTextSize(0.048);
					leg->SetHeader(Form("#bf{%s}, %g #leq %s < %g", isNonPrompt ? "non Prompt" : "Prompt",
					                    lo, varLabels[v].Data(), hi), "L");
					leg->AddEntry(h[0], Form("#psi(2S), %s %.2f%%", word.Data(), share[0]), "l");
					leg->AddEntry(h[1], Form("X(3872), %s %.2f%%", word.Data(), share[1]), "l");
					leg->AddEntry(line, Form("%s %s %g cm", s.lxyLabel.Data(), isNonPrompt ? ">" : "<", s.lxyCut), "l");
					leg->Draw();
				}
			}
		}
		cb.SaveAs(Form("%s/lxy_binned_X_PSI2S.pdf", s.outDir.Data()));
	}

	TFile out(Form("%s/lxy_shapes.root", s.outDir.Data()), "RECREATE");
	hPromptPsi.Write();
	hPromptX.Write();
	hNonPromptPsi.Write();
	hNonPromptX.Write();
	for (TH1F* h : binnedHists) h->Write();
	out.Close();
}
