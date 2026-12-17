#pragma once

#include <stdexcept>
#include <vector>

#include <TAxis.h>
#include <TBox.h>
#include <TCanvas.h>
#include <TError.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TObjString.h>
#include <TString.h>
#include <TTree.h>


// root -l -b -q 'plot_nonPrompt_lxyShapes.C("PbPb2325")'


// Everything that changes between the systems lives here and only here: ppRef, the PbPb years (PbPb23, PbPb24,
// PbPb25) and PbPb2325 (merged by luminosity). A system that is not listed has no samples and breaks at the first read.
// The lxy cuts MUST stay identical to the ones in the fitER nonPrompt .sh files,
// otherwise the MC efficiency and the B-enriched yields do not describe the same sample.
struct NonPromptSetup {
	TString system;
	TString promptPsi;
	TString promptX;
	TString nonPromptPsi;
	TString nonPromptX;
	TString baseCut;          // the complete rectangular selection, pT window included
	TString mcWeight;         // the MC weight of the inclusive fit (its mcWeight), for every MC count
	TString lxyExpr;          // displacement variable used to enrich the B component
	TString lxyLabel;         // how that variable is written on the axes
	double  lxyCut;           // [cm]  -> fitER/*doRoofit_nonPrompt.sh
	TString ptLabel;          // caption only, never part of a selection
	double  lxyPromptMin;
	double  lxyPromptMax;
	double  lxyNonPromptMin;
	double  lxyNonPromptMax;
	TString fitDir;           // inclusive (prompt+nonprompt) fits
	TString fitDirNonPrompt;  // B-enriched (lxy cut) fits
	TString outDir;
};

inline NonPromptSetup NonPromptSetupFor(TString systemNAME)
{
	NonPromptSetup s;
	s.system          = systemNAME;
	s.fitDir          = Form("../../fitER/ROOTfiles/%s", systemNAME.Data());
	s.fitDirNonPrompt = Form("../../fitER/ROOTfiles/%s_nonPrompt", systemNAME.Data());
	s.outDir          = systemNAME;
	s.lxyExpr         = "BLxy*(Bmass/Bpt)";
	s.lxyLabel        = "l_{xy}";

	if (systemNAME == "PbPb2325") {
		// PbPb23-25 merged by luminosity; the selection needs the XGB Prediction, so the scored samples are used
		// (selectionER ntmix/PbPb2325_pt10y24_q20, XGB fullPOOL/production)
		const TString dir = "/eos/user/h/hmarques/Analysis_CODES/selectionER/scored_samples/ntmix/PbPb2325_pt10y24_q20/flat_ntmix_PbPb2325_pt10y24_q20_xgb_auc_scored";
		s.promptPsi     = dir + "_MC_PSI2S.root";
		s.promptX       = dir + "_MC_X3872.root";
		s.nonPromptPsi  = dir + "_MC_PSI2S_NONPROMPT.root";
		s.nonPromptX    = dir + "_MC_X3872_NONPROMPT.root";
		s.lxyCut        = 0.01;   // user choice; the prompt share excluded and nonprompt share retained are on the lxy plots
		s.ptLabel       = "10 < p_{T} < 50 GeV";
		s.lxyPromptMin     = -0.05;
		s.lxyPromptMax     = 0.05;
		s.lxyNonPromptMin  = -0.02;
		s.lxyNonPromptMax  = 0.5;
	} else if (systemNAME == "PbPb23" || systemNAME == "PbPb24" || systemNAME == "PbPb25") {
		// one PbPb year: the NN production samples of the year (selectionER ntmix/<YEAR>_pt10y24_q20), the inputs of its
		// combined fit (fitER/combinedANA/doCombinedRoofit.sh); the lxy settings of PbPb2325
		const TString dir = Form("/eos/user/h/hmarques/Analysis_CODES/selectionER/scored_samples/ntmix/%s_pt10y24_q20/flat_ntmix_%s_pt10y24_q20_nn_auc_scored",
		                         systemNAME.Data(), systemNAME.Data());
		s.promptPsi     = dir + "_MC_PSI2S.root";
		s.promptX       = dir + "_MC_X3872.root";
		s.nonPromptPsi  = dir + "_MC_PSI2S_NONPROMPT.root";
		s.nonPromptX    = dir + "_MC_X3872_NONPROMPT.root";
		s.lxyCut        = 0.01;
		s.ptLabel       = "10 < p_{T} < 50 GeV";
		s.lxyPromptMin     = -0.05;
		s.lxyPromptMax     = 0.05;
		s.lxyNonPromptMin  = -0.02;
		s.lxyNonPromptMax  = 0.5;
	} else if (systemNAME == "ppRef") {
		// the ppRef selection needs the NN Prediction, so the scored samples are used (selectionER ntmix/ppRef_pt7p5y24, NN fullPOOL/qpipi)
		const TString dir = "/eos/user/h/hmarques/Analysis_CODES/selectionER/scored_samples/ntmix/ppRef_pt7p5y24/flat_ntmix_ppRef_pt7p5y24_nn_auc_scored";
		s.promptPsi     = dir + "_MC_PSI2S.root";
		s.promptX       = dir + "_MC_X3872.root";
		s.nonPromptPsi  = dir + "_MC_PSI2S_NONPROMPT.root";
		s.nonPromptX    = dir + "_MC_X3872_NONPROMPT.root";
		s.lxyCut        = 0.015;
		s.ptLabel       = "7.5 #leq p_{T} < 50 GeV";
		s.lxyPromptMin     = -0.05;
		s.lxyPromptMax     = 0.05;
		s.lxyNonPromptMin  = -0.1;
		s.lxyNonPromptMax  = .5;
	}

	const TString inclusiveFitPath = Form("%s/nominalFitModel_ntmix_PSI2S_%s.root", s.fitDir.Data(), s.system.Data());
	TFile* inclusiveFit = TFile::Open(inclusiveFitPath, "READ");
	if (!inclusiveFit || inclusiveFit->IsZombie()) {
		::Warning("NonPromptSetupFor",
		          "Run the inclusive psi(2S) fit first; its metadata is required: %s",
		          inclusiveFitPath.Data());
		throw std::runtime_error("Missing inclusive fit metadata");
	}
	TObjString* selectionCut = nullptr;
	inclusiveFit->GetObject("mcSelectionCut", selectionCut);
	if (!selectionCut) inclusiveFit->GetObject("selectionCut", selectionCut);
	if (!selectionCut) { // these warnings must stay for smothness of future calls
		::Warning("NonPromptSetupFor",
		          "Run the inclusive psi(2S) fit again; selectionCut is missing from: %s",
		          inclusiveFitPath.Data());
		inclusiveFit->Close();
		delete inclusiveFit;
		throw std::runtime_error("Missing selectionCut metadata");
	}
	s.baseCut = selectionCut->GetString();
	s.mcWeight = inclusiveFit->Get<TObjString>("mcWeight")->GetString();
	inclusiveFit->Close();
	delete inclusiveFit;
	return s;
}


struct WeightedCount {
	double sumW = 0.;
	double sumW2 = 0.;
};

// WEIGHT: the MC weight of the fits (NonPromptSetup::mcWeight), a branch of every X3872/psi(2S) MC sample.
inline WeightedCount WeightedEntries(TTree* tree, const TString& selection, const TString& weight)
{
	tree->SetEstimate(tree->GetEntries() + 1);
	const Long64_t n = tree->Draw(weight, selection, "goff");
	const double* values = tree->GetV1();
	WeightedCount count;
	for (Long64_t i = 0; i < n; ++i) {
		count.sumW += values[i];
		count.sumW2 += values[i] * values[i];
	}
	return count;
}

// The binning is always inherited from the fit output, so the MC efficiency and
// the fitted yields can never end up on different bin edges.
inline TH1D* LoadHpt(TString path, TString cloneName)
{
	TFile* f = TFile::Open(path, "READ");
	TH1D* out = (TH1D*) f->Get("hPt")->Clone(cloneName);
	out->SetDirectory(nullptr);
	f->Close();
	return out;
}

// A fresh histogram on ref's binning. Built from the bin edges rather than cloned:
// the fit's hPt carries alphanumeric bin labels (the mean of the variable in each
// bin, set in roofitB.C), and a Clone drags them along and turns every axis drawn
// here into a labelled one instead of a numeric one.
inline TH1D* EmptyLike(const TH1D* ref, TString name, TString title)
{
	const TAxis* ax = ref->GetXaxis();
	const int nbins = ax->GetNbins();
	std::vector<double> edges(nbins + 1);
	for (int i = 1; i <= nbins; ++i) edges[i - 1] = ax->GetBinLowEdge(i);
	edges[nbins] = ax->GetBinUpEdge(nbins);
	TH1D* h = new TH1D(name, title, nbins, edges.data());
	h->SetDirectory(nullptr);
	h->SetStats(0);
	return h;
}

// Fraction of nonprompt MC surviving the lxy cut, bin by bin of ref.
inline TH1D* LxyPassFraction(TTree* tree, TString name, const TH1D* ref, TString varExpr, const NonPromptSetup& s)
{
	TH1D* h = EmptyLike(ref, name, Form(";%s;N(%s > %g cm) / N", varExpr.Data(), s.lxyLabel.Data(), s.lxyCut));
	for (int i = 1; i <= h->GetNbinsX(); ++i) {
		const double lo = h->GetXaxis()->GetBinLowEdge(i);
		const double hi = h->GetXaxis()->GetBinUpEdge(i);
		const TString binCut = Form("%s >= %.8f && %s < %.8f", varExpr.Data(), lo, varExpr.Data(), hi);
		const TString den = Form("(%s) && (%s)", s.baseCut.Data(), binCut.Data());
		const TString num = Form("(%s) && (%s > %.6f)", den.Data(), s.lxyExpr.Data(), s.lxyCut);
		const WeightedCount d = WeightedEntries(tree, den, s.mcWeight);
		const WeightedCount n = WeightedEntries(tree, num, s.mcWeight);
		const double f = (d.sumW > 0.) ? n.sumW / d.sumW : 0.;
		const double failSumW2 = d.sumW2 - n.sumW2;
		const double variance = (d.sumW > 0.)
			? ((1. - f) * (1. - f) * n.sumW2 + f * f * failSumW2) / (d.sumW * d.sumW)
			: 0.;
		h->SetBinContent(i, f);
		h->SetBinError(i, TMath::Sqrt(variance));
		printf("  %s [%g, %g): %.4f (%g / %g)\n", varExpr.Data(), lo, hi, f, n.sumW, d.sumW);
	}
	return h;
}

// f_nonprompt = N_Benriched / (eff_lxy^MC * N_inclusive). The stored fit and weighted-MC errors are propagated; the covariance of the nested data fits is not available here.
inline void FillNonPromptFraction(TH1D& hOut, TH1D* hIncl, TH1D* hBenr, TH1D* hBenrNonPromptMC)
{
	for (int i = 1; i <= hOut.GetNbinsX(); ++i) {
		const double incl = hIncl->GetBinContent(i);
		const double inclErr = hIncl->GetBinError(i);
		const double benr = hBenr->GetBinContent(i);
		const double benrErr = hBenr->GetBinError(i);
		const double fmc = hBenrNonPromptMC->GetBinContent(i);
		const double fmcErr = hBenrNonPromptMC->GetBinError(i);
		if (incl <= 0. || fmc <= 0.) continue;
		const double nonprompt = benr / (fmc * incl);
		const double dB = 1. / (fmc * incl);
		const double dI = -benr / (fmc * incl * incl);
		const double dF = -benr / (fmc * fmc * incl);
		hOut.SetBinContent(i, nonprompt);
		hOut.SetBinError(i, TMath::Sqrt(dB * dB * benrErr * benrErr +
		                                dI * dI * inclErr * inclErr + dF * dF * fmcErr * fmcErr));
	}
}

inline TLine* DrawInclusiveBand(TH1D& hInclusive, Color_t color, double xLow, double xHigh)
{
	const double y = hInclusive.GetBinContent(1);
	const double e = hInclusive.GetBinError(1);
	TBox* band = new TBox(xLow, y - e, xHigh, y + e);
	band->SetFillColorAlpha(color, 0.14);
	band->SetLineColor(color);
	band->SetLineStyle(2);
	band->SetLineWidth(1);
	band->Draw("same");
	TLine* line = new TLine(xLow, y, xHigh, y);
	line->SetLineColor(color);
	line->SetLineStyle(2);
	line->SetLineWidth(3);
	line->Draw("same");
	return line;
}

inline void DrawFractionCanvas(TH1D& hPsi, TH1D& hX, TH1D& hPsiIncl, TH1D& hXIncl,
                               TString xTitle, TString outPdf,
                               const NonPromptSetup& s, bool drawBinnedPoints)
{
	TH1D* hPsiPrompt = (TH1D*) hPsi.Clone(Form("%s_prompt", hPsi.GetName()));
	TH1D* hXPrompt = (TH1D*) hX.Clone(Form("%s_prompt", hX.GetName()));
	TH1D* hPsiInclPrompt = (TH1D*) hPsiIncl.Clone(Form("%s_prompt", hPsiIncl.GetName()));
	TH1D* hXInclPrompt = (TH1D*) hXIncl.Clone(Form("%s_prompt", hXIncl.GetName()));
	for (TH1D* h : {hPsiPrompt, hXPrompt, hPsiInclPrompt, hXInclPrompt}) {
		h->SetDirectory(nullptr);
		for (int i = 1; i <= h->GetNbinsX(); ++i) {
			h->SetBinContent(i, 1. - h->GetBinContent(i));
		}
	}

	auto drawPage = [&](TH1D& pagePsi, TH1D& pageX,
	                    TH1D& pagePsiIncl, TH1D& pageXIncl,
	                    TString yTitle, TString pdfName) {
		pagePsi.SetLineColor(kOrange - 2);   pagePsi.SetMarkerColor(kOrange - 2);
		pagePsi.SetMarkerStyle(20);          pagePsi.SetMarkerSize(1.0);
		pagePsi.SetLineWidth(3);             pagePsi.SetStats(0);
		pageX.SetLineColor(kOrange - 3);     pageX.SetMarkerColor(kOrange - 3);
		pageX.SetMarkerStyle(21);            pageX.SetMarkerSize(1.0);
		pageX.SetLineWidth(3);               pageX.SetStats(0);

		double yMax = 0.;
		if (drawBinnedPoints) {
			for (int i = 1; i <= pagePsi.GetNbinsX(); ++i) {
				yMax = TMath::Max(yMax, pagePsi.GetBinContent(i) + pagePsi.GetBinError(i));
				yMax = TMath::Max(yMax, pageX.GetBinContent(i) + pageX.GetBinError(i));
			}
		}
		yMax = TMath::Max(yMax, pagePsiIncl.GetBinContent(1) + pagePsiIncl.GetBinError(1));
		yMax = TMath::Max(yMax, pageXIncl.GetBinContent(1) + pageXIncl.GetBinError(1));
		yMax = TMath::Max(1.25, 1.35 * yMax);

		const double xLow = pagePsi.GetXaxis()->GetXmin();
		const double xHigh = pagePsi.GetXaxis()->GetXmax();
		TH1D* frame = EmptyLike(&pagePsi, "hFractionFrame", Form(";%s;%s", xTitle.Data(), yTitle.Data()));
		frame->SetMinimum(0.);
		frame->SetMaximum(yMax);
		frame->GetXaxis()->SetTitleSize(0.045);
		frame->GetYaxis()->SetTitleSize(0.050);
		frame->GetYaxis()->SetTitleOffset(1.15);

		TCanvas c("cFraction", "", 700, 700);
		c.SetLeftMargin(0.15);
		c.SetRightMargin(0.05);
		c.SetTopMargin(0.07);
		c.SetBottomMargin(0.12);
		frame->Draw("AXIS");
		TLine* psiInclusiveLine = DrawInclusiveBand(pagePsiIncl, kOrange - 2, xLow, xHigh);
		TLine* xInclusiveLine = DrawInclusiveBand(pageXIncl, kOrange - 3, xLow, xHigh);
		if (drawBinnedPoints) {
			pagePsi.Draw("E1 SAME");
			pageX.Draw("E1 SAME");
		}
		frame->Draw("AXIS SAME");

		TLegend leg(0.58, 0.68, 0.93, 0.82);
		leg.SetBorderSize(0);
		leg.SetFillStyle(0);
		leg.SetTextFont(42);
		leg.SetTextSize(0.032);
		if (drawBinnedPoints) {
			leg.AddEntry(&pagePsi, "#psi(2S)", "lep");
			leg.AddEntry(&pageX, "X(3872)", "lep");
		} else {
			leg.AddEntry(psiInclusiveLine, "#psi(2S)", "l");
			leg.AddEntry(xInclusiveLine, "X(3872)", "l");
		}
		leg.Draw();

		TLatex text;
		text.SetNDC();
		text.SetTextFont(42);
		text.SetTextSize(0.042);
		text.SetTextAlign(11);
		text.DrawLatex(0.16, 0.95, "#bf{CMS} #it{Preliminary}");
		text.SetTextAlign(31);
		text.SetTextSize(0.040);
		text.DrawLatex(0.93, 0.87, "#bf{B-enriched method}");
		text.SetTextAlign(11);
		text.SetTextSize(0.035);
		text.DrawLatex(0.58, 0.63, s.ptLabel);
		c.Print(pdfName);
	};

	drawPage(hPsi, hX, hPsiIncl, hXIncl, "f_{nonprompt}", outPdf + "(");
	drawPage(*hPsiPrompt, *hXPrompt, *hPsiInclPrompt, *hXInclPrompt, "f_{prompt}", outPdf + ")");

	delete hPsiPrompt;
	delete hXPrompt;
	delete hPsiInclPrompt;
	delete hXInclPrompt;
}
