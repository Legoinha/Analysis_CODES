#pragma once

#include "aux/uti.h"
#include "RooWorkspace.h"
#include "TString.h"

using namespace RooFit;
using namespace std;

Int_t _count=0;
RooFitResult *fit(TString system, TString variation, TString pdf, TString tree, TCanvas* c, TCanvas* cMC, TCanvas* cMCWT, RooDataSet* ds, RooDataSet* dsMC, RooRealVar* mass, float binmin, float binmax, RooWorkspace& w, RooWorkspace& wMC, TString which_var, int NBIN, bool strict=false){
	if (strict && (!ds->numEntries() || dsMC->sumEntries() <= 0)) throw std::runtime_error("Empty fit bin");
	double init_mean = Bs_MASS;
	if (tree == "ntKp") init_mean = Bu_MASS;
	else if (tree == "ntKstar") init_mean = Bd_MASS;
	else if (tree == "ntmix_X3872") init_mean = X3872_MASS;
	else if (tree == "ntmix_PSI2S") init_mean = PSI2S_MASS;
	
	double init_sigma1 = 0.01, init_sigma2 = 0.005, min_sigma1 = 0.001, max_sigma1 = 0.1, min_sigma2 = 0.001, max_sigma2 = 0.1;
	if (system.Contains("nonPrompt")) { init_sigma1 = 0.01; init_sigma2 = 0.005; min_sigma1 = 0.005; max_sigma1 = 0.1; min_sigma2 = 0.004; max_sigma2 = 0.01; }

	// X(3872) and psi(2S): few signal candidates on a large background, the mean stays within 3 MeV of the nominal mass
	const double meanRange = (tree == "ntmix_X3872" || tree == "ntmix_PSI2S") ? 0.003 : 0.01;
	RooRealVar mean(Form("mean%d_%s", _count, pdf.Data()), "", init_mean, init_mean - meanRange, init_mean + meanRange);
	RooRealVar sigma1(Form("sigma1%d_%s", _count, pdf.Data()), "", init_sigma1, min_sigma1, max_sigma1);
	RooRealVar sigma2(Form("sigma2%d_%s", _count, pdf.Data()), "", init_sigma2, min_sigma2, max_sigma2);
	RooRealVar sigma3(Form("sigma3%d_%s", _count, pdf.Data()), "", 0.01, 0.001, 0.03);
	RooRealVar sigma4cb(Form("sigma4cb%d_%s", _count, pdf.Data()), "", 0.005, 0.001, 0.05);
	RooRealVar alpha(Form("alpha%d_%s", _count, pdf.Data()), "", 4., 0.5, 5);   // as roofitCombined.h (2026-11-23)
	RooRealVar n(Form("n_%d_%s", _count, pdf.Data()), "", 10, 1, 50);
	RooRealVar* scale = new RooRealVar("scale", "scale", 1, 0.9, 1.15);
	RooProduct scaled_sigma1(Form("scaled_sigma1%d_%s", _count, pdf.Data()), "scaled_sigma1", RooArgList(*scale, sigma1));
	RooProduct scaled_sigma2(Form("scaled_sigma2%d_%s", _count, pdf.Data()), "scaled_sigma2", RooArgList(*scale, sigma2));
	RooProduct scaled_sigma3(Form("scaled_sigma3%d_%s", _count, pdf.Data()), "scaled_sigma3", RooArgList(*scale, sigma3));
	RooProduct scaled_sigmacb(Form("scaled_sigmacb%d_%s", _count, pdf.Data()), "scaled_sigmacb", RooArgList(*scale, sigma4cb));
	RooGaussian sig1(Form("sig1%d_%s", _count, pdf.Data()), "", *mass, mean, scaled_sigma1);
	RooGaussian sig2(Form("sig2%d_%s", _count, pdf.Data()), "", *mass, mean, scaled_sigma2);
	RooGaussian sig3(Form("sig3%d_%s", _count, pdf.Data()), "", *mass, mean, scaled_sigma3);
	RooCBShape CB(Form("CB%d_%s", _count, pdf.Data()), "", *mass, mean, scaled_sigmacb, alpha, n);
	RooRealVar sig1frac(Form("sig1frac%d_%s", _count, pdf.Data()), "", 0.5, 0.01, 1);
	RooRealVar sig2frac(Form("sig2frac%d_%s", _count, pdf.Data()), "", 0.5, 0.01, 1);

	RooAddPdf* sig = nullptr;
	if ((variation == "" && pdf == "") || variation == "background" || (variation == "signal" && pdf == "floating")) sig = new RooAddPdf(Form("sig_doubleG%d_%s", _count, pdf.Data()), "", RooArgList(sig1, sig2), sig1frac);
	if (variation == "signal" && pdf == "1gauss") sig = new RooAddPdf(Form("sig_Gaussian%d_%s", _count, pdf.Data()), "", RooArgList(sig1), RooArgList(), true);
	if (variation == "signal" && pdf == "3gauss") sig = new RooAddPdf(Form("sig_tripleG%d_%s", _count, pdf.Data()), "", RooArgList(sig1, sig2, sig3), RooArgList(sig1frac, sig2frac), true);
	if (variation == "signal" && pdf == "gauss_cb") sig = new RooAddPdf(Form("sig_gaussCB%d_%s", _count, pdf.Data()), "", RooArgList(sig1, CB), sig1frac);

	// B0: the candidates with the K and pi masses swapped (wrong tag, WT: Bgen == 41000) are a signal of their own shape,
	// a double Gaussian at the right-tag (RT) mean plus an offset, its widths x scale. The RT shape comes from the RT MC,
	// the WT shape from the WT MC; both and the WT fraction of the MC signal are then fixed: the signal is RT + WT.
	// The other trees have no WT candidates (their RT MC is their whole MC).
	RooDataSet* dsRT = (RooDataSet*) dsMC->reduce("Bgen != 41000");
	RooDataSet* dsWT = (RooDataSet*) dsMC->reduce("Bgen == 41000");
	RooRealVar dmeanWT(Form("dmeanWT%d_%s", _count, pdf.Data()), "", 0., -0.05, 0.05);
	RooFormulaVar meanWT(Form("meanWT%d_%s", _count, pdf.Data()), "@0+@1", RooArgList(mean, dmeanWT));
	RooRealVar sigmaWT1(Form("sigmaWT1%d_%s", _count, pdf.Data()), "", 0.04, 0.005, 0.3);
	RooRealVar sigmaWT2(Form("sigmaWT2%d_%s", _count, pdf.Data()), "", 0.1, 0.005, 0.3);
	RooRealVar sigWT1frac(Form("sigWT1frac%d_%s", _count, pdf.Data()), "", 0.7, 0.01, 1);
	RooProduct scaled_sigmaWT1(Form("scaled_sigmaWT1%d_%s", _count, pdf.Data()), "", RooArgList(*scale, sigmaWT1));
	RooProduct scaled_sigmaWT2(Form("scaled_sigmaWT2%d_%s", _count, pdf.Data()), "", RooArgList(*scale, sigmaWT2));
	RooGaussian sigWT1(Form("sigWT1%d_%s", _count, pdf.Data()), "", *mass, meanWT, scaled_sigmaWT1);
	RooGaussian sigWT2(Form("sigWT2%d_%s", _count, pdf.Data()), "", *mass, meanWT, scaled_sigmaWT2);
	RooAddPdf sigWT(Form("sig_WT%d_%s", _count, pdf.Data()), "", RooArgList(sigWT1, sigWT2), sigWT1frac);
	RooRealVar fracWT(Form("fracWT%d_%s", _count, pdf.Data()), "", dsWT->sumEntries() / dsMC->sumEntries());

	RooRealVar* nsigMC = new RooRealVar(Form("nsigMC%d_%s", _count, pdf.Data()), "", dsRT->sumEntries(), 0.9 * dsRT->sumEntries(), 1.1 * dsRT->sumEntries());
	RooAddPdf* modelMC = new RooAddPdf(Form("modelMC%d_%s", _count, pdf.Data()), "", RooArgList(*sig), RooArgList(*nsigMC));
	scale->setConstant();

	mass->setRange("signal", init_mean - 0.07, init_mean + 0.07);
	if (tree == "ntKp") mass->setRange("signal", init_mean - 0.1, init_mean + 0.1);
	else if (tree == "ntmix_X3872") mass->setRange("signal", init_mean - 0.035, init_mean + 0.035);
	else if (tree == "ntmix_PSI2S") mass->setRange("signal", init_mean - 0.03, init_mean + 0.03);

	RooFitResult* fitResultMC = modelMC->fitTo(*dsRT, Save(), Extended(), Range("signal"), AsymptoticError(true), EvalBackend("cpu"));
	if (strict) checkFit(fitResultMC, "MC", _count);
	RooAddPdf* sigRT = sig;
	if (tree == "ntKstar") {
		mean.setConstant();
		sigWT.fitTo(*dsWT, AsymptoticError(true), EvalBackend("cpu"));
		mean.setConstant(false);
		sig = new RooAddPdf(Form("sig_RTWT%d_%s", _count, pdf.Data()), "", RooArgList(sigWT, *sig), fracWT);
	}
	if (variation == "" && pdf == "") {
		wMC.import(*dsMC);
		wMC.import(*modelMC, RecycleConflictNodes());
		RooArgSet* mcFitParameters = wMC.pdf(Form("modelMC%d_", _count))->getParameters(*wMC.data(Form("mc%d", _count)));
		wMC.saveSnapshot(Form("mcFitPars_bin%d", _count), *mcFitParameters, true);
		delete mcFitParameters;
	}
	w.import(*nsigMC);

	double xMinPlot = mass->getMin();
	double xMaxPlot = mass->getMax();
	if (tree == "ntphi") { xMinPlot = 5.2; xMaxPlot = 5.55; }
	else if (tree == "ntKp") { xMinPlot = 5.05; xMaxPlot = 5.55; }
	else if (tree == "ntKstar") { xMinPlot = 5.05; xMaxPlot = 5.55; }

	TString xTtile_decayC = "";
	if (tree == "ntmix_X3872" || tree == "ntmix_PSI2S") xTtile_decayC = "m_{J/#psi #pi^{+} #pi^{-}} [GeV/c^{2}]";
	else if (tree == "ntphi") xTtile_decayC = "m_{J/#psi K^{+} K^{-}} [GeV/c^{2}]";
	else if (tree == "ntKstar") xTtile_decayC = "m_{J/#psi #pi^{+} K^{-}} [GeV/c^{2}]";
	else if (tree == "ntKp") xTtile_decayC = "m_{J/#psi K^{+}} [GeV/c^{2}]";

	const int signalColor = (tree == "ntmix_PSI2S") ? kOrange - 2 : kOrange - 3;

	// The MC fit on CV: the right-tag one (the signal MC of every tree but B0) or, B0, the wrong-tag one (cMCWT)
	auto drawMC = [&](TCanvas* cv, bool wrongTag) {
		RooDataSet* dsPlot = wrongTag ? dsWT : dsRT;
		RooAbsPdf* pdfMC = wrongTag ? static_cast<RooAbsPdf*>(&sigWT) : static_cast<RooAbsPdf*>(modelMC);
		const TString range = wrongTag ? "all" : "signal";
		const int color = wrongTag ? kYellow + 1 : signalColor;
		cv->Clear();
		cv->cd();
		TPad* pMC1 = new TPad(Form("pMC1_%d_%d", _count, wrongTag), "", 0., 0., 1., 1.);
		pMC1->SetBorderMode(1);
		pMC1->SetFrameBorderMode(0);
		pMC1->SetBorderSize(2);
		pMC1->SetBottomMargin(0.22);
		pMC1->SetLeftMargin(0.14);
		pMC1->SetRightMargin(0.04);
		pMC1->Draw();

		RooPlot* frameMC = mass->frame(Range(xMinPlot, xMaxPlot));
		frameMC->SetTitle("");
		frameMC->GetYaxis()->SetTitle(TString::Format("Events / (%g MeV/c^{2})", (mass->getMax() - mass->getMin()) / NBIN * 1000));
		frameMC->GetYaxis()->SetTitleOffset(2.15);
		frameMC->GetYaxis()->SetTitleSize(0.035);
		frameMC->GetXaxis()->SetTitle(xTtile_decayC);
		frameMC->GetXaxis()->SetTitleSize(0.030);
		frameMC->GetXaxis()->SetTitleOffset(1.10);
		frameMC->GetXaxis()->CenterTitle();
		frameMC->GetYaxis()->SetTitleFont(42);
		frameMC->GetXaxis()->SetLabelFont(42);
		frameMC->GetYaxis()->SetLabelFont(42);
		frameMC->GetXaxis()->SetLabelOffset(0.012);
		frameMC->GetXaxis()->SetLabelSize(0.031);
		frameMC->GetXaxis()->SetTickLength(0.035);
		frameMC->GetYaxis()->SetTitleSize(0.027);
		frameMC->GetYaxis()->SetLabelSize(0.027);
		frameMC->SetStats(0);

		pMC1->cd();
		dsPlot->plotOn(frameMC, Name(Form("dsMC%d_%s", _count, pdf.Data())), Binning(NBIN), MarkerSize(0.5), MarkerStyle(8), LineColor(1), LineWidth(1));
		pdfMC->plotOn(frameMC, Name(Form("sigMC%d_%s", _count, pdf.Data())), Range(range), NormRange(range), Normalization(wrongTag ? dsWT->sumEntries() : nsigMC->getVal(), RooAbsReal::NumEvent), DrawOption("LF"), FillStyle(3002), FillColor(color), LineStyle(7), LineColor(color), LineWidth(1));
		pdfMC->plotOn(frameMC, Name(Form("modelMCcurve%d_%s", _count, pdf.Data())), DrawOption("L"), LineWidth(0));
		frameMC->SetMinimum(0);
		frameMC->SetMaximum(2.6 * frameMC->GetMaximum());
		FitColumns(frameMC, pMC1, pdfMC, Form("dsMC%d_%s", _count, pdf.Data()), 0.69, true, 1.0);
		frameMC->Draw();
		TLatex* mesonNameMC = new TLatex(0.2, 0.85, FitParticleLabel(tree, true));
		setupLABELS(mesonNameMC, 0.060, true);
		cv->RedrawAxis();

		const TString kind = wrongTag ? "Wrong-tag" : (tree == "ntKstar" ? "Right-tag" : "Signal");
		TLegend* legMC = new TLegend(0.17, 0.69, 0.45, 0.78, NULL, "brNDC");  // under the particle label
		legMC->SetBorderSize(0);
		legMC->SetTextSize(0.035);
		legMC->SetTextFont(42);
		legMC->SetFillStyle(0);
		legMC->AddEntry(frameMC->findObject(Form("dsMC%d_%s", _count, pdf.Data())), kind + " MC", "lp");
		legMC->AddEntry(frameMC->findObject(Form("sigMC%d_%s", _count, pdf.Data())), kind + " PDF", "f");
		legMC->Draw();
	};
	drawMC(cMC, false);
	if (tree == "ntKstar") drawMC(cMCWT, true);

	double n_signal_initial = ds->sumEntries(TString::Format("abs(Bmass-%g)<%g", init_mean, (tree == "ntmix_X3872" || tree == "ntmix_PSI2S") ? 0.005 : 0.05));
	const double nsigInit = std::max(0.0, n_signal_initial * 0.4);
	const double nsigMax = std::max(10.0, n_signal_initial * 2.0);
	RooRealVar nsig(Form("nsig%d_%s", _count, pdf.Data()), "", nsigInit, 0.0, nsigMax);

	RooRealVar nbkg(Form("nbkg%d_%s", _count, pdf.Data()), "", ds->sumEntries() * 0.7, ds->sumEntries() * 0.1, ds->sumEntries());
	RooRealVar a0(Form("a0%d_%s", _count, pdf.Data()), "", -0.35, -2, 2);
	RooRealVar a1(Form("a1%d_%s", _count, pdf.Data()), "", -0.05, -2, 2);
	RooRealVar a2(Form("a2%d_%s", _count, pdf.Data()), "", 0.01, -2, 2);
	RooChebychev bkg_2nd(Form("bkg%d_%s", _count, pdf.Data()), "", *mass, RooArgList(a0, a1));
	RooChebychev bkg_3rd(Form("bkg%d_%s", _count, pdf.Data()), "", *mass, RooArgSet(a0, a1, a2));
	RooRealVar lambda(Form("lambda%d_%s", _count, pdf.Data()), "lambda", -0.5, -5., 0.1);
	RooExponential bkg(Form("bkg%d_%s", _count, pdf.Data()), "", *mass, lambda);

	// at least 25 partially reconstructed B (user, 2026-11-22): the free yield went to 0 in some bins and variations
	const double nbkgPartInit = std::max(25.0, 0.05 * ds->sumEntries());
	RooRealVar nbkg_part_r(Form("nbkg_part_r%d_%s", _count, pdf.Data()), "", nbkgPartInit, 25.0, ds->sumEntries());
	// edge width at least 15 MeV (user, 2026-11-22): a smooth partially reconstructed B, not the step the free fit took
	RooRealVar* m_nonprompt_scale = new RooRealVar(Form("m_nonprompt_scale%d_%s", _count, ""), "m_nonprompt_scale", 0.02, 0.015, 0.1);
	RooRealVar* m_nonprompt_shift = new RooRealVar(Form("m_nonprompt_shift%d_%s", _count, ""), "m_nonprompt_shift", 5.15, 5.1, 5.2);
	RooGenericPdf* erfc = new RooGenericPdf(Form("erfc%d", _count), "0.5*TMath::Erfc((@0-@2)/@1)", RooArgList(*mass, *m_nonprompt_scale, *m_nonprompt_shift));

	RooAddPdf* model = nullptr;
	if (tree == "ntmix_X3872" || tree == "ntmix_PSI2S") {
		if ((variation == "" && pdf == "") || variation == "signal") model = new RooAddPdf(Form("model%d_%s", _count, pdf.Data()), "", RooArgList(*sig, bkg_2nd), RooArgList(nsig, nbkg));
		if (variation == "background" && pdf == "3rd") model = new RooAddPdf(Form("model%d_%s", _count, pdf.Data()), "", RooArgList(*sig, bkg_3rd), RooArgList(nsig, nbkg));
	}
	// B mesons, every system: exponential nominal background, 2nd-order Chebychev variation (as roofitCombined.h)
	if (tree == "ntphi" || tree == "ntKstar") {
		if ((variation == "" && pdf == "") || variation == "signal") model = new RooAddPdf(Form("model%d_%s", _count, pdf.Data()), "", RooArgList(*sig, bkg), RooArgList(nsig, nbkg));
		if (variation == "background" && pdf == "2nd") model = new RooAddPdf(Form("model%d_%s", _count, pdf.Data()), "", RooArgList(*sig, bkg_2nd), RooArgList(nsig, nbkg));
	}
	if (tree == "ntKp") {
		if ((variation == "" && pdf == "")) model = new RooAddPdf(Form("model%d_%s", _count, pdf.Data()), "", RooArgList(*sig, bkg, *erfc), RooArgList(nsig, nbkg, nbkg_part_r));
		if (pdf == "mass_range") model = new RooAddPdf(Form("model%d_%s", _count, pdf.Data()), "", RooArgList(*sig, bkg), RooArgList(nsig, nbkg));
		if (variation == "background" && pdf == "2nd") model = new RooAddPdf(Form("model%d_%s", _count, pdf.Data()), "", RooArgList(bkg_2nd, *sig, *erfc), RooArgList(nbkg, nsig, nbkg_part_r));
		if (variation == "signal" && pdf == "1gauss") model = new RooAddPdf(Form("model%d_%s", _count, pdf.Data()), "", RooArgList(bkg, sig1, *erfc), RooArgList(nbkg, nsig, nbkg_part_r));
		if (variation == "signal" && (pdf == "3gauss" || pdf == "floating" || pdf == "gauss_cb")) model = new RooAddPdf(Form("model%d_%s", _count, pdf.Data()), "", RooArgList(*sig, bkg, *erfc), RooArgList(nsig, nbkg, nbkg_part_r));
	}

	scale->setConstant(false);
	sigma1.setConstant();
	if (pdf != "1gauss") {
		sigma2.setConstant();
		sig1frac.setConstant();
	}
	if (variation == "signal" && pdf == "3gauss") {
		sigma3.setConstant();
		sig2frac.setConstant();
	}
	if (variation == "signal" && pdf == "gauss_cb") {
		sigma4cb.setConstant();
		n.setConstant();
		alpha.setConstant();
	}
	// the mean keeps the value of the MC fit in every case but the systematic variation "floating" (GetSignalSystematicModels)
	if (pdf != "floating") mean.setConstant();
	// B0: the WT shape of the WT MC
	dmeanWT.setConstant();
	sigmaWT1.setConstant();
	sigmaWT2.setConstant();
	sigWT1frac.setConstant();

	TString fitRange = (pdf == "mass_range") ? "m_rangeB" : "all";
	RooFitResult* fitResult = model->fitTo(*ds, Save(), Extended(kTRUE), Range(fitRange), EvalBackend("cpu"));
	if (strict) checkFit(fitResult, "DATA", _count);
	fitResult->Print("v");
	w.import(*model);

	c->cd();
	RooPlot* frame = mass->frame(Range(xMinPlot, xMaxPlot));
	frame->SetStats(0);
	frame->SetTitle("");
	frame->GetYaxis()->SetTitle(TString::Format("Events / (%g MeV/c^{2})", (mass->getMax() - mass->getMin()) / NBIN * 1000));
	frame->GetYaxis()->SetTitleOffset(2.);
	frame->GetXaxis()->SetTitleOffset(1.2);
	frame->GetYaxis()->SetTitleSize(0.035);
	frame->GetXaxis()->SetTitleSize(0.);
	frame->GetXaxis()->SetTitleFont(0);
	frame->GetYaxis()->SetTitleFont(42);
	frame->GetXaxis()->SetLabelFont(42);
	frame->GetYaxis()->SetLabelFont(42);
	frame->GetXaxis()->SetLabelSize(0);
	frame->GetYaxis()->SetLabelSize(0.035);
	TPad* p1 = new TPad("p1", "p1", 0., 0.22, 1., 1);
	p1->SetBorderMode(1);
	p1->SetFrameBorderMode(0);
	p1->SetBorderSize(2);
	p1->SetBottomMargin(0.01);
	p1->SetLeftMargin(0.14);
	p1->SetRightMargin(0.04);
	p1->Draw();
	TPad* p2 = new TPad("p2", "p2", 0., 0., 1., 0.22);
	p2->SetTopMargin(0.0);
	p2->SetBottomMargin(0.34);
	p2->SetLeftMargin(0.14);
	p2->SetRightMargin(0.04);
	p2->SetBorderMode(0);
	p2->SetBorderSize(2);
	p2->SetFrameBorderMode(0);
	p2->SetTicks(1, 1);
	p2->Draw();

	p1->cd();
	ds->plotOn(frame, Name(Form("ds_cut%d", _count)), Binning(NBIN), MarkerSize(0.5), MarkerStyle(8), MarkerColor(1), LineColor(1), LineWidth(1));
	model->plotOn(frame, Name(Form("model%d_%s", _count, pdf.Data())), Range(fitRange), NormRange(fitRange), Precision(1e-6), DrawOption("L"), LineColor(2), LineWidth(1));
	model->plotOn(frame, Name(Form("sig%d_%s", _count, pdf.Data())), Components(*sigRT), DrawOption("LF"), FillStyle(3002), FillColor(signalColor), LineStyle(7), LineColor(signalColor), LineWidth(1));
	if (tree == "ntKp") model->plotOn(frame, RooFit::Name(Form("erfc%d_%s", _count, "")), Components(*erfc), Range(fitRange), NormRange(fitRange), LineColor(kGreen + 3), LineStyle(9), LineWidth(2), DrawOption("L"));
	if (tree == "ntKstar") model->plotOn(frame, Name(Form("wt%d_%s", _count, pdf.Data())), Components(sigWT), DrawOption("LF"), FillStyle(3002), FillColor(kYellow + 1), LineStyle(7), LineColor(kYellow + 1), LineWidth(1));
	model->plotOn(frame, Name(Form("bkg%d_%s", _count, pdf.Data())), Components(bkg), Range(fitRange), NormRange(fitRange), Precision(1e-6), DrawOption("L"), LineStyle(7), LineColor(4), LineWidth(1));
	double chi2Ndf = frame->chiSquare(Form("model%d_%s", _count, pdf.Data()), Form("ds_cut%d", _count), fitResult->floatParsFinal().getSize());
	if (!std::isfinite(chi2Ndf) || chi2Ndf < 0) chi2Ndf = -1.0;
	RooRealVar chi2Var(Form("chi2_data_norm%d_%s", _count, pdf.Data()), "", chi2Ndf);
	w.import(chi2Var);
	const double legBottom = 0.78 - 0.045 * ((tree == "ntKp" || tree == "ntKstar") ? 5 : 4);
	FitColumns(frame, p1, model, Form("ds_cut%d", _count), legBottom, true, 0.47);
	frame->Draw();

	TLegend* leg = new TLegend(0.17, legBottom, 0.45, 0.78, NULL, "brNDC");
	leg->SetBorderSize(0);
	leg->SetFillStyle(0);
	leg->SetTextSize(0.035);
	leg->SetTextFont(42);
	leg->AddEntry(frame->findObject(Form("ds_cut%d", _count)),
	              system.Contains("nonPrompt") ? "B-enriched Data" : "Data", "LEP");
	leg->AddEntry(frame->findObject(Form("model%d_%s", _count, pdf.Data())), "Fit Model", "l");
	leg->AddEntry(frame->findObject(Form("bkg%d_%s", _count, pdf.Data())), " Comb. Bkg.", "l");
	if (tree == "ntKp") {
		leg->AddEntry(frame->findObject(Form("sig%d_%s", _count, pdf.Data())), " B^{+} #rightarrow J/#psi K^{+}", "f");
		leg->AddEntry(frame->findObject(Form("erfc%d_%s", _count, pdf.Data())), " B #rightarrow J/#psi X", "l");
	} else if (tree == "ntmix_X3872") {
		leg->AddEntry(frame->findObject(Form("sig%d_%s", _count, pdf.Data())), " X(3872) #rightarrow J/#psi #pi^{+} #pi^{-}", "f");
	} else if (tree == "ntmix_PSI2S") {
		leg->AddEntry(frame->findObject(Form("sig%d_%s", _count, pdf.Data())), " #psi(2S) #rightarrow J/#psi #pi^{+} #pi^{-}", "f");
	} else if (tree == "ntphi") {
		leg->AddEntry(frame->findObject(Form("sig%d_%s", _count, pdf.Data())), " B_{s}^{0} #rightarrow J/#psi K^{+}K^{-}", "f");
	} else if (tree == "ntKstar") {
		leg->AddEntry(frame->findObject(Form("sig%d_%s", _count, pdf.Data())), " B^{0} #rightarrow J/#psi K^{*} (RT)", "f");
		leg->AddEntry(frame->findObject(Form("wt%d_%s", _count, pdf.Data())), " B^{0}, K#leftrightarrow#pi swap (WT)", "f");
	}
	leg->Draw();

	p2->cd();
	RooHist* pull_hist = frame->pullHist(Form("ds_cut%d", _count), Form("model%d_%s", _count, pdf.Data()));
	pull_hist->SetMarkerSize(0.5);
	RooPlot* pull_plot = mass->frame(Range(xMinPlot, xMaxPlot));
	pull_plot->addPlotable(static_cast<RooPlotable*>(pull_hist), "XP");
	pull_plot->SetTitle("");
	pull_plot->SetXTitle(xTtile_decayC.Data());
	pull_plot->SetYTitle("Pull");
	pull_plot->GetYaxis()->SetTitleFont(42);
	pull_plot->GetYaxis()->SetTitleSize(0.13);
	pull_plot->GetYaxis()->CenterTitle(kTRUE);
	pull_plot->GetYaxis()->SetLabelOffset(0.01);
	pull_plot->GetYaxis()->SetLabelFont(42);
	pull_plot->GetYaxis()->SetLabelSize(0.12);
	pull_plot->GetYaxis()->SetNdivisions(305);
	pull_plot->GetYaxis()->SetTitleOffset(0.55);
	pull_plot->GetYaxis()->SetRangeUser(-3.5, 3.5);
	pull_plot->GetXaxis()->SetTitleSize(0.13);
	pull_plot->GetXaxis()->SetTitleOffset(1.0);
	pull_plot->GetXaxis()->CenterTitle();
	pull_plot->GetXaxis()->SetLabelFont(42);
	pull_plot->GetXaxis()->SetLabelOffset(0.01);
	pull_plot->GetXaxis()->SetLabelSize(0.14);
	pull_plot->GetXaxis()->SetTickLength(0.16);
	pull_plot->Draw();
	TLine* line_ref = new TLine(xMinPlot, 0., xMaxPlot, 0.);
	line_ref->SetLineStyle(1);
	line_ref->SetLineColor(2);
	line_ref->SetLineWidth(1);
	line_ref->Draw("same");

	cout << "\n-------------------------------------------------------------------------------------- \n" << endl;
	cout << "Signal Yield Y_s = " << nsig.getVal() << "     yield Error = " << nsig.getError();
	cout << "\n-------------------------------------------------------------------------------------- \n" << endl;

	p1->cd();
	return fitResult;
}
// END OF MAIN FITTING FUNCTION
