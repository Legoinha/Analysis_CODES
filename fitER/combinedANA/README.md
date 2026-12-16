# combinedANA: simultaneous fit of the PbPb years

`roofitCombined.C` fits the PbPb years of one tree together, bin by bin: one `RooSimultaneous` over a `year`
category. It works for the five fit trees, `ntmix_X3872`, `ntmix_PSI2S`, `ntKp`, `ntphi` and `ntKstar`, with
the model of `../roofitB.h` in every year:

| tree | signal | background |
|---|---|---|
| `ntmix_X3872`, `ntmix_PSI2S` | double Gaussian | 2nd-order Chebychev |
| `ntphi` | double Gaussian | exponential |
| `ntKstar` | double Gaussian + wrong tag (double Gaussian, fraction fixed from MC) | exponential |
| `ntKp` | double Gaussian | exponential + erfc (partially reconstructed B) |

Common to all years (one object for all of them) are:

- the peak position `mean`: fixed to its (common) MC value in the nominal fit of every tree; letting it float in
  the data is the signal variation `floating`;
- for `ntKp`, the shape of the partially reconstructed B (`m_nonprompt_scale`, at least 15 MeV for a smooth edge,
  `m_nonprompt_shift`; its yield at least 25 events per year and bin): the same decays in every year, one erfc pdf for all years (its numerical normalization is
  computed once per likelihood evaluation); its yield stays per year.

Every other parameter belongs to its year:

- the yields: signal, combinatorial background, partially reconstructed B (ntKp) and the MC normalization;
- the signal shape (sigmas and fractions), fitted on the MC of the year and then locked;
- the data/MC resolution scale factor `scale`, floating;
- the combinatorial background shape (Chebychev coefficients or exponential slope).

The single-year fit, `../roofitB.C`, stays the fit of ppRef (one year per tree) and the check of each PbPb year on
its own. Both write the same files in the same place (Products).

## Inputs and selection

Every fit, combined or single-year (`../doRoofit.sh`), takes its inputs the same way, from `../fit_inputs.sh`
(`read_record TREE SYSTEM`): the Punzi record of the tree in the system (`optimalCUT_X_punzi.C`, run first on the files
by path), `selectionER/optimalCUT/<record tree>/<case>/<tag>/punzi_summary.root`. From it: its `data_file`, `mc_file`,
its selection, for the inclusive, pT and centrality fits alike, the pre-cut and the pT range of the inclusive bin
(`preCut`) with the working point of each pT bin of the scan in that bin,
`preCut && ((pT bin 1 && Prediction > WP1) || (pT bin 2 && Prediction > WP2) || ...)` (2026-11-22: against the
inclusive working point in every bin, it gains in the lowest pT bin and is neutral above). The pT bins of the scan only
set where the working point changes; the bins of the fits are defined in `../fit_inputs.sh` alone (`fit_bins`), and from
the fit on they are metadata (`analysisVarBins`). The records of each tree:

- B mesons (PbPb23-26, samples of an external XGBoost: pre-cut 5 < m < 6 GeV, pT > 7.5 GeV, |y| < 2.4; one PbPb23
  MC, scored by the model of each year): `optimalCUT/<tree>/<year>/xgb_external/`.
- ntmix (PbPb23-25, the NN production samples `selectionER/scored_samples/ntmix/<YEAR>_pt10y24_q20/`, pre-cut
  10 < pT < 50 GeV, |y| < 2.4, Q < 0.20, scan bins 10-15-25-50): `optimalCUT/ntmix/<YEAR>_pt10y24_q20/nn_auc/`, the
  X(3872) case; ppRef `optimalCUT/ntmix/ppRef_pt7p5y24/nn_auc/`. psi(2S) takes the same DATA and selection, with its
  own MC (the X(3872) MC file name with `_PSI2S` for `_X3872`). The PbPb records are not produced yet: until they are,
  the ntmix combined fits stop at reading them.
- `<system>_nonPrompt` (single-year fits): the record of the system, the non-prompt MC next to the prompt one
  (`_NONPROMPT`) and `BLxy*(Bmass/Bpt) > 0.015` added to the selection.

The fits use the vectorized RooFit evaluation (`EvalBackend("cpu")`) and the asymptotic errors for the weighted MC.

The driver settings: `YEARS` per tree and `SYST` (top of `doCombinedRoofit.sh`); the bins of every fit (`fit_bins`: B
mesons 7.5-50 GeV, pT bins 7.5-12.5-17.5-22.5-50; ntmix PbPb 15-50 GeV, 15-25-50; ntmix ppRef 7.5-50 GeV, 7.5-10-15-25-50;
centrality 0-10-20-30-40-50 %, multiplicity) and the MC weight (`mc_weight`: PbPb `pThatXncoll`) in `../fit_inputs.sh`.

`FIT` is one fit: `inclusive` (for validation), `Bpt`, `CentBin` or `nChargedTracks` (binned, with `SYST`). They write
different files, so the fits of every tree run in parallel, one tmux window each:

```bash
cd fitER/combinedANA
tmux new-session -d -s fit_Bmesons -n ntKp_inclusive "bash doCombinedRoofit.sh ntKp inclusive > ../logs/combined_PbPb23242526_ntKp_inclusive.log 2>&1"
tmux new-window -t fit_Bmesons -n ntKp_Bpt "bash doCombinedRoofit.sh ntKp Bpt > ../logs/combined_PbPb23242526_ntKp_Bpt.log 2>&1"
tmux new-window -t fit_Bmesons -n ntKp_CentBin "bash doCombinedRoofit.sh ntKp CentBin > ../logs/combined_PbPb23242526_ntKp_CentBin.log 2>&1"
tmux new-window -t fit_Bmesons -n ntKp_mult "bash doCombinedRoofit.sh ntKp nChargedTracks > ../logs/combined_PbPb2324_ntKp_nChargedTracks.log 2>&1"
bash doCombinedRoofit.sh ntmix_X3872 inclusive
bash doCombinedRoofit.sh ntmix_X3872 Bpt
```

The single-year fit (`../roofitB.C`: ppRef, ppRef_nonPrompt, or one PbPb year on its own) has the same driver
structure, `../doRoofit.sh <TREE> <SYSTEM> <FIT>` (FIT: inclusive, Bpt, nChargedTracks, CentBin), with the same
inputs (`../fit_inputs.sh`):

```bash
cd fitER
for f in inclusive Bpt nChargedTracks; do bash doRoofit.sh ntmix_X3872 ppRef $f > logs/ppRef_ntmix_X3872_$f.log 2>&1; done
bash doRoofit.sh ntmix_PSI2S ppRef_nonPrompt Bpt
```

The macro itself:

```cpp
roofitCombined(TREE, FULL, YEARS, INPUTDATA, INPUTMC, SELECTIONS, VAR, VAR_BINS, SYST, MCWEIGHT)
```

`FULL=1` is the inclusive fit (validation), `FULL=0` the binned fit (Acc x Eff); `SYST=1` adds the fit-model
variations (Systematics) to the binned fit. `MCWEIGHT` is the MC weight, `pThatreweight` or `pThatreweight` times an event
weight (`pThatXncoll`, `pThatXmult`) read from the weights file of the tree and year,
`flatER/weights/<TREE>_<YEAR>_eventWeights.root` (`flatER/EventWeights.C`, `flatER/EventWeight.h`); it is recorded
(`mcWeight`) and read from there by validation and Acc x Eff. `doCombinedRoofit.sh` uses `pThatXncoll` in every PbPb fit
(inclusive, pT, centrality, multiplicity).
With a single year in `YEARS` the combined fit is a single-year fit
with the products below, which tests the chain before the other years exist.

`VAR` is any branch of the fit datasets: `Bpt` (pT-binned, `FIT=Bpt`), `CentBin` (centrality-binned, B mesons,
`FIT=CentBin`: bins `CENT_BINS` in %, in the pT range of the inclusive fit, part of the selection) or `nChargedTracks`
(multiplicity-binned, B mesons, `FIT=nChargedTracks`: bins `MULT_BINS` of PbPb, 1000-2000-3000-4000-5000-6000, in the pT
range of the inclusive fit; the efficiency-corrected multiplicity, so PbPb23 and PbPb24 only, combined in
`ROOTfiles/PbPb23_PbPb24/`: PbPb25/26 have no tracking-efficiency table, nChargedTracks == nChargedTracks_UNCORR there).
The products carry the variable in their names (`fitResults_<TREE>_CentBin_<YEAR>.root`, plots in
`results/<YEAR>/<TREE>/CentBin/`), next to the pT ones.

## The fit of one bin

1. The MC of all years, fitted simultaneously in the signal window (pThat-weighted, `scale` fixed to 1, a shape
   and a normalization per year, one `mean`), sets the signal shape of every year. It is the right-tag MC
   (`Bgen != 41000`, the whole MC but for B0). B0: then the wrong-tag candidates (K and pi masses swapped,
   `Bgen == 41000`) of each year on their own, a double Gaussian at `mean` plus an offset, its widths times `scale`;
   the B0 signal is right tag + wrong tag, the wrong-tag fraction the share of the year's MC. One yield `nsig` is the
   whole B0 signal, so the sPlot (validation, Acc x Eff) takes both.
2. With the shapes locked, the data of all years are fitted simultaneously over the mass range of `roofitB.C`:
   one `mean` (and, for ntKp, one partially reconstructed B shape) for all years, per-year yields, `scale` and
   combinatorial background shapes.

## Systematics (`SYST=1`, binned fit)

Every variation of `GetBackgroundSystematicModels` and `GetSignalSystematicModels` (`../aux/uti.h`) is a whole
combined fit again, with the variation in every year at once and, again, the same parameters common:

- background variations (B mesons: 2nd-order Chebychev; ntmix: 3rd-order) replace the nominal background of every year; the MC fit
  is unchanged;
- signal variations (1gauss, 3gauss, gauss_cb) refit the MC of every year with the varied shape, then the data;
  `floating` lets the (shared) mean float in the data, for every tree.

For every year and bin, the deviation of the year's signal yield from the nominal one, |Y_var - Y_nom| / Y_nom, is
recorded; the background and signal systematics are the largest deviation of each family, the total their sum
in quadrature, as in `roofitB.C`. Each year gets its tables, its graph and
`fit_totalSystematic_leadingUnc_<TREE>_<YEAR>_<VAR>.root`, the resultER input. Because a variation is applied to
all years together, the deviations of the years are fully correlated by construction: a result summed over years
adds them linearly, not in quadrature. Sharing the shapes across the years is not varied.

## Significance (X(3872) and B0: `TreeSetup::significance`)

- On the plot of each year: S/sqrt(S+B) in +-2 sigma_eff around the mean (`GetSignificance`), computed on the
  per-year export of the combined fit.
- On the add-up plot and in `hCombinedSignificance`: the significance of the signal of all years together, from
  the likelihood ratio of the simultaneous fit against no signal in any year (all yields fixed to 0, everything
  else refitted), q0 = 2 (NLL_0 - NLL). With k years whose yields are bounded at 0, q0 follows the chi-bar-squared
  mixture sum_j C(k,j)/2^k chi2_j, which gives the p-value and Z_LR. Past q0 ~ 1400 the p-value underflows a
  double; Z_LR is then sqrt(q0), the asymptotic value for one bounded yield.

## Products

Everything goes to the folders of `roofitB.C`. **Each year gets the files of a single-year fit, under the same
names, in `fitER/ROOTfiles/<YEAR>/`, replacing the ones there**: validation, Acc x Eff and resultER read one place,
whichever fit wrote it last. To be sure the files of a PbPb year are those of the combined fit, run the combined
fit again; its files carry `fitStrategy = combined` (a single-year fit writes no such key).

```text
fitER/ROOTfiles/<YEAR>/nominalFitModel_<TREE>_<YEAR>.root          FULL=1   validation
fitER/ROOTfiles/<YEAR>/fitResults_<TREE>_<VAR>_<YEAR>.root         FULL=0   Acc x Eff (data)
fitER/ROOTfiles/<YEAR>/mcFitResults_<TREE>_<VAR>_<YEAR>.root       FULL=0   Acc x Eff (MC closure)
fitER/ROOTfiles/<YEAR>/systematicFILES/fit_totalSystematic_leadingUnc_<TREE>_<YEAR>_<VAR>.root   SYST=1, resultER
fitER/ROOTfiles/<COMBO>/combinedFitModel_<TREE>_<COMBO>.root              FULL=1
fitER/ROOTfiles/<COMBO>/combinedFitResults_<TREE>_<VAR>_<COMBO>.root      FULL=0

fitER/results/<YEAR>/<TREE>/<VAR>/data_<YEAR>_<VAR>_<low>_<high>[_<variation>]_<TREE>.pdf   (and mc_)
fitER/results/<YEAR>/tables/systematics_tables_<TREE>_<YEAR>_<VAR>.tex/.pdf
fitER/results/<YEAR>/Graphs/general_systematics_plot_<TREE>_<YEAR>_<VAR>.pdf
fitER/results/<COMBO>/<TREE>/<VAR>/data_<COMBO>_<VAR>_<low>_<high>_<TREE>.pdf   add-up plots (below)
fitER/results/<COMBO>/Graphs/{raw_yield,chi2,resolution,scale_variation}_<TREE>_<COMBO>_<VAR>.pdf
```

`<COMBO>` is the years joined by `_` (`PbPb23_PbPb24`).

**Add-up plot.** No fit is made to the summed data: the fit is simultaneous, and each year's model is normalized to
that year's yields. The add-up plot shows the data of all years summed, the combined fit (the sum of the yearly
fits, red, drawn above everything), the signal of every year (dashed: PbPb23 orange, PbPb24 yellowish) and the
background of all years ("Bkg.": combinatorial and partially reconstructed B, dashed blue); the pulls and the chi2/ndf compare the summed data with the
combined fit, with the floating parameters of the combined fit.

The per-year files have the keys and object names of `roofitB.C`: the year's data as `data`, `model<N>_`,
`nsig<N>_`, `nbkg<N>_`, `nbkg_part_r<N>_`, `mean<N>_`, `sigma1<N>_`, `sig_doubleG<N>_`, `bkg<N>_`, `erfc<N>`,
`scale`, the snapshots `nominalPars_bin<N>` (the floating parameters of the combined fit, shared ones included)
and `mcFitPars_bin<N>`, `hPt`, `hPtMC`, and the metadata keys `inputData`, `inputMC`, `selectionCut`,
`variableName`, `analysisVarBins`, `massMin`, `massMax`, `nMassBins`. They add `fitStrategy` (`combined`),
`combinedYears`, `sharedParameters` (`the signal mean`, plus the partially reconstructed B shape for ntKp),
`combinedFile`. So the validation and the Acc x Eff
correction run on each year independently, exactly as on a single-year fit.

The combined file holds `ws_combined` (the `RooSimultaneous` of every bin, the combined data with its `year`
category, the snapshots `nominalPars_bin<N>`), `hPt_<year>` of every year, `hPtSum` (the summed yield, its error
from the covariance of the combined fit), `hCombinedSignificance` (X(3872)) and the inputs and selection of every
year (`inputData_<year>`, `inputMC_<year>`, `selectionCut_<year>`).

## Downstream

Validation (`plotER/Validation/run_DataSIGNAL_VS_MC.sh <TREE> <YEAR>`), Acc x Eff (`effER/`) and resultER read
`fitER/ROOTfiles/<YEAR>/` for every year, ppRef and PbPb alike.
