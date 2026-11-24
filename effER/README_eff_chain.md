# Acc x Eff production chain

Run these commands from **effER/**. Every call works on one tree in one year, independently of the others.
Supported names are exact and case-sensitive:

- trees: **ntmix_X3872**, **ntmix_PSI2S**, **ntKp**, **ntphi**, **ntKstar**
- years: **ppRef** and the PbPb years (**PbPb23**, **PbPb24**, **PbPb25**, **PbPb26**); each PbPb year is its own
  system, with its own inputs and outputs (below)
- map dimensions: **0D**, **1D**, **2D**
- efficiency weights: **raw** and **Prediction** (the classifier score) only; never a variable that is an axis of
  the map (**Bpt**, **By**), see section 1
- reading methods: **sPlot**, **mWindow**, **sideband**

There are no aliases, fallback samples, or name normalization.

## Inputs

Only binned fit products enter this chain, from **../fitER/ROOTfiles/<YEAR>/** for every year: the single-year
fit (`roofitB.C`) or, for a PbPb year, the per-year files of the combined fit (`combinedANA`), which have the same
names and replace them.

~~~text
../fitER/ROOTfiles/<YEAR>/fitResults_<TREE>_Bpt_<YEAR>.root
../fitER/ROOTfiles/<YEAR>/fitResults_<TREE>_<VAR>_<YEAR>.root
../fitER/ROOTfiles/<YEAR>/mcFitResults_<TREE>_<VAR>_<YEAR>.root
~~~

The first file supplies **inputMC**, the reconstructed selection, and the Bpt analysis bins to map production.
The second supplies fitted data yields, stored data, snapshots, and models to map reading. The third is the
MC-only closure input.

**inputMC** is the scored MC sample the fit of the year read (the reconstructed tree and its score). The generator
tree **ntGen** is read from the flat MC of the year:

the file `GetAccEffSetup` (`aux/uti.h`) names for the tree and year, in the shared area `RUN3_Data_MC_sharing`, for
every tree the flat MC the scored MC of the fit was made from (`selectionER/ML_selection/settings.py`, CASES files):

- B mesons: `Bmesons/<YEAR>/flat_<TREE>_<YEAR>_MC.root`. For now there is one PbPb MC, the PbPb23 one, for every PbPb
  year; when a year gets its own MC, its entry points to it.
- X(3872), psi(2S): `X3872/merged_tmp/flat_ntmix_PbPb23_MC_<P>_merged.root` (PbPb23), the private
  `X3872/<PbPb24|PbPb25|ppRef24>/flat_ntmix_<YEAR>_MC_<P>_private.root` (PbPb26: the PbPb25 one).

The B-meson scored MC of every PbPb year is that same PbPb23 MC scored by the model of the year
(`Bu|Bs|Bd/v1_fid1/<B>_pbYY_.../MC_with_score.root`), so the maps of the years differ only by the score of the year.

Validation supplies the weights of each tree and year:

~~~text
../plotER/Validation/WEIGHTS/<DATA TREE>_<YEAR>_<PARTICLE>_weight.root
    ntmix_<YEAR>_X3872, ntmix_<YEAR>_PSI2S, ntKp_<YEAR>_Bp, ntphi_<YEAR>_Bs, ntKstar_<YEAR>_B0
~~~

The map code reads **hWeight_<WEIGHT>** and its stored **weightExpression_<WEIGHT>**. A validation weight
modifies only the selected reconstructed numerator. Generator and acceptance counts are never variable-reweighted.
The generated and accepted counts (**ntGen**) use **pThatreweight**. The selected candidates use the MC weight of the
fit of the year, its metadata key **mcWeight**: **pThatreweight**, or **pThatreweight** times an event weight
(centrality or multiplicity) read from `flatER/weights/<TREE>_<YEAR>_eventWeights.root` (`flatER/EventWeight.h`), whose
mean over the MC events is 1, so the denominator needs none. The fit is the one place where the MC weight is chosen;
validation and this chain read it from there.

The weight therefore tests how well the MC models the selection: the data/MC ratio of the classifier score
**Prediction**, the only weight used. A variable that is an axis of the map (**Bpt**, **By**) must not be used: in a
fine map bin the numerator-only weight just scales the efficiency by the data/MC ratio of the spectrum, so the
corrected yield moves by its inverse (B+ PbPb: up to -23% at 30-50 GeV), which measures the spectrum difference, not
an efficiency mismodeling. The data distribution inside each analysis bin is already taken into account by the sPlot
reading of the 2D map.

## Settings of each tree and year

`GetAccEffSetup` (`aux/uti.h`) holds them; a tree or year it does not list breaks the lookup:

| tree | year | generator cut | track acceptance | map pT bins (number) | map abs(y) bins |
|---|---|---|---|---|---|
| ntmix_X3872 | ppRef | 7.5 < pT < 50, abs(y) < 2.4 | 2 tracks, pT > 0.5 | 43, 0.5-5 GeV wide | 0, 0.6, 1.2, 1.6, 2.0, 2.4 |
| ntmix_X3872 | PbPb | 10 < pT < 50, abs(y) < 2.4 | 2 tracks, pT > 0.9 | 10: 10, 15, 18, 20, 22, 25, 28, 30, 34, 38, 50 | 0, 0.8, 1.6, 2.4 |
| ntmix_PSI2S | as X(3872) | | | | |
| ntKp | all | 7.5 < pT < 50, abs(y) < 2.4 | 1 track, pT > 0.5 (ppRef), 0.9 (PbPb) | 16: 7.5-12.5, then 2.5 GeV wide | 0, 0.6, 1.2, 1.8, 2.4 |
| ntKstar | all | as ntKp | 2 tracks | as ntKp | as ntKp |
| ntphi | all | as ntKp | 2 tracks | as ntKp | as ntKp |

Every tree and system makes its own map, from the MC of its fit; the table sets its binning. The edges of every map
hold the pT bins of the Punzi scan of the case, where the working point of the selection changes (ntmix ppRef
7.5-10-15-25-50, ntmix PbPb 10-15-25-50, B mesons 7.5-12.5-17.5-22.5-50), so no map cell spans two working points.
They are not the analysis bins: those come from the fit (`analysisVarBins`).

Muon acceptance (all trees): the soft-muon acceptance in pT and abs(eta) < 2.4. Tracks: abs(eta) < 2.4 and the pT
threshold of the reconstruction. The mass windows of the readings are the regions of the fit of each analysis bin
(`GetMassRegions`, `fitER/aux/uti.h`): signal region +-2 sigma_eff, sidebands 4-8 sigma_eff (section 2).

## Outputs

Everything of one tree in one year is in **output/<TREE>/<YEAR>/**:

~~~text
output/<TREE>/<YEAR>/ROOTs/            maps, corrected yields, comparisons, closure
output/<TREE>/<YEAR>/2Dmaps/           2D map PDFs
output/<TREE>/<YEAR>/ACCxEFF_plots/    <1/(Acc x Eff)> per analysis bin
output/<TREE>/<YEAR>/systematicFILES/  comparison PDFs
output/<TREE>/<YEAR>/closure/          closure PDFs
~~~

## 1. Produce the maps

~~~cpp
accXeff_MAPS(TREE, YEAR, DIMENSION, WEIGHT)
~~~

- **2D**: fine pT-versus-abs(y) map from MC counts; ROOT and PDF output.
- **1D**: pT axis of those counts, integrated over the abs(y) range; ROOT output only.
- **0D**: one direct **Nsel/Nacc** value in every Bpt analysis bin; ROOT output only.

~~~bash
# for every tree and year, e.g. ntKp PbPb24
root -l -b -q 'accXeff_MAPS.C("ntKp","PbPb24","0D","raw")'
root -l -b -q 'accXeff_MAPS.C("ntKp","PbPb24","1D","raw")'
root -l -b -q 'accXeff_MAPS.C("ntKp","PbPb24","2D","raw")'
root -l -b -q 'accXeff_MAPS.C("ntKp","PbPb24","2D","Prediction")'
~~~

~~~text
output/<TREE>/<YEAR>/ROOTs/<TREE>_<YEAR>_<DIMENSION>map_ACCxEFF_<WEIGHT>.root
output/<TREE>/<YEAR>/ROOTs/<TREE>_<YEAR>_<DIMENSION>map_ACC.root
~~~

## 2. Read the maps in each analysis bin

~~~cpp
accXeff_READ(TREE, YEAR, VAR, METHOD, DIMENSION, WEIGHT, MAPS = "inclusive")
~~~

**sPlot** reads the signal sWeights of every analysis bin from the validation of the bin
(`../plotER/Validation/Compare_<YEAR>/<TREE>/sPlot/sPlot_<TREE>_<YEAR>_<VAR>_<low>_<high>.root`, built from the model of
the bin, **nominalPars_binN** with its yields floating; `run_DataSIGNAL_VS_MC.sh` first), and computes:

~~~text
corrected yield = sum_i signal_sWeight_i / AccEff_i
~~~

**mWindow** averages **1/AccEff** over all selected data candidates in the signal region of the fit of the bin, then
multiplies it by the binned fitted signal yield. The window holds the background too: where the signal purity is low,
its average is the one of the background.

**sideband** subtracts the background: the average of **1/AccEff** over the signal region minus w_SB times the one over
the sidebands, times the binned fitted signal yield. The regions come from the fit of each bin (`GetMassRegions`,
`fitER/aux/uti.h`, shared with the validation): signal region mean +- 2 sigma_eff, with sigma_eff the effective width of
the fitted double Gaussian (times the data/MC scale), sidebands 4-8 sigma_eff on both sides (B+ above the peak only),
within the fitted mass range; w_SB (`sidebandScale`) is the integral of the fitted background (every non-signal component, with its
yield) over the signal region over the one over the sidebands. A signal region of +-1 sigma_eff does not close in MC
(4-15% off at low pT, the resolution depends on pT); +-2 sigma_eff closes within 1-2%. Its plots,
`ACCxEFF_plots/<stem>_projection.pdf`, show the 1/AccEff distributions over the full range of VAR (every bin with its own
regions) of the signal region, w_SB x sidebands, their difference and the sPlot, with the means of every candidate.

**MAPS**: `inclusive` reads the maps of section 1 (every candidate the same map); `binned` the map of the bin of an
event variable of each candidate and `integrated` the integrated map of the binned maps file, both made by
`accXeff_MAPS_binned.C` (`centMultBinned/README.md`, outputs in `centMultBinned/output/`). The same three methods, one
code.

The error of every average is its map uncertainty and the statistical one of the candidates averaged.

~~~bash
root -l -b -q 'accXeff_READ.C("ntKp","PbPb24","Bpt","sPlot","0D","raw")'
root -l -b -q 'accXeff_READ.C("ntKp","PbPb24","Bpt","sPlot","1D","raw")'
root -l -b -q 'accXeff_READ.C("ntKp","PbPb24","Bpt","sPlot","2D","raw")'
root -l -b -q 'accXeff_READ.C("ntKp","PbPb24","Bpt","mWindow","2D","raw")'
root -l -b -q 'accXeff_READ.C("ntKp","PbPb24","Bpt","sideband","2D","raw")'
root -l -b -q 'accXeff_READ.C("ntKp","PbPb24","Bpt","sPlot","2D","Prediction")'
~~~

The raw 2D sPlot case is nominal, but it uses the same code path as every other combination.

~~~text
output/<TREE>/<YEAR>/ROOTs/<TREE>_<YEAR>_<VAR>_<DIMENSION>_<WEIGHT>_<METHOD>_CorrectedYields.root
~~~

## 3. Produce the two systematic comparisons

The comparison receives explicit **{DIMENSION, WEIGHT, METHOD}** triples:

~~~cpp
accXeff_COMPARISONS(TREE, YEAR, VAR, CASES, TAG, SAVE_ROOT)
~~~

The raw 2D sPlot case is the reference. A PDF is always written. With **SAVE_ROOT=true**, the comparison ROOT
file stores both `<1/(Acc x Eff)>` and the corrected yield for every named case, together with `referenceCase` and
`case<N>` metadata. `resultER` uses the corrected yields to propagate paired X(3872) and psi(2S) variations through
the final ratio. With **SAVE_ROOT=false**, any existing systematic ROOT artifact remains untouched, so an exploratory
plot cannot replace a resultER input.

~~~bash
root -l -b -q 'accXeff_COMPARISONS.C("ntKp","PbPb24","Bpt",{{"2D","raw","sPlot"},{"2D","raw","mWindow"},{"2D","raw","sideband"}},"METHODS_comparison",true)'
root -l -b -q 'accXeff_COMPARISONS.C("ntKp","PbPb24","Bpt",{{"2D","raw","sPlot"},{"2D","Prediction","sPlot"}},"DATA_MC_AGREEMENT_reweight_comparison",true)'
~~~

~~~text
output/<TREE>/<YEAR>/systematicFILES/METHODS_comparison_<TREE>_<YEAR>_<VAR>.pdf
output/<TREE>/<YEAR>/ROOTs/METHODS_comparison_<TREE>_<YEAR>_<VAR>.root
output/<TREE>/<YEAR>/systematicFILES/DATA_MC_AGREEMENT_reweight_comparison_<TREE>_<YEAR>_<VAR>.pdf
output/<TREE>/<YEAR>/ROOTs/DATA_MC_AGREEMENT_reweight_comparison_<TREE>_<YEAR>_<VAR>.root
~~~

resultER reads only these exact tagged ROOT filenames. Other tags do not enter uncertainty propagation.

## 4. Run the MC-only closure

**Closure_methods.C** never opens data. It reads the raw maps and the **mcFitResults** companion of the year (and the
model of the DATA fit of each bin, for the signal region, sidebands and w_SB of the sideband reading). All candidates
in each stored MC dataset are selected and generator matched already: the sidebands hold only the signal tails, so the
sideband case tests the signal region (and the subtraction of the tails).

~~~bash
root -l -b -q 'Closure_methods.C("ntKp","PbPb24","Bpt")'
root -l -b -q 'Closure_methods.C("ntKp","PbPb24","CentBin","binned")'   # the per-bin maps (centMultBinned/output/)
~~~

The single closure PDF contains:

- raw 0D using all selected signal MC (the reference: one MC-averaged efficiency per bin, exact on the signal-only MC)
- raw 1D using all selected signal MC
- raw 2D using all selected signal MC
- raw 2D using the signal region of the DATA fit (mWindow)
- raw 2D using the saved MC model and sPlot
- raw 2D sideband-subtracted, with the regions and w_SB of the DATA fit

The closure PDF shows <1/AccEff> and the corrected signal of every case in every analysis bin. The 1/AccEff
distributions over the full range of VAR (all MC, signal region, w_SB x sidebands, their difference, sPlot; means of
every candidate) are in `closure/projection_<TREE>_<YEAR>_<VAR>.pdf`. All six cases use the MC weight of the fit
(**mcWeight**). No validation-derived variable weight is used in closure.

~~~text
output/<TREE>/<YEAR>/closure/closure_<TREE>_<YEAR>_<VAR>.pdf
output/<TREE>/<YEAR>/ROOTs/closure_<TREE>_<YEAR>_<VAR>.root
~~~

## 5. resultER contract

~~~text
../effER/output/ntmix_X3872/<YEAR>/ROOTs/ntmix_X3872_<YEAR>_<VAR>_2D_raw_sPlot_CorrectedYields.root
../effER/output/ntmix_PSI2S/<YEAR>/ROOTs/ntmix_PSI2S_<YEAR>_<VAR>_2D_raw_sPlot_CorrectedYields.root
~~~

Run the ratio-level uncertainty producer from `resultER/`:

~~~bash
root -l -b -q 'ntmix_UNCpropagator.C("ppRef","Bpt")'
root -l -b -q 'ntmix_UNCpropagator.C("ppRef","nChargedTracks")'
~~~

For each Acc x Eff source, **ntmix_UNCpropagator.C** matches the same stored case for X(3872) and psi(2S), forms the
varied corrected-yield ratio, and assigns the largest absolute variation from the nominal ratio in each analysis bin.
The method source quotes one case of METHODS_comparison, `kQuotedAccEffMethod` in `resultER/aux.h`: the sideband
reading, 2D_raw_sideband (the comparison shows all the methods).

The maps of the corrected yields are a flag of the resultER macros, `ACCEFF` (`AccEffInput`, `resultER/aux.h`):
`inclusive` (nominal for X(3872)/psi(2S)) the maps above, integrated over the event variable, for pT and multiplicity
alike; `binned` the per-bin maps of `centMultBinned/` (event variables only), whose outputs go to
`resultER/output_ntmix/binnedAccEff/`. `Bmeson_Ratios.C` takes `inclusive` by default too (`binned`: outputs `*_binnedAccEff`).
It combines the two particle fit-model uncertainties as independent because the fit artifacts currently contain only
the leading per-particle uncertainty. The fit-ratio, data-MC-ratio, and method-ratio sources are then added in
quadrature. The result is:

~~~text
resultER/output_ntmix/systematicFILES/ntmix_ratioUnc_X3872_over_PSI2S_<YEAR>_<VAR>.root
~~~

`Ratio_CorrectedYields.C` reads this ratio-level total. The procedure is independent of whether `<VAR>` is pT,
multiplicity, rapidity, or centrality; the binning comes from the stored corrected-yield histograms.
