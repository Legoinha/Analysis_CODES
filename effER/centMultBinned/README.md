# Acc x Eff in centrality / multiplicity bins

The chain of `effER/` (`../README_eff_chain.md`) with the maps of each bin of an event variable **VAR**, **CentBin**
(PbPb) or **nChargedTracks** (ppRef, PbPb23/24: the efficiency-corrected multiplicity), to probe the dependence of Acc x Eff on centrality or multiplicity: every bin gets its own
maps (`../accXeff_MAPS_binned.C`), then the main-chain macros read them with `MAPS = "binned"` (or `"integrated"`):
`../accXeff_READ.C`, `../accXeff_COMPARISONS.C` and `../Closure_methods.C` are the only copies, with the same methods
(sPlot, mWindow, sideband). This folder holds the driver, its logs and the outputs (`output/<TREE>/<YEAR>/`).

~~~bash
bash run_centMultBinned.sh <TREE> <YEAR> <VAR>
bash run_centMultBinned.sh ntKp PbPb23 CentBin
bash run_centMultBinned.sh ntKp PbPb23 nChargedTracks
bash run_centMultBinned.sh ntmix_X3872 ppRef nChargedTracks
~~~

The driver runs, in order, the calls below from `effER/` (`SKIP_MAPS=1` skips the maps); log in
`logs/<TREE>_<YEAR>_<VAR>.log`.

## Inputs

- the binned fit of VAR of the year, `fitER/ROOTfiles/<YEAR>/fitResults_<TREE>_<VAR>_<YEAR>.root` (input MC, selection,
  MC weight `mcWeight`, the VAR bins `analysisVarBins`, the data for the reading) and its `mcFitResults_` companion (closure);
- the generator tree `ntGen` and the event tree `ntEvent` of the flat MC of the year, as in the main chain (`GetAccEffSetup`
  for every tree);
- for the `Prediction` maps, the validation weights of the year, `plotER/Validation/WEIGHTS/` (inclusive in VAR, as in
  the main chain);
- for an MC weight with an event weight (`pThatXncoll`, `pThatXmult`), the weights file of the tree and year,
  `flatER/weights/<TREE>_<YEAR>_eventWeights.root` (`flatER/EventWeights.C`, read by `flatER/EventWeight.h`);
- for the sPlot reading, the validation sPlot of every VAR bin,
  `plotER/Validation/Compare_<YEAR>/<TREE>/sPlot/sPlot_<TREE>_<YEAR>_<VAR>_<low>_<high>.root`.

## What differs from the main chain

- **Maps per VAR bin.** The generated, accepted and selected counts are split by the VAR of the event. `ntGen` has no event
  variables: each generated B is linked to its `ntEvent` row (`GenEventRows`, `../aux/binned.h`): `Flat_TREEs.C` writes `ntGen`
  in the order of the input events and `ntEvent` one row per event, both with the event `pthat` and `pThats`. Checked on the
  PbPb23 B MC and the ppRef X(3872)/psi(2S) MC: every row linked, the event of every reconstructed candidate holds a
  generated B within 10% of its pT (>= 99.99%).
- **Generated counts with the event weight.** The selected counts use `mcWeight`, as in the main chain. In one VAR bin the
  event weight inside `mcWeight` (w(CentBin) of `pThatXncoll`, w(nChargedTracks) of `pThatXmult`) does not average to 1, so the
  generated and accepted counts take `pThatreweight` times the same event weight (`flatER/EventWeight.h`, the same code
  as the selected ones).
- **Coarser map bins.** The binned bins of the case (`GetAccEffSetup`: `binnedPtBins`, `binnedYBins`), with the pT bins
  of the Punzi scan (where the working point changes) on edges, as the main map: B mesons 7.5, 12.5, then 5 GeV bins to 47.5, 50, the main |y| bins; ntmix
  ppRef 7.5, 10, 2.5 GeV bins to 25, then 27, 30, 34, 38, 45, 50 (a patch for the size of the current MC: 1 GeV cells
  were left without selected MC at low multiplicity), |y| 0, 0.6, 1.6, 2.4; ntmix PbPb 10, 15, 20, 25, 30, 38, 50 and
  |y| 0, 0.8, 2.4. 0D is one value per VAR bin (Nsel/Ngen over the
  map pT and |y| range), 1D the pT axis, 2D the pT-versus-|y| map.
- **Integrated map.** Every map file also holds the map of every event (`_all`, no VAR restriction: 0-100% in PbPb, every
  N_trk in ppRef), the single map of the main chain, and the 2D map of each bin over it (`hACCxEFF_bin<N>_over_all`, the VAR dependence at fixed pT and |y|).

## 1. Maps

~~~cpp
accXeff_MAPS_binned(TREE, YEAR, VAR, DIMENSION, WEIGHT)     // DIMENSION 0D 1D 2D; WEIGHT raw Prediction
~~~

~~~text
output/<TREE>/<YEAR>/ROOTs/<TREE>_<YEAR>_<VAR>_<DIMENSION>map_ACCxEFF_<WEIGHT>.root   hACCxEFF_bin<N>, ..._all, hACC_, hEFF_, counts
output/<TREE>/<YEAR>/ROOTs/<TREE>_<YEAR>_<VAR>_<DIMENSION>map_ACC.root
output/<TREE>/<YEAR>/2Dmaps/<TREE>_<YEAR>_<VAR>_<low>_<high>_{ACC,EFF_<WEIGHT>,ACCxEFF_<WEIGHT>}.pdf   (each bin; <VAR>_all for the integrated map)
output/<TREE>/<YEAR>/2Dmaps/<TREE>_<YEAR>_<VAR>_<low>_<high>_ACCxEFF_<WEIGHT>_over_integrated.pdf
~~~

The log lists, for every bin, the generated, accepted and selected MC and the map cells without selected MC.

## 2. Reading

~~~cpp
accXeff_READ(TREE, YEAR, VAR, METHOD, DIMENSION, WEIGHT, MAPS)   // METHOD sPlot mWindow sideband; MAPS binned integrated
~~~

The candidates of a VAR bin are read with the map of their bin (`binned`), or with the integrated map (`integrated`). A
candidate in a map cell without selected MC (no efficiency) stops the reading with its pT, |y| and bin: the map binning is
too fine for that bin.

~~~text
output/<TREE>/<YEAR>/ROOTs/<TREE>_<YEAR>_<VAR>_<DIMENSION>_<WEIGHT>_<METHOD>_<MAPS>_CorrectedYields.root
output/<TREE>/<YEAR>/ACCxEFF_plots/<TREE>_<YEAR>_<VAR>_<DIMENSION>_<WEIGHT>_<METHOD>_<MAPS>_AvgInvEffxAcc.pdf
~~~

## 3. Comparisons

~~~cpp
accXeff_COMPARISONS(TREE, YEAR, VAR, CASES, TAG, SAVE_ROOT)   // CASES: {DIMENSION, WEIGHT, METHOD, MAPS}
~~~

The reference is the raw 2D sPlot case with the per-bin maps. The driver writes three:

| TAG | cases |
|---|---|
| METHODS_comparison | 2D raw sPlot vs 2D raw mWindow vs 2D raw sideband sub (per-bin maps) |
| DATA_MC_AGREEMENT_reweight_comparison | 2D raw sPlot vs 2D Prediction sPlot (per-bin maps) |
| VARBIN_DEPENDENCE_comparison | per-bin vs integrated maps (2D raw sPlot) |

~~~text
output/<TREE>/<YEAR>/systematicFILES/<TAG>_<TREE>_<YEAR>_<VAR>.pdf
output/<TREE>/<YEAR>/ROOTs/<TAG>_<TREE>_<YEAR>_<VAR>.root   (+ _summary_table.tex/.pdf)
~~~

## 4. MC closure

~~~cpp
Closure_methods(TREE, YEAR, VAR, "binned")
~~~

The selected MC of each VAR bin read with the raw maps of its bin (0D, 1D, 2D, 2D mass window, 2D sPlot, 2D sideband sub;
reference 0D): a check of the methods in each bin. The generated count of each bin is stored (`hClosureGenerated`); the
1/(Acc x Eff) distributions over the full VAR range in `closure/projection_<TREE>_<YEAR>_<VAR>.pdf`.

~~~text
output/<TREE>/<YEAR>/closure/closure_<TREE>_<YEAR>_<VAR>.pdf
output/<TREE>/<YEAR>/ROOTs/closure_<TREE>_<YEAR>_<VAR>.root
~~~

## 5. The years together

The nominal correction (2D raw sPlot, maps of each bin) of every year in one plot, after all years ran (from `effER/`):

~~~bash
root -l -b -q 'accXeff_YEARS.C("ntKp","CentBin",{"PbPb23","PbPb24","PbPb25","PbPb26"},"binned")'
~~~
~~~text
output/<TREE>/run3_Acc_Eff_comp_<VAR>.pdf
~~~

The xrootd message `Error in <TNetXNGFile::Open>: ... Required argument not present` printed when the EOS fit files are
opened is harmless (the main chain prints it too); the driver leaves it out of its error summary.
