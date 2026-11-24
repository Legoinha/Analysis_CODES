# Glauber Ncoll table

`<Ncoll>` per centrality class of PbPb collisions, for the Ncoll weight of the MC (`pThatXncoll`, `../EventWeight.h`): the MC
is flat in centrality, a hard process scales with Ncoll. No Run 3 Glauber table exists in the conditions DB (the
CentralityTable payloads carry the HF bin edges only, Ncoll/Npart/b = -99), so it is generated here.

## Generator (external, not tracked)

TGlauberMC v3.2 (C. Loizides, J. Kamin, D. d'Enterria, PRC 97 (2018) 054910, arXiv:1710.07098), into `external/`:

```bash
mkdir -p external /tmp/$USER/tglauber && cd /tmp/$USER/tglauber
curl -sSL -o TGlauberMC-3.2.tar.gz "https://tglaubermc.hepforge.org/downloads/?f=TGlauberMC-3.2.tar.gz"
tar -xzf TGlauberMC-3.2.tar.gz && cp runglauber_v3.2.C <this folder>/external/
```

## Tables

```bash
root -l -b -q -e '.L external/runglauber_v3.2.C+' 'NcollTable.C("5p36TeV", 68.3, 1000000)'   # nominal (Run 3 table)
root -l -b -q -e '.L external/runglauber_v3.2.C+' 'NcollTable.C("5p02TeV", 70.0, 1000000)'   # Run 2 comparison
root -l -b -q -e '.L external/runglauber_v3.2.C+' 'NcollTable.C("2p76TeV", 64.0, 1000000)'   # Run 1 comparison
```

each writes `Ncoll_PbPb_<TAG>.root`: `hNcoll_hiBin` (200 classes of 0.5%) and `hNcoll_cent` (100 classes of 1%, the
`CentBin` = hiBin/2 of the flat trees), with the inputs as metadata.

- Nucleus: TGlauberMC `"Pb"`, Woods-Saxon R = 6.62 fm, a = 0.546 fm; nucleon minimum distance 0.4 fm.
- Centrality: percentile of the impact parameter among the events with at least one NN collision (0-100% = the total
  hadronic cross section), 0 the most central, as the CMS hiBin.
- Nominal: the Run 3 table, `Ncoll_PbPb_5p36TeV.root`, sigma_NN = 68.3 mb (between the TGlauberMC values 67.6 mb at
  5.02 TeV and 68.4 mb at 5.44 TeV, interpolated in ln(s)).
- Comparison with the published Run 1 and Run 2 <Ncoll> (`closure/Ncoll_Run1_Run2_Run3.pdf`, ratio = Run N / Run 3):
  within their uncertainties in every class. With the CMS Run 2 inputs (5.02 TeV, 70 mb; `Ncoll_PbPb_5p02TeV.root`)
  the same setup reproduces the published Run 2 values within 1-2% (0-70%) and 6% (70-90%, uncertainty 15%).

Published CMS <Ncoll>, in 0-5, 5-10, 10-30, 30-50, 50-70, 70-90%:
- Run 1, 2.76 TeV, sigma_NN = 64 mb: CMS-HIN-10-005 (EPJC 72 (2012) 1945), Table 1: 1660 +- 130, 1310 +- 110, 745 +- 67,
  251 +- 28, 62.8 +- 9.4, 10.8 +- 2.0
- Run 2, 5.02 TeV, sigma_NN = 70 mb: CMS-HIN-15-015 (JHEP 04 (2017) 039), Table 1: 1820 +130-140, 1430 +100-110,
  805 +55-58, 267 +- 20, 65.4 +7.0-6.6, 10.7 +1.7-1.5
