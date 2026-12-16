# selectionER: candidate selection and its working point

The selection of a **case** (one candidate tree in one data set, `<tree>/<year>`, `settings.CASES`) has three parts:
the case's pre-cut, a classifier score stored as the branch `Prediction`, and a threshold on that score in each pT
bin, the Punzi working point. `optimalCUT_X_punzi.C` finds the working point. It writes its result to
`punzi_summary.root`, the **record** that every fit reads.

| tree | signal | cases | score | record tag |
|---|---|---|---|---|
| `ntmix` | prompt X(3872) → J/ψ ρ; ψ(2S) through the `<case>_psi2s` twin | `EXPERT_CASES`: `PbPb2326_10pt_y24_5chi2P_Q015`, `ppRef_10pt_y24_5chi2P_Q015`; also in `CASES`, run by name: `PbPb1826_15pt_y24_10chi2P_Q015` (merged flat files) | the experts, `ML_selection/experts/` | `<expert>_bce`, `cwola_<expert>_bce` |
| `ntKp`, `ntphi`, `ntKstar` | B+ → J/ψ K+, Bs → J/ψ φ, B0 → J/ψ K*0 | PbPb23-26 (the DATA of the year with the PbPb23 MC), `ntKp/ppRef` (its own MC) | an external XGBoost | `xgb_external` |

## Layout

```text
selectionER/
├── optimalCUT_X_punzi.C               Punzi working point of a case, on scored samples given by path
├── optimalCUT/<tree>/<year>/<tag>/    its outputs; punzi_summary.root is the record
├── scored_samples/ntmix/<case>/       the scored samples written by the experts
├── correlations/                      correlation_dataMC.py and its matrices, <tree>/<year>/
└── ML_selection/
    ├── settings.py                    every setting, the only file to edit by hand
    ├── experts/                       NN, XGB and QSVM: tune, train, combine, score (experts/README.md)
    ├── results/                       the experts' outputs, results/<strategy>/<case>/<target>/<expert>/, and logs/
    ├── merged_flat/ntmix/             merge_ntmix.py and the merged flat files of settings.X_MERGES
    └── methods/ML_common/             ml_samples.py, ml_fom.py, ml_settings.h (generated)
```

## Settings and shared code

`ML_selection/settings.py` holds, per tree:
- `INPUTS`: the input keys, each with its tree in the flat file, the KIND that names the scored files, and a label;
- `MASS`: peak, Punzi window and sidebands, training sidebands, DATA range and sculpting regions.

It holds, per case, `CASES[tree][year]`:
- `files`: the flat file of every input;
- `pre_cut`: ROOT syntax;
- `pt_bins`: the bins of the Punzi scan;
- any per-tree setting the case sets for itself (as the `_psi2s` twins do).

It also holds the merged samples (`X_MERGES`), `MC_WEIGHT_BRANCH` (`pThatreweight`), `K_FOLDS`, the Punzi constants
(`PUNZI_A`, `PUNZI_B`, `PUNZI_MIN_BACKGROUND`) and the "Experts" block. A new case is one more entry of `CASES`.

The pT bins of a case only set where the working point changes. The bins of the fits are defined in fitER
(`fit_inputs.sh`, `fit_bins`), and the Acc × Eff maps keep the scan bins on their edges (`effER/aux/uti.h`,
`GetAccEffSetup`).

`ML_selection/methods/ML_common/` provides:
- `ml_samples.py`:
  - `case("<tree>/<year>")`: the settings of a case, with its inputs (tree, kind, label, file per input key);
  - `read_branches()`: reads one tree of an EOS file, through XRootD when `ML_USE_XROOTD=1`, with retries;
  - `cut_mask()`: a ROOT cut string evaluated with NumPy in double precision;
  - `DERIVED`: inputs computed from flat branches when reading (`BtrkMaxDxy`, the larger |dxy| of the two tracks);
  - `write_cpp_settings()`: writes `ml_settings.h`.
- `ml_fom.py`:
  - `window_background()`: the Punzi-window background from the sideband DATA;
  - `punzi_curve()`: the Punzi FOM along the score thresholds, as `optimalCUT_X_punzi.C` computes it;
  - `sculpting()`: the background efficiency versus mass, with a fitted line and R_gap.
- `ml_settings.h`: the C++ copy of every case (input trees, peak, Punzi window and sidebands, pT bins) and of
  `MC_WEIGHT_BRANCH` and the Punzi constants, which `optimalCUT_X_punzi.C` includes. Edit `settings.py`, never the
  header. `python -m experts.score` refreshes it. By hand, in the LCG view:
  `cd ML_selection/methods/ML_common && python3 -c "import ml_samples; ml_samples.write_cpp_settings()"`.

## Merged flat files (`ML_selection/merged_flat/ntmix/merge_ntmix.py`)

The `ntmix` cases read merged flat files. Run `python3 merge_ntmix.py <sample> > merge_<sample>.log` from
`merged_flat/ntmix/` in the LCG view, with `<sample>` one of `X_MERGES`:
- `PbPb1826`: PbPb 2018 + 2023-2026, 15-50 GeV;
- `PbPb2326`: PbPb 2023-2026, 10-50 GeV;
- `ppRef`: ppRef 2024, 10-50 GeV.

For every input key, the script joins the candidate tree of every year of the sample after the sample's cut (the
DATA also inside the `ntmix` data range, 3.60-4.00 GeV) and the extra cuts of the year. It keeps the branches every
year has and adds `DATAyear` (DATA) or `MCsample` (the index of the MC sample). The MC is merged by luminosity at
generator level: each MC sample's `pThatreweight` is scaled so that its generated candidates in `gen_fiducial` sum to
L_year / ΣL. The PbPb18 inputs are the legacy Run 2 flat files with `EvtNo` added (events counted in file order),
which the folds need.

## The chain

X(3872) and ψ(2S) (`ntmix`):
1. Make the merged flat files (`merge_ntmix.py`, above).
2. Run the experts: `python -m experts.submit` for tune, then train, then combine, from `ML_selection/`
   (`experts/README.md`).
3. Score: `python -m experts.score` (or its batch stage) writes
   `scored_samples/ntmix/<case>/flat_ntmix_<case>_<tag>_scored_<KIND>.root` (`<case>_psi2s` for the ψ(2S) target).
   It then runs `optimalCUT_X_punzi.C` on the scored DATA and signal MC with the case's pre-cut, which writes
   `optimalCUT/ntmix/<case>/<tag>/punzi_summary.root`. This holds for both strategies: the `cwola` records also take
   their working point from the signal-MC efficiency against the sideband DATA; the DATA-only optimum of a `cwola` run
   is `z_scan_maximum` in its `metrics.json`.
4. Fit: `fitER/fit_inputs.sh` (`read_record`, sourced by `fitER/doRoofit.sh` and `fitER/combinedANA/doCombinedRoofit.sh`)
   maps each tree and system to its record. A new record needs a line there.

B mesons (`ntKp`, `ntphi`, `ntKstar`): the scored samples come from an external XGBoost, outside this framework.
They are flat trees with the branch `Prediction`, the trees of `INPUTS`, and `pThatreweight` in the MC.
`optimalCUT_X_punzi.C` reads them by path with the tag `xgb_external`:

```bash
root -l -b -q 'optimalCUT_X_punzi.C("ntKp/PbPb23", "<scored DATA>", "<scored MC>", "<pre-cut>", "xgb_external")'   # from selectionER/
```

`read_record` takes `optimalCUT/<tree>/<system>/xgb_external/punzi_summary.root` for the three B-meson trees. Their
pre-cut is 7.5 < pT < 50 GeV, |y| < 2.4, Bχ²Prob > 0.05, with the scan bins 7.5, 12.5, 17.5, 22.5, 50 GeV.

## `optimalCUT_X_punzi.C`: the Punzi working point and the record

```bash
root -l -b -q 'optimalCUT_X_punzi.C("<tree>/<year>", "<scored DATA>", "<scored signal MC>", "<pre-cut>", "<tag>")'   # from selectionER/
```

The macro is interpreted. It takes the scored files by path, wherever they are, and the pre-cut as an argument. The
case's input trees, peak, Punzi window and sidebands, and pT bins come from `ml_settings.h`. The score is
`Prediction` and the MC weight is `MC_WEIGHT_BRANCH`. It scans the inclusive bin (first to last edge of `pt_bins`) and
each pT bin:

- **FOM** = e_S / S_min(B), with S_min = b²/2 + a√B + (b/2)√(b² + 4a√B + 4B), a = `PUNZI_A` (5) and b = `PUNZI_B` (2).
  e_S is the weighted efficiency of the signal MC after the pre-cut and the bin cut. B is the passing DATA in the
  Punzi sidebands, scaled to the window: × half-width / sideband width × 2 / (number of sides).
- **Windows and sidebands** (`MASS`, or the case's own):

  | | window | Punzi sidebands |
  |---|---|---|
  | X(3872) | ±10 MeV | 25-50 MeV, both sides |
  | ψ(2S) | ±7.5 MeV | 25-50 MeV, both sides |
  | B+ | ±40 MeV | 100-200 MeV, high side only (partially reconstructed decays below the peak) |
  | Bs | ±25 MeV | 100-200 MeV, both sides |
  | B0 | ±40 MeV | 100-200 MeV, both sides |

- **Threshold grid.** The scan uses 0.01 steps over 0.01-0.99. While the maximum sits at the top of a level, it
  continues with 0.001 steps over 0.990-0.999 and then 0.0001 steps over 0.9990-0.9999. The working-point
  candidates add the zoom below the last level reached (0.980-0.990 in 0.001 steps, or 0.998-0.999 in 0.0001 steps).
  A threshold that leaves fewer than `PUNZI_MIN_BACKGROUND` (10) sideband candidates is skipped.
- **Uncertainty**: the weighted binomial uncertainty of the MC efficiency and the Poisson uncertainty of the sideband
  count, propagated to the FOM.
- **Working point**: the first (loosest) threshold whose FOM + σ reaches FOM_max − σ_max. It is the loosest cut
  statistically compatible with the best one, and the record's selection uses it.

Outputs in `optimalCUT/<tree>/<year>/<tag>/`:
- `punzi_scan_<bin>.pdf`: the FOM versus 1 − threshold, with its uncertainty, the band of the maximum and the
  working point.
- `punzi_summary.tex`: the table of the bins.
- `punzi_summary.root`, the record:
  - `metadata/`: sample, tag, data_file, mc_file, data_tree, mc_tree, score_branch, mc_weight, pre_cut,
    sideband_cut, signal_window, threshold_grid, working_point, a, b;
  - the tree `punziResults`, one entry per bin: binCut, preCut, selection, ptLow, ptHigh, inclusive,
    optimalThreshold, punziFOM, punziFOMError, signalEfficiency, backgroundEstimate, workingPoint, workingPointFOM,
    workingPointSignalEfficiency.

`read_record` takes the DATA and MC files from `metadata/` and builds the selection as
`(pre-cut of the inclusive bin) && ((pT bin 1 && Prediction > WP1) || (pT bin 2 && Prediction > WP2) || ...)`. For
`ntmix`, one record serves both trees: the MC file name is swapped between `_X3872` and `_PSI2S`; for
`<system>_nonPrompt` the `_NONPROMPT` MC is taken and BLxy·(Bmass/Bpt) > 0.015 is added to the selection. The KIND names of the scored files (DATA, MC_X3872, MC_X3872_NONPROMPT, MC_PSI2S,
MC_PSI2S_NONPROMPT) keep these swaps valid.

## Correlations (`correlations/correlation_dataMC.py`)

The script draws the weighted correlation matrices of the feature-strategy expert inputs (`EXPERT_FEATURES`) and Bmass of an `ntmix`
case, for the DATA of the training sidebands and for the pThat-weighted signal MC, both after the case's pre-cut,
into `correlations/<tree>/<year>/`. In the LCG view: `python3 correlation_dataMC.py` (every case of `EXPERT_CASES` and
its `_psi2s` twin) or `python3 correlation_dataMC.py ntmix/<case>`.

## A tmux that survives the logout

lxplus kills every process of a login session when that session ends (`KillUserProcesses=yes`), including a tmux
started from it. At the last logout from a node, `kdestroy.service` erases the Kerberos tickets, which cuts access to
EOS and condor. To keep a long interactive run alive:
- run the tmux server in the systemd user manager instead (lxplus's own `tmux.service`), kept alive by lingering;
- let `krenew` renew the tickets, up to their renewable lifetime of 5 days after the login that made them.

```bash
loginctl enable-linger                 # once per node; loginctl disable-linger when done
systemctl --user start tmux.service    # the tmux server, outside the login session
tmux new-session -d -s <name> 'krenew -K 60 -t -- <command>'
tmux attach -t <name>                  # from any later login to the same node
```

Start it on a node where `tmux ls` shows no server yet: a new session joins the server already running, and one
started from a login dies with it. A reboot of the node still ends the run.
