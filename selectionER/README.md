# selectionER: ML selection and threshold optimization

Three classifiers (NN, XGBoost, TMVA BDTG; every tree uses the first two at present, `ML_METHODS`) separate signal MC from DATA in the mass sidebands, for
every **case**: one candidate tree in one data set, named `<tree>/<year>`.

| tree | signal | years | MC of PbPb24 | pre-cut | sidebands | feature-study pool |
|---|---|---|---|---|---|---|
| `ntmix` | prompt X(3872) → J/ψ ρ | PbPb18 | — | 15 < pT < 50, \|y\| < 1.6, BQ < 0.15, Bχ²Prob > 0.10 | both | BtrkLeadPt BtrkSubPt BtrkMaxdR BmuLeadPt Bpt BmuMaxdR |
| `ntmix` | prompt X(3872) → J/ψ ρ | `PbPb23_<region>[_noQ]` (official + private MC), `PbPb24`, `PbPb25`, `ppRef` (private MC), `PbPb26` (PbPb25 private MC) with region `pt10y24`, `pt15y16`, `pt10y16`, `pt10y12` (pT > 10 or 15, \|y\| < 2.4, 1.6 or 1.2) | — | pT < 50, BQ < 0.15; `_noQ`: no Q-value cut | both | the inputs of the sets `ratio`, `phys`, `inter`; production Btrk1dR Btrk2Pt Btrk1Pt Bmu1pt Bujeta; sets `prod`, `ratio`, `phys`, `inter` (`FEATURE_SETS`) |
| `ntmix` | prompt ψ(2S) → J/ψ ππ | `PbPb23_<region>[_noQ]_psi2s`: the PbPb23 cases with the ψ(2S) driving the selection | — | as the PbPb23 case | both, around the ψ(2S) | as the PbPb23 case |
| `ntKp` | B+ → J/ψ K+ | PbPb23, PbPb24, ppRef | PbPb23 | 7.5 < pT < 50, \|y\| < 2.4, Bχ²Prob > 0.05 | high only | Balpha_log Bchi2Prob Bnorm_svpvDistance_2D_log Bnorm_trk1Dxy Btrk1Pt_log Bujeta Btrk1dR |
| `ntphi` | Bs → J/ψ φ | PbPb23, PbPb24 | PbPb23 | 7.5 < pT < 50, \|y\| < 2.4, Bχ²Prob > 0.05 | both | as ntKp |
| `ntKstar` | B0 → J/ψ K*0 | PbPb23, PbPb24 | PbPb23 | 7.5 < pT < 50, \|y\| < 2.4, Bχ²Prob > 0.05 | both | as ntKp |

The `_psi2s` cases (`X_PSI2S_DRIVEN` in `settings.py`) take the DATA and merged MC of their PbPb23 case with
the roles swapped: the prompt ψ(2S) MC is the signal, the X(3872) MC (prompt, nonprompt) and the nonprompt
ψ(2S) MC are spectators (a case may set its own `inputs`), and the mass regions of the X(3872) are moved to
the ψ(2S): Punzi window ±5 MeV with 15–35 MeV sidebands, training sidebands 20–80 MeV, sculpting line over
3.60–3.80 GeV outside ±20 MeV. They have their own skims, studies and scored samples (`<year>` =
`PbPb23_<region>_psi2s`).

The B mesons use one set of inputs for the production features and the feature-study pool (fullPOOL/all,
and its trimmed version), with XGBoost and the NN only (`ML_METHODS`; no TMVA).
B+ takes its training background and its Punzi background from the high sideband only: the low one holds
partially reconstructed B decays (a lost particle puts the mass below the peak). A feature
`<branch>_log` is log10 of the flat branch, computed in the skims and when scoring, like the derived inputs
(`ml_samples.DERIVED`, below): Balpha,
the decay-length significance and the track pT span 1–4 decades (Balpha: signal 0.0005–2.4 rad), which
the NN needs as log10; XGBoost bins its inputs by quantiles, so log10 changes nothing for it. The B-meson
pre-cut tightens the Bχ²Prob > 0.005 of the flattening to 0.05. The X(3872) cases also report the efficiency of the spectator MC
samples (nonprompt X(3872), prompt and nonprompt ψ(2S)); the B mesons have none. The NN trains with a
penalty on the mass dependence of its score (DisCo), XGBoost without (see Folds and mass decorrelation).

**Every setting is in [`ML_selection/settings.py`](ML_selection/settings.py)**: the cases and their flat
files, pre-cuts and pT bins, the production features, pool and fixed input sets (`FEATURE_SETS`, the
only place a set's inputs are written) of each tree, the mass regions of each
tree (peak, Punzi window and sidebands, training sidebands, DATA range and sculpting regions), the
sample sizes, the folds, the mass penalty and the model-selection settings. A new case (ntmix/ppRef when its MC is ready, ppRef Bs
and B0, ...) is one more entry of `CASES`. An entry can also set any per-tree setting (`features`, `pool`,
...) for itself (the Run 3 ntmix cases). TMVA and `optimalCUT_X_punzi.C` read the C++ copy
`ML_selection/methods/ML_tmva/ml_settings.h`, which `make_skims.py`, `feature_study.py`,
`fresh_ML_scan.sh` and `train_best_ML.sh` write again from `settings.py` when they start.

## Layout

```text
selectionER/
├── optimalCUT_X_punzi.C            Punzi threshold on scored samples given by path (standalone)
├── optimalCUT/<tree>/<year>/<tag>/  its results and punzi_summary.root, the record of its inputs
├── scored_samples/<tree>/<year>/   the final samples: flat_<tree>_<year>_<method>_<fom>_scored_<KIND>.root
├── correlations/                   correlation_dataMC.py, and <tree>/<year>/ signal and background matrices
└── ML_selection/
    ├── settings.py                 all settings
    ├── scripts/                    make_skims.py, feature_study.py, macro_metrics.py, fresh_ML_scan.sh, train_best_ML.sh
    ├── skims/<tree>/<year>/        skims
    ├── feature_study/<tree>/<year>/<method>/       feature studies
    ├── cwola/ntmix/<year>_pt<low>to<high>/          CWoLa trainings on DATA alone (methods/ML_cwola/CWoLa.py)
    └── methods/                    the code the scripts drive
        ├── ML_common/              samples, derived inputs and training data, folds, FOMs, plots
        ├── ML_pytorch/  ML_xgboost/  ML_tmva/      trainers, scans, scoring; outputs in
        │                           <method>_outputs/<tree>/<year>_<fom>/, condor_logs/
        └── ML_cwola/               CWoLa.py: X(3872) signal region against its sidebands in DATA, no MC
                                    (settings CWOLA_*; targets X3872, psi2S and a null control)
```

A test variant (`ML_VARIANT`, see `methods/ML_common/ml_samples.py`: `2018MCall`, `dR035`, `XJpsi`,
`small` for ntmix) has its skims and studies in `<tree>/<year>_<variant>/`; the C++
copy holds its cases as `<tree>/<year>:<variant>`.

## The chain

From `ML_selection/scripts/`, in the LCG view:

```bash
python3 make_skims.py --tree ntKp --year PbPb23                # once per pre-cut or input change: skims
./feature_study.py run --tree ntKp                              # optional: choose the inputs (below)
./fresh_ML_scan.sh [auc|sigeff|pauc|punzi] [nn xgb tmva] [ntKp/PbPb23 ...]   # check inputs, clean, submit scans
./train_best_ML.sh ntKp/PbPb23 auc [nn xgb tmva]               # check scans, train the best trial
# score: the commands are printed at the end of train_best_ML.sh, into scored_samples/ntKp/PbPb23/
root -l -b -q 'optimalCUT_X_punzi.C("ntKp/PbPb23", "<DATA>", "<MC>", "<pre-cut>", "xgb_auc")'   # from selectionER/: Punzi threshold
python3 ../../correlations/correlation_dataMC.py ntKp/PbPb23     # correlation matrices, from the skims
```

`fresh_ML_scan.sh` writes `ml_settings.h`, then checks every input tree of the selected cases
(branches exist, cuts parse, ROOT and the NumPy translation used by NN and XGB select the same
candidates) and that the skims match the current pre-cut and flat files, before it cleans and submits.

**PbPb24** has no MC of its own: its cases pair the 2024 DATA with the PbPb23 MC (and the PbPb23
pre-cut). Its background and Punzi sidebands come from the 2024 DATA.

## Skims (`scripts/make_skims.py`)

Every training and scan reads the skims in `skims/<tree>/<year>/`: the flat trees after the case's
pre-cut (DATA also inside `data_range` of the tree, 3.60–4.00 GeV for the X(3872), ±350 MeV around a B
peak: the only DATA the selection uses), with the branches the trainings read (the flat branches of every
feature a model of the case may use, from its production features, pool and sets, Bmass, Bpt, EvtNo,
CentBin, the pre-cut branches and, for MC, `pThatreweight`), plus every derived and `_log` feature. The
DATA skim keeps every candidate of the training sidebands (which hold the Punzi sidebands), the only DATA
the training and the Punzi background use, and 1 in `DATA_THINNING` of the others (B mesons 10, X(3872)
1): those serve the NN mass penalty, the sculpting check and the mass plots, which count each of them
`DATA_THINNING` times (`ml_fom.data_weights`). The skims exist so that the hundreds of scan jobs of a
candidate read only the candidates and branches they need: the B0 DATA flat file holds 264M candidates in
35 GB (both K/π mass assignments in a ±150 MeV K*0 window), of which ~90M pass its pre-cut and ~55M lie
in the mass window, ~16M of them in the sidebands, so its DATA skim keeps ~20M (ppRef B+: 4.2M in the
window, 1.0M kept); about 2/3 of the B-meson DATA has pT < 10 GeV. Scoring (`*_apply`) reads the full flat
files and computes the derived and `_log` features itself. The skims are written in chunks, on local disk
first.

**Derived inputs** (`ml_samples.DERIVED`, X(3872)), computed from flat branches (and checked against
ROOT GenVector to 3·10⁻⁸):
- `BtrkMaxdRScaled`, `BtrkMindRScaled`, `BtktkdRScaled`: ΔR of the farther and nearer track, and of the ππ
  system, to the J/ψ, times Bpt / m_X(PDG). The opening angle of a decay scales as m / pT, so these keep a
  cut's signal efficiency nearly flat in pT (the nearer track exactly; the farther one is shaped at low pT
  by the 0.9 GeV track threshold), where a cut on the raw ΔR keeps 63% of the signal at 10–12 GeV and all
  of it above 20 GeV;
- `BtktkPtFrac`: ππ pT / Bpt (the track fractions `BtrkLeadPtFrac`, `BtrkSubPtFrac` are flat branches);
- `BujCosHel`, `BtktkCosHel`: |cos| of the helicity angles: μ1 (π1) in the J/ψ (ππ) rest frame against the
  J/ψ (ππ) direction in the candidate rest frame. |cos|: the flat trees hold no charges;
- `BtktkdR`: ΔR of the ππ system to the J/ψ (unscaled); `BujPtFrac`: J/ψ pT / Bpt; `BtktkUjPtRatio`: ππ pT /
  J/ψ pT; `BtrkLeaddR`, `BmuLeaddR`: ΔR to the J/ψ of the track and of the muon leading in pT;
  `BtrkLeadSubdRRatio`, `BmuLeadSubdRRatio`: that ΔR over the one of the subleading track (muon);
  `BtrkMuLeadPtRatio`: BtrkLeadPt / BmuLeadPt.

The PbPb18 legacy flat files hold no event number, which the folds need: `REflated_EvtNo/` holds copies with
`EvtNo`, the events counted in file order (the candidates of one event are contiguous and share the primary
vertex and CentBin: as many distinct vertices as runs of equal ones in every file).

## Folds and mass decorrelation (`methods/ML_common/ml_fom.py`, `ML_pytorch/NN_train.py`)

**k-fold.** Every candidate belongs to fold `EvtNo % K_FOLDS` (5; the candidates of an event share a
fold). A training is 5 models: model k is tested on fold k, stops early on fold k+1 and trains on the
other three (60/20/20). Every signal MC and DATA candidate is then scored by the model that never saw it,
in the studies (the working point, the efficiencies, the sculpting check) and in the scored samples
(`*_apply.py` scores each candidate with the model of its fold), so the efficiencies of the analysis come
from out-of-sample scores, with all the MC. A scan trains model 0 only (its hyperparameters on fold 1);
the refit trains the 5 with them.

**Mass decorrelation of the NN score (DisCo).** The NN loss is the weighted BCE plus λ · dCor²(score,
Bmass), the distance correlation (arXiv:2001.05310) of the score with the mass on `DISCO_BATCH` DATA
candidates per step. These are all DATA of `sculpting_range` in the training folds (X(3872):
3.75–4.00 GeV, without the ψ(2S), a real signal), the peak region included: there the signal is
negligible next to the background, and a penalty on the sidebands alone would leave the score free to
rise between them. The penalty acts on the score, not on single inputs, so
it also stops the network from rebuilding the mass from combinations of inputs: with the quantile
morphing of each input that it replaces (`_dc` features, removed), the NN still sculpted (R_gap up to 16). λ is scanned
(`DISCO_LAMBDAS`: 3, 10, 30, 100, 300; without the penalty the NN learned the mass: AUC 0.98–0.995 and
no ψ(2S) left), and an NN trial is rejected, like an overtrained one, when its R_gap at its working point
(validation fold) is more than `SCULPT_SIGMA` (3) σ or `SCULPT_MAX_DEVIATION` (0.2) from 1: the best
passing trial has the smallest λ that does not sculpt. The second limit catches a model that keeps
background only around the peak, where the line through its empty sidebands is ~0 with a large error
(R_gap = 500 ± 162 was only 3.1σ from 1). XGBoost has no penalty: trained on the same inputs, it
shows what the decorrelation costs. Its trials face the same sculpting test as the NN ones (since
2026-11-11: without it the overtrained ppRef and PbPb23 refits reached R_gap 1.3–1.95). The training history
shows dCor² per epoch.

## Runs are tagged with their FOM

The FOM a scan maximizes (`auc`, `sigeff`, `pauc`, `punzi`) is part of the run name, so runs with
different FOMs are kept side by side:

```text
ML_selection/methods/ML_<method>/<method>_outputs/ntKp/PbPb23_punzi/        scans, model, training report
ML_selection/methods/ML_<method>/condor_logs/optuna_ntKp_PbPb23_punzi_<cluster>_<job>.*   logs (optimize_* for TMVA)
scored_samples/ntKp/PbPb23/flat_ntKp_PbPb23_<method>_punzi_scored_<KIND>.root
optimalCUT/ntKp/PbPb23/<method>_punzi/                                        Punzi results
```

## Model selection (`methods/ML_common/ml_fom.py`, `methods/ML_tmva/TMVA_common.h`)

**Split.** The folds above: 60% training, 20% validation, 20% test per model. The validation fold chooses
the model: early stopping (NN, XGB) and the hyperparameters of every scan. The scores file of a refit
holds every candidate three times: by the model that trained on it (`train`), stopped on it
(`validation`) and never saw it (`test`). The validation scores compare models (the feature study), the
test scores give the working point and the final report. TMVA (used by no tree) still has the single
random split of before: its test sample (40%) split into the validation and test parts.

**Figures of merit**, all on the weighted validation ROC curve:

- `auc`: the ROC area.
- `sigeff`: the signal efficiency at background efficiency `BKG_EFF_TARGET` (0.02, close to the
  background efficiency of the X(3872) Punzi working point).
- `pauc`: the ROC area for background efficiency from 0 to `PAUC_MAX_BKG_EFF` (0.05), divided by that
  width (0 to 1). It covers the region around the working point but averages over many ROC points,
  so it fluctuates less than `sigeff`.
- `punzi`: the best `e_S / S_min(B)` over thresholds, with the Punzi `a`, `b` of the settings, computed
  as `optimalCUT_X_punzi.C` computes it. `e_S` is the signal efficiency; `B` is the background left in
  the window after the cut: the DATA candidates in the Punzi sidebands that pass, scaled to the window
  width. In the scans and step comparisons it is evaluated on the validation split, where B is the
  whole-DATA sideband count before the cut times the passing fraction of the split's sideband
  candidates.

  **Window and sidebands** (`MASS` of each tree in `settings.py`). X(3872): |m − m_X| < 5 MeV,
  background from 15–35 MeV on both sides scaled by 10/40; the signal MC peak holds 68% within 6 MeV,
  so the window keeps about 60% of it, and only about 2% of the window signal falls in the sidebands.
  B mesons: |m − m_B| < 40 MeV (Bs 25 MeV, about 2σ of the MC peak), background from 100–200 MeV on
  both sides (B+: the high side only, scaled by 80/100). The training
  sidebands span 20–100 MeV from the peak for the X(3872) and 65–235 MeV for the B mesons; the Punzi background is counted on all DATA,
  the training candidates included, exactly as
  `optimalCUT_X_punzi.C` counts it on the full DATA. The maximum is taken only over cuts that keep at
  least `PUNZI_MIN_BACKGROUND` (10) background candidates. Otherwise a cut that leaves no validation
  background, and so gets B = 0, would win by chance: that happened for TMVA at 1.7% signal
  efficiency. `optimalCUT_X_punzi.C` applies the same window, sidebands and minimum (to the DATA
  sidebands).

  **Threshold grid.** The model selection (Python and TMVA) scans the Punzi FOM on thresholds k × `THRESHOLD_STEP`
  (per tree: X(3872) 0.02, B mesons 0.001). `optimalCUT_X_punzi.C` scans an adaptive grid: 0.01 steps over 0.01-0.99,
  then 0.001 over 0.990-0.999 and 0.0001 over 0.9990-0.9999 while the maximum sits at the top of the previous level, the
  working-point candidates adding the zoom below the last level (0.980-0.990 or 0.998-0.999). Scanning every candidate's
  score would let the maximum land on an upward fluctuation of the curve. `refit/punzi.pdf` shows the
  validation curve with its bootstrap ±1σ band: a training curve inside the band differs from it by
  statistics only.

**Overtraining is pass/fail, not a penalty.** Every fold model is tested on its own candidates: its
scores on its training folds against those on the candidates it never trained on. A scan trial (model 0
only) is tested against its validation fold; a refit, every model against its validation and test folds
together (`ml_fom.refit_overtraining`, the `Validation + test:` lines of the training log, `overtraining` in
`metrics.json`), so that the sample fluctuation of a single fold counts half while an overtrained model
still differs from both: the ppRef sideband fold 4 (`EvtNo % 5 == 4`), whose BtrkLeadPtFrac differs from
the other folds at p = 7e-4 before any training, failed the background KS of the model validated on it
in every input set (p ≈ 4e-4), and its own untouched test fold gave p = 0.55. A model passes when the
train-validation AUC gap is at most `MAX_AUC_GAP` or `AUC_GAP_SIGMA` (per tree: X(3872) 3, B mesons 2) times its statistical uncertainty, whichever is larger
(Hanley-McNeil errors of the two AUCs with the effective entries of each class, within 10% of the
bootstrap), and the weighted KS p-values of the signal and background scores (train vs validation,
effective sample sizes `(sum w)^2 / sum w^2`) are both at least `KS_PVALUE_MIN`. The uncertainty matters
for the X(3872) PbPb23 signal MC (X → J/ψ ρ): about 3.4k effective entries of 118k after the pre-cut
(the pThat-5 and pThat-10 campaigns carry about 70% of the weight); a model fitted on the test split
alone already showed a train-validation gap of 0.012-0.016 ± 0.011, so a fixed 0.01 rejected every NN
trial of a two-input model. The B-meson MC has more (7.5–60 GeV: B+ PbPb23 37k of 279k, ppRef 39k of 298k; Bs 19k of 156k; B0 7k of 109k;
nearly the same in 7.5–50 GeV). Failing
trials are rejected (Optuna: pruned; TMVA: `passed = 0`) and are never chosen; a refit passes when all
its fold models pass (the log and `per_model` list each), each with the KS limit divided by the number
of models (Bonferroni: 0.01 / 5), so that a refit fails by chance as often as one model. A scan job in which every
trial fails still writes its summary, with `best_value` null.

**Working point.** The working point is the Punzi maximum on all signal MC and all DATA, each candidate
scored by the model that never saw it (the scored samples score them the same way), the threshold and
value `optimalCUT_X_punzi.C` finds for it: the same
formula, window, sidebands, threshold grid and 10-candidate minimum. The record of `optimalCUT_X_punzi.C` then selects at
its working point instead: the first threshold whose FOM reaches the statistical band of the maximum (FOM + sigma >=
FOM_max - sigma_max, sigma from the MC efficiency and the sideband count), the loosest cut compatible with the best one. The training report compares the
signal and background efficiencies at that threshold between training and test, with binomial
uncertainties for weighted events and their pull: overtraining in the high-score tail, which biases
the efficiency of the analysis cut, shows up there even when the global AUC gap is small.

The `Validation:`, `Test:` and `Validation + test:` lines of the training log and the `metrics` of
`training_report.root` (`validation_*`, `test_*`) hold all these numbers.

**Scores file.** Every training also writes `scores.root`, identical for the three methods
(`ml_fom.write_scores`):
- `train`, `validation`, `test`: y, w, score, bmass, bpt, idx (the skim entry) and model (the fold model
  that gave the score), every training candidate in each;
- `sculpt`: every DATA candidate of the skim (bmass, bpt, score), by the model of its fold;
- `spectator_<key>`: the spectator MC samples of the case (X(3872) only), by the model of the fold;
- `metadata_json`.

`ml_fom.study_metrics` computes everything the feature study compares from it:
- the four FOMs with bootstrap errors, the overtraining test (`overtraining`: against the validation and
  test folds together, the verdict of the refit), and the working-point efficiencies;
- the test split at the validation working point;
- the spectator efficiencies;
- the sculpting check;
- `pt_dependence`: the efficiencies at the working point in six Bpt bins (sextiles of the signal) of the
  signal, the spectators and the sideband DATA; `refit/pt_dependence.pdf` shows them with the nonprompt over
  prompt ratios. The selection is for the prompt signal without cutting against the nonprompt one: no
  displacement input, and the ratio is watched.

**Sculpting check.** The background efficiency versus Bmass on the DATA (out-of-fold scores), at the working
point and at twice and half its background efficiency:
- a straight line fitted in bins of `sculpting_bin` over `sculpting_range` outside `sculpting_excluded`
  (X(3872): 5 MeV bins over 3.75–3.85 and 3.89–4.00 GeV; B mesons: 10 MeV bins from 150 to 350 MeV off
  the peak) (slope per 100 MeV relative to the mean, and χ²/ndf);
- `R_gap`: the efficiency measured from `sculpting_gap` off the peak (X(3872) 11 MeV, B+ and B0 60–70 MeV,
  Bs 40 MeV) to the excluded edges, divided by the line's prediction there. This is the primary test.
- `R_punzi_sidebands`: the same ratio in the Punzi sidebands.

R = 1 and a flat line mean the cut keeps the same fraction of background next to the peak as far from
it. For the B+ the partially reconstructed decays below the peak make the efficiency versus mass less
linear on the low side. In the feature study every candidate also gets `refit/sculpting.pdf`
(`methods/ML_common/ml_plots.py`): the untrained DATA mass spectrum before and after the working-point
cut, and the background efficiency vs Bmass at the three cuts with the fitted line and the mass regions
shaded. Every figure (study, trainers, TMVA, `optimalCUT_X_punzi.C`) carries its case in a box in a
corner. `refit/mass_punzi_cut.pdf` shows the whole DATA spectrum (`data_range`, 10 MeV bins)
before and after the Punzi-optimal cut, with the signal (and ψ(2S)) masses, the Punzi window and
sidebands, and the window count against the sideband estimate; pages 2–6 repeat it at cuts 5% tighter,
and 5%, 10%, 15% and 20% looser (threshold + f·|threshold|, f = +0.05, −0.05, −0.10, −0.15, −0.20), to
tell a real excess from a fluctuation of the few candidates left at high threshold.
`refit/mass_punzi_cut_1percent_cut.pdf` is the same in 1% steps, from 5% looser up to the tightest cut
that still keeps a DATA candidate (f = −0.05, …, +0.01·k_max), so a loose working point is followed until
the DATA runs out. `refit/punzi.pdf`
shows the Punzi FOM and the signal and background efficiencies versus the threshold (validation and
training), with the working point.

## Feature study (`scripts/feature_study.py`)

One study per method (xgb, nn, tmva) and case, in `feature_study/<tree>/<year>/<method>/`: it trains the
input sets written in `settings.py` (the pool, `POOL`, the production inputs and the fixed sets,
`FEATURE_SETS` or the case's own), each with its trimmed version; it does not search the inputs itself. The
central FOM (`CENTRAL_FOM` = auc, or `--fom auc|sigeff|pauc|punzi`) tunes every candidate; all four FOMs are
recorded for every model. A study refuses another `--fom` than its own.
- **Test variants** (X(3872) only). `ML_VARIANT=<variant>` (`methods/ML_common/ml_samples.py`, passed to
  every job) runs a test round from the same code with its own skims (`skims/ntmix/<year>_<variant>/`,
  made by `ML_VARIANT=<variant> python3 make_skims.py`) and studies (`feature_study/ntmix/<year>_<variant>/`):
  `2018MCall` trains PbPb23 and PbPb24 on the PbPb18 MC, `dR035` adds Btrk1dR < 0.35 and Btrk2dR < 0.35
  to every pre-cut, `XJpsi` adds Bujeta, Bujpt, By and Bpt to the pool with |By| < 2.4, `small` uses the
  pool BtrkLeadPt, BtrkSubPt, BtrkMaxdR.
- **Candidates.** Every method trains on the features as they are; the NN with the mass penalty (its λ
  scanned, trials that sculpt rejected), XGB and TMVA without, their mass dependence watched by the
  sculpting metrics. Each candidate is tuned by 100 condor jobs of 1 Optuna trial each, 100 independent
  random draws (TMVA: 100 random draws, every tree count evaluated); the best passing trial is refitted
  once (5 fold models) and measured with `ml_fom.study_metrics`. Every refit also measures the importance of its inputs on the
  validation split: XGB mean |SHAP|, NN and TMVA the AUC drop when the input is shuffled.
- **fullPOOL**, the candidates:
  - `all`: all pool features at once. `production` (the production `FEATURES` of the case) is trained
    alongside as the reference (not in a pT-bin study, nor when it is `all`, as for the B mesons).
  - `<name>/trimmed`, for every candidate once its refit is measured (also when the refit fails the
    overtraining test; not when no trial passes): its inputs in decreasing importance up to the one that
    brings the cumulative share to 90% (`IMPORTANCE_CUMULATIVE`), none when that keeps every input.
    `comparison.json` and `comparison.pdf` compare it with the full set: the trimming, the FOMs with their
    paired differences, the working point, sculpting, spectator efficiencies, both DATA mass spectra and
    both Punzi curves. Trimming is on by default; `advance` and `run` with `--no-trim` make no
    trimmed versions (a study is then done with its full sets; trimmed folders already there are left alone).
  - the fixed input sets (`FEATURE_SETS` of the tree, or the `sets` of the case). X(3872), for the
    prompt signal: no displacement input (Balpha, decay length, impact parameters would cut against the
    nonprompt signal), no Bchi2Prob (its MC modelling is not trusted); the J/ψ side is the same in signal and background (a real J/ψ with two tracks), so
    the inputs describe the pions and the momentum sharing; never BQvalue with Btktkmass (with the J/ψ mass
    they give Bmass).
    - `prod`: BtrkMaxdR BtrkMindR BtrkPtimb BtrkLeadPt, the raw kinematics, the reference;
    - `ratio`: BtrkLeadPtFrac BtrkSubPtFrac BtktkPtFrac BtrkMaxdRScaled BtrkMindRScaled BtrkPtimb;
    - `phys`: BQvalue BujCosHel BtrkLeadPtFrac BtrkMindRScaled;
    - `inter`: BQvalue BtktkPtFrac BtktkdRScaled BujCosHel BtktkCosHel (the ππ system);
    - `legacy`: Btrk1dR Btrk2Pt Btrk1Pt, the inputs of earlier rounds that worked.

    `ntmix/ppRef_pt7p5y24` has its own sets, a ladder that adds one part of the decay at a time, with two
    controls (Q < 0.20 in the pre-cut of every one):
    - `qcore`: BQvalue BtrkLeadPtFrac BtrkMaxdRScaled;
    - `qtrack`: `qcore` + BtrkSubPtFrac BtrkMindRScaled (the other track);
    - `qpipi`: `qtrack` + BtktkPtFrac (the ππ system); `all` (the pool) adds BtktkdRScaled;
    - `core`: `qcore` without BQvalue, which then acts only through the pre-cut;
    - `qcore_raw`, `qtrack_raw`, `qpipi_raw`: the same inputs without the pT scaling (`X_RAW`): BtrkLeadPt,
      BtrkSubPt and Btktkpt instead of the pT fractions, BtrkMaxdR and BtrkMindR instead of ΔR × pT / m_X.

    `ntmix/<year>_pt10y24_q20` (PbPb23, PbPb24, PbPb25; pT > 10, |y| < 2.4, Q < 0.20) and
    `ntmix/PbPb18_pt15y24_q20` (from pT 15 GeV, where its MC starts), and `ntmix/PbPb2325_pt10y24_q20` (the
    PbPb23–25 DATA merged, branch `DATAyear`, with the PbPb MC merged by luminosity, pThatreweight ×
    L_year / ΣL, branch `MCsample`: the scored samples keep both, for checks year by year), have the sets of the 2026-11-14 round
    (`X_SETS_2026_11`), by part of the decay: `mumu`, `pipi`, `rho`, `rho_Jpsi`, `rho_mumu`, `pipi_mumu`,
    `tracks`, `2018_v1`–`2018_v3` (track 1 and 2 pT and track 1 ΔR, + Q, + J/ψ pT), `leading`, `selected`,
    `fractions` (inputs in `settings.py`); `all` (the pool) holds every pT and ΔR of the sets. The
    `<year>_pt10y16_q20_sel2018` cases (PbPb18: `pt15y16`) train only the 2018 analysis classifier, with its
    inputs (Btrk1Pt Btrk2Pt Btrk1dR BtrkPtimb Bchi2Prob, the user's exception to the two rules below) and its
    |y| < 1.6 and Bχ²Prob > 0.10, as `fullPOOL/all`.

    The 2026-11-16 round (`X_PHASE_SPACES`) runs the same sets, their pool and the production inputs, each with
    Bchi2Prob, in seven phase spaces named `<low>pt[<high>]_y<10×|y|>_<Bχ²Prob in %>chi2P_Mmumu005` (Bpt from
    `<low>`, to `<high>` or 50): `10pt`, `15pt`, `20pt`, `10pt20`, `10pt15`, `15pt20` with |y| < 2.4 and
    Bχ²Prob > 0.05, and the 2018 one `15pt_y16_10chi2P_Mmumu005` (|y| < 1.6, Bχ²Prob > 0.10). Every one holds
    Q < 0.20 and the dimuon-mass cut of the 2018 preselection, |m_μμ − m_J/ψ| < 0.05 (`MUMU_CUT`: the invariant
    mass of the two muons, rebuilt from them in the pre-cut for the flat files made before flatER wrote
    `Bmumumass`), for PbPb23, PbPb24, PbPb25 and PbPb2325, and the 2018 one also for PbPb18.

    BQvalue = Bmass − m_J/ψ − m_ππ is the strongest input whose signal efficiency does not depend on pT
    (PbPb23 pt10y16 without the Q cut: AUC 0.86 at 10–20 GeV, 0.93 at 20–50); a cut on it lowers the DATA
    background efficiency smoothly with the mass (no peak), unlike a fixed m_ππ cut, which removes the low
    sideband. The `_noQ` cases leave it to the classifier.
- **pT bins** (`--ml-pt-bins 10,15,25,50` when a study starts, kept in `<method>/pt_bins.json` for every
  later pass; NN and XGB). One classifier per bin, a full study in `<method>/pt<low>to<high>/`: every
  sample (signal MC, the DATA of the training, of the Punzi sidebands and of the sculpting check, the
  spectators) is restricted to low ≤ Bpt < high of the bin (from the `Bpt` of the case's skims), so each
  bin has its own scan, refit, metrics, Punzi working point, importance and trimming, and its NN mass
  penalty on the DATA of the bin. A binned study trains no `production` reference. The jobs of all bins go into one cluster per pass; a
  study refuses other bins than its own.
No set holds a feature that is a function of the others in it: BtrkPtimb = (BtrkLeadPt − BtrkSubPt) /
(BtrkLeadPt + BtrkSubPt) never comes with both track pT, nor with both track pT fractions (BtrkLeadPtFrac,
BtrkSubPtFrac: the same pT over the same Bpt), and BQvalue never with Btktkmass.

**A new setup starts every study again.** When the pool, the sets, the production inputs, the folds, the
mass penalty (NN), the budget, the pre-cut, the skims, the training sidebands or the overtraining test
change, the next pass removes the study's jobs and results (move a finished round you keep out of
`feature_study/` first). A new trimming rule keeps the full sets: every `<name>/trimmed` whose inputs change
starts again. A change of the FOM settings (window, sidebands, ...) or of `SCULPT_SIGMA` only
measures the candidates again from their stored scores.

```bash
./feature_study.py run --tree ntKp --tree ntphi --tree ntKstar          # in tmux: those studies, a pass every 10 min
./feature_study.py run --tree ntmix --year PbPb23_pt10y16 --ml-pt-bins 10,20,50   # one study per pT bin
./feature_study.py run --tree ntmix --year PbPb23_pt10y24_q20 --no-trim     # the full sets only, no <name>/trimmed
./feature_study.py advance --method xgb --tree ntKp --year ppRef --dry-run   # write the next submit files only
./feature_study.py status --year PbPb23
./feature_study.py replot --tree ntmix                                       # redraw every plot from the stored results
./feature_study.py adopt --method xgb --tree ntKp --year PbPb23 --selection all/trimmed   # a fullPOOL candidate -> FEATURES of the tree
./feature_study.py candidate --method xgb --tree ntmix --year PbPb18 --features BtrkLeadPt,BtrkMaxdR   # one candidate, locally
./feature_study.py candidate --method xgb --tree ntmix --year PbPb18 --features BtrkLeadPt,BtrkMaxdR --condor   # the same on condor
```

The outputs live in `feature_study/<tree>/<year>/<method>/`:
- `fullPOOL/<name>/` (`all`, `production`, every set) and `fullPOOL/<name>/trimmed/`: `scan/`,
  `best.json`, `refit/`, `metrics.json`; `trimmed/` also `comparison.json`, `comparison.pdf`;
- `summary.json`, `summary.pdf`: every candidate and its trimmed version side by side (validation FOM,
  Punzi FOM, R_gap at the working point; open markers: the refit fails the overtraining test).

Every candidate's `refit/` keeps the fold models, `scores.root` and the plots, about 10 MB for X(3872) (TMVA's
duplicate `tmva_training.root` is removed); `scores.root` holds every DATA candidate of the skim, so a B0
refit takes about 0.3 GB. Once the candidate is measured, the results of all its scan jobs go into
`scan/trials.json`, only the best job's summary (which the refit reads) is kept, and the job logs and
condor log are removed (`./feature_study.py compact` does the same for older studies); submit files are
removed once submitted. The jobs cannot drop their stdout: the EOS-submit schedds refuse `output = /dev/null`.
A scan job that ends without output is resubmitted once; a candidate then goes on with the jobs it has,
or is marked `no_passing_trial`.

`./macro_metrics.py` compares the ntmix PbPb candidates across years in `feature_study/ntmix/macro_metrics/`.
The cases are grouped by their pre-cut, the case name without the year (`10pt_y24_5chi2P_Mmumu005`:
PbPb23/24/25 and PbPb2325; `15pt_y16_10chi2P_Mmumu005` also PbPb18). Each `<pre-cut>/<method>/` gets:
- `summary.json`, `summary.txt` and `summary.pdf`: for every candidate and year, the validation AUC, the best
  Punzi FOM and the inclusive signal efficiency at it, and the refit status;
- `<set>[/trimmed]/` with `pt_dependence.pdf` (one panel per year: DATA, prompt X(3872) and psi(2S), their
  nonprompt partners), `roc_curve.pdf` (every year), `scores_mass.pdf` (one page per year: the score
  distributions of the trainers' `score_distributions.pdf` with the Punzi FOM of `punzi.pdf`, and the DATA mass
  at the Punzi cut; last page: the single Run 3 years stacked,
  each at its own cut, with the PbPb2325 model's and PbPb18's spectra on top, not added) and
  `feature_importance.pdf` (one page per year).

A year without a refit of the candidate is left out of its plots. The script is incremental: the summaries are
written every time, and a candidate is drawn again only when the `metrics.json` of one of its years changed
(`plotted.json` in its folder), so a round driver runs it every 30 min while the studies go on.

## Scored samples and metadata

The apply scripts write `scored_samples/<tree>/<year>/flat_<tree>_<year>_<method>_<fom>_scored_<KIND>.root`:
the flat tree with the `Prediction` branch, for every input of the case (X(3872): DATA, MC_X3872,
MC_X3872_NONPROMPT, MC_PSI2S, MC_PSI2S_NONPROMPT; B mesons: DATA, MC). Every scored file carries a
`metadata/` directory of `TObjString`s: `classifier`, `sample` (the case), `fom`, `kind`, `tree`,
`input_file`, `model`, `features`, `feature_set` (the `FEATURE_SETS` name of its inputs, if any), `pre_cut`
(the pre-cut of the training that wrote the model), `mc_weight`, `score_branch`, `score_min`, `score_max`,
and `fold_rule` (`EvtNo % 5`: each candidate is scored by the fold model that never saw its event; `model`
is the path of the fold models with `{}` for the fold).

pT-bin models: `--pt-bins 10,15,25,50 --output-dir <refit of bin 1> <refit of bin 2> ...` writes one
branch per bin model, `Prediction_pt10to15`, `Prediction_pt15to25`, `Prediction_pt25to50`, each evaluated
on every candidate; the metadata then holds `pt_bins`, `score_branches`, the case `pre_cut`, and per bin
`model_<bin>`, `features_<bin>`, `feature_set_<bin>` and `pre_cut_<bin>` (the training pre-cut with the
bin). `optimalCUT_X_punzi.C` reads only the single-model files, by path (the printed command of `train_best_ML.sh`, or
files scored outside the framework, wherever they are), with the pre-cut given with them; the trees, Punzi window,
sidebands, pT bins and threshold grid of the case come from `ml_settings.h`, the weight is `MC_WEIGHT_BRANCH`. Its
`punzi_summary.root` records the inputs (files, trees, pre-cut, score, weight) and the selection of every bin, the
record every fit reads (`fitER/fit_inputs.sh`, for `fitER/doRoofit.sh` and `fitER/combinedANA/doCombinedRoofit.sh`): its files,
its selection (the working point of each pT bin in that bin). The bins of the fits are defined in fitER, apart.
