# experts: NN, XGB and QSVM selection of the X(3872) and ψ(2S)

Three unrelated classifiers ("experts") score the `ntmix` candidates: a PyTorch MLP (`nn`), XGBoost trees (`xgb`) and a
quantum-kernel SVM with Qiskit (`qsvm`). Each is tuned with Optuna and then trained as five fold models. Their scores
can be stacked into a fourth score (`comb`). One run is one (case, strategy, target, expert). The settings are the
"Experts" block of `../settings.py`, plus the case entries (`CASES`, `MASS`, `INPUTS`).

## Design

| strategy | label 1 | label 0 |
|---|---|---|
| `feature` | the target's prompt MC, weighted with `pThatreweight` | the target's DATA in the training sidebands |
| `cwola` | the target's DATA in the signal region | the target's DATA in the training sidebands |

- **Targets are never mixed.** `X3872` uses the case as it is named in `settings.CASES["ntmix"]`. `PSI2S` uses its
  `<case>_psi2s` twin, which has the same DATA and pre-cut, the ψ(2S) peak, signal region and sidebands, and the
  prompt ψ(2S) MC as signal (the X(3872) MC is scored alongside).
- **The background is always DATA sidebands** (`training_sidebands` of the case). The signal region is
  |Bmass − peak| < `punzi_half_width`. Every row passes the case's `pre_cut`.
- **Weights.** All label-1 rows together weigh `EXPERT_SIGNAL_WEIGHT` (2) times all label-0 rows, and the weights of
  the table have mean 1. Within label 1 of `feature`, the rows keep their `pThatreweight` ratios; DATA rows all weigh
  the same. These weights enter every loss and every classifier metric.
- **Folds.** A candidate's fold is `EvtNo % K_FOLDS` (5), so all candidates of an event share a fold; the scored
  samples state the same rule. Model k is tested on fold k, validated on fold k+1 (early stopping, QSVM Platt
  scaling) and trained on the other three. Tuning uses model 0's split (train on folds 2-4, validate on fold 1), so
  fold 0 is not seen until the final training. Each candidate of each input file is scored by the model of its fold,
  so every score is out-of-fold.
- **CWoLa and the MC.** In `cwola` the MC is read only for comparison. It shows as dashed curves labelled
  "comparison only" in the plots. In `metrics.json` (`mc_role`: `"comparison only"`) it enters only
  `cuts.<cut>.signal_mc_efficiency_comparison` and `punzi_maximum_comparison`. No loss, tuning objective or
  training metric uses it; `z_scan_maximum` is the DATA-only optimum. Downstream, the working point of a `cwola`
  record is still the Punzi one, from the signal-MC efficiency (see "Scored samples and the Punzi record").

## Inputs

- Cases: `EXPERT_CASES` (`PbPb2326_10pt_y24_5chi2P_Q015`: PbPb 2023-2026 DATA, with the MC merged by luminosity;
  `ppRef_10pt_y24_5chi2P_Q015`). Both read the merged flat files of `../merged_flat/ntmix/`. Pre-cut: 10 < Bpt < 50,
  |By| < 2.4, BQvalue < 0.15, Bchi2Prob > 0.05. Regions: X(3872) ±10 MeV and ψ(2S) ±7.5 MeV, with sidebands 25-50 MeV
  off the peak on both sides (the same sidebands serve the training and the Punzi background).
- The five input files of the case are read in full: `data`, `signal`, `signal_nonprompt`, `spectator` and
  `spectator_nonprompt`.
- Features (`EXPERT_FEATURES`, per strategy, the same for every expert): `feature` takes `BtrkLeadPt`, `BtrkSubPt`,
  `BtrkMaxdR`, `BtrkMaxDxy` (the larger |dxy| of the two tracks, computed by `ml_samples.DERIVED`) and `Bujpt`; `cwola`
  the same without `BtrkMaxDxy`, as its signal region holds the prompt and the nonprompt signal and the displacement
  would make it select the nonprompt one. Also read: Bmass, Bpt, CentBin, EvtNo,
  `DATAyear` (DATA) or `MCsample` and `pThatreweight` (MC), and the branches of the pre-cut.
- With `ML_USE_XROOTD=1` (set in the batch jobs) the files are read through `root://eosuser.cern.ch/`.

## The experts

- **nn** (`nn.py`): an MLP on the inputs, quantile-transformed to a standard normal (fitted on the training rows).
  Training uses the weighted BCE with AdamW. ReduceLROnPlateau (factor 0.5) watches the validation BCE. Training
  stops after 20 epochs without improvement (at most 300), and the best epoch is kept. Tuned: layers 1-6, units
  16-512, activation (relu, silu, elu, tanh), dropout 0-0.4, batch norm, learning rate 1e-4 to 1e-2, weight decay
  1e-7 to 1e-2, batch size 512-16384, scheduler patience 2-10. Logged per epoch: BCE and AUC (train on 200k rows, and
  validation), learning rate, mean gradient norm, weight norm and time. Also the kept epoch (size) and the parameter
  count.
- **xgb** (`xgb.py`): xgboost `hist` with `binary:logistic` on the raw inputs and the weighted logloss. At most 5000
  rounds; training stops after 100 rounds without a lower validation logloss, and the best round is kept. Tuned:
  max_depth 2-10, eta 0.005-0.3, min_child_weight 0.1-1000, gamma 0-10, subsample 0.5-1, colsample_bytree 0.4-1,
  reg_lambda 1e-3 to 100, reg_alpha 1e-3 to 10, max_bin 64-512. Logged per round: logloss (= BCE) and AUC (train on
  200k rows, and validation). Also the tree count of the kept round (size) and, in the final training only, the
  importance as total gain and as mean |SHAP| on up to 10k validation rows.
- **qsvm** (`qsvm.py`): Qiskit `QSVC` on the fidelity kernel |⟨ψ(x)|ψ(x′)⟩|² of a `z_feature_map` or `zz_feature_map`,
  with one qubit per input. The inputs are quantile-transformed to [0, 1] on the training rows and enter as angles
  π·u. The SVC trains on `QSVM_TRAIN_N` (10000) training rows, half per class, using their training weights as sample
  weights with label 1 rescaled to weigh `EXPERT_SIGNAL_WEIGHT` times label 0, as in every loss; tuning and final
  training use the same N. Every candidate is scored from the support vectors (Aer
  statevectors, decision Σ aᵢ k(x, svᵢ) + b). Platt scaling, fitted on `QSVM_PLATT_N` (50000) validation rows, turns
  the decision into a probability. Tuned: feature map (z, zz), reps 1-3, entanglement (linear, circular, full; used
  by zz), bandwidth alpha 0.05-2, C 0.01-100. Logged: diagnostics of the training kernel on 2000 rows (kernel values
  of signal-signal, background-background and signal-background pairs, kernel-target alignment, eigenvalue spectrum,
  effective dimension). Also the support vectors per class and the fraction at the bound, the fit time, the Platt
  coefficients, the largest difference between the QSVC and Aer decisions, and the decision distributions (train,
  validation).
- **comb** (`combine.py`): a stacking of the experts in `EXPERT_COMBINE` (nn, xgb, qsvm). It is a logistic regression
  on the logits of their scores, standardized and fitted with the training weights. The combiner for fold k is
  fitted on the out-of-fold scores of the table rows outside fold k and applied to the candidates of fold k, so its
  scores are out-of-fold too. Logged: coefficients and intercept per fold. It has no tuning; its fold models are
  the five logistic regressions.

## Running

Interactively, from `selectionER/ML_selection` in the environment of `job.sh` (the Qiskit venv only matters for `qsvm`):

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt/setup.sh
export PYTHONPATH=/eos/user/h/hmarques/venvs/qml_lcg109/lib/python3.13/site-packages:$PYTHONPATH
export MALLOC_MMAP_THRESHOLD_=65536 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg OMP_NUM_THREADS=2
cd /eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection
python -m experts.tune    <case> <feature|cwola> <X3872|PSI2S> <nn|xgb|qsvm> [trials]
python -m experts.train   <case> <feature|cwola> <X3872|PSI2S> <nn|xgb|qsvm>
python -m experts.combine <case> <feature|cwola> <X3872|PSI2S> comb      # after train of nn, xgb and qsvm
python -m experts.report  <case> <feature|cwola> <X3872|PSI2S> <nn|xgb|qsvm|comb>   # metrics.json and plots again, no refit
python -m experts.score   <case> <feature|cwola> <X3872|PSI2S> <nn|xgb|qsvm|comb>
```

`experts/job.sh <stage> <case> <strategy> <target> <expert>` runs one stage in that same environment.

- **tune** uses Optuna TPE (seed 1, 20 random start-up trials). It minimizes the weighted validation BCE of model 0's
  split. The NN prunes trials with the median rule on its per-epoch validation BCE. The number of trials is the
  argument or `EXPERT_TRIALS` (nn 100, xgb 150, qsvm 100). No trial starts after `EXPERT_TUNE_HOURS` (18). A trial
  that raises ValueError, FloatingPointError or RuntimeError is recorded as failed, and the study goes on. The study
  is kept in a journal file, so a stopped job resumes where it stopped: a trial it left running is closed as failed
  and run again, and the sampler is seeded with 1 + the number of trials, so the random start-up trials are not
  repeated. `trials.csv` and `best.json` are rewritten after every complete trial, so a job stopped by the wall time
  leaves them. Each trial records valid_auc, train_auc, train_bce, bce_gap (validation minus train BCE),
  mass_learning and its error, size (kept epoch, tree count or support vectors) and seconds.
- **train** takes `tuning/best.json` and trains the five fold models (seed 1 + k). It scores every candidate of the
  five files. Each fold model also scores 100k of its own training rows (for the train-vs-test checks) and gets a
  permutation importance on 100k test rows.
- **report** rebuilds `metrics.json` and the plots of a finished training from its saved fold models, histories and
  scores (the train-vs-test checks and the importance are computed again from the fold models), without refitting.
- **combine** and **score** are described above and below.

Batch (HTCondor through `lxbatch/eossubmit`), from `selectionER/ML_selection` in the LCG view:

```bash
python -m experts.submit <tune|train|report|score|combine> <cases> <strategies> <targets> <experts>
python -m experts.submit tune all all all all          # EXPERT_CASES x feature,cwola x X3872,PSI2S x nn,xgb,qsvm
python -m experts.submit combine all all all comb
```

Each list is comma-separated or `all`, and each combination is one job. Run the stages in order: tune, train,
combine, score. A rerun of tune continues its study; the other stages replace their products.

| stage | flavour | CPUs (`OMP_NUM_THREADS`) | memory |
|---|---|---|---|
| tune | tomorrow | 8 | 8 GB |
| train | tomorrow | 8 | 8 GB |
| score | workday | 2 | 8 GB |
| combine | workday | 4 | 8 GB |

`job.sh` sources the LCG_109 view before `set -e`, because the view's setup script returns non-zero on batch nodes.
It puts the Qiskit venv `/eos/user/h/hmarques/venvs/qml_lcg109` ahead on `PYTHONPATH`, because its `stevedore` is the
one Qiskit's transpiler needs on Python 3.13. It sets `MALLOC_MMAP_THRESHOLD_=65536`, `PYTHONDONTWRITEBYTECODE=1` and
`MPLBACKEND=Agg`, then runs `python -m experts.<stage>` from `ML_selection`.

## Outputs

```text
ML_selection/results/<strategy>/<case>/<target>/<expert>/
├── tuning/     journal.log (the Optuna study), trials.csv, best.json, tuning.pdf
└── training/   model_fold<k>.joblib, history_fold<k>.json, scores.npz, metrics.json,
                training.pdf, performance.pdf, physics.pdf, inputs.pdf
ML_selection/results/<strategy>/<case>/<target>/comb/training/   the same (no tuning/)
ML_selection/results/logs/<stage>/   submit.sub, condor.log, <case>_<strategy>_<target>_<expert>.<cluster>.{out,err}
```

Here `<case>` is the name in `EXPERT_CASES`, without `_psi2s`. `best.json` holds the parameters, validation BCE,
trial number and attributes of the best trial, plus `at_edge` (parameters within 5% of a bound of their range, in log
for log ranges), the trial count and the features. `history_fold<k>.json` is the expert's log (above). `scores.npz`
holds one array per input key: the score of every candidate, in file order.

### metrics.json

| key | content |
|---|---|
| `strategy`, `mc_role`, `features`, `signal_weight` | the run (`mc_role`: "signal of the training" or "comparison only") |
| `rows` | label-1 and label-0 rows, effective label-1 entries (Σw)²/Σw² |
| `folds` | per fold model: test BCE and AUC, size; train BCE and AUC on its own rows; weighted KS distance and p-value, train vs test, per label |
| `out_of_fold` | BCE, AUC, `partial_auc_5%` (ROC area up to 5% background efficiency, normalized), Brier score, background efficiency at signal efficiency 0.95 ... 0.1 |
| `cuts` | at the cuts of the checks, a threshold per pT bin of the case (`feature`: the Punzi working point of each bin, `Punzi`; `cwola`: the pT-inclusive cuts keeping 10%, 1% and 0.1% of the sideband DATA): `thresholds` per bin, sideband efficiency, `mass_learning` (ratio, error, passing counts inner and outer), `signal_mc_efficiency` (`feature`) or `signal_mc_efficiency_comparison` (`cwola`), `sculpting` (`ml_fom.sculpting`: slope and χ²/ndf of the background-efficiency line, R_gap, R in the Punzi sidebands), and per bin (`pt_bins`) the sideband and signal-MC efficiencies |
| `z_scan_maximum` | `cwola` only, DATA only: the cut with the largest Z = (N − B)/√(B(1 + r)) and B ≥ 10, where N is the signal-region DATA passing, r = N_SR/N_SB before the cut and B is the passing sideband DATA × r (scan from 100% down to 1e-6 of the sidebands) |
| `punzi_maximum` (`feature`) / `punzi_maximum_comparison` (`cwola`) | per pT bin of the case (as `optimalCUT_X_punzi.C`): the largest Punzi FOM of `ml_fom.punzi_curve` (signal MC, sideband DATA of the bin scaled to the window) on the bin's Z-scan thresholds: FOM, threshold, sideband and signal-MC efficiency |
| `importance` | experts only: permutation importance per input, BCE increase and AUC drop (mean and std over folds) |

`mass_learning` is the sideband-DATA efficiency in the inner half of the sidebands divided by the efficiency in the
outer half, with its Poisson error from the passing counts. It is 1 when the score does not depend on the mass there.

The maximum of Z over the scan is biased upward. For a score that carries no information it is about 1.5 (90% of
toys below 2.5, 99% below 3.3-3.9, from toys at the ppRef and PbPb2326 sizes): only a maximum well above that means
the selection finds an excess.

### Plots

- `tuning.pdf`: Optuna optimization history, intermediate values (NN pruning curves), parameter importances, slices,
  parallel coordinates, timeline, EDF and the contour of the two most important parameters. A last page plots
  valid_auc, train_auc, bce_gap, mass_learning, size and seconds of every completed trial, coloured by validation BCE,
  with the best trial marked.
- `training.pdf`: nn and xgb: per-fold training curves (train solid, validation dashed, kept epoch or round dotted;
  NN also learning rate, gradient and weight norm, time); xgb also its gain and SHAP shares. qsvm: its kernel page
  (pair-type kernel distributions, eigenvalue spectrum, decision distributions of fold 0, per-fold summary). comb:
  the stacking coefficients.
- `performance.pdf`: the ROC of each test fold, overtraining (experts only: each model on its
  training rows against its test fold, per label, with KS and the test/train ratio), calibration, permutation
  importance (experts only), and the scores after the pre-cut of the DATA (signal region and sidebands) and of the
  prompt signal and other-peak MC.
- `physics.pdf`: the Punzi scan in each pT bin (FOM, signal-MC and Punzi-sideband DATA efficiencies versus the
  threshold; for `cwola` a comparison); `cwola` only: Z, N, B and the efficiencies along the pT-inclusive cuts; DATA versus mass
  at the cuts (efficiency over the sideband efficiency, flat meaning no sculpting, and the spectra); the DATA score
  versus mass; the efficiencies at the main cut (`feature`: Punzi, `cwola`: 1%) versus Bpt, CentBin and year.
- `inputs.pdf`: each input for label 1 and label 0, before and after the main cut.
- `punzi_mass.pdf`: the DATA mass spectrum after and before the cut, every pT bin at its own Punzi working point,
  at -1% to -5% of the thresholds, and in +1% steps up to the last cut that keeps a DATA candidate (for `cwola` the
  Punzi point is a comparison); `punzi_mass_pt<low>-<high>.pdf`: the same in each pT bin.

## Scored samples and the Punzi record

The tag of a run is `<expert>_bce` for `feature` and `cwola_<expert>_bce` for `cwola`. `python -m experts.score` copies
every input file of the case (every candidate, every branch) with the branch `Prediction` added; the values come from
`training/scores.npz`. The copies go to

`selectionER/scored_samples/ntmix/<case>/flat_ntmix_<case>_<tag>_scored_<KIND>.root`

- `<case>` is the case of the target: `<case>_psi2s` for PSI2S.
- `KIND` is one of DATA, MC_X3872, MC_X3872_NONPROMPT, MC_PSI2S, MC_PSI2S_NONPROMPT.
- `metadata/` holds one string per key: sample, strategy, classifier, fom, score_branch, score_min, score_max,
  fold_rule, model (`{}` stands for the fold), features, pre_cut, mc_weight, kind, tree, input_file.
- Each file is written on local disk and then copied, because uproot writing on the EOS mount can corrupt baskets.

Then `score` refreshes `ml_settings.h` (`ml_samples.write_cpp_settings()`) and runs, from `selectionER/`:

```bash
root -l -b -q 'optimalCUT_X_punzi.C("ntmix/<case>", "<scored DATA>", "<scored signal MC>", "<pre-cut>", "<tag>")'
```

This writes the record `selectionER/optimalCUT/ntmix/<case>/<tag>/punzi_summary.root` (described in
`selectionER/README.md`). For both strategies, the working point of the record is the Punzi one: the signal-MC
efficiency against the sideband DATA. The fits read a record only through `read_record` in `fitER/fit_inputs.sh`, so
a new record needs a line there pointing to its `punzi_summary.root`. A merged PbPb system (PbPb2326, like
PbPb1826) also needs `mc_weight` in `fit_inputs.sh` to return `pThatreweight`: the merged files have no event tree,
so there is no `flatER/weights` file for `pThatXncoll`. One record serves both ntmix trees: `read_record`
swaps the MC file between `_X3872` and `_PSI2S`; for `<system>_nonPrompt` it takes the `_NONPROMPT` MC and also
requires BLxy·(Bmass/Bpt) > 0.015.
