# ML selection of X(3872) and ψ(2S)

`settings.py` holds every setting and is the only file to edit by hand.

## What is trained

| | |
|---|---|
| Cases | PbPb 2023-2026 merged: inclusive, centrality 0-20% and 20-80%, pT 10-20 and 20-50 GeV, each for X(3872) and (`_psi2s`) for ψ(2S); ppRef: inclusive, X(3872) only |
| Pre-cut | 10 < pT < 50 GeV, \|y\| < 2.4, Q < 0.15 GeV, Bχ² probability > 5%, for both strategies |
| Strategy | `feature`: signal MC against the DATA sidebands. Second plan, run only with `--strategy cwola`: CWoLa, the DATA of the signal window against the DATA sidebands, no MC |
| Background | DATA 25-75 MeV off the peak, both sides; the same sidebands give the Punzi background |
| Methods | `xgb` (gradient-boosted trees) and `nn` (neural network). `qsvm` (quantum kernel classifier) is kept and runs only with `--method qsvm` |
| Input sets | `set0`, `set0plus`, `set1extra`; no displacement, so that the prompt and nonprompt signal are kept alike |
| Loss | weighted binary cross entropy (BCE), signal class weight = 2 × background, the same for every method and strategy |
| Tuning | Optuna, minimizing the same BCE on the validation fold: 150 trials for xgb, 100 for nn and qsvm |
| Final training | 5 fold models (fold = `EvtNo % 5`); each candidate is scored by the model that never saw it |

The Punzi figure of merit only chooses the cut. The overtraining test, the sculpting ratio R_gap and the CWoLa mass enrichment
are recorded and flagged for every trial and model; they reject nothing.

## Files

```text
settings.py
scripts/make_skims.py              the candidates of every case, read by the trainings
scripts/study.py                   condor jobs, state and summaries of both strategies
methods/ML_common/ml_samples.py    cases, skims, class weights
                  ml_fom.py        BCE, Punzi, overtraining, sculpting, the metrics of a training
                  ml_scan.py       the Optuna scan of every method
                  ml_train.py      the fold models of every method, their scores and metrics
                  ml_plots.py      the figures of the scans, trainings and checks
                  ml_model_plots.py   model.pdf: the optimal classifier drawn
                  ml_apply.py      scores added to the flat files
                  run_batch.sh     the environment of every job
methods/ML_xgboost/XGB_model.py, ML_pytorch/NN_model.py, ML_qml/QSVM_model.py
                                   search space, training, saving and structure of each method
methods/ML_qml/qml_check.py        the circuit simulation against Qiskit's
methods/ML_cwola/CWoLa.py          CWoLa: scan, training, DATA-only cut and excess
merged_flat/ntmix/                 merge_ntmix.py and the merged flat files
feature_study/, cwola/             the outputs, <tree>/<case>/<method>/<set>/{scan,refit}
```

## Running

In the LCG view, from `scripts/`:

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt/setup.sh
python3 make_skims.py                                   # every case, or the cases named
./study.py advance                   # writes the submit files of the next pass, submits nothing
./study.py run --submit              # in tmux: scans, then trainings, then summaries
./study.py status
```

`--case`, `--method` and `--set` narrow every command; `--strategy cwola` runs them for CWoLa. A scan job stops after `SCAN_HOURS` and the next pass continues it. When
`settings.py` changes after a candidate started, `study.py` reports it and leaves it alone: move the old study away to start again.

One candidate by hand, with a few trials:

```bash
cd ../methods/ML_common
./run_batch.sh ml_scan.py --case ntmix/<case> --method xgb --features BtrkLeadPt,BtrkSubPt,BtrkMaxdR --out <scan> --trials 3 --max-candidates 20000
./run_batch.sh ml_train.py --case ntmix/<case> --method xgb --scan <scan> --out <refit> --max-candidates 20000
```

Scores for `optimalCUT_X_punzi.C`:

```bash
./run_batch.sh ml_apply.py --case ntmix/<case> --training <.../set0plus/refit> --tag xgb_set0plus
```

## Outputs of a candidate

- `scan/`: `journal.log` and `summary.json` (every trial), `scan_history.pdf` (the BCE of the trials, their other numbers, and the
  BCE against every hyperparameter).
- `refit/`:
  - `model.pdf`: the optimal classifier. The hyperparameters inside their scanned ranges; nn: the network, the
    functions its embedding learned of every input, the weight matrix of every layer and the weight distributions; xgb: three trees, leaves, depth, gain and split thresholds; qsvm: the circuit, the
    kernel between candidates and its spectrum, and the readout weights; all: the response to every input.
  - `model_card.json`, `model_card.txt`: inputs, hyperparameters, structure, steps kept.
  - `training_history.pdf`, `feature_importance.pdf`, `roc_curve.pdf`, `score_distributions.pdf`, `confusion_matrix.pdf`.
  - `mass_punzi_cut.pdf` and `mass_punzi_cut_1percent_cut.pdf`: the DATA around the target at the working point and at the cuts
    around it. `punzi.pdf`, `sculpting.pdf`, `score_vs_mass.pdf`, `pt_dependence.pdf`.
  - CWoLa also `data_excess.pdf`.
  - `scores.root`, `metrics.json`: the scores and every number.
- `summary.pdf` in the folder of the case: every method and set side by side, and the hyperparameters found.

## The models

The scan chooses the architecture together with the training parameters.

- **nn**: the standardized inputs, then (optional) a piecewise-linear embedding, which turns every input into several learned
  functions of it with knots at its quantiles, then 1-6 hidden layers of 16-256 nodes, with or without residual connections, with
  batch, layer or no normalization, four activations and dropout. AdamW, learning rate halved on a plateau.
- **xgb**: trees grown level by level (`max_depth`) or by the largest gain first (`max_leaves`), with row sampling, column
  sampling per tree and per node, and the L1, L2, gamma and minimum child weight penalties.

## The quantum kernel classifier

One qubit per input, at the angle bandwidth · π · Φ(z) (z the standardized input, Φ the normal CDF). The scan chooses the feature
map, its repetitions and entanglement, the bandwidth, the kernel (fidelity, in its exact primal form, or projected) and whether the
kernel is trained. With the BCE it is, strictly, a quantum-kernel logistic regression: a support vector machine is the same model
with the hinge loss. The circuits are simulated exactly on statevectors; the cost grows with the number of inputs, so this method
trains on at most 200k signal and 200k background candidates (`MAX_SIGNAL`, `MAX_BACKGROUND`, `CWOLA_MAX_USED`).

Qiskit is in a venv over the LCG view, which `run_batch.sh` adds:

```bash
python3 -m venv --system-site-packages /eos/user/h/hmarques/venvs/qml_lcg109
source /eos/user/h/hmarques/venvs/qml_lcg109/bin/activate
pip install "qiskit>=2.1,<3" "qiskit-machine-learning==0.9.1"
pip install --ignore-installed --no-deps "stevedore>=5.4"      # the one of the view fails with Python 3.13
```

After an update of Qiskit: `../ML_common/run_batch.sh qml_check.py`, from `methods/ML_qml/`.
