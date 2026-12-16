# Kernel SVMs and quantum classifiers (ML_qml)

Three more classifiers for the feature study and CWoLa, next to `xgb` and `nn`:

| Method | Model | Loss | Parameters (5 inputs) |
|---|---|---|---|
| `svm` | SVM with the Gaussian (RBF) kernel: random Fourier features + linear layer | weighted squared hinge | `rff_features` + 1 |
| `qsvm` | SVM with the quantum fidelity kernel of a Qiskit feature map (the `QSVC` of the Qiskit tutorials) | weighted squared hinge | 4^n + 1 = 1025 |
| `vqc` | variational quantum classifier: feature map, trainable ansatz, logit `s <O> + b` | weighted BCE | ~10-60 |

`svm` is the classical control of `qsvm`: the same loss, penalty, training and inputs, only the kernel differs.
`qsvm` with `feature_map z` (no entanglement: a product of one-qubit kernels) is the control of `zz` (do the
pair interactions help?). Each is a network of the NN trainer (`../ML_pytorch/NN_train.py`, `params["architecture"]`),
so it has the NN's folds (`settings.K_FOLDS`, model k tested on fold k, validated on k + 1), inputs, sample
weights (pThat-weighted signal MC and sideband DATA at equal class sums; CWoLa: SR and sideband DATA), training
loop (AdamW, the learning rate halved on a plateau, the epoch of lowest validation loss kept), scores file,
plots, permutation importance and scoring (`NN_apply.py`). Everything downstream of `scores.root`
(`ml_fom.study_metrics`, Punzi working point, sculpting, overtraining test, CWoLa scan and fit Z, `macro_metrics.py`)
is unchanged.

## Files

| File | Role |
|---|---|
| `qml_architectures.py` | The networks (`network`), the Qiskit circuits, the batched statevector simulation, the Optuna search space (`suggest_params`) |
| `qml_check.py` | Checks the simulation against Qiskit and times it |
| `run_qml_batch.sh` | The LCG view of the NN with Qiskit from the venv below |

## Models

Inputs: the standardized inputs z of the NN (log1p of `settings.LOG_FEATURES`, then mean 0 and width 1 on the
training folds). The quantum ones take one qubit per input with the angle `x = bandwidth · π · Φ(z)` (Φ the
standard normal CDF: bounded, monotonic, about the quantile of the input).

- **svm**: `f(z) = w · φ(z) + b`, φ the `rff_features` random Fourier features of the kernel
  `exp(-gamma |z - z'|² / (2n))` (gamma 1 = the median heuristic of standardized inputs), drawn once per model
  and stored with it. The primal of the L2-SVM: the RBF `SVC` needs the kernel matrix of every pair of the
  ~150k training candidates of a fold (~90 GB), the primal does not.
- **qsvm**: a quantum kernel of `pauli_feature_map` (`feature_map`: the Pauli strings of `FEATURE_MAPS`, z = Z
  rotations, zz = also the ZZ terms of the qubit pairs of `entanglement` (the `ZZFeatureMap`), zzz, y, yy, xyz,
  heisenberg; `fm_reps` repetitions; `entanglement` linear, circular, full), with `kernel`:
  - `fidelity`: `k(x, x') = |<ψ(x)|ψ(x')>|² = Tr[ρ(x) ρ(x')]`. Its functions are exactly
    `f(x) = <ψ(x)|W|ψ(x)> + b` with W Hermitian (2^n × 2^n), of RKHS norm `|W|_F`: the primal of `QSVC` with no
    approximation, every candidate of the fold at once.
  - `projected` (Huang et al., Nat. Commun. 12, 2631): `exp(-γ Σ_q |ρ_q(x) - ρ_q(x')|²_F)` of the one-qubit
    reduced states, i.e. an RBF kernel on the 3n Bloch-vector components (`BlochVectors`), as for `svm` with
    `rff_features` random Fourier features and `gamma`. It does not shrink to the identity as the fidelity kernel
    does with many qubits or a large bandwidth.

  and `kernel_training` (quantum kernel alignment, the kernel trained with the SVM on the same loss): `none`;
  `scales`, one trainable width per input (the angle `x · e^{s_i}`); `rotations`, a trainable `efficient_su2`
  layer between the repetitions of the feature map.
- **vqc**: the feature map, then the ansatz (`real_amplitudes` or `efficient_su2`, `ansatz_reps`), `layers`
  times with their own angles (data re-uploading when `layers > 1`), and the logit `s <O> + b` with `s`, `b`
  trained: O the parity `Z...Z` (the binary readout of Qiskit's `VQC` and the default of `EstimatorQNN`) or `Z`
  on qubit 0 (`observable z0`). `layers 1` is the `VQC` of the Qiskit tutorials.

The circuits are Qiskit's (`qiskit.circuit.library`), transpiled to `u` and `cx` and simulated exactly on
statevectors in torch, a batch of candidates at a time, the gradients of the ansatz angles by autograd
(Qiskit's primitives simulate one circuit per candidate, with 2 more per trainable angle for parameter-shift
gradients). 5 qubits: 100k candidates in ~1 s. Circuits with trainable angles (vqc, kernel training) are
checkpointed every `CHECKPOINT_GATES` gates. Memory: `run_qml_batch.sh` fixes the glibc mmap threshold
(`MALLOC_MMAP_THRESHOLD_`): with the dynamic one the 1 MB statevector of every gate came from a heap fragmented
by the small autograd nodes and was never returned, 5.5 GB instead of 0.6 GB for the largest VQC at batch 1024
and > 80 GB at 16384 (2026-12-07); now 2.6 GB at 16384 (zzz, full, 4 reps, 4 layers, 7 qubits, 4328 gates).

## Loss, training metric, figure of merit

- **Training loss**: `qsvm`, `svm`: the weighted squared hinge
  `Σ w · max(0, 1 - t f)² / Σ w`, `t = ±1`, the loss of the L2-SVM (sklearn `LinearSVC`), with the L2 penalty as the
  weight decay (`weight_decay`; AdamW's, decoupled: the regularization of the SVM approximately). Not the hinge:
  its minimizer is `sign(2η - 1)` (η the posterior), only the side of the boundary, no ranking. The squared
  hinge's is `2η - 1`, monotonic in the likelihood ratio, which the tail of the Punzi cut needs and CWoLa needs
  (there η is 1/2 + ~1% everywhere). `vqc`: the weighted BCE of the NN.
- **Training metric**: the same loss on the validation fold: the epoch kept, the learning-rate steps
  (`monitor loss`).
- **Calibration**: with the squared hinge the logits are calibrated after the training, `sigmoid(a f + b)`
  fitted to the weighted BCE of the validation fold and folded into the last layer (NN_train, every loss but
  bce): the ranking unchanged, the 5 fold models on one scale (one cut for all of them), scores in [0, 1] for
  the Punzi grid.
- **Figure of merit**: the Punzi FOM, after the classification, as for every method.

## Hyperparameters

Scan (`suggest_params`, `NN_optuna.py --architecture`): `learning_rate` 1e-3 – 1e-1, `weight_decay` 1e-6 – 1e-1,
`batch_size` 2048 – 16384, and

```text
svm    rff_features 1024, 2048, 4096; gamma 0.05 - 20 (log)
qsvm   feature_map z, zz, zzz, y, yy, xyz, heisenberg; fm_reps 1 - 4; entanglement linear, circular, full;
       bandwidth 0.01 - 1 (log); kernel fidelity, projected (+ rff_features, gamma); kernel_training none,
       scales, rotations
vqc    feature map as qsvm, and layers 1 - 4; ansatz real_amplitudes, efficient_su2; ansatz_reps 1 - 3;
       observable parity, z0
```

A large bandwidth makes the states of any two candidates nearly orthogonal (the kernel matrix → identity):
the model memorizes, which the AUC-gap test of every trial catches. The off-diagonal spread of the kernel
is the diagnostic (Shaydulin and Wild, PRA 106, 042407).

CWoLa trains `settings.FIXED_QML`, chosen on model 0 of PbPb25 ψ(2S), set0 (2026-12-07, validation AUC / Punzi FOM):

```text
xgb   0.797 / 0.00194    nn    0.814 / 0.00196    svm (gamma 1, 2048 features)   0.805 / 0.00190
qsvm  zz, 2 reps: bandwidth 0.1  0.798 / 0.00193, 0.25  0.795 / 0.00189, 0.5  0.757 / 0.00161, 1  0.687 / 0.00133;
      z, 2 reps, bandwidth 1  0.672 / 0.00151
vqc   zz, 3 layers of real_amplitudes (1 rep), bandwidth 0.25  0.780 / 0.00181; 0.5  0.751 / 0.00156;
      2 layers (2 reps), bandwidth 1  0.672 / 0.00129
```

## Environment

Qiskit is not in the LCG view. A venv on EOS (the eossubmit schedds need every job path in /eos) over the view,
once:

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt/setup.sh
python3 -m venv --system-site-packages /eos/user/h/hmarques/venvs/qml_lcg109
source /eos/user/h/hmarques/venvs/qml_lcg109/bin/activate
export PIP_CACHE_DIR=/tmp/$USER/pipcache
pip install "qiskit>=2.1,<3" "qiskit-machine-learning==0.9.1"
pip install --ignore-installed --no-deps "stevedore>=5.4"
```

Installed 2026-12-07: qiskit 2.6.3, qiskit-machine-learning 0.9.1, rustworkx 0.18.1, stevedore 5.10.0; numpy,
scipy, scikit-learn and torch are the view's. The view's stevedore (3.3) fails with Python 3.13 in the Qiskit
transpiler: `run_qml_batch.sh` puts the venv ahead of the view on `PYTHONPATH`.

## Check

```bash
./run_qml_batch.sh qml_check.py
```

Statevectors, fidelity kernel (`FidelityStatevectorKernel`), qsvm readout and the vqc expectation with its
parameter-shift gradients (`EstimatorQNN`) for 3 and 5 qubits, every feature map and entanglement, the Bloch
vectors of the projected kernel and the trainable-rotation circuit: all 90 checks agree to ~1e-14, and the largest
VQC trains a batch of 16384 in 2.6 GB (2026-12-07). Run it again after any Qiskit update.

## Use

The methods are `settings.QML_METHODS`, in `ML_METHODS["ntmix"]` and `CWOLA_METHODS`:

- **Feature study**: `feature_study.py` runs them as every method (`--method svm|qsvm|vqc`): the scan is
  `NN_optuna.py --architecture <method>` (50 trials, `suggest_params`, the validation Punzi FOM), the refit
  `NN_train.py --params-json` (the summary carries the architecture), each job with `run_qml_batch.sh` and
  `qml_architectures.py` (the `modules` of its `METHODS` entry). A local candidate (`feature_study.py candidate`
  without `--condor`) runs with the Python of the command: start it with `run_qml_batch.sh`.
- **CWoLa**: `CWoLa.py --methods svm qsvm vqc` trains `settings.FIXED_QML` (`FIXED_NN_EPOCHS` epochs, the epoch of
  lowest validation loss). Its Condor jobs need `executable = .../methods/ML_qml/run_qml_batch.sh` and
  `.../methods/ML_qml/qml_architectures.py` in `transfer_input_files`.
- **By hand**: `./run_qml_batch.sh ../ML_pytorch/NN_optuna.py --case <case> --fom punzi --architecture qsvm ...`,
  then `./run_qml_batch.sh ../ML_pytorch/NN_train.py --case <case> --fom punzi --params-json <summary>`.

Scoring of the flat files: `./run_qml_batch.sh ../ML_pytorch/NN_apply.py --case <case> --fom punzi --output-dir <refit>`
(from `ML_pytorch/`, Qiskit needed), files named `flat_<tree>_<year>_<architecture>_<fom>_scored_<KIND>.root`.
Not yet: `train_best_ML.sh` knows only `nn` and `xgb`.
