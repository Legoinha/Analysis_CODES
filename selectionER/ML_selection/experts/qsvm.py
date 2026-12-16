"""Expert QSVM: Qiskit's QSVC (qiskit-machine-learning) on the fidelity kernel |<psi(x)|psi(x')>|^2 of a Qiskit
feature map, one qubit per input: z_feature_map or zz_feature_map (Nature 567 (2019) 209), with reps, entanglement
and the bandwidth alpha (Phys. Rev. A 106 (2022) 042407) tuned together with C. The inputs are quantile-transformed to
[0, 1] on the training rows and enter as angles pi * u.
The kernel costs N^2, so the SVC trains on settings.QSVM_TRAIN_N rows of the training folds (half per class, their
training weights as sample weights with label 1 rescaled to weigh settings.EXPERT_SIGNAL_WEIGHT times label 0, as in
every loss), the same N in the tuning and in the final training. Every other candidate is
scored from the support vectors, decision(x) = sum_i a_i |<psi(x)|psi(sv_i)>|^2 + b, with the statevectors from Qiskit
Aer in batches (recorded check: equal to QSVC.decision_function). Probability: Platt scaling, a logistic regression of
the decision on QSVM_PLATT_N validation rows. The history holds the diagnostics of the training kernel."""
import os
import time

import numpy as np
from qiskit import transpile
from qiskit.circuit.library import z_feature_map, zz_feature_map
from qiskit_aer import AerSimulator
from qiskit_machine_learning.algorithms import QSVC
from qiskit_machine_learning.kernels import FidelityStatevectorKernel
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import QuantileTransformer

from experts.common import settings

SIMULATOR = AerSimulator(method="statevector", max_parallel_threads=int(os.environ["OMP_NUM_THREADS"]))
DIAGNOSTICS_N = 2000


def space(trial):
    return {"feature_map": trial.suggest_categorical("feature_map", ["z", "zz"]), "reps": trial.suggest_int("reps", 1, 3),
            "entanglement": trial.suggest_categorical("entanglement", ["linear", "circular", "full"]),
            "alpha": trial.suggest_float("alpha", 0.05, 2.0, log=True), "C": trial.suggest_float("C", 0.01, 100.0, log=True)}


def feature_map(p, qubits):
    if p["feature_map"] == "z":
        return z_feature_map(qubits, reps=p["reps"], alpha=p["alpha"])
    return zz_feature_map(qubits, reps=p["reps"], entanglement=p["entanglement"], alpha=p["alpha"])


def states(fmap, angles, chunk=10000):
    """The statevector of the feature map at each row of angles, from Aer (one parameter bind per row)."""
    circuit = fmap.copy()
    circuit.save_statevector()
    circuit = transpile(circuit, SIMULATOR)
    out = np.empty((len(angles), 2 ** fmap.num_qubits), np.complex128)
    for start in range(0, len(angles), chunk):
        a = angles[start:start + chunk]
        result = SIMULATOR.run(circuit, parameter_binds=[dict(zip(fmap.parameters, a.T))]).result()
        out[start:start + len(a)] = [np.asarray(result.data(j)["statevector"]) for j in range(len(a))]
    return out


def decision(model, x, chunk=5000):
    fmap = feature_map(model["params"], x.shape[1])
    out = np.empty(len(x))
    for start in range(0, len(x), chunk):
        s = states(fmap, np.pi * model["scaler"].transform(x[start:start + chunk]))
        out[start:start + len(s)] = (np.abs(s.conj() @ model["sv"].T) ** 2) @ model["coef"] + model["intercept"]
    return out


def diagnostics(s, y, w, qsvc, c):
    """The training kernel on DIAGNOSTICS_N rows (half per class; all of them when fewer): off-diagonal values per pair
    type (signal-signal, background-background, signal-background), kernel-target alignment, eigenvalue spectrum and
    effective dimension; the support vectors per class and the fraction at the bound C x sample weight."""
    half, n = len(y) // 2, min(DIAGNOSTICS_N, len(y)) // 2
    sub = np.r_[0:n, half:half + n]
    k = np.abs(s[sub].conj() @ s[sub].T) ** 2
    t = np.where(y[sub] == 1, 1.0, -1.0)
    off = ~np.eye(len(sub), dtype=bool)
    eigenvalues = np.linalg.eigvalsh(k)[::-1]
    out = {f"kernel_{name}": {"mean": float(k[m & off].mean()), "std": float(k[m & off].std()), "histogram": np.histogram(k[m & off], 50, (0, 1))[0].tolist()}
           for name, m in (("SS", np.outer(t > 0, t > 0)), ("BB", np.outer(t < 0, t < 0)), ("SB", np.outer(t > 0, t < 0)))}
    alpha, bound = np.abs(qsvc.dual_coef_[0]), c * (w / w.mean())[qsvc.support_]
    return {**out, "alignment": float(t @ k @ t / (len(t) * np.linalg.norm(k))), "eigenvalues": (eigenvalues / eigenvalues.sum()).tolist(),
            "effective_dimension": float(eigenvalues.sum() ** 2 / (eigenvalues ** 2).sum()),
            "support_signal": int(np.sum(y[qsvc.support_] == 1)), "support_background": int(np.sum(y[qsvc.support_] == 0)),
            "support_at_bound": float(np.mean(alpha >= 0.999 * bound))}


def fit(params, train, valid, seed, trial=None):
    rng = np.random.default_rng(seed)
    scaler = QuantileTransformer(n_quantiles=1000, subsample=1000000, random_state=seed).fit(train["x"])
    pick = np.concatenate([rng.choice(np.flatnonzero(train["y"] == label), settings.QSVM_TRAIN_N // 2, replace=False) for label in (1, 0)])
    x, y, w = np.pi * scaler.transform(train["x"][pick]), train["y"][pick], train["w"][pick]
    # Equal counts per class: label 1 rescaled back to EXPERT_SIGNAL_WEIGHT times label 0, as in the other experts' losses.
    w = np.where(y == 1, w * settings.EXPERT_SIGNAL_WEIGHT * w[y == 0].sum() / w[y == 1].sum(), w)
    fmap = feature_map(params, x.shape[1])
    start = time.time()
    qsvc = QSVC(quantum_kernel=FidelityStatevectorKernel(feature_map=fmap), C=params["C"]).fit(x, y, sample_weight=w / w.mean())
    seconds = time.time() - start
    s = states(fmap, x)
    model = {"params": params, "scaler": scaler, "sv": s[qsvc.support_], "coef": qsvc.dual_coef_[0], "intercept": float(qsvc.intercept_[0])}
    d_train = (np.abs(s.conj() @ model["sv"].T) ** 2) @ model["coef"] + model["intercept"]
    platt = rng.choice(len(valid["y"]), min(settings.QSVM_PLATT_N, len(valid["y"])), replace=False)
    d_valid = decision(model, valid["x"][platt])
    # Fitted on the standardized decision: a decision that barely varies would otherwise act as a second intercept.
    mean, std = d_valid.mean(), d_valid.std()
    logistic = LogisticRegression().fit(((d_valid - mean) / std)[:, None], valid["y"][platt], sample_weight=valid["w"][platt])
    slope = float(logistic.coef_[0, 0] / std)
    model["platt"] = (slope, float(logistic.intercept_[0] - slope * mean))
    edges = np.linspace(min(d_train.min(), d_valid.min()), max(d_train.max(), d_valid.max()), 51)
    histograms = {f"{part}_{label}": np.histogram(d[yy == value], edges, weights=ww[yy == value] / ww[yy == value].sum())[0].tolist()
                  for part, d, yy, ww in (("train", d_train, y, w), ("valid", d_valid, valid["y"][platt], valid["w"][platt]))
                  for label, value in (("signal", 1), ("background", 0))}
    return model, {"size": len(qsvc.support_), "seconds_fit": seconds, "platt": model["platt"], "diagnostics": diagnostics(s, y, w, qsvc, params["C"]),
                   "check_qsvc_vs_aer": float(np.abs(qsvc.decision_function(x[:200]) - d_train[:200]).max()),
                   "decision": {"edges": edges.tolist(), **histograms}}


def predict(model, x):
    a, b = model["platt"]
    return 1 / (1 + np.exp(-(a * decision(model, x) + b)))
