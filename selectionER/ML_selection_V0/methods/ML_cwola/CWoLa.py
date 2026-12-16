"""CWoLa (Classification Without Labels) selection on DATA alone: the X(3872) (ntmix) and the B mesons (ntKp, ntphi,
ntKstar).

The settings of a tree are settings.CWOLA[tree] (CFG below). For each DATA set (data), Bpt range (pt_ranges, with the
pre_cut of the data set), target (targets) and input set (sets, each input as it is or mass-decorrelated,
ml_samples.decorrelation_map with the decorrelation of the tree), with each method of CWOLA_METHODS: a classifier of the
DATA of the signal region (SR, |Bmass - target| < sr_half_width of the target) against the DATA of its training
sidebands (targets), K_FOLDS models (model k
tested on fold k = EvtNo % K_FOLDS, validated on fold k + 1, trained on the others). No MC enters the training nor its
tuning (2026-12-07, user: CWoLa MC-agnostic, the MC a spectator after the training). The models are those of the feature
study: XGB_train.train_model, NN_train.train_network, the training loss the weighted BCE, the training metric (the early
stopping of XGBoost, the epoch the NN keeps) the same BCE on the validation fold; the networks of ML_qml
(settings.QML_METHODS: svm, qsvm, vqc) as the NN (the SVMs with the squared hinge loss), Qiskit from
ML_qml/run_qml_batch.sh. Their hyperparameters: an Optuna scan of the search space of the feature study on the DATA alone
(tune: the SR-over-sideband enrichment of the validation fold, the trials whose inner sidebands are enriched over the
outer ones, a score that learned the mass, rejected).

At most CWOLA_MAX_USED SR and sideband candidates train (a random subset). The selection is then measured as every XGB
and NN training is, with the MC of the target as the signal (mc, scored by the fold models, evaluation only) and the DATA
sidebands as the background: the scores file of ml_fom.write_scores (train, validation and test splits of signal MC and
sideband DATA, every DATA candidate of mass_range by the model of its fold, the spectator MC), ml_fom.study_metrics and
the plots of ml_plots and of ML_xgboost/XGB_train.py or ML_pytorch/NN_train.py. The cut (the working point, since
2026-12-07 from the DATA alone): the cross-fitted Z scan (cross_fit) on CWOLA_SCAN_POINTS cuts keeping 100% down to
CWOLA_SCAN_MIN_EFFICIENCY of the sideband DATA: for each fold, the cut where Z = (N - B) / sqrt(B) of the other folds (B
of the Punzi sidebands times the SR / sideband ratio before the cut, z_scan) is maximal, applied to that fold, N and B summed over the folds; its counting Z
calibrated by CWOLA_TOYS background-only toys (null_toys), as the maximum of the scan (a diagnostic). Its significance
(excess): the SR DATA N against the background B +- sigma_B of a fit of the passing DATA with the SR masked
(background_fit), Z of the profile likelihood (significance); also at the fixed fractions CWOLA_SB_EFFICIENCIES of
arXiv:1902.02634. The signal MC is a reference only (its Punzi curve, its efficiency at the cut). The plots, the metrics
of the feature study and the other peak take one cut for all folds, the median of the fold fractions of the sideband
DATA. In the CWoLa outputs:
  tuning.json, tuning.pdf   the Optuna scan (tune): every trial with its parameters, objective, mass enrichment, state
  training_history.pdf      the SR-vs-sideband AUC per boosting round (epoch, with the BCE, the training metric and dCor^2
                            of the NN in training_report.root) of every fold model
  score_distributions.pdf   the scores on the fraction of the sideband DATA they keep: SR and sideband DATA (train and
                            test: the overtraining), the signal MC and the prompt MC of the other peak, each over the
                            sideband DATA (score_distributions)
  punzi.pdf                 along the scan: the counting Z of the DATA with its maximum (diagnostic) and the fold cuts of
                            the working point, the Punzi FOM of the signal MC (reference), and the efficiencies (plot_scan)
  roc_curve.pdf, confusion_matrix.pdf, pt_dependence.pdf, training_report.root
                            signal MC against the sideband DATA, as for XGB and NN
  sculpting.pdf, mass_punzi_cut(_1percent_cut).pdf   DATA at the working point (the median fold cut; mass_plots)
  mass_<other>_cut(_1percent_cut).pdf   the cut keeping the same fraction of the sideband DATA for the other peak
                            (CWOLA_CROSS_TARGETS), on the score or on 1 - score, the side of its prompt MC
  metrics.json              ml_fom.study_metrics at the working point, and "cwola": the SR-vs-sideband AUC and training
                            metric of every fold model, the working point (its fold cuts, N, B and Z of the fit and of the
                            Punzi sidebands, the signal MC efficiency, the toy p-values), the excess at CWOLA_SB_EFFICIENCIES,
                            the maximum of the scan, the Punzi maximum (reference), the other peak (cross_target), the scan
  data_excess.pdf           page 1 the DATA mass spectrum with no cut, at the working point and at CWOLA_SB_EFFICIENCIES,
                            each over its fraction of the sideband DATA (top), and its efficiency over the sideband one per
                            mass bin (bottom: flat at 1 = no mass dependence, a narrow peak at the target = the resonance
                            enriched, a broad hump around the SR = the mass learned); page 2 Z and the SR efficiency along
                            the scan; page 3 the counting Z of the working point and of the scan maximum against those
                            of the background-only toys
  decorrelation.npz         the decorrelation map of the inputs (settings.DECORRELATION_FILE), for the scoring
The null target has no resonance: its selection must not make a peak (sculpting, data excess Z ~0); the maximum Z of
its scan is what the maximum of a curve without signal picks up.

Outputs in ML_selection/cwola/<tree>/<year>_pt<low>to<high>/<method>/<target>/<set>/. The summaries, made again as
each job ends (--summary: only them, from the existing outputs): summary.json and summary.pdf of every set of a method
and target in <method>/<target>/ (summarize), and summary_<target>.pdf of every method and set in the case folder (overview).

    python3 CWoLa.py [--tree ntmix] [--years <data sets>] [--pt-low <pT from>] [--methods xgb nn] [--sets <sets>]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import uproot
import xgboost as xgb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import norm
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ML_common"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ML_xgboost"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ML_pytorch"))
import ml_fom
import ml_plots
import ml_samples
import NN_optuna
import NN_train
import optuna
import XGB_optuna
import XGB_train
from ml_samples import settings


OUTPUT = f"{ml_samples.ML_SELECTION}/cwola"
CFG = None   # settings.CWOLA of the tree (main)
XGB_train.OUTPUT_MODEL = "xgb_cwola_fold{}.json"
NN_train.OUTPUT_MODEL = "nn_cwola_fold{}.pt"
XGB_train.HISTORY_RANGE = NN_train.HISTORY_RANGE = (0.3, 0.75)   # the SR-vs-sideband AUC stays near 0.5
METHODS = {"xgb": XGB_train, "nn": NN_train, **{method: NN_train for method in settings.QML_METHODS}}


def case(tree, year, low, high, target_name, set_name):
    """The case dict of ml_samples.case for one training: the mass regions of the tree (settings.MASS) around the
    target, with the SR as the Punzi window, the training sidebands of the target as the Punzi sidebands (since
    2026-12-07), the sculpting line outside them with R_gap from twice the SR half width (the X(3872) MC holds ~2% of its
    peak beyond 20 MeV), and the inputs of the target with their flat files ("skim": the flat file)."""
    peak, sculpting_range, inputs, training_sidebands = CFG["targets"][target_name]
    near, far = sorted(abs(edge - peak) for edge in training_sidebands[0])
    half = CFG["sr_half_width"][peak]
    files = {"DATA": CFG["data"][year], **CFG["mc"][year]}
    c = {**settings.MASS[tree], "peak": peak, "punzi_half_width": half, "punzi_sideband_start": near, "punzi_sideband_width": far - near,
         "training_sidebands": training_sidebands,
         "data_range": CFG["mass_range"], "sculpting_range": sculpting_range, "sculpting_excluded": (peak - near, peak + near),
         "sculpting_gap": 2 * half, "data_thinning": 1, "threshold_step": settings.THRESHOLD_STEP[tree],
         "auc_gap_sigma": settings.AUC_GAP_SIGMA[tree],
         "xgb_max_depth": settings.XGB_MAX_DEPTH[tree], "xgb_min_child_weight": settings.XGB_MIN_CHILD_WEIGHT[tree],
         "name": f"{tree}/{year}", "tree": tree, "year": year, "pt_range": None, "pt_label": "", "pt": (low, high),
         "target": target_name, "set_name": set_name,
         "label": f"CWoLa {year}, {low:g} < pT < {high:g}, {target_name}, {set_name}",
         "pre_cut": f"(Bpt > {low}) && (Bpt < {high}) && {CFG['pre_cut'][year]}",
         "inputs": {key: {"tree": tree, "kind": kind, "label": label, "file": files[kind], "skim": files[kind]}
                    for key, (tree, kind, label) in inputs.items()}}
    c["spectators"] = [key for key in c["inputs"] if key not in ("data", "signal")]
    c["training_sideband_cut"] = " || ".join(f"((Bmass > {lo:.5f}) && (Bmass < {hi:.5f}))" for lo, hi in c["training_sidebands"])
    return c


def z_scan(bmass, score, sb_score, c, efficiencies):
    """The DATA excess in the SR of case c at the scores keeping each of efficiencies of sb_score (the sideband DATA;
    1: no cut): the threshold, the SR count N, the background B with its error, S = N - B and Z = S / sqrt(B) (NaN where
    B = 0), as arrays. B: the Punzi-sideband DATA passing the cut times r, the SR over Punzi-sideband DATA before the cut
    (2026-12-08: not their widths, the flat interpolation that a curved background biases toward the loose cuts, the
    X(3872) working points at 80-99% of the sidebands with counting Z 3-12 against 1-3 of the fit). The CWoLa null (a
    background score independent of the mass) makes it unbiased whatever the background shape; with a signal S in the
    SR, S (e_S - e) at a cut keeping e of the background (the enrichment of tune): 0 with no cut."""
    efficiencies = np.asarray(efficiencies, np.float64)
    thresholds = np.where(efficiencies >= 1.0, score.min(), np.quantile(sb_score, 1.0 - np.minimum(efficiencies, 1.0)))
    offset = bmass - c["peak"]
    start, width, sides = c["punzi_sideband_start"], c["punzi_sideband_width"], c["punzi_sides"]
    in_sidebands = np.any([(side * offset > start) & (side * offset < start + width) for side in sides], axis=0)
    in_sr = np.abs(offset) < c["punzi_half_width"]
    scale = in_sr.sum() / in_sidebands.sum()
    n, sideband = (np.asarray(len(values) - np.searchsorted(values, thresholds, side="left"), np.float64)
                   for values in (np.sort(score[in_sr]), np.sort(score[in_sidebands])))
    background = scale * sideband
    return {"sb_efficiency": efficiencies, "threshold": thresholds, "sr_entries": n, "background": background,
            "background_error": scale * np.sqrt(sideband), "excess": n - background,
            "significance": np.divide(n - background, np.sqrt(background), out=np.full_like(background, np.nan),
                                      where=background > 0)}


def background_fit(bmass, c):
    """The background in the SR of case c from the DATA mass spectrum bmass (the candidates passing a cut) over the
    sculpting range of the target with the SR masked: a binned Poisson likelihood fit (Newton, the Fisher information as
    the Hessian) of exp(polynomial of degree CWOLA_FIT_DEGREE in (m - target) / 0.1 GeV), in bins of CFG["bin"] from the
    SR edges outward, integrated over the SR. Returns B, its error from the covariance of the fit (the inverse Fisher
    information) and the Poisson deviance over the degrees of freedom; NaN with no candidate in the range."""
    peak, half, width = c["peak"], c["punzi_half_width"], CFG["bin"]
    low, high = c["sculpting_range"]
    edges = (np.sort(peak - half - width * np.arange(int((peak - half - low) / width) + 1)),
             peak + half + width * np.arange(int((high - peak - half) / width) + 1))
    counts = np.concatenate([np.histogram(bmass, e)[0] for e in edges]).astype(np.float64)
    # No candidate in the fit range (a tight cut of the other peak): no background measured.
    if counts.sum() == 0:
        return np.nan, np.nan, np.nan
    design = np.vander((np.concatenate([0.5 * (e[1:] + e[:-1]) for e in edges]) - peak) / 0.1, settings.CWOLA_FIT_DEGREE + 1, increasing=True)
    beta = np.zeros(design.shape[1])
    beta[0] = np.log(counts.mean() / width)
    for _ in range(50):
        mu = width * np.exp(design @ beta)
        beta += np.linalg.solve(design.T @ (mu[:, None] * design), design.T @ (counts - mu))
    mu = width * np.exp(design @ beta)
    covariance = np.linalg.inv(design.T @ (mu[:, None] * design))
    step = 2 * half / 200
    sr = np.vander((peak - half + step * (np.arange(200) + 0.5) - peak) / 0.1, settings.CWOLA_FIT_DEGREE + 1, increasing=True)
    density = np.exp(sr @ beta)
    gradient = step * (sr * density[:, None]).sum(axis=0)
    deviance = 2 * np.sum(counts * np.log(np.where(counts > 0, counts, 1) / mu) - (counts - mu))
    return float(step * density.sum()), float(np.sqrt(gradient @ covariance @ gradient)), float(deviance / (len(counts) - len(beta)))


def significance(n, b, sigma):
    """Z of n observed over a background b +- sigma, signed (negative below b): the profile likelihood ratio of a count
    with an uncertain background (G. Cowan, "Discovery sensitivity for a counting experiment with background
    uncertainty", 2012); sqrt(2 (n ln(n / b) - (n - b))) for sigma -> 0."""
    s2 = sigma ** 2
    z2 = 2 * (n * np.log(n * (b + s2) / (b ** 2 + n * s2)) - b ** 2 / s2 * np.log(1 + s2 * (n - b) / (b * (b + s2))))
    return float(np.sign(n - b) * np.sqrt(z2))


def excess(bmass, score, sb_score, c, efficiency):
    """The DATA excess in the SR of case c at the score keeping `efficiency` of sb_score (1: no cut): z_scan (B of the
    Punzi sidebands) and the background fit of the passing DATA (fit_background, its error, fit_deviance_ndf and
    fit_significance)."""
    point = {key: float(values[0]) for key, values in z_scan(bmass, score, sb_score, c, [efficiency]).items()}
    b, error, deviance = background_fit(bmass[score >= point["threshold"]], c)
    point.update({"fit_background": b, "fit_background_error": error, "fit_deviance_ndf": deviance,
                  "fit_significance": significance(point["sr_entries"], b, error)})
    return point


def enrichment(score, inside, outside, efficiencies):
    """How much more the candidates inside than outside keep the cuts at the fractions `efficiencies` of the outside
    scores: (N_in - r N_out) / sqrt(r N_out), r = N_in / N_out before the cut, its mean over the cuts. 0 when the score
    does not tell the two apart, whatever the mass dependence of the background; with a signal of S inside,
    S (e_S - e) / sqrt((B + S) e) at each cut."""
    s_in, s_out = np.sort(score[inside]), np.sort(score[outside])
    thresholds = np.quantile(s_out, 1.0 - efficiencies)
    n_in, n_out = (len(values) - np.searchsorted(values, thresholds, side="left") for values in (s_in, s_out))
    r = len(s_in) / len(s_out)
    return float(np.mean((n_in - r * n_out) / np.sqrt(r * n_out)))


def tune(c, method, features, x, label, weight, trained, fold, bmass, window_bkg, out):
    """The hyperparameters of method for case c from the DATA alone (2026-12-07, user): CWOLA_OPTUNA_TRIALS Optuna trials
    (at most CWOLA_OPTUNA_HOURS) of the search space of the feature study (XGB_optuna.suggest_params,
    NN_optuna.suggest_params with the BCE and no mass penalty, qml_architectures.suggest_params), each the model 0 of run
    (trained on folds 2 to K_FOLDS - 1, early stopping on fold 1). Objective: the enrichment of the SR over the training
    sidebands in the DATA of fold 1 (enrichment, the cuts keeping CWOLA_OPTUNA_EFFICIENCIES of the sidebands); a trial
    whose inner training sidebands (the half next to the SR) are enriched over the outer ones by more than CWOLA_MASS_GATE
    (the score learned the mass) is pruned. Writes tuning.json and tuning.pdf; returns the best parameters and the
    summary of the scan."""
    offset = np.abs(bmass - c["peak"])
    sb = np.any([(bmass > lo) & (bmass < hi) for lo, hi in c["training_sidebands"]], axis=0)
    middle = c["punzi_sideband_start"] + 0.5 * c["punzi_sideband_width"]
    regions = {"sr": offset < c["punzi_half_width"], "sb": sb, "inner": sb & (offset < middle), "outer": sb & (offset >= middle)}
    validation_fold = fold == 1
    regions = {name: mask[validation_fold] for name, mask in regions.items()}
    efficiencies = np.logspace(*np.log10(settings.CWOLA_OPTUNA_EFFICIENCIES), 20)
    training, validation = trained & (fold > 1), trained & validation_fold
    train_part, validation_part = ({"x": x[m], "y": label[m], "w": weight[m]} for m in (training, validation))
    low, high = c["sculpting_range"]
    penalty = (fold > 1) & (bmass > low) & (bmass < high)
    if method in settings.QML_METHODS:
        import qml_architectures   # here: Qiskit, only for the networks of ML_qml

    def objective(trial):
        if method == "xgb":
            params = XGB_optuna.suggest_params(trial, c)
            model, history, best_iteration, _ = XGB_train.train_model(train_part, validation_part, features, params,
                                                                      settings.FIXED_XGB_ROUNDS, settings.FIXED_XGB_EARLY_STOPPING, verbose_eval=False)
            score = model.predict(xgb.DMatrix(x[validation_fold], feature_names=features))
            loss = history["validation"]["logloss"][best_iteration]
        else:
            if method == "nn":
                # NN_optuna draws a mass penalty: none here (the gate below), as in every CWoLa NN.
                params = {**NN_optuna.suggest_params(trial, "bce"), "disco_lambda": 0.0}
            else:
                params = qml_architectures.suggest_params(trial, method)
            model, history, best_iteration = NN_train.train_network(
                train_part["x"], train_part["y"], train_part["w"], validation_part["x"], validation_part["y"], validation_part["w"],
                (x[penalty], bmass[penalty], np.ones(penalty.sum())), params=params, max_epochs=NN_optuna.DEFAULT_MAX_EPOCHS,
                early_stopping=NN_optuna.DEFAULT_EARLY_STOPPING, feature_names=features, window_bkg=window_bkg,
                verbose_eval=0, seed=NN_train.RANDOM_STATE)
            score = NN_train.predict_scores(model, x[validation_fold])
            loss = history["validation_loss"][best_iteration - 1]
        value = enrichment(score, regions["sr"], regions["sb"], efficiencies)
        mass = enrichment(score, regions["inner"], regions["outer"], efficiencies)
        for name, attr in (("params", params), ("enrichment", value), ("mass_enrichment", mass), ("validation_loss", float(loss)),
                           ("best_iteration", int(best_iteration))):
            trial.set_user_attr(name, attr)
        print(f"    trial {trial.number}: enrichment {value:.3f}, mass enrichment {mass:.3f}, validation loss {loss:.5f}", flush=True)
        if mass > settings.CWOLA_MASS_GATE:
            raise optuna.TrialPruned()
        return value

    optuna.logging.set_verbosity(optuna.logging.WARNING)
    study = optuna.create_study(direction="maximize", sampler=optuna.samplers.TPESampler(seed=NN_train.RANDOM_STATE))
    study.optimize(objective, n_trials=settings.CWOLA_OPTUNA_TRIALS, timeout=3600.0 * settings.CWOLA_OPTUNA_HOURS)
    trials = [{"number": t.number, "state": t.state.name, **t.user_attrs} for t in study.trials]
    best = study.best_trial
    summary = {"objective": "SR-over-sideband enrichment of the DATA of fold 1 (CWoLa.enrichment), mean over the cuts keeping "
                            f"{settings.CWOLA_OPTUNA_EFFICIENCIES[0]:g} to {settings.CWOLA_OPTUNA_EFFICIENCIES[1]:g} of the sidebands",
               "mass_gate": settings.CWOLA_MASS_GATE, "n_trials": len(trials),
               "n_rejected_mass": sum(t["state"] == "PRUNED" for t in trials),
               "best_trial": best.number, "best_value": best.value, "best_mass_enrichment": best.user_attrs["mass_enrichment"],
               "best_params": best.user_attrs["params"]}
    (out / "tuning.json").write_text(json.dumps({**summary, "trials": trials}, indent=1, default=float))
    done = [t for t in trials if "enrichment" in t]
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(8, 6))
    for axis, key, label in ((top, "enrichment", "SR over sidebands (objective)"), (bottom, "mass_enrichment", "inner over outer sidebands")):
        for state, color in (("COMPLETE", "tab:blue"), ("PRUNED", "tab:red")):
            chosen = [t for t in done if t["state"] == state]
            axis.plot([t["number"] for t in chosen], [t[key] for t in chosen], "o", ms=4, color=color,
                      label="passed" if state == "COMPLETE" else "rejected: the mass learned")
        axis.set_ylabel(f"enrichment, {label}", fontsize=9)
        axis.grid(alpha=0.3)
    top.plot(best.number, best.value, "*", ms=14, color="gold", markeredgecolor="black", label="best")
    bottom.axhline(settings.CWOLA_MASS_GATE, color="tab:red", ls="--", lw=1, label="gate")
    top.legend(fontsize=8)
    bottom.legend(fontsize=8)
    bottom.set_xlabel("trial")
    fig.tight_layout()
    ml_plots.label_sample(fig, c["label"])
    fig.savefig(out / "tuning.pdf")
    plt.close(fig)
    return best.user_attrs["params"], summary


def cross_fit(bmass, score, fold, c, grid):
    """The working point (cross-fitted Z scan): for each fold k, the cut keeping the fraction e_k of the grid of its
    training-sideband DATA with e_k the maximum of the counting Z of the other folds (z_scan, B >= CWOLA_MIN_BACKGROUND),
    so that no candidate is counted with a cut chosen on it. Returns the z_scan point of every fold at its cut, the sums
    over the folds (N, B, its error, excess, counting Z) and the mask of the passing candidates."""
    sb = np.any([(bmass > lo) & (bmass < hi) for lo, hi in c["training_sidebands"]], axis=0)
    folds, passing = [], np.zeros(len(bmass), bool)
    for k in np.unique(fold):
        others, mine = fold != k, fold == k
        scan = z_scan(bmass[others], score[others], score[others & sb], c, grid)
        valid = np.flatnonzero(scan["background"] >= settings.CWOLA_MIN_BACKGROUND)
        chosen = grid[valid[np.argmax(scan["significance"][valid])]]
        point = {key: float(values[0]) for key, values in z_scan(bmass[mine], score[mine], score[mine & sb], c, [chosen]).items()}
        passing |= mine & (score >= point["threshold"])
        folds.append(point)
    n, b = sum(p["sr_entries"] for p in folds), sum(p["background"] for p in folds)
    return {"folds": folds, "sr_entries": n, "background": b, "background_error": float(np.sqrt(sum(p["background_error"] ** 2 for p in folds))),
            "excess": n - b, "significance": (n - b) / np.sqrt(b)}, passing


def null_toys(bmass, score, fold, c, grid):
    """CWOLA_TOYS background-only pseudo-datasets: the sideband DATA as it is, the SR DATA of each fold replaced by
    Poisson(N) candidates (N: its SR count, no cut) with scores drawn from its training-sideband DATA (the CWoLa null hypothesis: the background score does not depend on the mass). Returns the counting Z of the
    cross-fitted working point (cross_fit) and the maximum of the scan over all folds (z_scan, B >=
    CWOLA_MIN_BACKGROUND) of every toy: what the procedure and the scan maximum give without a signal."""
    rng = np.random.default_rng(2)
    offset = np.abs(bmass - c["peak"])
    start, width = c["punzi_sideband_start"], c["punzi_sideband_width"]
    sb = np.any([(bmass > lo) & (bmass < hi) for lo, hi in c["training_sidebands"]], axis=0)
    kept = ~(offset < c["punzi_half_width"]) & (sb | ((offset > start) & (offset < start + width)))
    folds = np.unique(fold)
    expected = [z_scan(bmass[fold == k], score[fold == k], score[(fold == k) & sb], c, [1.0])["background"][0] for k in folds]
    cross, maximum = [], []
    for _ in range(settings.CWOLA_TOYS):
        counts = rng.poisson(expected)
        toy_score = np.concatenate([score[kept]] + [rng.choice(score[(fold == k) & sb], n) for k, n in zip(folds, counts)])
        toy_fold = np.concatenate([fold[kept]] + [np.full(n, k) for k, n in zip(folds, counts)])
        toy_mass = np.concatenate([bmass[kept], np.full(counts.sum(), c["peak"])])
        cross.append(cross_fit(toy_mass, toy_score, toy_fold, c, grid)[0]["significance"])
        scan = z_scan(toy_mass, toy_score, score[sb], c, grid)
        maximum.append(np.max(scan["significance"][scan["background"] >= settings.CWOLA_MIN_BACKGROUND]))
    return np.array(cross), np.array(maximum)


def toy_p_value(toys, observed):
    """The p-value of observed among the toys (the fraction at or above it, counting the observation: at least
    1 / (CWOLA_TOYS + 1), its Z then a lower bound), its one-sided Z, and the distance of observed from the toy mean in toy
    standard deviations (z_gauss: beyond the reach of the toys, assuming a Gaussian tail)."""
    p = (1 + np.sum(toys >= observed)) / (1 + len(toys))
    mean, std = float(np.mean(toys)), float(np.std(toys))
    return {"p_value": float(p), "z": float(norm.isf(p)), "toy_mean": mean, "toy_std": std, "z_gauss": (float(observed) - mean) / std}


def mass_plots(stem, c, bmass, score, sb_score, efficiency, above=True):
    """<stem>.pdf: the DATA mass spectrum (ml_plots.mass_pages) at the working point, the cut keeping `efficiency` of the
    sideband DATA (sb_score); <stem>_1percent_cut.pdf the working point first, then CWOLA_FINE_STEPS steps per decade of
    that fraction from 2x looser to the last cut that keeps a sideband candidate, each with the working-point score and how
    much tighter or looser it is (in the fraction of the sideband DATA kept). score and sb_score: the CWoLa score, or
    1 - score when not above (the cut then written as score <= 1 - cut)."""
    steps = settings.CWOLA_FINE_STEPS
    last = int(np.floor(steps * np.log10(efficiency * len(sb_score))))
    exponents = np.arange(-round(steps * np.log10(2.0)), last + 1)
    fine = 10.0 ** (-np.concatenate([[0], exponents[exponents != 0]]) / steps)
    cuts = {f: float(np.quantile(sb_score, 1.0 - efficiency * f)) for f in fine if efficiency * f <= 1.0}
    shown = {f: cut if above else 1.0 - cut for f, cut in cuts.items()}
    sign = ">=" if above else "<="
    pages = [(cut, f"score {sign} {shown[f]:.4f}" + ("" if f == 1.0 else
              f"\n(working point: {shown[1.0]:.4f}, {100 * abs(f - 1):.3g}% {'looser' if f > 1 else 'tighter'})"))
             for f, cut in cuts.items()]
    ml_plots.mass_pages(bmass, score, pages[:1], f"{stem}.pdf", c)
    ml_plots.mass_pages(bmass, score, pages, f"{stem}_1percent_cut.pdf", c)


def plot_scan(path, c, scan, wp, maximum, best, punzi):
    """punzi.pdf of CWoLa: along the scan (the fraction of the sideband DATA kept, the cuts tightening to the right), the
    counting Z of the DATA in the SR where B >= CWOLA_MIN_BACKGROUND with its maximum (maximum, local: a diagnostic) and
    the cuts of the working point (wp of cross_fit, each chosen on the other folds), the Punzi FOM of the signal MC with
    its maximum (best; a reference, MC sets no cut), and the efficiencies of the signal MC, of the SR DATA and of the
    Punzi-sideband DATA. punzi: (Punzi-sideband efficiency, signal MC efficiency, FOM) of ml_fom.punzi_curve."""
    efficiency = scan["sb_efficiency"]
    valid = scan["background"] >= settings.CWOLA_MIN_BACKGROUND
    passing, signal_eff, fom = punzi
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(9, 8), gridspec_kw={"height_ratios": [1.4, 1]})
    top.plot(efficiency, fom, color="tab:red", lw=1, alpha=0.6, label="Punzi FOM of the signal MC (reference)")
    top.axvline(efficiency[best], color="tab:red", ls=":", lw=1, label=f"its maximum: {100 * efficiency[best]:.3g}% of the sidebands")
    top.set_ylabel(f"e_S / S_min(B), a = {settings.PUNZI_A:g}, b = {settings.PUNZI_B:g}", color="tab:red")
    twin = top.twinx()
    twin.plot(efficiency[valid], scan["significance"][valid], color="black", lw=1.5, label="DATA: (N - B) / sqrt(B) in the SR")
    twin.axvline(efficiency[maximum], color="black", ls=":", lw=1,
                 label=f"its maximum: {100 * efficiency[maximum]:.3g}% of the sidebands, local Z = {scan['significance'][maximum]:.1f}, "
                       f"{wp['toys']['scan_maximum']['z']:.1f} from the toys ({wp['toys']['scan_maximum']['z_gauss']:.1f} Gaussian)")
    for k, point in enumerate(wp["folds"]):
        twin.axvline(point["sb_efficiency"], color="tab:green", ls="--", lw=1,
                     label=f"working point: fold cuts chosen on the other folds, Z = {wp['fit_significance']:.1f} (fit), "
                           f"{wp['toys']['cross_fit']['z']:.1f} from the toys ({wp['toys']['cross_fit']['z_gauss']:.1f} Gaussian)" if k == 0 else None)
    twin.set_ylabel("Z of the DATA (B: Punzi sidebands x SR / sidebands before the cut)")
    handles, labels = top.get_legend_handles_labels()
    twin_handles, twin_labels = twin.get_legend_handles_labels()
    top.legend(handles + twin_handles, labels + twin_labels, fontsize=9, loc="upper left")
    top.grid(alpha=0.3)
    bottom.plot(efficiency, signal_eff, color="tab:red", lw=1.5, label="signal MC")
    bottom.plot(efficiency, scan["sr_entries"] / scan["sr_entries"][0], color="tab:orange", lw=1.5, label="SR DATA")
    bottom.plot(efficiency, passing, color="tab:blue", lw=1.5, label="Punzi-sideband DATA")
    bottom.plot(efficiency, efficiency, color="black", ls=":", lw=1, label="training-sideband DATA")
    bottom.set_xscale("log")
    bottom.set_yscale("log")
    bottom.set_xlim(efficiency[0], efficiency[-1])
    bottom.set_ylim(0.3 * efficiency[-1], 1.5)
    bottom.set_xlabel("fraction of the training-sideband DATA kept by the cut")
    bottom.set_ylabel("efficiency")
    bottom.grid(alpha=0.3)
    bottom.legend(fontsize=9, loc="lower left")
    fig.tight_layout()
    ml_plots.label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def plot_data_excess(path, c, bmass, selections, scan, toys, wp):
    """data_excess.pdf (see the module doc); selections: label -> (mask of the passing DATA, excess); toys: the cross_fit
    and scan-maximum Z of null_toys; wp: the working point (cross_fit)."""
    peak, half, width = c["peak"], c["punzi_half_width"], CFG["bin"]
    start, sb_width = c["punzi_sideband_start"], c["punzi_sideband_width"]
    edges = np.arange(CFG["mass_range"][0], CFG["mass_range"][1] + 1e-9, width)
    centers = 0.5 * (edges[:-1] + edges[1:])
    total = np.histogram(bmass, edges)[0]
    with PdfPages(path) as pdf:
        fig, (top, bottom) = plt.subplots(2, 1, figsize=(9, 9), sharex=True, gridspec_kw={"height_ratios": [3, 2]})
        for name, (selected, point) in selections.items():
            passed = np.histogram(bmass[selected], edges)[0]
            top.step(centers, passed / point["sb_efficiency"], where="mid",
                     label=f"{name}: {100 * point['sb_efficiency']:.3g}% of the sidebands kept, Z = {point['fit_significance']:.1f} (fit)")
            bottom.errorbar(centers, passed / np.maximum(total, 1) / point["sb_efficiency"],
                            np.sqrt(passed) / np.maximum(total, 1) / point["sb_efficiency"], fmt=".", ms=3)
        for axis in (top, bottom):
            axis.axvspan(peak - half, peak + half, color="tab:red", alpha=0.12, lw=0, label="SR" if axis is top else None)
            for i, (low, high) in enumerate(c["training_sidebands"]):
                axis.axvspan(low, high, color="tab:blue", alpha=0.08, lw=0, label="sidebands" if axis is top and i == 0 else None)
            for i, side in enumerate(c["punzi_sides"]):
                axis.axvspan(*sorted((peak + side * start, peak + side * (start + sb_width))), facecolor="none",
                             edgecolor="tab:orange", hatch="//", lw=0, label="Punzi sidebands (B)" if axis is top and i == 0 else None)
            for mass in c["marks"].values():
                axis.axvline(mass, color="gray", ls=":", lw=1)
        top.set_ylabel(f"DATA / {1000 * width:g} MeV / sideband efficiency")
        top.set_yscale("log")
        top.legend(fontsize=8)
        top.set_title("DATA: mass spectrum at the working point and at fixed sideband efficiencies; dotted: " + ", ".join(c["marks"]), fontsize=10)
        bottom.axhline(1, color="black", lw=0.8)
        bottom.set_ylim(0, 3)
        bottom.set_ylabel("efficiency / sideband efficiency")
        bottom.set_xlabel("Bmass [GeV]")
        fig.tight_layout()
        ml_plots.label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.5))
        valid = scan["background"] >= settings.CWOLA_MIN_BACKGROUND
        efficiency = scan["sb_efficiency"][valid]
        left.plot(efficiency, scan["significance"][valid], "-")
        right.plot(efficiency, scan["sr_entries"][valid] / scan["sr_entries"][0], "-", label="SR DATA")
        right.plot(efficiency, efficiency, "k:", label="sidebands")
        for axis, label in ((left, "Z = S / sqrt(B), DATA in the SR"), (right, "efficiency")):
            axis.set_xscale("log")
            axis.set_xlim(scan["sb_efficiency"][0], scan["sb_efficiency"][-1])
            axis.set_xlabel("sideband efficiency")
            axis.set_ylabel(label)
            axis.grid(alpha=0.3)
        right.legend(fontsize=8)
        fig.tight_layout()
        ml_plots.label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
        for axis, (key, title) in zip(axes, (("cross_fit", "working point (cross-fitted), counting Z"),
                                             ("scan_maximum", "maximum of the scan, counting Z"))):
            calibration = wp["toys"][key]
            axis.hist(toys[key], bins=40, histtype="stepfilled", alpha=0.4, label=f"{len(toys[key])} background-only toys")
            axis.axvline(calibration["observed"], color="black", lw=1.5,
                         label=f"DATA: {calibration['observed']:.2f}, p = {calibration['p_value']:.3g} (Z = {calibration['z']:.2f}; "
                               f"{calibration['z_gauss']:.2f} Gaussian)")
            axis.set_xlabel(title)
            axis.set_yscale("log")
            axis.legend(fontsize=8)
            axis.grid(alpha=0.3)
        fig.tight_layout()
        ml_plots.label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)


def score_distributions(path, c, cwola_splits, samples, working_point):
    """score_distributions.pdf of CWoLa: the score axis as the fraction of the test sideband DATA each score keeps (log,
    10 bins per decade from 1 to CWOLA_SCAN_MIN_EFFICIENCY, the cuts tightening to the right), every sample as its
    fraction per bin over the width of the bin, i.e. over the fraction of the test sideband DATA there (flat at 1 by
    construction): how many times more often than the background each sample sits in that score slice. SR and
    sideband DATA, train (lines) and test (filled sidebands, SR points), and samples (label: (score, w), MC); below,
    test - train (the overtraining), with the weighted KS distances of the scores; dashed, the working point
    (working_point: the fraction of the sideband DATA it keeps)."""
    test, train = cwola_splits["test"], cwola_splits["train"]
    sb_test = test["score"][test["y"] == 0]
    fractions = np.logspace(0.0, np.log10(settings.CWOLA_SCAN_MIN_EFFICIENCY), 31)
    edges = np.quantile(sb_test, 1.0 - fractions)
    edges[0] = -1.0   # every score (0 to 1) below the cut keeping 100%
    width = fractions[:-1] - fractions[1:]
    centers = np.sqrt(fractions[:-1] * fractions[1:])
    data = {(name, split): (part["score"][part["y"] == label], part["w"][part["y"] == label])
            for name, label in (("SR", 1), ("sideband", 0)) for split, part in (("train", train), ("test", test))}
    density = {}
    for key, (score, w) in {**data, **samples}.items():
        counts, squares = (np.histogram(score, edges, weights=weights)[0] for weights in (w, w ** 2))
        density[key] = (counts / w.sum() / width, np.sqrt(squares) / w.sum() / width)
    fig, (ax, ax_diff) = plt.subplots(2, 1, figsize=(7, 7), sharex=True, constrained_layout=True,
                                      gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05})
    for name, color in (("sideband", "tab:blue"), ("SR", "tab:orange")):
        (train_score, train_w), (test_score, test_w) = data[name, "train"], data[name, "test"]
        ks = ml_fom.ks_statistic(train_score, test_score, train_w, test_w)
        ax.stairs(density[name, "train"][0][::-1], fractions[::-1], lw=1.5, color=color, label=f"{name} DATA train (KS {ks:.4f})")
        if name == "sideband":
            ax.stairs(density[name, "test"][0][::-1], fractions[::-1], fill=True, alpha=0.25, color=color, label=f"{name} DATA test")
        else:
            ax.errorbar(centers, *density[name, "test"], fmt="o", ms=3, color=color, label=f"{name} DATA test")
        train_density = density[name, "train"][0]
        ax_diff.plot(centers, 100.0 * (density[name, "test"][0] - train_density) / np.where(train_density > 0, train_density, np.nan),
                     marker="o", ms=3, lw=1.2, color=color, label=name)
    for (label, _), (color, style) in zip(samples.items(), (("tab:red", "-"), *XGB_train.SPECTATOR_STYLES)):
        ax.stairs(density[label][0][::-1], fractions[::-1], lw=2, ls=style, color=color, label=label)
    for axis in (ax, ax_diff):
        axis.axvline(working_point, color="black", ls="--", lw=1,
                     label=f"working point: {100 * working_point:.3g}% of the sidebands" if axis is ax else None)
    thresholds = np.quantile(sb_test, [0.9, 0.99, 0.999])
    ax.text(0.98, 0.03, "score at 10%, 1%, 0.1%: " + ", ".join(f"{t:.4f}" for t in thresholds), transform=ax.transAxes,
            ha="right", va="bottom", fontsize=8)
    ax.set_xscale("log")
    ax.set_xlim(fractions[0], fractions[-1])
    ax.set_yscale("log")
    ax.set_ylabel("fraction per bin / sideband fraction per bin")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    ax_diff.axhline(0.0, color="gray", lw=1)
    ax_diff.set_xlabel("fraction of the test sideband DATA kept by a cut at the score")
    ax_diff.set_ylabel("(test-train)/train [%]")
    ax_diff.grid(alpha=0.3)
    ax_diff.legend(fontsize=8, loc="best")
    ml_plots.label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def measure(c, module, out, scores, fold, cwola):
    """The working point of a CWoLa training of case c and its measurement, from its scores (ml_fom.read_scores of
    scores.root) and the fold of every DATA candidate of its sculpt: metrics.json ("cwola": the entries of cwola, the
    training, and the working point), sculpting.pdf, mass_punzi_cut, mass_<other>_cut, punzi.pdf, pt_dependence.pdf,
    data_excess.pdf and confusion_matrix.pdf (module: XGB_train or NN_train, set up for out). Returns the metrics and the
    sideband fraction of the cut shown."""
    sculpt, te = scores["sculpt"], scores["test"]
    spectators = {key: scores[f"spectator_{key}"] for key in c["spectators"]}
    window_bkg = scores["metadata"]["window_background"]
    training_metric = scores["metadata"]["training_metric"]
    # The working point (2026-12-07, user: no MC in the cut): the cross-fitted Z scan of the DATA (cross_fit), its counting
    # Z calibrated by background-only toys (null_toys); the signal MC only as a reference (its Punzi curve, its efficiency).
    data_scores = sculpt["bmass"], sculpt["score"]
    in_sb = np.any([(sculpt["bmass"] > lo) & (sculpt["bmass"] < hi) for lo, hi in c["training_sidebands"]], axis=0)
    sb_score = sculpt["score"][in_sb]
    grid = np.logspace(0.0, np.log10(settings.CWOLA_SCAN_MIN_EFFICIENCY), settings.CWOLA_SCAN_POINTS)
    scan = z_scan(*data_scores, sb_score, c, grid)
    valid = np.flatnonzero(scan["background"] >= settings.CWOLA_MIN_BACKGROUND)
    maximum = int(valid[np.argmax(scan["significance"][valid])])
    wp, selected = cross_fit(*data_scores, fold, c, grid)
    b, error, deviance = background_fit(sculpt["bmass"][selected], c)
    wp.update({"sb_efficiency": float(selected[in_sb].mean()), "fit_background": b, "fit_background_error": error,
               "fit_deviance_ndf": deviance, "fit_significance": significance(wp["sr_entries"], b, error)})
    is_signal = te["y"] == 1
    wp["signal_mc_efficiency"] = float(sum(te["w"][is_signal & (te["model"] == k) & (te["score"] >= point["threshold"])].sum()
                                           for k, point in enumerate(wp["folds"])) / te["w"][is_signal].sum())
    toys = dict(zip(("cross_fit", "scan_maximum"), null_toys(*data_scores, fold, c, grid)))
    wp["toys"] = {key: {"observed": float(observed), **toy_p_value(toys[key], observed)}
                  for key, observed in (("cross_fit", wp["significance"]), ("scan_maximum", scan["significance"][maximum]))}
    # The plots, the metrics of the feature study and the other peak at one cut for all folds: the one keeping the median of
    # the fold fractions of the sideband DATA.
    shown = float(np.median([point["sb_efficiency"] for point in wp["folds"]]))
    passing, signal_eff, _, punzi_fom = ml_fom.punzi_curve(*ml_fom.full_sample(scores), window_bkg, c, scan["threshold"])
    best = int(np.nanargmax(punzi_fom))
    points = {"no cut": excess(*data_scores, sb_score, c, 1.0), "working point": wp,
              **{f"{100 * e:g}%": excess(*data_scores, sb_score, c, e) for e in settings.CWOLA_SB_EFFICIENCIES}}
    # The fit excess over the one before the cut (the counting excess is 0 there by construction, z_scan).
    for point in points.values():
        point["excess_fraction"] = (point["sr_entries"] - point["fit_background"]) / (points["no cut"]["sr_entries"] - points["no cut"]["fit_background"])
    metrics = ml_fom.study_metrics(scores, c, float(np.quantile(sb_score, 1.0 - shown)))

    # The other peak: the cut keeping the same fraction of the sideband DATA, on the side of the score where its prompt MC lies.
    cross = None
    other = settings.CWOLA_CROSS_TARGETS.get(c["target"])
    if other:
        oc = case(c["tree"], c["year"], *c["pt"], other, c["set_name"])
        oc["label"] = f"{c['label']}, cut for {other}"
        kind = CFG["targets"][other][2]["signal"][1]
        part = spectators[next(key for key, item in c["inputs"].items() if item["kind"] == kind)]
        above = np.average(part["score"], weights=part["w"]) >= sb_score.mean()
        # Below: on 1 - score, the cut keeps the low scores.
        o_score, o_sb, o_mc = ((values if above else 1.0 - values) for values in (sculpt["score"], sb_score, part["score"]))
        cross = {"target": other, "cut": "score" if above else "1 - score", **excess(sculpt["bmass"], o_score, o_sb, oc, shown)}
        cross["mc_efficiency"] = float(np.sum(part["w"][o_mc >= cross["threshold"]]) / np.sum(part["w"]))
        mass_plots(out / f"mass_{other}_cut", oc, sculpt["bmass"], o_score, o_sb, shown, above)

    metrics["fom_settings"].update({
        "working_point": "cross-fitted Z scan of the DATA: for each fold the cut keeping the fraction of its training-sideband "
                         "DATA where the counting Z of the other folds is maximal (B >= min_background); its counting Z "
                         f"calibrated by {settings.CWOLA_TOYS} background-only toys; no MC",
        "shown_cut": "the median of the fold fractions of the training-sideband DATA, one cut for all folds (plots, "
                     "study metrics, other peak)",
        "scan_points": settings.CWOLA_SCAN_POINTS, "scan_min_efficiency": settings.CWOLA_SCAN_MIN_EFFICIENCY,
        "significance": f"SR DATA against the background fit with the SR masked (exp(polynomial of degree "
                        f"{settings.CWOLA_FIT_DEGREE}), sculpting range, bins of {CFG['bin']:g} GeV), profile-likelihood Z with its error",
        "training_metric": training_metric,
        "min_background": settings.CWOLA_MIN_BACKGROUND})
    metrics["cwola"] = {**cwola, "working_point": wp, "shown_sb_efficiency": shown,
                        "punzi_reference": {"sb_efficiency": float(grid[best]), "punzi": float(punzi_fom[best]),
                                            "signal_eff": float(signal_eff[best])},
                        "data_excess": points,
                        "scan_maximum": {key: float(values[maximum]) for key, values in scan.items()},
                        "cross_target": cross,
                        "scan": {key: values.tolist() for key, values in scan.items()}}
    (out / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    print(f"    working point (fold cuts at " + ", ".join(f"{100 * p['sb_efficiency']:.3g}%" for p in wp["folds"])
          + f" of the sidebands): N {wp['sr_entries']:.0f}, B {wp['fit_background']:.1f} +- {wp['fit_background_error']:.1f}, "
          f"Z {wp['fit_significance']:.2f} (counting {wp['significance']:.2f}, toys p {wp['toys']['cross_fit']['p_value']:.3g} "
          f"Z {wp['toys']['cross_fit']['z']:.2f}, Gaussian {wp['toys']['cross_fit']['z_gauss']:.2f}), signal MC eff. {wp['signal_mc_efficiency']:.3f}, "
          f"R_gap {metrics['sculpting']['working_point']['R_gap']:.3f}; "
          + ", ".join(f"{name} Z {p['fit_significance']:.2f}" for name, p in points.items() if name.endswith("%"))
          + f"; maximum counting Z {scan['significance'][maximum]:.2f} at {100 * grid[maximum]:.3g}% (toys Z "
          f"{wp['toys']['scan_maximum']['z']:.2f})"
          + (f"; {other} ({cross['cut']}): Z {cross['fit_significance']:.2f}" if cross else ""), flush=True)

    # The plots of the feature study (scripts/feature_study.py, Candidate.plot), on the cuts of the scan.
    threshold = metrics["validation"]["working_point"]
    ml_plots.sculpting(*data_scores, metrics["sculpting"], out / "sculpting.pdf", "DATA, each candidate by the model of its fold", c)
    mass_plots(out / "mass_punzi_cut", c, *data_scores, sb_score, shown)
    plot_scan(out / "punzi.pdf", c, scan, wp, maximum, best, (passing, signal_eff, punzi_fom))
    ml_plots.pt_dependence(metrics, out / "pt_dependence.pdf", f"{c['label']}: efficiencies at the working point", c)
    selections = {name: (sculpt["score"] >= point["threshold"], point) for name, point in points.items() if name != "working point"}
    selections["working point"] = (selected, wp)
    plot_data_excess(out / "data_excess.pdf", c, sculpt["bmass"], selections, scan, toys, wp)
    module.save_confusion_matrix_plot(te["y"], te["score"], threshold, te["w"])
    return metrics, shown


def run(c, method, features, dc, data, mc, out):
    """One CWoLa training of method (K_FOLDS models) and its measurement, in out."""
    out.mkdir(parents=True, exist_ok=True)
    module = METHODS[method]
    module.CURRENT_CASE, module.CURRENT_FOM, module.CURRENT_FEATURES, module.OUTPUT_DIR = c, "auc", features, out
    k_folds = settings.K_FOLDS
    bmass, fold = data["bmass"], data["fold"]
    sr = np.abs(bmass - c["peak"]) < c["punzi_half_width"]
    sb = np.any([(bmass > lo) & (bmass < hi) for lo, hi in c["training_sidebands"]], axis=0)
    used = sr | sb
    trained = used & (np.random.default_rng(1).random(len(bmass)) < settings.CWOLA_MAX_USED / used.sum())
    x = np.column_stack([data["x"][(f, dc)] for f in features])
    label = sr.astype(np.float32)
    # Both CWoLa classes weigh half of the used candidates; in the evaluation the signal MC (pThatreweight) and the
    # sideband DATA weigh half of theirs (ml_samples.load_training_data).
    weight = np.where(sr, 0.5 * used.sum() / sr.sum(), 0.5 * used.sum() / sb.sum()).astype(np.float32)
    samples = {key: mc[part["kind"]] for key, part in c["inputs"].items() if key != "data"}
    mc_x = {key: np.column_stack([part["x"][(f, dc)] for f in features]) for key, part in samples.items()}
    signal = samples["signal"]
    class_sum = 0.5 * (len(signal["w"]) + sb.sum())
    signal_w = signal["w"] * class_sum / signal["w"].sum()
    sideband_w = class_sum / sb.sum()
    window_bkg = ml_fom.window_background(bmass, c)
    print(f"  {c['label']}: SR {sr.sum()}, sidebands {sb.sum()}, signal MC {len(signal_w)}", flush=True)
    if dc:
        np.savez(out / settings.DECORRELATION_FILE, **{key: data["curves"][key] for key in ("levels", "mass", "range", *features)})

    params, tuning = tune(c, method, features, x, label, weight, trained, fold, bmass, window_bkg, out)
    print(f"    tuned: trial {tuning['best_trial']} of {tuning['n_trials']} ({tuning['n_rejected_mass']} rejected for the mass), "
          f"enrichment {tuning['best_value']:.3f}, mass enrichment {tuning['best_mass_enrichment']:.3f}: {params}", flush=True)

    roles = {role: [] for role in ("train", "validation", "test")}
    cwola_roles = {role: [] for role in roles}
    sculpt, spectators = [], {key: [] for key in samples if key != "signal"}
    histories, best_iterations, importances, models, boosters = [], [], [], [], []
    for k in range(k_folds):
        training = trained & (fold != k) & (fold != (k + 1) % k_folds)
        validation = trained & (fold == (k + 1) % k_folds)
        train_part, validation_part = ({"x": x[m], "y": label[m], "w": weight[m]} for m in (training, validation))
        entry = {}
        # The tuned hyperparameters (tune), on the validation loss.
        if method == "xgb":
            model, history, best_iteration, importance = XGB_train.train_model(
                train_part, validation_part, features, params, settings.FIXED_XGB_ROUNDS,
                settings.FIXED_XGB_EARLY_STOPPING, verbose_eval=False)
            model.save_model(out / XGB_train.OUTPUT_MODEL.format(k))
            boosters.append(model)
            predict = lambda a: model.predict(xgb.DMatrix(a, feature_names=features))
            entry["validation_loss"] = history["validation"]["logloss"][best_iteration]
        else:
            # dCor^2 of the score and the mass on the DATA of the training folds in the sculpting range of the target:
            # recorded per epoch (no penalty, disco_lambda 0).
            low, high = c["sculpting_range"]
            penalty = (fold != k) & (fold != (k + 1) % k_folds) & (bmass > low) & (bmass < high)
            model, history, best_iteration = NN_train.train_network(
                train_part["x"], train_part["y"], train_part["w"], validation_part["x"], validation_part["y"], validation_part["w"],
                (x[penalty], bmass[penalty], np.ones(penalty.sum())), params=params,
                max_epochs=NN_optuna.DEFAULT_MAX_EPOCHS, early_stopping=NN_optuna.DEFAULT_EARLY_STOPPING,
                feature_names=features, window_bkg=window_bkg, seed=NN_train.RANDOM_STATE + k)
            NN_train.save_model(model, out / NN_train.OUTPUT_MODEL.format(k), params, features, best_iteration)
            predict = lambda a: NN_train.predict_scores(model, a)
            importance = NN_train.permutation_importance(model, validation_part["x"], validation_part["y"], validation_part["w"])
            entry["validation_loss"] = history["validation_loss"][best_iteration - 1]
        importances.append(importance)
        entry["best_iteration"] = best_iteration
        # Every candidate once per role: test fold k, validation fold k + 1, train fold k + 2 (one of its training folds).
        for role, f in (("test", k), ("validation", (k + 1) % k_folds), ("train", (k + 2) % k_folds)):
            mine = fold == f
            score = predict(x[mine])
            in_used, in_sb = used[mine], sb[mine]
            cwola_roles[role].append({"y": label[mine][in_used], "w": weight[mine][in_used], "score": score[in_used]})
            entry[f"auc_{role}"] = float(roc_auc_score(label[mine][in_used], score[in_used], sample_weight=weight[mine][in_used]))
            mine_mc = signal["fold"] == f
            roles[role].append({"y": np.concatenate([np.ones(mine_mc.sum()), np.zeros(in_sb.sum())]),
                                "w": np.concatenate([signal_w[mine_mc], np.full(in_sb.sum(), sideband_w)]),
                                "score": np.concatenate([predict(mc_x["signal"][mine_mc]), score[in_sb]]),
                                "bmass": np.concatenate([signal["bmass"][mine_mc], bmass[mine][in_sb]]),
                                "bpt": np.concatenate([signal["bpt"][mine_mc], data["bpt"][mine][in_sb]]),
                                "idx": np.concatenate([np.flatnonzero(mine_mc), np.flatnonzero(mine & sb)]),
                                "model": np.full(mine_mc.sum() + in_sb.sum(), k)})
            if role == "test":
                sculpt.append({"bmass": bmass[mine], "bpt": data["bpt"][mine], "score": score, "fold": np.full(mine.sum(), k)})
                for key in spectators:
                    part = samples[key]
                    mine_mc = part["fold"] == k
                    spectators[key].append({"w": part["w"][mine_mc], "bpt": part["bpt"][mine_mc],
                                            "score": predict(mc_x[key][mine_mc])})
        histories.append(history)
        best_iterations.append(best_iteration)
        models.append(entry)
        print(f"    model {k}: best {'round' if method == 'xgb' else 'epoch'} {best_iteration}, validation loss "
              f"{entry['validation_loss']:.5f}, SR-vs-sideband "
              f"AUC train {entry['auc_train']:.4f} validation {entry['auc_validation']:.4f} test {entry['auc_test']:.4f}", flush=True)
    joined = lambda parts: {name: np.concatenate([p[name] for p in parts]) for name in parts[0]}
    splits = {role: joined(parts) for role, parts in roles.items()}
    cwola_splits = {role: joined(parts) for role, parts in cwola_roles.items()}
    sculpt = joined(sculpt)
    spectators = {key: joined(parts) for key, parts in spectators.items()}
    importance = np.mean(importances, axis=0)
    if method == "xgb":
        XGB_train.save_model_card(boosters, params, features, best_iterations, importance)
    else:
        NN_train.save_model_card(model, params, features, best_iterations)
    training_metric = f"weighted {'squared hinge' if params.get('loss') == 'squared_hinge' else 'BCE'} of the validation fold"

    ml_fom.write_scores(out / "scores.root", splits, sculpt, spectators, {
        "method": f"cwola_{method}", "sample": c["label"], "pt_range": None, "fom": "auc", "features": features,
        "decorrelated": dc, "window_background": window_bkg, "pre_cut": c["pre_cut"], "params": params,
        "training_metric": training_metric,
        "best_iterations": best_iterations, "k_folds": k_folds,
        "importance": dict(zip(features, (importance / importance.sum()).tolist())),
        "importance_method": ("SHAP (mean |SHAP|, validation fold)" if method == "xgb" else
                              "permutation (validation SR-vs-sideband AUC drop)") + ", mean of the fold models"})
    scores = ml_fom.read_scores(out / "scores.root")

    metrics, shown = measure(c, module, out, scores, sculpt["fold"],
                             {"features": features, "decorrelated": dc, "tuning": tuning, "sr_entries": int(sr.sum()),
                              "sideband_entries": int(sb.sum()), "evaluation_signal": c["inputs"]["signal"]["label"], "models": models})

    # The plots and report of an XGB or NN training (ML_xgboost/XGB_train.py, ML_pytorch/NN_train.py).
    tr, te = splits["train"], splits["test"]
    module.save_roc_plot(te["y"], te["score"], te["w"])
    if method == "xgb":
        XGB_train.save_training_history(histories, best_iterations)
        XGB_train.save_shap_importance(importance, features)
    else:
        NN_train.save_training_history(histories, best_iterations, params["loss"])
        NN_train.save_feature_importance(importance, features)
    prompt = {c["inputs"][key]["label"]: (part["score"], part["w"]) for key, part in spectators.items() if not key.endswith("_nonprompt")}
    score_distributions(out / "score_distributions.pdf", c, cwola_splits,
                        {c["inputs"]["signal"]["label"]: (te["score"][te["y"] == 1], te["w"][te["y"] == 1]), **prompt}, shown)
    validation = ml_fom.evaluate(tr, splits["validation"], window_bkg, c)
    test = ml_fom.evaluate(tr, te, window_bkg, c, threshold=validation["punzi_threshold"])
    report = dict(importance=importance, score_train=tr["score"], y_train=tr["y"], w_train=tr["w"], score_test=te["score"],
                  y_test=te["y"], w_test=te["w"], spectators=spectators, validation=validation, test=test,
                  window_bkg=window_bkg, pre_cut=c["pre_cut"], max_signal=len(signal_w), max_background=int(sb.sum()),
                  sample_stats={"signal_mc": ml_samples.weight_stats(signal["w"]), "sr_entries": int(sr.sum()),
                                "sideband_entries": int(sb.sum()), "data_entries": int(len(bmass))})
    if method == "xgb":
        XGB_train.save_training_report(best_iterations=best_iterations, evals_results=histories, params=params,
                                       n_rounds=settings.FIXED_XGB_ROUNDS, early_stopping=settings.FIXED_XGB_EARLY_STOPPING, **report)
    else:
        NN_train.save_training_report(model=model, histories=histories, best_epochs=best_iterations, params=params,
                                      max_epochs=NN_optuna.DEFAULT_MAX_EPOCHS, early_stopping=NN_optuna.DEFAULT_EARLY_STOPPING, **report)


def summary_entry(path):
    """The numbers of one CWoLa output (its metrics.json) that the summaries show: the tuning (the SR-over-sideband
    enrichment of the best trial, the trials rejected for the mass), the working point (its fraction of the sideband
    DATA, R_gap, the toy Z of the counting) and, for the target and the other peak at the cut keeping the same fraction
    (cross_target; none for the B mesons), the excess N - B of the background fit with the SR masked, its error sqrt(N + sigma_B^2) and the fit Z."""
    m = json.loads(path.read_text())
    cw = m["cwola"]
    peaks = {name: {"sr_entries": wp["sr_entries"], "fit_background": wp["fit_background"],
                    "excess": wp["sr_entries"] - wp["fit_background"],
                    "excess_error": float(np.sqrt(wp["sr_entries"] + wp["fit_background_error"] ** 2)),
                    "fit_significance": wp["fit_significance"]}
             for name, wp in [(path.parent.parent.name, cw["working_point"]),
                              *([(cw["cross_target"]["target"], cw["cross_target"])] if cw["cross_target"] else [])]}
    t = cw["tuning"]
    return {"features": cw["features"], "enrichment": t["best_value"], "n_rejected_mass": t["n_rejected_mass"],
            "n_trials": t["n_trials"], "sb_efficiency": cw["working_point"]["sb_efficiency"],
            "toy_z": cw["working_point"]["toys"]["cross_fit"]["z"], "R_gap": m["sculpting"]["working_point"]["R_gap"],
            "peaks": peaks}


def summarize(folder):
    """summary.json and summary.pdf of the outputs of one method and target (folder: <case>/<method>/<target>), its sets
    in the order of CFG (2026-12-10, user: the CWoLa summary, as the feature study's): the enrichment of the tuning with
    the trials rejected for the mass, the fraction of the sideband DATA the working point keeps with R_gap (red: off 1 by
    more than SCULPT_MAX_DEVIATION), and the excess of the background fit at the working point with its fit Z (and the toy
    Z of the counting) for the target and, below it in blue, for the other peak at the same fraction of the sideband DATA."""
    entries = {name: summary_entry(folder / name / "metrics.json") for name in CFG["sets"] if (folder / name / "metrics.json").exists()}
    target, other = folder.name, settings.CWOLA_CROSS_TARGETS.get(folder.name)
    (folder / "summary.json").write_text(json.dumps({"case": folder.parent.parent.name, "method": folder.parent.name,
                                                     "target": target, "sets": entries}, indent=1, default=float))
    fig, (left, middle, right) = plt.subplots(1, 3, figsize=(15, 4 + 0.4 * len(entries)))
    for k, e in enumerate(entries.values()):
        left.plot(e["enrichment"], k, "o", color="black")
        left.annotate(f"{e['n_rejected_mass']}/{e['n_trials']} rejected", (e["enrichment"], k), xytext=(6, 0),
                      textcoords="offset points", va="center", fontsize=8)
        middle.plot(e["sb_efficiency"], k, "o", color="black")
        middle.annotate(f"R_gap {e['R_gap']:.2f}", (e["sb_efficiency"], k), xytext=(6, 0), textcoords="offset points", va="center",
                        fontsize=8, color="tab:red" if abs(e["R_gap"] - 1.0) > settings.SCULPT_MAX_DEVIATION else "black")
        for (name, p), row, color, marker in zip(e["peaks"].items(), (k, k + 0.3), ("black", "tab:blue"), ("o", "s")):
            right.errorbar(p["excess"], row, xerr=p["excess_error"], fmt=marker, color=color)
            text = f"Z = {p['fit_significance']:.1f}" + (f" (toys {e['toy_z']:.1f})" if name == target else "")
            right.annotate(text, (p["excess"] + p["excess_error"], row), xytext=(4, 0), textcoords="offset points",
                           va="center", fontsize=8, color=color)
    left.margins(x=0.25)
    left.set_xlabel("tuning: SR-over-sideband enrichment of the best trial")
    middle.set_xscale("log")
    middle.margins(x=0.25)
    middle.set_xlabel("fraction of the sideband DATA kept at the working point")
    right.axvline(0.0, color="grey", lw=0.8)
    right.margins(x=0.2)
    right.legend(handles=[plt.Line2D([], [], color="black", marker="o", ls="", label=target),
                          *([plt.Line2D([], [], color="tab:blue", marker="s", ls="", label=f"{other}, same sideband fraction")] if other else [])],
                 fontsize=8, loc="best")
    right.set_xlabel("DATA excess in the SR at the working point\n(N - B of the fit; Z of the fit, toys: Z of the counting)")
    for ax in (left, middle, right):
        ax.set_yticks(np.arange(len(entries)))
        ax.set_yticklabels([f"{n} ({len(e['features'])})" for n, e in entries.items()], fontsize=9)
        ax.invert_yaxis()
        ax.grid(axis="x", alpha=0.3)
    fig.suptitle(f"CWoLa {folder.parent.name}, target {target}: input sets (number of inputs)")
    fig.tight_layout()
    ml_plots.label_sample(fig, folder.parent.parent.name)
    fig.savefig(folder / "summary.pdf")
    plt.close(fig)


def overview(folder, target):
    """summary_<target>.pdf of one case (folder: <case>): the fit Z at the working point of every method (the summaries
    of CWOLA_METHODS) and set, for the target (left) and, when it has one, the other peak at the same fraction of the
    sideband DATA (right)."""
    methods = {method: json.loads(path.read_text())["sets"] for method in settings.CWOLA_METHODS
               if (path := folder / method / target / "summary.json").exists()}
    sets = [name for name in CFG["sets"] if any(name in entries for entries in methods.values())]
    peaks = [target, *([settings.CWOLA_CROSS_TARGETS[target]] if target in settings.CWOLA_CROSS_TARGETS else [])]
    fig, axes = plt.subplots(1, len(peaks), figsize=(6.5 * len(peaks), 3 + 0.45 * len(sets)), sharey=True, squeeze=False)
    axes = axes[0]
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for (method, entries), dy, color in zip(methods.items(), np.linspace(-0.25, 0.25, len(methods)), colors):
        for ax, peak in zip(axes, peaks):
            k = [sets.index(name) for name in entries]
            ax.plot([e["peaks"][peak]["fit_significance"] for e in entries.values()], np.array(k) + dy, "o", color=color, label=method)
    for ax, peak in zip(axes, peaks):
        ax.axvline(0.0, color="grey", lw=0.8)
        ax.set_xlabel(f"{peak}: Z of the fit at the working point" + ("" if peak == target else f" of the {target} target (same sideband fraction)"))
        ax.grid(axis="x", alpha=0.3)
    axes[0].set_yticks(np.arange(len(sets)))
    axes[0].set_yticklabels(sets, fontsize=9)
    axes[0].invert_yaxis()
    axes[0].legend(fontsize=8, loc="best")
    fig.suptitle(f"CWoLa, target {target}: every method and input set")
    fig.tight_layout()
    ml_plots.label_sample(fig, folder.name)
    fig.savefig(folder / f"summary_{target}.pdf")
    plt.close(fig)


def read(path, tree, features, cut, mc, fraction=1.0, curves=None):
    """The candidates of a flat file (or skim) passing cut, of the fraction of its events kept ((EvtNo // K_FOLDS) % 1000
    below 1000 x fraction: whole events, independent of the fold), read in chunks: Bmass, Bpt, fold, w (pThatreweight of
    MC) and x, every input as it is and mass-decorrelated with curves (ml_samples.decorrelation_map; fitted here on these
    candidates, with the decorrelation of the tree, when None)."""
    branches = (ml_samples.source_branches(features) + ["Bmass", "Bpt", "EvtNo"] + ([settings.MC_WEIGHT_BRANCH] if mc else [])
                + [name for name in ml_samples.CUT_NAMES.findall(cut) if name not in ml_samples.CUT_FUNCTIONS])
    parts = []
    for chunk in uproot.iterate({ml_samples.XROOTD + str(path): tree}, list(dict.fromkeys(branches)), step_size="500 MB", library="np"):
        keep = ml_samples.cut_mask(chunk, cut) & ((np.asarray(chunk["EvtNo"], np.uint64) // settings.K_FOLDS) % 1000 < 1000 * fraction)
        parts.append({k: v[keep] for k, v in chunk.items()})
    a = {k: np.concatenate([part[k] for part in parts]) for k in parts[0]}
    ml_samples.add_computed_features(a, features)
    bmass = np.asarray(a["Bmass"], np.float64)
    if curves is None:
        curves = ml_samples.decorrelation_map(a, features, CFG["decorrelation"])
    x = {}
    for f in features:
        x[(f, False)] = np.asarray(a[f], np.float32)
        x[(f, True)] = ml_samples.decorrelate(curves, f, np.asarray(a[f], np.float64), bmass)
    return {"bmass": bmass, "bpt": np.asarray(a["Bpt"], np.float64), "x": x, "curves": curves,
            "fold": (np.asarray(a["EvtNo"], np.uint64) % settings.K_FOLDS).astype(np.int64),
            "w": np.asarray(a[settings.MC_WEIGHT_BRANCH], np.float64) if mc else None}


def main():
    global CFG
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tree", default="ntmix", choices=list(settings.CWOLA))
    parser.add_argument("--years", nargs="+", help="data sets of settings.CWOLA[tree] (default: all)")
    parser.add_argument("--pt-low", nargs="+", type=float, help="its pt_ranges to run, by their lower Bpt (default: all)")
    parser.add_argument("--methods", nargs="+", default=list(settings.CWOLA_METHODS), choices=list(settings.CWOLA_METHODS))
    parser.add_argument("--sets", nargs="+", help="its input sets (default: all)")
    parser.add_argument("--targets", nargs="+", help="its targets (default: all)")
    parser.add_argument("--summary", action="store_true", help="only the summaries (summarize, overview) of the existing outputs")
    args = parser.parse_args()
    CFG = settings.CWOLA[args.tree]
    NN_train.torch.set_num_threads(NN_train.NTHREAD)

    if args.summary:
        for year in args.years or list(CFG["data"]):
            for low, high in CFG["pt_ranges"]:
                folder = Path(OUTPUT) / args.tree / f"{year}_pt{low:g}to{high:g}".replace(".", "p")
                if low not in (args.pt_low or [low]) or not folder.is_dir():
                    continue
                for target_name in args.targets or list(CFG["targets"]):
                    done = [folder / method / target_name for method in args.methods if (folder / method / target_name).is_dir()]
                    if not done:
                        continue
                    for path in done:
                        summarize(path)
                    overview(folder, target_name)
                    print(f"summaries: {folder} {target_name}", flush=True)
        return
    sets = args.sets or list(CFG["sets"])
    features = list(dict.fromkeys(f for name in sets for f in CFG["sets"][name][0]))
    inputs = settings.INPUTS[args.tree]
    trees = {kind: tree for tree, kind, _ in inputs.values()}
    for year in args.years or list(CFG["data"]):
        fraction = CFG["data_fraction"].get(year, 1.0)
        for low, high in CFG["pt_ranges"]:
            if low not in (args.pt_low or [low]):
                continue
            cut = f"(Bpt > {low}) && (Bpt < {high}) && {CFG['pre_cut'][year]}"
            low_mass, high_mass = CFG["mass_range"]
            data = read(CFG["data"][year], inputs["data"][0], features, f"{cut} && (Bmass >= {low_mass}) && (Bmass <= {high_mass})",
                        False, fraction)
            # The MC with the decorrelation of the DATA background (the same map as the classifier sees in DATA).
            mc = {kind: read(path, trees[kind], features, cut, True, curves=data["curves"]) for kind, path in CFG["mc"][year].items()}
            print(f"{args.tree} {year} {low:g}-{high:g} GeV: {len(data['bmass'])} DATA candidates (fraction {fraction:g} of the "
                  "events), MC " + ", ".join(f"{kind} {len(part['bmass'])}" for kind, part in mc.items()), flush=True)
            for method in args.methods:
                for target_name in args.targets or list(CFG["targets"]):
                    folder = Path(OUTPUT) / args.tree / f"{year}_pt{low:g}to{high:g}".replace(".", "p")
                    for set_name in sets:
                        set_features, dc = CFG["sets"][set_name]
                        run(case(args.tree, year, low, high, target_name, f"{set_name}, {method.upper()}"), method, set_features,
                            dc, data, mc, folder / method / target_name / set_name)
                    # The summaries with every output so far (the other jobs of the case update them as they end).
                    summarize(folder / method / target_name)
                    overview(folder, target_name)


if __name__ == "__main__":
    main()
