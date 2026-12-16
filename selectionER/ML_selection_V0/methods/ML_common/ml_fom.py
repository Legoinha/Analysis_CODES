"""Model selection shared by ML_pytorch and ML_xgboost, and the study metrics of all three methods.

- the k-fold splits (settings.K_FOLDS),
- the four figures of merit (FOM) a scan can maximize: "auc", "sigeff", "pauc", "punzi",
- the overtraining pass/fail test (the AUC gap; the KS p-values are only reported) and the working-point efficiencies,
- bootstrap uncertainties of the FOMs and of the FOM gain between two models,
- the mass-sculpting check on DATA never used for training (a crosscheck: it rejects nothing),
- the scores file every training writes (NN and XGB alike) and the metrics read from it.

Model k of a training is tested on fold k, stops early on fold k+1 (validation) and trains on the others;
a scan trains model 0 and chooses its hyperparameters on fold 1. A training of K_FOLDS models scores every
candidate three times: test (the model that never saw it), validation (the model that stopped on it) and
train (a model that trained on it); the validation scores choose between models, the test scores give the
working point and the final report. The settings are in ML_selection/settings.py: the shared ones below, and those of the mass regions of each tree in the
case dict c (ml_samples.case): peak, punzi_half_width, punzi_sideband_start, punzi_sideband_width,
punzi_sides (-1 below the peak, +1 above) and the sculpting_* regions.
"""
import json
import sys
from pathlib import Path

import numpy as np
import uproot
from scipy.special import kolmogorov
from sklearn.metrics import auc as roc_area, roc_auc_score, roc_curve

# settings.py is in ML_selection/; batch jobs get it next to this file.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import settings


FOMS = ("auc", "sigeff", "pauc", "punzi")


def fom_settings(c):
    """Every setting a FOM, the working point or the overtraining test of case c depends on. The sides of the
    Punzi sidebands are recorded only when there is one (B+): with both, the key is left out, so the settings
    of the studies made before the sides existed (X(3872)) stay valid."""
    return {
        "bkg_eff_target": settings.BKG_EFF_TARGET,
        "pauc_max_bkg_eff": settings.PAUC_MAX_BKG_EFF,
        "punzi_a": settings.PUNZI_A,
        "punzi_b": settings.PUNZI_B,
        "signal_half_width": c["punzi_half_width"],
        "sideband_start": c["punzi_sideband_start"],
        "sideband_width": c["punzi_sideband_width"],
        "punzi_min_background": settings.PUNZI_MIN_BACKGROUND,
        "threshold_step": c["threshold_step"],
        "working_point": "Punzi maximum on all signal MC and all DATA, B counted in the Punzi sidebands (optimalCUT_X_punzi.C)",
        "ks_pvalue_min": settings.KS_PVALUE_MIN,
        "max_auc_gap": settings.MAX_AUC_GAP,
        "auc_gap_sigma": c["auc_gap_sigma"],
        "overtraining_test": "AUC gap only; the KS p-values below ks_pvalue_min / models are flagged (ks_passed), not rejected",
        "k_folds": settings.K_FOLDS,
        "refit_overtraining": "every model against its validation and test folds together",
        "excess": "DATA in the Punzi window minus B at the working point",
        **({"sideband_sides": list(c["punzi_sides"])} if len(c["punzi_sides"]) == 1 else {}),
    }


def fold_splits(arrays, model):
    """Training, validation and test dicts of model `model` from a dict of equally long arrays with a fold
    entry (EvtNo % K_FOLDS): test fold `model`, validation fold model + 1, training the others. The folds
    depend on the events only, so every feature set and method shares them."""
    test = arrays["fold"] == model
    validation = arrays["fold"] == (model + 1) % settings.K_FOLDS
    return tuple({name: values[mask] for name, values in arrays.items()} for mask in (~(test | validation), validation, test))


def window_background(bmass, c):
    """Background expected in the Punzi signal window from DATA candidates after the pre-ML cut:
    the count in the Punzi sidebands next to the window (on the punzi_sides of the peak), scaled to its
    width. The same estimate as optimalCUT_X_punzi.C without a classifier cut."""
    offset = np.asarray(bmass, dtype=np.float64) - c["peak"]
    start, width, sides = c["punzi_sideband_start"], c["punzi_sideband_width"], c["punzi_sides"]
    in_sidebands = np.any([(side * offset > start) & (side * offset < start + width) for side in sides], axis=0)
    return float(np.sum(in_sidebands)) * c["punzi_half_width"] / width * 2 / len(sides)


def data_weights(bmass, c):
    """Weight of every DATA candidate of a skim: 1 in the training sidebands, kept in full, and the
    data_thinning of the case elsewhere, where make_skims.py keeps 1 in data_thinning (settings.DATA_THINNING)."""
    bmass = np.asarray(bmass, np.float64)
    in_sidebands = np.any([(bmass > low) & (bmass < high) for low, high in c["training_sidebands"]], axis=0)
    return np.where(in_sidebands, 1, c["data_thinning"])


def peak_excess(data, c, threshold):
    """The DATA excess at the cut score >= threshold in the Punzi window of every mark of case c (by its name): the peak
    of c with the regions of c, any other (ntmix: the psi(2S) of an X(3872) case and the reverse) with its own
    (settings.X_REGIONS), counted as in optimalCUT_X_punzi.C: window_data N (the thinned DATA counted as often as it
    was thinned), window_background B = the Punzi sideband count scaled to the window, the excess N - B with the
    Poisson errors of both counts, and its significance (N - B) / sqrt(B + var B), the excess over the fluctuation
    of the two counts without a signal (2026-12-10, user: the summaries show it, and the other peak)."""
    passed = data["score"] >= threshold
    bmass, weights = data["bmass"][passed], data_weights(data["bmass"], c)[passed]
    peaks = {}
    for name, mass in c["marks"].items():
        regions = c if mass == c["peak"] else settings.X_REGIONS[mass]
        offset = bmass - mass
        start, width = regions["punzi_sideband_start"], regions["punzi_sideband_width"]
        in_window = np.abs(offset) < regions["punzi_half_width"]
        in_sidebands = np.any([(side * offset > start) & (side * offset < start + width) for side in c["punzi_sides"]], axis=0)
        scale = regions["punzi_half_width"] / width * 2 / len(c["punzi_sides"])
        n, b = weights[in_window].sum(), scale * weights[in_sidebands].sum()
        b_variance = scale ** 2 * np.sum(weights[in_sidebands] ** 2)
        peaks[name] = {"window_data": float(n), "window_background": float(b), "excess": float(n - b),
                       "excess_error": float(np.sqrt(np.sum(weights[in_window] ** 2) + b_variance)),
                       "significance": float((n - b) / np.sqrt(b + b_variance))}
    return peaks


def partial_auc(fpr, tpr):
    """ROC area for fpr from 0 to PAUC_MAX_BKG_EFF, divided by PAUC_MAX_BKG_EFF. The curve
    is closed at the boundary with the linearly interpolated tpr."""
    limit = settings.PAUC_MAX_BKG_EFF
    k = int(np.searchsorted(fpr, limit, side="right"))
    x, y = fpr[:k], tpr[:k]
    if k < len(fpr):
        edge = tpr[k - 1] + (tpr[k] - tpr[k - 1]) * (limit - fpr[k - 1]) / (fpr[k] - fpr[k - 1])
        x, y = np.append(x, limit), np.append(y, edge)
    return float(roc_area(x, y)) / limit


def punzi_curve(y, score, w, bmass, window_bkg, c, thresholds=None, sidebands=True):
    """The Punzi FOM of optimalCUT_X_punzi.C on the thresholds k * c["threshold_step"] covering the scores
    (or the given thresholds; score >= threshold): the signal efficiency, and B = the background
    candidates of the Punzi sidebands of case c that pass, scaled to the window. window_bkg is B before
    the cut from all DATA (window_background), so B = window_bkg x the passing fraction of the sample's
    sideband background; with all DATA as the sample (full_sample) this is exactly the count of optimalCUT_X_punzi.C.
    sidebands False: the passing fraction of all the background of the sample, for a split of a training (train,
    validation, test), whose background is the DATA of the training sidebands: these need not overlap the Punzi
    sidebands (since 2026-12-04 35-75 MeV against 17.5-37.5 MeV for the X(3872)), and with a decorrelated
    classifier the passing fraction is the same in both.
    Returns that fraction, the signal efficiency, the thresholds and the FOM, NaN where fewer than
    PUNZI_MIN_BACKGROUND sideband candidates pass (B would rest on a handful of candidates). A coarse
    grid keeps the maximum from landing on a fluctuation of the curve."""
    y, score, w = (np.asarray(a, np.float64) for a in (y, score, w))
    step = c["threshold_step"]
    if thresholds is None:
        thresholds = np.arange(np.floor(score.min() / step), np.ceil(score.max() / step) + 1) * step
    offset = np.asarray(bmass, np.float64) - c["peak"]
    start, width = c["punzi_sideband_start"], c["punzi_sideband_width"]
    signal = y == 1
    sideband = (y == 0) & (np.any([(side * offset > start) & (side * offset < start + width) for side in c["punzi_sides"]], axis=0)
                           | (not sidebands))
    # Weighted fraction of the signal (sideband) candidates with score >= each threshold.
    fractions = []
    for mask, weight in ((signal, w[signal]), (sideband, np.ones(sideband.sum()))):
        order = np.argsort(score[mask])
        cumulative = np.concatenate([[0.0], np.cumsum(weight[order])])
        fractions.append((cumulative[-1] - cumulative[np.searchsorted(score[mask][order], thresholds, side="left")]) / cumulative[-1])
    efficiency, passing = fractions
    background = window_bkg * passing
    sqrt_b = np.sqrt(background)
    a, b = settings.PUNZI_A, settings.PUNZI_B
    s_min = b**2 / 2.0 + a * sqrt_b + b / 2.0 * np.sqrt(b**2 + 4.0 * a * sqrt_b + 4.0 * background)
    fom = np.where(passing * sideband.sum() >= settings.PUNZI_MIN_BACKGROUND, efficiency / s_min, np.nan)
    return passing, efficiency, thresholds, fom


def full_sample(scores):
    """y, score, w, bmass of all signal MC and all DATA of a scores file (sculpt: every DATA candidate of the
    skims), each scored by the model that never saw it: the samples optimalCUT_X_punzi.C scans (DATA with unit
    weights)."""
    signal = scores["test"]["y"] == 1
    data = scores["sculpt"]
    return (np.concatenate([np.ones(int(signal.sum())), np.zeros(len(data["score"]))]),
            np.concatenate([scores["test"]["score"][signal], data["score"]]).astype(np.float64),
            np.concatenate([scores["test"]["w"][signal], np.ones(len(data["score"]))]).astype(np.float64),
            np.concatenate([scores["test"]["bmass"][signal], data["bmass"]]).astype(np.float64))


def figures_of_merit(y, score, w, bmass, window_bkg, c):
    """AUC, signal efficiency at BKG_EFF_TARGET and partial AUC up to PAUC_MAX_BKG_EFF from the
    weighted ROC curve, and the best Punzi FOM with its threshold (punzi_curve) of a split of a training (its
    background: the training-sideband DATA)."""
    fpr, tpr, _ = roc_curve(y, score, sample_weight=w, drop_intermediate=False)
    _, _, grid, punzi = punzi_curve(y, score, w, bmass, window_bkg, c, sidebands=False)
    best = int(np.nanargmax(punzi))
    return {
        "auc": float(roc_area(fpr, tpr)),
        "sigeff": float(np.max(tpr[fpr <= settings.BKG_EFF_TARGET])),
        "pauc": partial_auc(fpr, tpr),
        "punzi": float(punzi[best]),
        "punzi_threshold": float(grid[best]),
    }


def ks_statistic(sample_a, sample_b, weights_a, weights_b):
    a = np.asarray(sample_a, dtype=np.float64)
    b = np.asarray(sample_b, dtype=np.float64)
    wa = np.asarray(weights_a, dtype=np.float64)
    wb = np.asarray(weights_b, dtype=np.float64)
    order_a = np.argsort(a)
    order_b = np.argsort(b)
    a = a[order_a]
    b = b[order_b]
    cumulative_a = np.concatenate([[0.0], np.cumsum(wa[order_a]) / np.sum(wa)])
    cumulative_b = np.concatenate([[0.0], np.cumsum(wb[order_b]) / np.sum(wb)])
    grid = np.sort(np.unique(np.concatenate([a, b])))
    cdf_a = cumulative_a[np.searchsorted(a, grid, side="right")]
    cdf_b = cumulative_b[np.searchsorted(b, grid, side="right")]
    return float(np.max(np.abs(cdf_a - cdf_b)))


def efficiency(score, w, threshold):
    """Weighted fraction of entries with score >= threshold and its binomial uncertainty."""
    w = np.asarray(w, dtype=np.float64)
    passed = np.asarray(score) >= threshold
    total = np.sum(w)
    eff = np.sum(w[passed]) / total
    variance = ((1.0 - eff) ** 2 * np.sum(w[passed] ** 2) + eff**2 * np.sum(w[~passed] ** 2)) / total**2
    return float(eff), float(np.sqrt(variance))


def evaluate(train, other, window_bkg, c, threshold=None):
    """FOMs on `other` and the overtraining test of every model.

    train and other are dicts of y, score, w, bmass and model (the model that gave the score); train holds
    scores of candidates their model trained on, other of candidates it did not. The FOMs are those of all
    of `other`; the working point is its Punzi-optimal threshold, or `threshold` when given. Each model is
    tested on its own candidates (disjoint folds): it passes when the AUC gap between its train and other
    candidates is at most MAX_AUC_GAP or c["auc_gap_sigma"] (AUC_GAP_SIGMA of the tree) times its statistical
    uncertainty, whichever is larger. The weighted KS p-values of the signal and background scores (effective
    sample sizes (sum w)^2 / sum w^2) are a crosscheck only (since 2026-12-02): ks_passed flags both at least
    KS_PVALUE_MIN / the number of models (Bonferroni: a refit of K_FOLDS models is flagged by chance as often as
    one model), and the signal and background efficiencies at the working point are compared. per_model
    holds every model's test; the overtraining numbers at the top level are those of the model with the
    largest AUC gap over its limit, and passed (ks_passed) requires every model to pass (to be unflagged).
    """
    result = figures_of_merit(other["y"], other["score"], other["w"], other["bmass"], window_bkg, c)
    result["working_point"] = result["punzi_threshold"] if threshold is None else float(threshold)
    per_model = []
    models = np.unique(other["model"])
    ks_pvalue_min = settings.KS_PVALUE_MIN / len(models)
    for model in models:
        t, o = ({k: np.asarray(v)[part["model"] == model] for k, v in part.items()} for part in (train, other))
        entry = {"model": int(model), "train_auc": float(roc_auc_score(t["y"], t["score"], sample_weight=t["w"])),
                 "model_auc": float(roc_auc_score(o["y"], o["score"], sample_weight=o["w"]))}
        entry["auc_gap"] = entry["train_auc"] - entry["model_auc"]
        # Hanley-McNeil standard error of each weighted AUC with the effective entries of each class (within
        # 10% of the bootstrap error of the validation AUC); the two AUCs are on disjoint candidates.
        variance = 0.0
        for auc, part in ((entry["train_auc"], t), (entry["model_auc"], o)):
            w = np.asarray(part["w"], dtype=np.float64)
            n_s, n_b = (np.sum(w[part["y"] == label]) ** 2 / np.sum(w[part["y"] == label] ** 2) for label in (1, 0))
            q1, q2 = auc / (2.0 - auc), 2.0 * auc**2 / (1.0 + auc)
            variance += (auc * (1.0 - auc) + (n_s - 1.0) * (q1 - auc**2) + (n_b - 1.0) * (q2 - auc**2)) / (n_s * n_b)
        entry["auc_gap_error"] = float(np.sqrt(variance))
        entry["auc_gap_limit"] = max(settings.MAX_AUC_GAP, c["auc_gap_sigma"] * entry["auc_gap_error"])
        for name, label in (("signal", 1), ("background", 0)):
            in_train, in_other = t["y"] == label, o["y"] == label
            distance = ks_statistic(t["score"][in_train], o["score"][in_other], t["w"][in_train], o["w"][in_other])
            n_a, n_b = (np.sum(w) ** 2 / np.sum(w**2) for w in (np.asarray(t["w"][in_train], np.float64),
                                                                 np.asarray(o["w"][in_other], np.float64)))
            eff_train, err_train = efficiency(t["score"][in_train], t["w"][in_train], result["working_point"])
            eff_other, err_other = efficiency(o["score"][in_other], o["w"][in_other], result["working_point"])
            entry[f"ks_{name}"] = distance
            entry[f"ks_{name}_pvalue"] = float(kolmogorov(np.sqrt(n_a * n_b / (n_a + n_b)) * distance))
            entry[f"{name}_eff_train"] = eff_train
            entry[f"{name}_eff_train_error"] = err_train
            entry[f"{name}_eff"] = eff_other
            entry[f"{name}_eff_error"] = err_other
            entry[f"{name}_eff_pull"] = (eff_train - eff_other) / np.hypot(err_train, err_other)
        entry["passed"] = bool(entry["auc_gap"] <= entry["auc_gap_limit"])
        entry["ks_passed"] = bool(entry["ks_signal_pvalue"] >= ks_pvalue_min and entry["ks_background_pvalue"] >= ks_pvalue_min)
        per_model.append(entry)
    result.update(max(per_model, key=lambda e: e["auc_gap"] / e["auc_gap_limit"]))
    result["passed"] = all(e["passed"] for e in per_model)
    result["ks_passed"] = all(e["ks_passed"] for e in per_model)
    result["per_model"] = per_model
    return result


def refit_overtraining(splits, window_bkg, c, threshold):
    """The overtraining test of a refit (K_FOLDS models, evaluate): every model against all the candidates it
    never trained on, its validation and test folds together. A sample fluctuation of a single fold then counts
    half, while an overtrained model differs from both folds: the ppRef sideband fold 4 (its BtrkLeadPtFrac differs
    from the other folds at p 7e-4 before any training) failed the background KS of the model validated on it
    in every input set, and passes against both folds. The scan trials keep the test against the validation
    fold (one model). splits: train, validation and test dicts of y, w, score, bmass and model."""
    unseen = {k: np.concatenate([splits["validation"][k], splits["test"][k]]) for k in ("y", "w", "score", "bmass", "model")}
    train = {k: splits["train"][k] for k in ("y", "w", "score", "bmass", "model")}
    return evaluate(train, unseen, window_bkg, c, threshold=threshold)


def print_evaluation(label, result):
    print(f"{label}: AUC {result['auc']:.5f}, sigeff {result['sigeff']:.4f}, pauc {result['pauc']:.4f}, "
          f"Punzi FOM {result['punzi']:.6f} at threshold {result['punzi_threshold']:.4f}")
    for e in result["per_model"]:
        print(f"{label}, model {e['model']}: AUC train {e['train_auc']:.5f}, {label.lower()} {e['model_auc']:.5f} (gap "
              f"{e['auc_gap']:+.5f} +- {e['auc_gap_error']:.5f}, limit {e['auc_gap_limit']:.5f}), KS signal "
              f"{e['ks_signal']:.4f} (p {e['ks_signal_pvalue']:.3f}), KS background {e['ks_background']:.4f} "
              f"(p {e['ks_background_pvalue']:.3f}), efficiencies at {result['working_point']:.4f}: signal "
              f"{e['signal_eff_train']:.4f} / {e['signal_eff']:.4f}, background {e['background_eff_train']:.4f} / "
              f"{e['background_eff']:.4f}, {'passed' if e['passed'] else 'FAILED'}{'' if e['ks_passed'] else ' (KS p-value flagged)'}")
    print(f"{label}: overtraining test (AUC gap) {'passed' if result['passed'] else 'FAILED'}, KS crosscheck {'unflagged' if result['ks_passed'] else 'flagged'}")


# =============================================================================
# Uncertainties
# =============================================================================

N_BOOTSTRAP = 200


def bootstrap_foms(y, score, w, bmass, window_bkg, c, n=N_BOOTSTRAP, seed=1):
    """Standard deviation of each FOM over bootstrap resamples of (y, score, w, bmass)."""
    rng = np.random.default_rng(seed)
    values = {fom: [] for fom in FOMS}
    for _ in range(n):
        pick = rng.integers(0, len(y), len(y))
        result = figures_of_merit(y[pick], score[pick], w[pick], bmass[pick], window_bkg, c)
        for fom in FOMS:
            values[fom].append(result[fom])
    return {fom: float(np.std(v)) for fom, v in values.items()}


def paired_gain(new, old, window_bkg, c, n=N_BOOTSTRAP, seed=1):
    """FOM gain of model `new` over model `old` on the same validation candidates, with its
    bootstrap standard deviation. new and old are dicts of y, idx, w, bmass, score; candidates are
    matched by (y, idx). The same resamples are used for both models, so the common
    fluctuations cancel and the gain is much more precise than either FOM."""
    key_new = np.asarray(new["y"], np.int64) * (1 << 40) + np.asarray(new["idx"], np.int64)
    key_old = np.asarray(old["y"], np.int64) * (1 << 40) + np.asarray(old["idx"], np.int64)
    common, pick_new, pick_old = np.intersect1d(key_new, key_old, return_indices=True)
    y, w, m = new["y"][pick_new], new["w"][pick_new], new["bmass"][pick_new]
    s_new, s_old = new["score"][pick_new], old["score"][pick_old]
    gain = {fom: figures_of_merit(y, s_new, w, m, window_bkg, c)[fom] - figures_of_merit(y, s_old, w, m, window_bkg, c)[fom]
            for fom in FOMS}
    rng = np.random.default_rng(seed)
    samples = {fom: [] for fom in FOMS}
    for _ in range(n):
        pick = rng.integers(0, len(y), len(y))
        a = figures_of_merit(y[pick], s_new[pick], w[pick], m[pick], window_bkg, c)
        b = figures_of_merit(y[pick], s_old[pick], w[pick], m[pick], window_bkg, c)
        for fom in FOMS:
            samples[fom].append(a[fom] - b[fom])
    return {fom: {"gain": float(gain[fom]), "sigma": float(np.std(samples[fom]))} for fom in FOMS}, int(len(common))


# =============================================================================
# Sculpting
# =============================================================================

def sculpting(bmass, score, thresholds, c):
    """Background efficiency versus mass on DATA never used for training (in the training
    sidebands, their held-out part).

    For each threshold: a straight line fitted to the efficiency in sculpting_bin bins over
    sculpting_range outside sculpting_excluded (slope relative to the mean efficiency per 100 MeV,
    and chi2/ndf), and the ratio R of the efficiency measured in the gaps (sculpting_gap off the peak
    to the excluded edges, the primary local test) and in the Punzi sidebands to the line's
    prediction there. R = 1 and a small slope mean the classifier keeps the same fraction of
    background next to the peak as far from it. A crosscheck since 2026-12-02: no scan trial and no
    candidate is rejected for it; the scans record R_gap of every trial, the studies show it.
    """
    bmass = np.asarray(bmass, np.float64)
    score = np.asarray(score, np.float64)
    peak = c["peak"]
    low_edge, high_edge = c["sculpting_excluded"]
    distance = np.abs(bmass - peak)
    start, width = c["punzi_sideband_start"], c["punzi_sideband_width"]
    regions = {
        "gap": (distance > c["sculpting_gap"]) & (bmass > low_edge) & (bmass < high_edge),
        "punzi_sidebands": np.any([(side * (bmass - peak) > start) & (side * (bmass - peak) < start + width)
                                   for side in c["punzi_sides"]], axis=0),
    }
    width = c["sculpting_bin"]
    edges = np.concatenate([np.arange(c["sculpting_range"][0], low_edge + 1e-9, width),
                            np.arange(high_edge, c["sculpting_range"][1] + 1e-9, width)])
    bins = [(lo, hi) for lo, hi in zip(edges[:-1], edges[1:]) if not (lo >= low_edge and hi <= high_edge)]
    result = {}
    for name, threshold in thresholds.items():
        passed = score >= threshold
        centers, effs, errs = [], [], []
        for lo, hi in bins:
            inside = (bmass >= lo) & (bmass < hi)
            if inside.sum() < 20:
                continue
            eff = passed[inside].sum() / inside.sum()
            centers.append(0.5 * (lo + hi)); effs.append(eff)
            errs.append(np.sqrt(max(eff * (1.0 - eff), 1.0 / inside.sum()) / inside.sum()))
        centers, effs, errs = map(np.asarray, (centers, effs, errs))
        coeffs, cov = np.polyfit(centers - peak, effs, 1, w=1.0 / errs, cov="unscaled")
        chi2 = float(np.sum(((np.polyval(coeffs, centers - peak) - effs) / errs) ** 2))
        mean_eff = float(np.average(effs, weights=1.0 / errs ** 2))
        entry = {
            "threshold": float(threshold),
            "background_efficiency": mean_eff,
            "slope_per_100MeV_relative": float(coeffs[0] * 0.1 / mean_eff),
            "slope_per_100MeV_relative_error": float(np.sqrt(cov[0, 0]) * 0.1 / mean_eff),
            "chi2_ndf": chi2 / max(len(centers) - 2, 1),
            "fit_bins": int(len(centers)),
            "line": [float(v) for v in coeffs],   # efficiency = line[0] * (m - peak) + line[1]
        }
        for region, mask in regions.items():
            prediction = float(np.mean(np.polyval(coeffs, bmass[mask] - peak)))
            gradient = np.stack([np.mean(bmass[mask] - peak), 1.0])
            prediction_error = float(np.sqrt(gradient @ cov @ gradient))
            eff = passed[mask].sum() / mask.sum()
            err = np.sqrt(max(eff * (1.0 - eff), 1.0 / mask.sum()) / mask.sum())
            ratio = eff / prediction
            entry[f"R_{region}"] = float(ratio)
            # Propagated without dividing by eff: a gap with no passing background (the 5 MeV gaps of the 25-50 MeV
            # sidebands, tight working points) has R = 0 with the binomial error, not a zero error.
            entry[f"R_{region}_error"] = float(np.hypot(err, ratio * prediction_error) / prediction)
            entry[f"{region}_entries"] = int(mask.sum())
        result[name] = entry
    return result


# =============================================================================
# Scores file and study metrics
# =============================================================================

def write_scores(path, splits, sculpt, spectators, metadata):
    """Scores of the K_FOLDS models of one training, the common input of the study metrics.

    splits: {"train"|"validation"|"test": dict of y, w, score, bmass, bpt, idx, model}, every training
            candidate in each (fold_splits: train its score by a model that trained on it, validation by the
            model that stopped on it, test by the model that never saw it)
    sculpt: dict of bmass, bpt, score of every DATA candidate of the skims, by the model of its fold (CWoLa: and fold)
    spectators: {key: dict of w, bpt, score}, by the model of the fold
    metadata: dict written as metadata_json (window_background, features, method, ...)
    """
    with uproot.recreate(path) as out:
        for name, part in splits.items():
            out[name] = {k: np.asarray(part[k]) for k in ("y", "w", "score", "bmass", "bpt", "idx", "model")}
        out["sculpt"] = {k: np.asarray(v, np.float64) for k, v in sculpt.items()}
        for key, part in spectators.items():
            out[f"spectator_{key}"] = {k: np.asarray(part[k], np.float64) for k in ("w", "bpt", "score")}
        out["metadata_json"] = json.dumps(metadata, indent=2, sort_keys=True)


def read_scores(path):
    with uproot.open(path) as f:
        scores = {name.split(";")[0]: f[name].arrays(library="np") for name in f.keys()
                  if f[name].classname.startswith("TTree")}
        scores["metadata"] = json.loads(str(f["metadata_json"]))
    for part in ("train", "validation", "test"):
        scores[part] = {k: (np.asarray(v, np.float64) if k not in ("idx", "model") else np.asarray(v, np.int64))
                        for k, v in scores[part].items()}
    return scores


def study_metrics(scores, c, threshold=None):
    """Every metric of one training (K_FOLDS models) of case c, from its scores file.

    working_point: the Punzi maximum on all signal MC and all DATA, each scored by the model that never saw
    it (punzi_curve on full_sample), the threshold and FOM optimalCUT_X_punzi.C finds for the scored samples; or
    the given threshold, with its Punzi FOM (CWoLa: the maximum of its DATA excess).
    validation: the four FOMs on the validation scores, with bootstrap errors, the overtraining test of every
    model against its validation fold (as in the scans) and the efficiencies at the working point; test: the same
    on the test scores (for the final report only); overtraining: the test of the refit, every model against its
    validation and test folds together (refit_overtraining), which decides whether the refit passes; sculpting at the working point and at twice and half its background
    efficiency (a crosscheck); spectator efficiencies at the working point; pt_dependence: the efficiencies at the working
    point in six Bpt bins (sextiles of the signal MC) of the signal, the spectators and the DATA of the
    training sidebands, the pT dependence the selection must not have.
    """
    # The window background with the current window and sidebands, from all stored DATA.
    window_bkg = window_background(scores["sculpt"]["bmass"], c)
    passing, signal_eff, grid, fom = punzi_curve(*full_sample(scores), window_bkg, c, None if threshold is None else [threshold])
    best = 0 if threshold is not None else int(np.nanargmax(fom))
    working_point = {"threshold": float(grid[best]), "punzi": float(fom[best]), "signal_eff": float(signal_eff[best]),
                     "background_eff": float(passing[best]), "window_background": float(window_bkg * passing[best])}
    # The DATA excess and its significance at the working point in the window of the peak of the case, and at the
    # same cut in that of every other mark of the case (other_peaks; ntmix: the psi(2S) of an X(3872) case and the reverse).
    peaks = peak_excess(scores["sculpt"], c, working_point["threshold"])
    working_point.update(peaks.pop(next(name for name, mass in c["marks"].items() if mass == c["peak"])))
    working_point["other_peaks"] = peaks
    validation = evaluate(scores["train"], scores["validation"], window_bkg, c, threshold=working_point["threshold"])
    validation["errors"] = bootstrap_foms(*(scores["validation"][k] for k in ("y", "score", "w", "bmass")), window_bkg, c)
    test = evaluate(scores["train"], scores["test"], window_bkg, c, threshold=working_point["threshold"])
    overtraining = refit_overtraining(scores, window_bkg, c, working_point["threshold"])
    # Looser and tighter: twice and half the working-point background efficiency, measured on
    # the DATA of the sculpting fit regions.
    bmass, score = scores["sculpt"]["bmass"], scores["sculpt"]["score"]
    fit_region = ((bmass > c["sculpting_range"][0]) & (bmass < c["sculpting_range"][1])
                  & ~((bmass > c["sculpting_excluded"][0]) & (bmass < c["sculpting_excluded"][1])))
    # The thinned DATA counted as often as it was thinned (data_weights).
    background = np.repeat(score[fit_region], data_weights(bmass[fit_region], c))
    eff_wp = float(np.mean(background >= validation["working_point"]))
    thresholds = {
        "looser": float(np.quantile(background, 1.0 - min(2.0 * eff_wp, 1.0))),
        "working_point": validation["working_point"],
        "tighter": float(np.quantile(background, 1.0 - 0.5 * eff_wp)),
    }
    spectators = {}
    for name, part in scores.items():
        if name.startswith("spectator_"):
            eff, err = efficiency(part["score"], part["w"], validation["working_point"])
            spectators[name[len("spectator_"):]] = {"efficiency": eff, "error": err}
    signal = scores["test"]["y"] == 1
    edges = np.quantile(scores["test"]["bpt"][signal], np.linspace(0.0, 1.0, 7))
    if c["pt_range"]:
        edges[[0, -1]] = c["pt_range"]
    sideband = np.any([(bmass > low) & (bmass < high) for low, high in c["training_sidebands"]], axis=0)
    samples = {"signal": (scores["test"]["bpt"][signal], scores["test"]["score"][signal], scores["test"]["w"][signal]),
               **{name[len("spectator_"):]: (part["bpt"], part["score"], part["w"]) for name, part in scores.items()
                  if name.startswith("spectator_")},
               "background": (scores["sculpt"]["bpt"][sideband], score[sideband], np.ones(int(sideband.sum())))}
    pt_dependence = {"edges": [float(e) for e in edges]}
    for name, (bpt, sample_score, w) in samples.items():
        pt_dependence[name] = [efficiency(sample_score[(bpt >= lo) & (bpt < hi)], w[(bpt >= lo) & (bpt < hi)], validation["working_point"])
                               for lo, hi in zip(edges[:-1], edges[1:])]
    return {
        "validation": validation,
        "test": test,
        "overtraining": overtraining,
        "sculpting": sculpting(bmass, score, thresholds, c),
        "spectators": spectators,
        "pt_dependence": pt_dependence,
        "working_point": working_point,
        "window_background": window_bkg,
        "fom_settings": fom_settings(c),
        "metadata": scores["metadata"],
    }
