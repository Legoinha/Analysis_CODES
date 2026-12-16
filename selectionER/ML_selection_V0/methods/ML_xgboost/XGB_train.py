import argparse
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import uproot
import xgboost as xgb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from sklearn.metrics import auc as sklearn_auc, confusion_matrix, roc_curve
import sklearn

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ML_common"))
import ml_fom
import ml_samples
import ml_plots
from ml_samples import settings


# =============================================================================
# Configuration
# =============================================================================

# Cases, inputs, pre-cuts and training sidebands are in ML_selection/settings.py; training reads the
# skims made by ML_selection/scripts/make_skims.py. Outputs in xgb_outputs/<tree>/<year>_<fom>/.
# Sample size: settings.MAX_SIGNAL and MAX_BACKGROUND. A training is settings.K_FOLDS models (ml_fom.fold_splits);
# XGBoost has no mass penalty, it is the reference of what the NN's decorrelation costs.
RANDOM_STATE = 42

# XGBoost training controls.
N_ROUNDS       = 1000
EARLY_STOPPING = 100
VERBOSE_EVAL   = 50

# Default hyperparameters, used without --params-json (a scan summary or a JSON dict).
XGB_PARAMS = {
    "colsample_bytree": 0.8,
    "eta": 0.05,
    "eval_metric": "auc",
    "gamma": 0.0,
    "max_depth": 4,
    "min_child_weight": 1.0,
    "nthread": 4,
    "objective": "binary:logistic",
    "reg_alpha": 0.0,
    "reg_lambda": 1.0,
    "subsample": 0.8,
}
# Output files.
OUTPUT_MODEL = 'xgb_X3872_vs_sideband_fold{}.json'   # one per fold model
HISTORY_RANGE = (0.75, 1.0)   # AUC axis of training_history.pdf (CWoLa: its SR-vs-sideband AUC range)
OUTPUT_REPORT = 'training_report.root'
OUTPUT_SCORES = 'scores.root'

CURRENT_CASE = None
CURRENT_FOM = None
CURRENT_FEATURES = None
OUTPUT_DIR = None


# =============================================================================
# Training Workflow
# =============================================================================

def configure_case(case_name, fom, features=None, output_dir=None, pt_range=None):
    """The case, FOM, inputs (default: its production features) and output folder of this run (default:
    xgb_outputs/<tree>/<year>_<fom>)."""
    global CURRENT_CASE, CURRENT_FOM, CURRENT_FEATURES, OUTPUT_DIR
    CURRENT_CASE = ml_samples.case(case_name, pt_range=pt_range)
    CURRENT_FOM = fom
    CURRENT_FEATURES = list(features or CURRENT_CASE["features"])
    OUTPUT_DIR = Path(output_dir or f"xgb_outputs/{CURRENT_CASE['tree']}/{CURRENT_CASE['year']}_{fom}")


def train_model(train, validation, features, params, n_rounds, early_stopping, verbose_eval=VERBOSE_EVAL):
    """One fold model (the feature study and CWoLa alike): trained on train, early stopping on validation (dicts of x, y,
    w), on the last metric of params. Returns the model up to its best iteration, the metrics per round, the best
    iteration and the mean |SHAP| of every input on validation."""
    dtrain, dval = (xgb.DMatrix(part["x"], label=part["y"], weight=part["w"], feature_names=features) for part in (train, validation))
    evals_result = {}
    model = xgb.train(params, dtrain, num_boost_round=n_rounds, evals=[(dtrain, "train"), (dval, "validation")],
                      early_stopping_rounds=early_stopping, evals_result=evals_result, verbose_eval=verbose_eval)
    best_iteration = int(model.best_iteration)
    model = model[: best_iteration + 1]
    return model, evals_result, best_iteration, np.mean(np.abs(model.predict(dval, pred_contribs=True)[:, :-1]), axis=0)


def load_params(path):
    """Hyperparameters, boosting rounds and early stopping from a scan summary or a JSON dict."""
    content = json.loads(Path(path).read_text())
    if "best_params" not in content:
        return content, N_ROUNDS, EARLY_STOPPING
    config = content["config"]
    return content["best_params"], config["n_rounds"], config["early_stopping"]


def parse_args():
    parser = argparse.ArgumentParser(description="Train the XGBoost classifier of one case.")
    parser.add_argument("--case", choices=ml_samples.CASES, required=True, help="<tree>/<year>, e.g. ntKp/PbPb23.")
    parser.add_argument("--fom", choices=ml_fom.FOMS, required=True)
    parser.add_argument("--features", help="Comma-separated inputs (default: the production features of the tree).")
    parser.add_argument("--params-json", help="Scan summary or JSON dict with the hyperparameters.")
    parser.add_argument("--output-dir", help="Output folder (default: xgb_outputs/<tree>/<year>_<fom>).")
    parser.add_argument("--max-signal", type=int, default=settings.MAX_SIGNAL)
    parser.add_argument("--max-background", type=int, default=settings.MAX_BACKGROUND)
    parser.add_argument("--pt-range", nargs=2, type=float, metavar=("LOW", "HIGH"),
                        help="The model of one pT bin: only the candidates with LOW <= Bpt < HIGH.")
    return parser.parse_args()


def main(case_name, fom, features=None, params_json=None, output_dir=None,
         max_signal=settings.MAX_SIGNAL, max_background=settings.MAX_BACKGROUND, pt_range=None):
    configure_case(case_name, fom, features, output_dir, pt_range)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    # The hyperparameters: a scan summary or JSON dict; else the fixed training of the case (settings.FIXED_XGB, early
    # stopping on the validation log loss); else the defaults.
    if params_json:
        params, n_rounds, early_stopping = load_params(params_json)
    elif CURRENT_CASE["fixed_training"]:
        params, n_rounds, early_stopping = settings.FIXED_XGB, settings.FIXED_XGB_ROUNDS, settings.FIXED_XGB_EARLY_STOPPING
    else:
        params, n_rounds, early_stopping = XGB_PARAMS, N_ROUNDS, EARLY_STOPPING

    print("Training case:", CURRENT_CASE["name"])
    print("Model selection FOM:", CURRENT_FOM)
    print("Features:", ", ".join(CURRENT_FEATURES))
    print("Hyperparameters:", params)
    data = ml_samples.load_training_data(CURRENT_CASE, CURRENT_FEATURES, max_signal, max_background,
                                         RANDOM_STATE, with_extras=True)
    window_bkg = data["window_background"]
    print("Pre-cut of the skims:", data["pre_cut"])
    print("Signal / background candidates used:", data["stats"]["signal_used"]["entries"], "/", data["stats"]["background_used"])
    print("Background in the Punzi signal window before the classifier cut:", window_bkg)
    if data["decorrelation"]:
        np.savez(OUTPUT_DIR / settings.DECORRELATION_FILE, **data["decorrelation"])
        print("Inputs mass-decorrelated; map saved to", OUTPUT_DIR / settings.DECORRELATION_FILE)

    candidates, dat = data["candidates"], data["data"]
    k_folds = settings.K_FOLDS

    # Model k: test fold k, early stopping on fold k + 1, trained on the others. It scores, for the scores file,
    # fold k (test), fold k + 1 (validation), fold k + 2 (train, one of its training folds), and the DATA and
    # spectators of fold k: every candidate once per role.
    roles = {"train": [], "validation": [], "test": []}
    sculpt, spectators = [], {key: [] for key in data["spectators"]}
    evals_results, best_iterations, importances, models = [], [], [], []
    for k in range(k_folds):
        print(f"=== model {k} of {k_folds}: test fold {k}, validation fold {(k + 1) % k_folds}")
        tr, va, _ = ml_fom.fold_splits(candidates, k)
        # The model up to the best iteration of the early stopping: it is the one saved and evaluated.
        model, evals_result, best_iteration, importance = train_model(tr, va, CURRENT_FEATURES, params, n_rounds, early_stopping)
        print_train_validation_metric_diff(evals_result)
        for role, fold in (("test", k), ("validation", (k + 1) % k_folds), ("train", (k + 2) % k_folds)):
            part = {name: values[candidates["fold"] == fold] for name, values in candidates.items()}
            roles[role].append({**part, "score": model.predict(xgb.DMatrix(part["x"], feature_names=CURRENT_FEATURES)),
                                "model": np.full(len(part["y"]), k)})
        mine = dat["fold"] == k
        sculpt.append({"bmass": dat["bmass"][mine], "bpt": dat["bpt"][mine],
                       "score": model.predict(xgb.DMatrix(dat["x"][mine], feature_names=CURRENT_FEATURES))})
        for key, part in data["spectators"].items():
            mine = part["fold"] == k
            spectators[key].append({"w": part["w"][mine], "bpt": part["bpt"][mine],
                                    "score": model.predict(xgb.DMatrix(part["x"][mine], feature_names=CURRENT_FEATURES))})
        model.save_model(OUTPUT_DIR / OUTPUT_MODEL.format(k))
        models.append(model)
        # Mean |SHAP| of every input on the validation fold.
        importances.append(importance)
        evals_results.append(evals_result)
        best_iterations.append(best_iteration)
    print("Saved models to", OUTPUT_DIR / OUTPUT_MODEL.format("<k>"))
    save_model_card(models, params, CURRENT_FEATURES, best_iterations, np.mean(importances, axis=0))
    splits = {role: {name: np.concatenate([part[name] for part in parts]) for name in parts[0] if name != "x"}
              for role, parts in roles.items()}
    sculpt = {name: np.concatenate([part[name] for part in sculpt]) for name in sculpt[0]}
    spectators = {key: {name: np.concatenate([part[name] for part in parts]) for name in parts[0]} for key, parts in spectators.items()}
    importance = np.mean(importances, axis=0)

    validation = ml_fom.evaluate(splits["train"], splits["validation"], window_bkg, CURRENT_CASE)
    test = ml_fom.evaluate(splits["train"], splits["test"], window_bkg, CURRENT_CASE, threshold=validation["punzi_threshold"])
    ml_fom.print_evaluation("Validation", validation)
    ml_fom.print_evaluation("Test", test)
    # The verdict of the refit: every model against its validation and test folds together.
    ml_fom.print_evaluation("Validation + test", ml_fom.refit_overtraining(splits, window_bkg, CURRENT_CASE, validation["punzi_threshold"]))
    print(f"Selected FOM {CURRENT_FOM} on validation: {validation[CURRENT_FOM]:.6f}")

    tr, te = splits["train"], splits["test"]
    save_training_history(evals_results, best_iterations)
    save_roc_plot(te["y"], te["score"], te["w"])
    save_shap_importance(importance, CURRENT_FEATURES)
    save_score_distributions(tr["score"], tr["y"], tr["w"], te["score"], te["y"], te["w"], spectators, validation["punzi_threshold"])
    save_confusion_matrix_plot(te["y"], te["score"], validation["punzi_threshold"], te["w"])
    save_training_report(
        best_iterations=best_iterations,
        importance=importance,
        evals_results=evals_results,
        score_train=tr["score"],
        y_train=tr["y"],
        w_train=tr["w"],
        score_test=te["score"],
        y_test=te["y"],
        w_test=te["w"],
        spectators=spectators,
        validation=validation,
        test=test,
        window_bkg=window_bkg,
        pre_cut=data["pre_cut"],
        params=params,
        n_rounds=n_rounds,
        early_stopping=early_stopping,
        max_signal=max_signal,
        max_background=max_background,
        sample_stats=data["stats"],
    )
    ml_fom.write_scores(OUTPUT_DIR / OUTPUT_SCORES, splits, sculpt, spectators, {
                            "method": "xgb", "sample": CURRENT_CASE["name"], "pt_range": CURRENT_CASE["pt_range"], "fom": CURRENT_FOM,
                            "features": CURRENT_FEATURES, "window_background": window_bkg,
                            "pre_cut": data["pre_cut"], "params": params, "random_state": RANDOM_STATE,
                            "best_iterations": best_iterations, "k_folds": k_folds, "decorrelation": CURRENT_CASE["decorrelation"],
                            "importance": dict(zip(CURRENT_FEATURES, (importance / importance.sum()).tolist())),
                            "importance_method": "SHAP (mean |SHAP|, validation fold), mean of the fold models",
                        })
    print("Saved scores to", OUTPUT_DIR / OUTPUT_SCORES)


def print_train_validation_metric_diff(evals_result):
    metric = next(iter(evals_result["train"]))
    final_train = evals_result["train"][metric][-1]
    final_validation = evals_result["validation"][metric][-1]
    print(
        f"Final train-validation {metric.upper()} difference "
        f"(round {len(evals_result['train'][metric]) - 1}): {final_train - final_validation:.6f} "
        f"(train={final_train:.6f}, validation={final_validation:.6f})"
    )


# =============================================================================
# Plot Helpers
# =============================================================================

def save_model_card(models, params, feature_names, best_iterations, importance):
    """model_card.json and model_card.txt in OUTPUT_DIR (user, 2026-12-08: always a file of what the final model is, to
    follow it from case to case; scripts/model_cards.py tabulates them): the inputs with their mean |SHAP| share, the
    hyperparameters, and per fold model its trees (the best iteration + 1) and leaves."""
    frames = [model.trees_to_dataframe() for model in models]
    card = {"method": "xgb", "sample": CURRENT_CASE["name"], "features": list(feature_names), "params": params,
            "importance": dict(zip(feature_names, (np.asarray(importance) / np.sum(importance)).tolist())),
            "trees": [int(b) + 1 for b in best_iterations], "leaves": [int((f["Feature"] == "Leaf").sum()) for f in frames]}
    (OUTPUT_DIR / "model_card.json").write_text(json.dumps(card, indent=1, default=str))
    lines = [f"xgb of {card['sample']}", "inputs (mean |SHAP| share): " + ", ".join(f"{k} {v:.3f}" for k, v in card["importance"].items()),
             "hyperparameters: " + ", ".join(f"{k} {v}" for k, v in sorted(params.items())),
             f"per fold model: trees {card['trees']}, leaves {card['leaves']}"]
    (OUTPUT_DIR / "model_card.txt").write_text("\n".join(lines) + "\n")


def save_training_history(evals_results, best_iterations):
    """Per boosting round of every fold model, training solid, validation dashed, best round dotted: the first eval metric
    (AUC; top, always on HISTORY_RANGE, so that the histories of all candidates compare at a glance) and the last one, that
    of the early stopping (bottom: the log loss, the training loss)."""
    fig, (ax, ax_loss) = plt.subplots(2, 1, figsize=(7, 8), sharex=True)
    for k, (evals_result, best_iteration) in enumerate(zip(evals_results, best_iterations)):
        metric, stopping = list(evals_result["train"])[0], list(evals_result["train"])[-1]
        train_values, validation_values = evals_result["train"][metric], evals_result["validation"][metric]
        rounds = np.arange(1, len(train_values) + 1)
        gap = train_values[best_iteration] - validation_values[best_iteration]
        ax.plot(rounds, train_values, lw=1.5, color=f"C{k}", label=f"model {k}: best round {best_iteration + 1}, gap {gap:.4f}")
        ax.plot(rounds, validation_values, lw=1.5, ls="--", color=f"C{k}")
        ax_loss.plot(rounds, evals_result["train"][stopping], lw=1.5, color=f"C{k}")
        ax_loss.plot(rounds, evals_result["validation"][stopping], lw=1.5, ls="--", color=f"C{k}")
        for axis in (ax, ax_loss):
            axis.axvline(best_iteration + 1, color=f"C{k}", ls=":", lw=1)
    ax.set_ylabel(f"{metric.upper()} (training solid, validation dashed)")
    ax.set_ylim(*HISTORY_RANGE)
    ax.legend(fontsize=8, loc="lower right")
    ax_loss.set_xlabel("Boosting round")
    ax_loss.set_ylabel(f"{stopping} (training solid, validation dashed)")
    for axis in (ax, ax_loss):
        axis.grid(alpha=0.3)
    fig.tight_layout()
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "training_history.pdf")
    plt.close(fig)


def save_roc_plot(y_test, score_test, w_test):
    fpr, tpr, _ = roc_curve(y_test, score_test, sample_weight=w_test)
    roc_auc = sklearn_auc(fpr, tpr)

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot(fpr, tpr, lw=2, label=f"ROC (AUC = {roc_auc:.4f})")
    ax.plot([0, 1], [0, 1], "--", color="gray")
    ax.set_xlabel("Background efficiency")
    ax.set_ylabel("Signal efficiency")
    ax.set_title("ROC Curve")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "roc_curve.pdf")
    plt.close(fig)


def save_shap_importance(mean_abs_shap, feature_names):
    shap_percent = 100.0 * mean_abs_shap / np.sum(mean_abs_shap)
    order = np.argsort(shap_percent)[::-1]
    ordered_features = np.array(feature_names)[order]
    ordered_percent = shap_percent[order]
    cumulative_percent = np.cumsum(ordered_percent)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.barh(ordered_features, cumulative_percent, color="tab:green", alpha=0.35, label="Cumulative")
    ax.scatter(ordered_percent, ordered_features, color="black", zorder=3, label="Individual")
    for feature, individual, cumulative in zip(ordered_features, ordered_percent, cumulative_percent):
        ax.text(cumulative + 1.0, feature, f"{cumulative:.1f}%", va="center", fontsize=8)
        ax.text(individual + 1.0, feature, f"{individual:.1f}%", va="center", fontsize=8, color="black")
    ax.invert_yaxis()
    ax.set_xlabel("SHAP importance [%]")
    ax.set_title("Cumulative Feature Importance (SHAP)")
    ax.set_xlim(0.0, 108.0)
    ax.grid(axis="x", alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "shap_importance.pdf")
    plt.close(fig)


SPECTATOR_STYLES = (("gold", "--"), ("tab:purple", ":"), ("tab:green", "-."))


def save_score_distributions(score_train, y_train, w_train, score_test, y_test, w_test, spectators, threshold):
    """Normalized signal and background scores, train and test, with the prompt spectator MC samples of the
    case (not the nonprompt ones), the working point (threshold, dashed) and the test-train difference."""
    bins = np.linspace(0.0, 1.0, 21)
    bin_centers = 0.5 * (bins[1:] + bins[:-1])
    fig, (ax, ax_diff) = plt.subplots(
        2,
        1,
        figsize=(7, 7),
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05},
    )
    hists, ks = {}, {}
    for name, label in (("signal", 1), ("background", 0)):
        in_train, in_test = y_train == label, y_test == label
        for split, scores, weights, mask in (("train", score_train, w_train, in_train), ("test", score_test, w_test, in_test)):
            hists[name, split] = np.histogram(scores[mask], bins=bins, weights=weights[mask] / np.sum(weights[mask]))[0]
        ks[name] = ml_fom.ks_statistic(score_train[in_train], score_test[in_test], w_train[in_train], w_test[in_test])

    for name, color in (("signal", "tab:orange"), ("background", "tab:blue")):
        ax.stairs(hists[name, "train"], bins, lw=2, color=color, label=f"{name.capitalize()} train")
        ax.stairs(hists[name, "test"], bins, fill=True, alpha=0.25, color=color, label=f"{name.capitalize()} test")
        train = hists[name, "train"]
        difference = np.where(train > 0, 100.0 * (hists[name, "test"] - train) / np.where(train > 0, train, 1.0), np.nan)
        ax_diff.plot(bin_centers, difference, marker="o", ms=3, lw=1.5, color=color, label=name.capitalize())
    prompt = {key: part for key, part in spectators.items() if not key.endswith("_nonprompt")}
    for (key, part), (color, style) in zip(prompt.items(), SPECTATOR_STYLES):
        ax.hist(part["score"], bins=bins, weights=part["w"] / np.sum(part["w"]), histtype="step", lw=2, linestyle=style,
                color=color, label=CURRENT_CASE["inputs"][key]["label"])
    for axis in (ax, ax_diff):
        axis.axvline(threshold, color="black", ls="--", lw=1, label=f"working point: score >= {threshold:.4f}" if axis is ax else None)
    ax_diff.axhline(0.0, color="gray", lw=1)

    ax.set_ylabel("Normalized entries")
    ax.set_title("Score Distributions")
    ax.grid(alpha=0.3)
    distribution_legend = ax.legend(fontsize=9, loc="upper left")
    ax.add_artist(distribution_legend)
    ks_handles = [
        Line2D([], [], linestyle="none", label=f"Signal: {ks['signal']:.4f}"),
        Line2D([], [], linestyle="none", label=f"Background: {ks['background']:.4f}"),
    ]
    ax.legend(
        handles=ks_handles,
        fontsize=9,
        title="Weighted KS",
        title_fontsize=9,
        loc="upper left",
        bbox_to_anchor=(0.48, 1.0),
        handlelength=0,
        handletextpad=0,
    )
    ax_diff.set_xlabel("XGB score")
    ax_diff.set_ylabel("(test-train)/train [%]")
    ax_diff.grid(alpha=0.3)
    ax_diff.legend(fontsize=8, loc="best")
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "score_distributions.pdf")
    plt.close(fig)


def save_confusion_matrix_plot(y_test, score_test, threshold, w_test):
    y_pred = (score_test >= threshold).astype(int)
    cm = confusion_matrix(y_test, y_pred, sample_weight=w_test, labels=[0, 1])

    fig, ax = plt.subplots(figsize=(5, 4))
    im = ax.imshow(cm, cmap="Blues")
    ax.set_xticks([0, 1])
    ax.set_yticks([0, 1])
    ax.set_xticklabels(["Pred. bkg", "Pred. sig"])
    ax.set_yticklabels(["True bkg", "True sig"])
    ax.set_title(f"Confusion Matrix (thr = {threshold:.3f})")
    for i in range(2):
        for j in range(2):
            ax.text(j, i, f"{cm[i, j]:.3f}", ha="center", va="center", color="black")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "confusion_matrix.pdf")
    plt.close(fig)


# =============================================================================
# Persistent Training Report
# =============================================================================

def save_training_report(
    best_iterations,
    importance,
    evals_results,
    score_train,
    y_train,
    w_train,
    score_test,
    y_test,
    w_test,
    spectators,
    validation,
    test,
    window_bkg,
    pre_cut,
    params,
    n_rounds,
    early_stopping,
    max_signal,
    max_background,
    sample_stats,
):
    threshold = validation["punzi_threshold"]
    signal_train = y_train == 1
    signal_test = y_test == 1
    background_train = y_train == 0
    background_test = y_test == 0
    fpr, tpr, roc_thresholds = roc_curve(y_test, score_test, sample_weight=w_test)
    cm = confusion_matrix(y_test, (score_test >= threshold).astype(np.int8), sample_weight=w_test, labels=[0, 1])

    mean_abs_shap = importance
    shap_fraction = mean_abs_shap / np.sum(mean_abs_shap)

    bins = np.linspace(0.0, 1.0, 26)
    score_histograms = {"bin_low": bins[:-1], "bin_high": bins[1:]}
    for name, scores, weights in (
        ("signal_train", score_train[signal_train], w_train[signal_train]),
        ("background_train", score_train[background_train], w_train[background_train]),
        ("signal_test", score_test[signal_test], w_test[signal_test]),
        ("background_test", score_test[background_test], w_test[background_test]),
    ) + tuple((f"spectator_{key}", part["score"], part["w"]) for key, part in spectators.items()):
        weights = np.asarray(weights, dtype=np.float64)
        score_histograms[name] = np.histogram(scores, bins=bins, weights=weights / np.sum(weights))[0]

    metric_name = next(iter(evals_results[0]["train"]))
    metadata = {
        "format_version": 2,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "host": platform.node(),
        "python_version": sys.version,
        "package_versions": {
            "numpy": np.__version__,
            "uproot": uproot.__version__,
            "xgboost": xgb.__version__,
            "scikit_learn": sklearn.__version__,
        },
        "sample": CURRENT_CASE["name"],
        "pt_range": CURRENT_CASE["pt_range"],
        "fom": CURRENT_FOM,
        "fom_settings": ml_fom.fom_settings(CURRENT_CASE),
        "window_background": window_bkg,
        "skims": {key: part["skim"] for key, part in CURRENT_CASE["inputs"].items()},
        "trees": {key: part["tree"] for key, part in CURRENT_CASE["inputs"].items()},
        "features": list(CURRENT_FEATURES),
        "signal_cut": pre_cut,
        "background_sideband_cut": CURRENT_CASE["training_sideband_cut"],
        "mc_weight_branch": settings.MC_WEIGHT_BRANCH,
        "class_weighting": "pThat-weighted signal and unit-weight data, normalized to equal class sums",
        "random_state": RANDOM_STATE,
        "max_signal": max_signal,
        "max_background": max_background,
        "n_rounds": n_rounds,
        "early_stopping": early_stopping,
        "xgb_params": params,
        "model_file": OUTPUT_MODEL,
        "k_folds": settings.K_FOLDS,
        "best_iterations": best_iterations,
        "report_file": OUTPUT_REPORT,
        "sample_statistics": sample_stats,
    }
    # validation_*: model selection (train vs validation); test_*: final check (train vs test)
    # at the validation working point.
    metrics = {f"validation_{name}": float(value) for name, value in validation.items() if name != "per_model"}
    metrics.update({f"test_{name}": float(value) for name, value in test.items() if name != "per_model"})
    metrics.update({
        "train_entries": float(len(y_train)),
        "test_entries": float(len(y_test)),
        "train_weight_sum": float(np.sum(w_train)),
        "test_weight_sum": float(np.sum(w_test)),
    })

    report_path = OUTPUT_DIR / OUTPUT_REPORT
    with uproot.recreate(report_path) as report:
        report["metadata_json"] = json.dumps(metadata, indent=2, sort_keys=True)
        report["metrics"] = {name: np.asarray([value], dtype=np.float64) for name, value in metrics.items()}
        report["training_history"] = {
            "model": np.concatenate([np.full(len(e["train"][metric_name]), k, dtype=np.int32) for k, e in enumerate(evals_results)]),
            "round": np.concatenate([np.arange(1, len(e["train"][metric_name]) + 1, dtype=np.int32) for e in evals_results]),
            **{f"{split}_{metric_name}": np.concatenate([np.asarray(e[split][metric_name], dtype=np.float64) for e in evals_results])
               for split in ("train", "validation")},
        }
        report["roc_curve"] = {
            "false_positive_rate": np.asarray(fpr, dtype=np.float64),
            "true_positive_rate": np.asarray(tpr, dtype=np.float64),
            "threshold": np.asarray(roc_thresholds, dtype=np.float64),
        }
        report["confusion_matrix"] = {
            "true_class": np.repeat(np.asarray([0, 1], dtype=np.int8), 2),
            "predicted_class": np.tile(np.asarray([0, 1], dtype=np.int8), 2),
            "weighted_count": np.asarray(cm, dtype=np.float64).reshape(-1),
        }
        report["feature_importance"] = {
            "feature_index": np.arange(len(CURRENT_FEATURES), dtype=np.int32),
            "mean_abs_shap": np.asarray(mean_abs_shap, dtype=np.float64),
            "shap_fraction": np.asarray(shap_fraction, dtype=np.float64),
        }
        report["feature_names_json"] = json.dumps(CURRENT_FEATURES)
        report["score_distributions"] = {
            name: np.asarray(values, dtype=np.float64)
            for name, values in score_histograms.items()
        }
    print("Saved training report to", report_path)


# =============================================================================
# Script Entry Point
# =============================================================================

if __name__ == "__main__":
    args = parse_args()
    main(args.case, args.fom, args.features.split(",") if args.features else None, args.params_json,
         args.output_dir, args.max_signal, args.max_background, args.pt_range)
