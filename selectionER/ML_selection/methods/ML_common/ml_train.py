"""The final training of every method, for both strategies (feature study, CWoLa): settings.K_FOLDS models with the best
hyperparameters of the scan (ml_scan.py), each candidate then scored by the model that never saw it.

Model k is tested on fold k, stops early on fold k + 1 and trains on the others (model 0 is the best trial of the scan). Outputs
in the folder of the training:
  <method>_fold<k>.*       the models
  scores.root              the scores of every candidate (ml_fom.write_scores), the input of every metric and of most plots
  training.json            the history of every fold model, step by step
  model_card.json, .txt    the model: inputs, hyperparameters, scan, structure, steps kept
  model.pdf                the model drawn (ml_model_plots.py): network, weights, trees or circuit and kernel, and its response
  training_history.pdf, roc_curve.pdf, feature_importance.pdf, score_distributions.pdf, confusion_matrix.pdf
and, of the feature strategy (measure; CWoLa.measure for the other), metrics.json (ml_fom.study_metrics) with sculpting.pdf,
mass_punzi_cut.pdf, mass_punzi_cut_1percent_cut.pdf, punzi.pdf, pt_dependence.pdf and score_vs_mass.pdf.

    python ml_train.py --case ntmix/<case> --method xgb --scan <folder of the scan> --out <folder>
"""
import argparse
import importlib
import json
import sys
from pathlib import Path

import numpy as np

for folder in ("ML_xgboost", "ML_pytorch", "ML_qml"):   # batch jobs get every module next to this file
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / folder))
import ml_fom
import ml_model_plots
import ml_plots
import ml_samples
from ml_samples import settings

MODULES = {"xgb": "XGB_model", "nn": "NN_model", "qsvm": "QSVM_model"}
SEED = 42
LABELS = ("signal MC", "sideband DATA")   # class 1 and class 0
ROLES = {"test": 0, "validation": 1, "train": 2}   # model k scores fold k + offset in each role


def scores_by_role(module, models, part, role):
    """The score of every candidate of part (x, fold) in a role, and the model that gave it."""
    model_index = (part["fold"] - ROLES[role]) % settings.K_FOLDS
    score = np.empty(len(model_index), np.float32)
    for k, model in enumerate(models):
        score[model_index == k] = module.predict(model, part["x"][model_index == k])
    return score, model_index


def train_folds(c, method, features, summary, candidates, out, pre_cut, labels):
    """The K_FOLDS models on candidates (x, y, w, fold) with the best parameters of the scan (summary: its summary.json), saved
    with their card, history and drawings; labels: the names of class 1 and class 0. Returns the module, the models, their
    histories and the importance share of every input."""
    module = importlib.import_module(MODULES[method])
    params = summary["best_params"]
    out.mkdir(parents=True, exist_ok=True)
    models, histories, importances = [], [], []
    for k in range(settings.K_FOLDS):
        train, validation, _ = ml_fom.fold_splits(candidates, k)
        model, history = module.fit(train, validation, features, params, SEED + k)
        module.save(model, out / module.OUTPUT_MODEL.format(k), features, params)
        importances.append(module.importance(model, validation))
        models.append(model)
        histories.append(history)
        print(f"model {k}: step {history['kept']} of {len(history['step'])} kept, BCE train {history['train_bce'][history['kept'] - 1]:.5f}, "
              f"validation {history['validation_bce'][history['kept'] - 1]:.5f}", flush=True)
    importance = np.mean([i / i.sum() for i in importances], axis=0)
    structures = [module.card(model, params, len(features)) for model in models]
    card = {"method": method, "sample": c["name"], "features": features, "log_features": [f for f in features if f in settings.LOG_FEATURES and method != "xgb"],
            "pre_cut": pre_cut, "signal_weight": settings.SIGNAL_WEIGHT, "params": params, "kept_steps": [h["kept"] for h in histories],
            "validation_bce": [h["validation_bce"][h["kept"] - 1] for h in histories], "structure": [structure for structure, _ in structures],
            "importance": dict(zip(features, importance.tolist())), "importance_method": f"{module.IMPORTANCE}, mean of the fold models",
            "scan": {key: summary[key] for key in ("best_trial", "best_value", "n_trials", "target_trials", "n_pruned", "at_edge")}}
    (out / "model_card.json").write_text(json.dumps(card, indent=1))
    (out / "model_card.txt").write_text("\n".join([f"{key}: {value}" for key, value in card.items()]) + f"\n\n{structures[0][1]}\n")
    (out / "training.json").write_text(json.dumps(histories))
    ml_plots.training_history(histories, out / "training_history.pdf", c)
    ml_plots.feature_importance(importances, features, module.IMPORTANCE, out / "feature_importance.pdf", c)
    ml_model_plots.draw(method, module, models, card, summary, candidates, out / "model.pdf", labels, c)
    return module, models, card


def save_scores(module, models, candidates, data, spectators, metadata, out, cwola=None):
    """scores.root of the models: candidates (the signal MC and the sideband DATA: x, y, w, bmass, bpt, idx, fold) in the three
    roles, the DATA and the spectators by the model that never saw them. cwola: the candidates of a CWoLa training, in trees
    cwola_<role>."""
    splits = {}
    for prefix, part in (("", candidates), *([("cwola_", cwola)] if cwola else [])):
        for role in ROLES:
            score, model = scores_by_role(module, models, part, role)
            splits[f"{prefix}{role}"] = {**{key: part[key] for key in ("y", "w", "bmass", "bpt", "idx")}, "score": score, "model": model}
    sculpt = {**{key: data[key] for key in ("bmass", "bpt", "fold")}, "score": scores_by_role(module, models, data, "test")[0]}
    spectators = {key: {"w": part["w"], "bpt": part["bpt"], "score": scores_by_role(module, models, part, "test")[0]} for key, part in spectators.items()}
    ml_fom.write_scores(out / "scores.root", splits, sculpt, spectators, metadata)


def measure(c, out):
    """metrics.json and the plots of a feature-strategy training from its scores.root."""
    scores = ml_fom.read_scores(out / "scores.root")
    metrics = ml_fom.study_metrics(scores, c)
    (out / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    data, threshold = (scores["sculpt"]["bmass"], scores["sculpt"]["score"]), metrics["working_point"]["threshold"]
    for name in ("validation", "test", "overtraining"):
        ml_fom.print_evaluation(name, metrics[name])
    ml_plots.roc_curve(scores["test"], out / "roc_curve.pdf", c, LABELS)
    ml_plots.score_distributions(scores, threshold, out / "score_distributions.pdf", c)
    ml_plots.confusion_matrix(scores["test"], threshold, out / "confusion_matrix.pdf", c, LABELS)
    ml_plots.sculpting(*data, metrics["sculpting"], out / "sculpting.pdf", "DATA, each candidate by the model of its fold", c)
    ml_plots.punzi_mass(*data, threshold, out / "mass_punzi_cut.pdf", c)
    ml_plots.punzi_mass(*data, threshold, out / "mass_punzi_cut_1percent_cut.pdf", c, ml_plots.fine_variations(data[1], threshold))
    ml_plots.punzi(scores, metrics["window_background"], threshold, out / "punzi.pdf", f"Punzi FOM {metrics['working_point']['punzi']:.5f}", c)
    ml_plots.pt_dependence(metrics, out / "pt_dependence.pdf", "efficiencies at the working point", c)
    ml_plots.score_vs_mass(*data, threshold, out / "score_vs_mass.pdf", "score of the DATA vs Bmass", c)
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", choices=ml_samples.CASES, required=True)
    parser.add_argument("--method", choices=MODULES, required=True)
    parser.add_argument("--scan", type=Path, required=True, help="the folder of the scan (its summary.json: inputs and parameters)")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-candidates", type=int, help="a quick test: at most this many signal and background candidates")
    args = parser.parse_args()
    c, summary = ml_samples.case(args.case), json.loads((args.scan / "summary.json").read_text())
    features = summary["features"]
    ml_plots.scan_history(summary, args.scan / "scan_history.pdf", c)
    data = ml_samples.load_training_data(c, features, args.max_candidates or settings.MAX_SIGNAL[args.method],
                                         args.max_candidates or settings.MAX_BACKGROUND[args.method], SEED, with_spectators=True)
    print(f"{args.case}, {args.method}, {features}: {data['stats']}", flush=True)
    module, models, card = train_folds(c, args.method, features, summary, data["candidates"], args.out, data["pre_cut"], LABELS)
    save_scores(module, models, data["candidates"], data["data"], data["spectators"],
                {**card, "strategy": "feature", "window_background": data["window_background"], "sample_statistics": data["stats"]}, args.out)
    measure(c, args.out)


if __name__ == "__main__":
    main()
