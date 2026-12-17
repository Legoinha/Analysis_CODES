"""The gradient-boosted trees (xgb): xgboost on the raw inputs, log loss (the weighted BCE), early stopping on the log loss of
the validation fold. The scan chooses how a tree grows: depthwise, level by level down to max_depth; or lossguide, always the
split with the largest gain, up to max_leaves (deep and narrow where the signal is). The interface of every method (ML_common/ml_train.py, MODELS):
  suggest_params(trial, n_features)     the search space of the scans
  fit(train, validation, features, params, seed, report)   one model: train and validation are dicts of x, y, w. Returns the
                                        model at its best step and its history: per step the BCE and AUC of the validation fold and
                                        of MONITOR_N training candidates, and kept, the best step (counted from 1)
  predict(model, x), importance(model, part), save(model, path, features, params), load(path)
"""
import os

import numpy as np
import xgboost as xgb

from ml_samples import settings

OUTPUT_MODEL = "xgb_fold{}.json"
IMPORTANCE = "mean |SHAP| of the validation fold"
MONITOR_N = 200000
SHAP_N = 50000


def suggest_params(trial, n_features):
    params = {"grow_policy": trial.suggest_categorical("grow_policy", ["depthwise", "lossguide"]),
              "eta": trial.suggest_float("eta", 0.01, 0.3, log=True),
              "min_child_weight": trial.suggest_float("min_child_weight", 0.1, 1000.0, log=True),
              "gamma": trial.suggest_float("gamma", 0.0, 10.0),
              "subsample": trial.suggest_float("subsample", 0.4, 1.0),
              "colsample_bytree": trial.suggest_float("colsample_bytree", 0.4, 1.0),
              "colsample_bynode": trial.suggest_float("colsample_bynode", 0.4, 1.0),
              "reg_lambda": trial.suggest_float("reg_lambda", 1e-3, 100.0, log=True),
              "reg_alpha": trial.suggest_float("reg_alpha", 1e-3, 10.0, log=True),
              "max_bin": trial.suggest_categorical("max_bin", [64, 128, 256, 512])}
    if params["grow_policy"] == "depthwise":
        return {**params, "max_depth": trial.suggest_int("max_depth", 2, 10)}
    return {**params, "max_depth": 0, "max_leaves": trial.suggest_int("max_leaves", 4, 256, log=True)}


def fit(train, validation, features, params, seed, report=None):
    """report (a scan): no AUC per round. The rounds are not reported, a trial is never pruned: boosting stops by itself."""
    monitor = np.random.default_rng(seed).permutation(len(train["y"]))[:MONITOR_N]
    dtrain, dvalidation, dmonitor = (xgb.DMatrix(part["x"][rows], label=part["y"][rows], weight=part["w"][rows], feature_names=features)
                                     for part, rows in ((train, slice(None)), (validation, slice(None)), (train, monitor)))
    log = {}
    model = xgb.train({"objective": "binary:logistic", "eval_metric": ["logloss"] if report else ["auc", "logloss"], "tree_method": "hist",
                       "seed": seed, "nthread": int(os.environ.get("OMP_NUM_THREADS", 4)), **params},
                      dtrain, settings.MAX_STEPS["xgb"], evals=[(dmonitor, "train"), (dvalidation, "validation")],
                      early_stopping_rounds=settings.EARLY_STOPPING["xgb"], evals_result=log, verbose_eval=False)
    kept = model.best_iteration + 1
    history = {"step": list(range(1, len(log["train"]["logloss"]) + 1)), "kept": kept,
               **{f"{part}_{name}": values for part in log for name, values in (("bce", log[part]["logloss"]), ("auc", log[part].get("auc"))) if values}}
    return model[:kept], history


def predict(model, x):
    return model.predict(xgb.DMatrix(x, feature_names=model.feature_names))


def importance(model, part):
    rows = np.random.default_rng(1).permutation(len(part["y"]))[:SHAP_N]
    shap = model.predict(xgb.DMatrix(part["x"][rows], feature_names=model.feature_names), pred_contribs=True)[:, :-1]
    return np.mean(np.abs(shap), axis=0)


def save(model, path, features, params):
    model.save_model(path)


def load(path):
    model = xgb.Booster(model_file=str(path))
    return model, model.feature_names


def card(model, params, n_features):
    """The structure of one fold model for the model card, and the text of its card."""
    trees = model.trees_to_dataframe()
    leaves = trees["Feature"] == "Leaf"
    return {"trees": int(trees["Tree"].nunique()), "leaves": int(leaves.sum()), "splits": int((~leaves).sum())}, ""
