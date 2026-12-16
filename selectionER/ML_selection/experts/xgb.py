"""Expert XGB: gradient-boosted trees (xgboost, hist) on the raw inputs. Weighted logloss, early stopping on the
validation logloss (the best round is kept). Every round logs the logloss (= BCE) and AUC of the validation rows and of
common.MONITOR_N training rows. In the final training (not in the tuning trials) the history also holds the importance:
the total gain and the mean |SHAP| on SHAP_N validation rows."""
import os

import numpy as np
import xgboost as xgb

from experts import common

ROUNDS = 5000
EARLY_STOPPING = 100
SHAP_N = 10000


def space(trial):
    return {"max_depth": trial.suggest_int("max_depth", 2, 10), "eta": trial.suggest_float("eta", 0.005, 0.3, log=True),
            "min_child_weight": trial.suggest_float("min_child_weight", 0.1, 1000, log=True), "gamma": trial.suggest_float("gamma", 0.0, 10.0),
            "subsample": trial.suggest_float("subsample", 0.5, 1.0), "colsample_bytree": trial.suggest_float("colsample_bytree", 0.4, 1.0),
            "reg_lambda": trial.suggest_float("reg_lambda", 1e-3, 100, log=True), "reg_alpha": trial.suggest_float("reg_alpha", 1e-3, 10, log=True),
            "max_bin": trial.suggest_categorical("max_bin", [64, 128, 256, 512])}


def fit(params, train, valid, seed, trial=None):
    monitor = np.random.default_rng(seed).choice(len(train["y"]), min(common.MONITOR_N, len(train["y"])), replace=False)
    dtrain, dvalid = (xgb.DMatrix(s["x"], label=s["y"], weight=s["w"]) for s in (train, valid))
    dmonitor = xgb.DMatrix(train["x"][monitor], label=train["y"][monitor], weight=train["w"][monitor])
    log = {}
    booster = xgb.train({"objective": "binary:logistic", "eval_metric": ["auc", "logloss"], "tree_method": "hist", "seed": seed,
                         "nthread": int(os.environ["OMP_NUM_THREADS"]), **params},
                        dtrain, ROUNDS, evals=[(dmonitor, "train"), (dvalid, "valid")], early_stopping_rounds=EARLY_STOPPING, evals_result=log, verbose_eval=False)
    best = booster.best_iteration
    booster = booster[:best + 1]
    curve = [{"round": i + 1, "train_bce": log["train"]["logloss"][i], "valid_bce": log["valid"]["logloss"][i], "train_auc": log["train"]["auc"][i],
              "valid_auc": log["valid"]["auc"][i]} for i in range(len(log["train"]["logloss"]))]
    history = {"curve": curve, "size": best + 1}
    if trial is None:
        pick = np.random.default_rng(seed).choice(len(valid["y"]), min(SHAP_N, len(valid["y"])), replace=False)
        shap = booster.predict(xgb.DMatrix(valid["x"][pick]), pred_contribs=True)[:, :-1]
        gain = booster.get_score(importance_type="total_gain")
        history["importance"] = {"gain": [gain.get(f"f{j}", 0.0) for j in range(train["x"].shape[1])], "shap": np.abs(shap).mean(axis=0).tolist()}
    return {"booster": booster}, history


def predict(model, x):
    return model["booster"].predict(xgb.DMatrix(x))
