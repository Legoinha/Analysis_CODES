"""Stacking of the experts: python -m experts.combine <case> <strategy> <target> comb (the output's expert name).

A logistic regression on the logits of the experts' scores (settings.EXPERT_COMBINE, standardized, training weights),
one per fold k: fitted on the out-of-fold scores of the table rows outside fold k, applied to every candidate of fold k
(the same fold rule), so the combined scores are out-of-fold too. Written as the expert "comb" (training/scores.npz,
model_fold<k>.joblib, history_fold<k>.json with the coefficients, metrics.json and the plots of train.report), which
score.py takes."""
import sys

import joblib
import numpy as np
from scipy.special import logit
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from experts import common, metrics, train
from experts.common import settings


def main(name, strategy, target, expert):
    c, table, samples = common.load(name, strategy, target)
    parts = {e: np.load(common.run_dir(name, strategy, target, e) / "training" / "scores.npz") for e in settings.EXPERT_COMBINE}
    inputs = {kind: np.stack([logit(np.clip(parts[e][kind], metrics.EPS, 1 - metrics.EPS)) for e in parts], axis=1) for kind in common.KINDS}
    x = np.stack([logit(np.clip(common.table_scores(table, parts[e]), metrics.EPS, 1 - metrics.EPS)) for e in parts], axis=1)
    scores = {kind: np.empty(len(samples[kind]["fold"]), np.float32) for kind in common.KINDS}
    out = common.run_dir(name, strategy, target, expert) / "training"
    out.mkdir(parents=True, exist_ok=True)
    histories = []
    for k in range(common.K):
        rows = table["fold"] != k
        model = make_pipeline(StandardScaler(), LogisticRegression()).fit(x[rows], table["y"][rows], logisticregression__sample_weight=table["w"][rows])
        for kind in common.KINDS:
            mine = samples[kind]["fold"] == k
            scores[kind][mine] = model.predict_proba(inputs[kind][mine])[:, 1]
        joblib.dump(model, out / f"model_fold{k}.joblib")
        histories.append({"size": len(parts), "names": list(parts), "coefficients": model[-1].coef_[0].tolist(), "intercept": float(model[-1].intercept_[0])})
        common.write_json(out / f"history_fold{k}.json", histories[-1])
    np.savez(out / "scores.npz", **scores)
    train.report(out, c, strategy, table, samples, scores, histories, None, None, common.title(name, strategy, target, expert))


if __name__ == "__main__":
    main(*sys.argv[1:])
