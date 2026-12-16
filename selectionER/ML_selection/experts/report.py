"""Rebuild metrics.json and the plots of a finished training from its saved products, without refitting:
python -m experts.report <case> <strategy> <target> <expert>.

Reads training/: scores.npz, history_fold<k>.json and (experts, not comb) model_fold<k>.joblib, whose fold models
give again the train-vs-test checks and the permutation importance (train.checks)."""
import importlib
import json
import sys

import joblib
import numpy as np

from experts import common, train


def main(name, strategy, target, expert):
    c, table, samples = common.load(name, strategy, target)
    out = common.run_dir(name, strategy, target, expert) / "training"
    scores = dict(np.load(out / "scores.npz"))
    histories = [json.loads((out / f"history_fold{k}.json").read_text()) for k in range(common.K)]
    own, importance = None, None
    if expert != "comb":
        models = [joblib.load(out / f"model_fold{k}.joblib") for k in range(common.K)]
        own, importance = train.checks(importlib.import_module(f"experts.{expert}"), models, table)
    train.report(out, c, strategy, table, samples, scores, histories, own, importance, common.title(name, strategy, target, expert))


if __name__ == "__main__":
    main(*sys.argv[1:])
