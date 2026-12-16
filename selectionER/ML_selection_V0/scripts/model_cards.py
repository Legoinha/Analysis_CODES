#!/usr/bin/env python3
"""The model cards of the final trainings side by side (user, 2026-12-08: how the final NN, XGB or circuit changes from
case to case): every model_card.json of the feature study (feature_study/<tree>/<case>/<method>/fullPOOL/<set>/refit/,
NN_train.save_model_card, XGB_train.save_model_card) and of CWoLa (cwola/<tree>/<case>_pt<range>/<method>/<target>/<set>/),
one row each, the hyperparameters and the structure (trainable parameters, trees and leaves per fold model, qubits, gates,
kernel) as columns, in model_cards/<tree>.csv, sorted by method, case, set.

    python3 model_cards.py [--tree ntmix]
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ML = Path(__file__).resolve().parent.parent


def row(path, source, case, method, target, set_name):
    card = json.loads(path.read_text())
    entry = {"source": source, "case": case, "method": method, "target": target, "set": set_name, "inputs": len(card["features"]),
             "features": " ".join(card["features"]), **{f"p_{k}": v for k, v in card["params"].items() if not isinstance(v, (list, dict))}}
    if card["method"] == "xgb":
        entry.update(trees_mean=float(np.mean(card["trees"])), leaves_mean=float(np.mean(card["leaves"])),
                     top_input=max(card["importance"], key=card["importance"].get))
    else:
        entry.update(trainable_parameters=card["trainable_parameters"], epochs_mean=float(np.mean(card["best_epochs"])))
    for k, v in card.get("circuit", {}).items():
        entry[f"c_{k}"] = " ".join(v) if isinstance(v, list) else (" ".join(f"{g}:{n}" for g, n in v.items()) if isinstance(v, dict) else v)
    entry["card"] = str(path.relative_to(ML))
    return entry


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tree", default="ntmix")
    args = parser.parse_args()
    rows = [row(p, "feature", p.parts[-7], p.parts[-6], "", p.parts[-3])
            for p in sorted((ML / "feature_study" / args.tree).glob("*/*/fullPOOL/*/refit/model_card.json"))]
    rows += [row(p, "cwola", p.parts[-6], p.parts[-5], p.parts[-4], p.parts[-2])
             for p in sorted((ML / "cwola" / args.tree).glob("*/*/*/*/model_card.json"))]
    table = pd.DataFrame(rows).sort_values(["source", "method", "case", "target", "set"])
    out = ML / "model_cards" / f"{args.tree}.csv"
    out.parent.mkdir(exist_ok=True)
    table.to_csv(out, index=False)
    print(f"{len(table)} model cards -> {out}")


if __name__ == "__main__":
    main()
