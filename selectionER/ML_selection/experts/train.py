"""Final training of one expert: python -m experts.train <case> <strategy> <target> <expert>.

The tuned parameters (tuning/best.json), one model per fold k: trained on the three other folds, validated (early
stopping, Platt) on fold k+1, tested on fold k. Every candidate of the five input files is scored by the model of its
fold (EvtNo % 5, the downstream rule), so every training row gets an out-of-fold score. Writes <run>/training/:
model_fold<k>.joblib, history_fold<k>.json, scores.npz (the score of every candidate of each input, in file order),
metrics.json and the plots training.pdf, performance.pdf, physics.pdf, inputs.pdf, punzi_mass.pdf and
punzi_mass_pt<bin>.pdf."""
import importlib
import json
import sys

import joblib
import numpy as np

from experts import common, metrics, plots
from experts.common import settings
import ml_fom  # ML_common, put on the path by experts.common

OWN_N = 100000         # training rows each fold model scores, for its train-vs-test comparison
IMPORTANCE_N = 100000  # test rows of the permutation importance


def report(out, c, strategy, table, samples, scores, histories, own, importance, title):
    """metrics.json and the plots of one set of scores (own: per fold the scored training rows; importance: per fold the
    permutation importance; either may be None)."""
    p = common.table_scores(table, scores)
    features = settings.EXPERT_FEATURES[strategy]
    y, w, fold = table["y"], table["w"], table["fold"]
    data, signal = samples["data"], samples["signal"]
    mass, score = data["mass"][data["cut"]], scores["data"][data["cut"]]
    folds = []
    for k in range(common.K):
        test = fold == k
        entry = {"k": k, "test_bce": metrics.bce(y[test], p[test], w[test]), "test_auc": metrics.auc(y[test], p[test], w[test]), "size": histories[k]["size"]}
        if own is not None:
            rows, s = own[k]
            entry.update(train_bce=metrics.bce(y[rows], s, w[rows]), train_auc=metrics.auc(y[rows], s, w[rows]))
            for label in (1, 0):
                a, b = y[rows] == label, test & (y == label)
                entry[f"ks_label{label}"], entry[f"ks_label{label}_p"] = metrics.ks(s[a], p[b], w[rows][a], w[b])
        folds.append(entry)
    sideband = common.regions(c, mass)[1]
    # The Punzi scan in each pT bin of the case (its own working point per bin, as optimalCUT_X_punzi.C does).
    bins = np.asarray(c["pt_bins"])
    names = [f"{lo:g}-{hi:g}" for lo, hi in zip(bins[:-1], bins[1:])]
    index = {kind: np.clip(np.digitize(s["pt"], bins) - 1, 0, len(names) - 1) for kind, s in samples.items()}
    index["table"] = np.clip(np.digitize(table["pt"], bins) - 1, 0, len(names) - 1)
    mc_w, mc_score, mc_mass = signal["w"][signal["cut"]], scores["signal"][signal["cut"]], signal["mass"][signal["cut"]]
    data_bin, mc_bin = index["data"][data["cut"]], index["signal"][signal["cut"]]
    scans, punzis = [], []
    for b in range(len(names)):
        d, m = data_bin == b, mc_bin == b
        scan = metrics.z_scan(score[d], mass[d], c)
        passing, mc_efficiency, _, fom = ml_fom.punzi_curve(np.r_[np.ones(m.sum()), np.zeros(d.sum())], np.r_[mc_score[m], score[d]], np.r_[mc_w[m], np.ones(d.sum())],
                                                           np.r_[mc_mass[m], mass[d]], ml_fom.window_background(mass[d], c), c, scan["threshold"])
        scans.append(scan)
        punzis.append({"fom": fom, "signal_mc": mc_efficiency, "sidebands": passing, "top": int(np.nanargmax(fom))})
    punzi_thresholds = np.array([s["threshold"][p["top"]] for s, p in zip(scans, punzis)])
    # The cuts of the checks, a threshold per pT bin: feature, the Punzi working points; CWoLa (MC-free), the pT-inclusive cuts
    # keeping 10 %, 1 %, 0.1 % of the sideband DATA. margins: per cut, the score minus the threshold of its pT bin (passes: >= 0).
    if strategy == "feature":
        cuts, main = {"Punzi": punzi_thresholds}, "Punzi"
    else:
        cuts, main = {text: np.full(len(names), np.quantile(score[sideband], 1 - e)) for text, e in metrics.SIDEBAND_EFFICIENCIES.items()}, "1%"
    margins = {text: {**{kind: scores[kind] - t[index[kind]] for kind in samples}, "table": p - t[index["table"]]} for text, t in cuts.items()}
    efficiency = {text: float(np.mean(margins[text]["data"][data["cut"]][sideband] >= 0)) for text in cuts}
    mc = "" if strategy == "feature" else "_comparison"
    cut_metrics = {}
    for text, t in cuts.items():
        margin, mc_passed = margins[text]["data"][data["cut"]], margins[text]["signal"][signal["cut"]] >= 0
        cut_metrics[text] = {"thresholds": dict(zip(names, t.tolist())), "sideband_efficiency": efficiency[text],
                             "mass_learning": metrics.mass_learning(margin, mass, c, efficiency[text]),
                             "signal_mc_efficiency" + mc: float(np.sum(mc_w * mc_passed) / np.sum(mc_w)),
                             "sculpting": ml_fom.sculpting(mass, margin, {text: 0.0}, c)[text],
                             "pt_bins": {name: {"sideband_efficiency": float(np.mean(margin[sideband & (data_bin == b)] >= 0)),
                                                "signal_mc_efficiency" + mc: float(np.sum(mc_w[mc_bin == b] * mc_passed[mc_bin == b]) / np.sum(mc_w[mc_bin == b]))}
                                         for b, name in enumerate(names)}}
    result = {
        "strategy": strategy, "mc_role": "signal of the training" if strategy == "feature" else "comparison only", "features": features,
        "signal_weight": settings.EXPERT_SIGNAL_WEIGHT,
        "rows": {"label1": int(np.sum(y == 1)), "label0": int(np.sum(y == 0)), "label1_effective": float(np.sum(w[y == 1]) ** 2 / np.sum(w[y == 1] ** 2))},
        "folds": folds,
        "out_of_fold": {"bce": metrics.bce(y, p, w), "auc": metrics.auc(y, p, w), "partial_auc_5%": metrics.partial_auc(y, p, w),
                        "brier": float(np.sum(w * (p - y) ** 2) / np.sum(w)), "background_at_signal_efficiency": metrics.background_at(y, p, w)},
        "cuts": cut_metrics,
        "punzi_maximum" + mc: {name: {"punzi": float(q["fom"][q["top"]]), "threshold": float(s["threshold"][q["top"]]),
                                      "sideband_efficiency": float(s["sideband_efficiency"][q["top"]]), "signal_mc_efficiency": float(q["signal_mc"][q["top"]])}
                               for name, s, q in zip(names, scans, punzis)},
    }
    inclusive = metrics.z_scan(score, mass, c) if strategy == "cwola" else None  # CWoLa: the signal-region excess along its pT-inclusive cuts
    if strategy == "cwola":
        best = int(np.nanargmax(np.where(inclusive["background"] >= 10, inclusive["z"], np.nan)))
        result["z_scan_maximum"] = {key: float(value[best]) for key, value in inclusive.items()}
    if importance is not None:
        result["importance"] = {f: {"d_bce": float(np.mean(importance[:, j, 0])), "d_bce_std": float(np.std(importance[:, j, 0])),
                                    "d_auc": float(np.mean(importance[:, j, 1])), "d_auc_std": float(np.std(importance[:, j, 1]))}
                                for j, f in enumerate(features)}
    common.write_json(out / "metrics.json", result)
    plots.training(out / "training.pdf", histories, features, title)
    plots.performance(out / "performance.pdf", c, table, p, own, importance, samples, scores, strategy, features, title)
    plots.physics(out / "physics.pdf", c, strategy, samples, scores, margins, main, names, scans, punzis, inclusive, title)
    plots.inputs(out / "inputs.pdf", table, margins[main]["table"] >= 0, main, strategy, features, title)
    plots.punzi_mass(out / "punzi_mass.pdf", c, mass, score, punzi_thresholds[data_bin], strategy, f"{title} · pT {bins[0]:g}-{bins[-1]:g} GeV, each bin at its own cut")
    for b, name in enumerate(names):
        d = data_bin == b
        plots.punzi_mass(out / f"punzi_mass_pt{name}.pdf", c, mass[d], score[d], np.full(d.sum(), punzi_thresholds[b]), strategy, f"{title} · pT {name} GeV")


def checks(module, models, table):
    """Per fold model: its scores on OWN_N of its training rows (train-vs-test checks) and the permutation importance on
    IMPORTANCE_N of its test rows."""
    rng = np.random.default_rng(common.SEED)
    own, importance = [], []
    for k, model in enumerate(models):
        train_rows, _, test_rows = common.split(table, k)
        rows = np.sort(rng.choice(np.flatnonzero(train_rows), min(OWN_N, train_rows.sum()), replace=False))
        own.append((rows, module.predict(model, table["x"][rows])))
        test = np.sort(rng.choice(np.flatnonzero(test_rows), min(IMPORTANCE_N, test_rows.sum()), replace=False))
        importance.append(metrics.importance(lambda x: module.predict(model, x), table["x"][test], table["y"][test], table["w"][test], common.SEED + k))
    return own, np.array(importance)


def main(name, strategy, target, expert):
    c, table, samples = common.load(name, strategy, target)
    module = importlib.import_module(f"experts.{expert}")
    run = common.run_dir(name, strategy, target, expert)
    params = json.loads((run / "tuning" / "best.json").read_text())["params"]
    out = run / "training"
    out.mkdir(parents=True, exist_ok=True)
    scores = {kind: np.empty(len(s["fold"]), np.float32) for kind, s in samples.items()}
    histories, models = [], []
    for k in range(common.K):
        train_rows, valid_rows, _ = common.split(table, k)
        model, history = module.fit(params, common.rows(table, train_rows), common.rows(table, valid_rows), common.SEED + k)
        joblib.dump(model, out / f"model_fold{k}.joblib")
        common.write_json(out / f"history_fold{k}.json", history)
        histories.append(history)
        models.append(model)
        for kind, s in samples.items():
            mine = s["fold"] == k
            scores[kind][mine] = module.predict(model, s["x"][mine])
        print(f"fold {k}: done (model size {history['size']})", flush=True)
    np.savez(out / "scores.npz", **scores)
    own, importance = checks(module, models, table)
    report(out, c, strategy, table, samples, scores, histories, own, importance, common.title(name, strategy, target, expert))


if __name__ == "__main__":
    main(*sys.argv[1:])
