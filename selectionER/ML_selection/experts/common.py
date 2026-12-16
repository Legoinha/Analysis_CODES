"""Shared by every stage: the settings, the case of a (case, target), the training table of a (case, strategy, target),
the fold roles and the output folders.

Targets are never mixed: X3872 uses the case as named in settings.CASES, PSI2S its "_psi2s" twin (psi(2S) peak, signal
region and sidebands, psi(2S) MC as signal). Strategies:
  feature  label 1 = the target's prompt MC (weight pThatreweight), label 0 = the target's DATA sidebands.
  cwola    label 1 = DATA in the target's signal region, label 0 = DATA in its sidebands. The MC is read too, but only
           for comparisons (dashed in the plots, "_comparison" entries of metrics.json): no loss, choice or metric
           that decides anything uses it.
Background is always DATA sidebands. The label-1 class weighs settings.EXPERT_SIGNAL_WEIGHT times the label-0 class
(the weights have mean 1). Folds: EvtNo % K_FOLDS, the rule of the downstream scoring; model k is tested on fold k,
validated on fold k+1 and trained on the other three; the tuning uses model 0's split, so fold 0 stays unseen until
the final training."""
import json
import sys
from pathlib import Path

import numpy as np

ML = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ML / "methods" / "ML_common"))
import ml_samples  # noqa: E402
import settings  # noqa: E402

RESULTS = ML / "results"
TARGETS = {"X3872": "", "PSI2S": "_psi2s"}
KINDS = ("data", "signal", "signal_nonprompt", "spectator", "spectator_nonprompt")
K = settings.K_FOLDS
SEED = 1
MONITOR_N = 200000  # training rows evaluated for the train side of the curves and of the tuning metrics


def case(name, target):
    return ml_samples.case(f"ntmix/{name}{TARGETS[target]}")


def run_dir(name, strategy, target, expert):
    return RESULTS / strategy / name / target / expert


def read(c, kind, features):
    """Every candidate of one input file of the case, in file order: the features (n, len(features)), mass, pT, centrality, fold,
    year (DATAyear, or MCsample for MC), the MC weight (1 for DATA) and whether it passes the case's pre-cut."""
    source = c["inputs"][kind]
    mc = kind != "data"
    cut_names = [name for name in ml_samples.CUT_NAMES.findall(c["pre_cut"]) if name not in ml_samples.CUT_FUNCTIONS]
    extra = ["MCsample", settings.MC_WEIGHT_BRANCH] if mc else ["DATAyear"]
    n, a = ml_samples.read_branches(source["file"], source["tree"], ml_samples.source_branches(features) + ["Bmass", "Bpt", "CentBin", "EvtNo"] + extra + cut_names)
    ml_samples.add_computed_features(a, features)
    return {"x": np.stack([a[f] for f in features], axis=1).astype(np.float32), "mass": a["Bmass"].astype(np.float64),
            "pt": a["Bpt"].astype(np.float32), "cent": a["CentBin"].astype(np.float32), "fold": (a["EvtNo"].astype(np.uint64) % K).astype(np.int8),
            "year": a["MCsample" if mc else "DATAyear"].astype(np.int32),
            "w": a[settings.MC_WEIGHT_BRANCH].astype(np.float64) if mc else np.ones(n), "cut": ml_samples.cut_mask(a, c["pre_cut"])}


def regions(c, mass):
    """(signal region, training sidebands) masks of masses."""
    return np.abs(mass - c["peak"]) < c["punzi_half_width"], np.any([(mass > lo) & (mass < hi) for lo, hi in c["training_sidebands"]], axis=0)


def load(name, strategy, target):
    """(case, table, samples). samples: the five input files of the case (read). table: the training rows of the
    strategy (x, y, w, mass, pt, cent, year, fold), with kind and row locating each one in samples."""
    c = case(name, target)
    samples = {kind: read(c, kind, settings.EXPERT_FEATURES[strategy]) for kind in KINDS}
    data = samples["data"]
    region, sideband = regions(c, data["mass"])
    signal = ("signal", np.flatnonzero(samples["signal"]["cut"])) if strategy == "feature" else ("data", np.flatnonzero(data["cut"] & region))
    parts = [(1, *signal), (0, "data", np.flatnonzero(data["cut"] & sideband))]
    table = {key: np.concatenate([samples[kind][key][rows] for _, kind, rows in parts]) for key in ("x", "w", "mass", "pt", "cent", "year", "fold")}
    table["y"] = np.concatenate([np.full(len(rows), label, np.int8) for label, _, rows in parts])
    table["kind"] = np.concatenate([np.full(len(rows), kind) for _, kind, rows in parts])
    table["row"] = np.concatenate([rows for _, _, rows in parts])
    k = settings.EXPERT_SIGNAL_WEIGHT
    for label, share in ((1, k / (1 + k)), (0, 1 / (1 + k))):
        mine = table["y"] == label
        table["w"][mine] *= share * len(mine) / table["w"][mine].sum()
    print(f"{name} {strategy} {target}: label 1 {np.sum(table['y'] == 1)}, label 0 {np.sum(table['y'] == 0)} rows", flush=True)
    return c, table, samples


def split(table, k):
    """(train, valid, test) row masks of model k."""
    fold = table["fold"]
    return (fold != k) & (fold != (k + 1) % K), fold == (k + 1) % K, fold == k


def rows(table, mask):
    return {key: value[mask] for key, value in table.items()}


def table_scores(table, scores):
    """The score of every table row, taken from the per-file scores."""
    out = np.empty(len(table["y"]), np.float32)
    for kind in np.unique(table["kind"]):
        mine = table["kind"] == kind
        out[mine] = scores[kind][table["row"][mine]]
    return out


def write_json(path, value):
    path.write_text(json.dumps(value, indent=1, default=float))


def title(name, strategy, target, expert):
    return f"{expert} · {strategy} · {target} · {name}"
