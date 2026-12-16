#!/usr/bin/env python3
"""Correlation matrices of the feature-strategy expert inputs (ML_selection/settings.py EXPERT_FEATURES) and Bmass in the training
populations of an ntmix case, read from its flat files after its pre-cut: DATA in the training sidebands
(background), and the signal MC weighted with pThatreweight (signal). Informative only.

Usage, in the LCG view:  python3 correlation_dataMC.py                      every case of EXPERT_CASES and its _psi2s twin
                         python3 correlation_dataMC.py ntmix/ppRef_10pt_y24_5chi2P_Q015_psi2s
Output: <tree>/<year>/corr_<tree>_<year>_data_sidebands.pdf and corr_<tree>_<year>_mc_signal.pdf
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ML_selection" / "methods" / "ML_common"))
import ml_samples
import settings


def draw(arrays, weights, variables, title, path, label):
    """The weighted correlation matrix of `variables`, with its values written in the cells."""
    x = np.column_stack([np.asarray(arrays[name], np.float64) for name in variables])
    centered = x - np.average(x, axis=0, weights=weights)
    covariance = (centered * weights[:, None]).T @ centered / weights.sum()
    sigma = np.sqrt(np.diag(covariance))
    matrix = covariance / np.outer(sigma, sigma)
    fig, ax = plt.subplots(figsize=(0.6 * len(variables) + 3, 0.55 * len(variables) + 3))
    image = ax.imshow(matrix, cmap="coolwarm", vmin=-1.0, vmax=1.0)
    ax.set_xticks(range(len(variables)))
    ax.set_yticks(range(len(variables)))
    ax.set_xticklabels(variables, rotation=45, ha="right")
    ax.set_yticklabels(variables)
    ax.set_title(title, fontsize=14, fontweight="bold")
    for i in range(len(variables)):
        for j in range(len(variables)):
            ax.text(j, i, f"{matrix[i, j]:.2f}", ha="center", va="center", fontsize=8)
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.text(0.004, 0.996, label, ha="left", va="top", fontsize=10, fontweight="bold", bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "0.5"})
    fig.savefig(path)
    plt.close(fig)
    print("Saved", path)


def main(name):
    c = ml_samples.case(name)
    variables = settings.EXPERT_FEATURES["feature"] + ["Bmass"]
    cut_names = [n for n in ml_samples.CUT_NAMES.findall(c["pre_cut"]) if n not in ml_samples.CUT_FUNCTIONS]
    label = f"{c['tree']} {c['year']}"
    out = HERE / c["tree"] / c["year"]
    out.mkdir(parents=True, exist_ok=True)
    stem = f"corr_{c['tree']}_{c['year']}"
    data = ml_samples.read_branches(c["inputs"]["data"]["file"], c["inputs"]["data"]["tree"], ml_samples.source_branches(variables + cut_names))[1]
    ml_samples.add_computed_features(data, variables)
    bmass = np.asarray(data["Bmass"], np.float64)
    keep = ml_samples.cut_mask(data, c["pre_cut"]) & np.any([(bmass > low) & (bmass < high) for low, high in c["training_sidebands"]], axis=0)
    data = {key: values[keep] for key, values in data.items()}
    draw(data, np.ones(int(keep.sum())), variables, f"{label} DATA training sidebands ({int(keep.sum())} candidates)", out / f"{stem}_data_sidebands.pdf", label)
    signal = c["inputs"]["signal"]
    mc = ml_samples.read_branches(signal["file"], signal["tree"], ml_samples.source_branches(variables + cut_names + [settings.MC_WEIGHT_BRANCH]))[1]
    ml_samples.add_computed_features(mc, variables)
    keep = ml_samples.cut_mask(mc, c["pre_cut"])
    mc = {key: values[keep] for key, values in mc.items()}
    draw(mc, np.asarray(mc[settings.MC_WEIGHT_BRANCH], np.float64), variables, f"{label} {signal['label']}, pThat-weighted ({int(keep.sum())} candidates)",
         out / f"{stem}_mc_signal.pdf", label)


if __name__ == "__main__":
    for name in sys.argv[1:] or [f"ntmix/{case}{suffix}" for case in settings.EXPERT_CASES for suffix in ("", "_psi2s")]:
        main(name)
