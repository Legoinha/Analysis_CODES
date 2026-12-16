"""Metrics of a score, the same for every expert. Classifier metrics are weighted with the training weights (label 1
weighs settings.EXPERT_SIGNAL_WEIGHT times label 0). The mass checks use DATA only: the reference cuts keep a fraction
of the sideband DATA, so they mean the same for both strategies and never need MC."""
import numpy as np
from scipy.special import kolmogorov
from sklearn.metrics import roc_auc_score, roc_curve

from experts.common import regions

EPS = 1e-7
SIGNAL_EFFICIENCIES = (0.95, 0.9, 0.8, 0.7, 0.5, 0.3, 0.1)
SIDEBAND_EFFICIENCIES = {"10%": 0.1, "1%": 0.01, "0.1%": 0.001}


def bce(y, p, w):
    p = np.clip(p, EPS, 1 - EPS)
    return float(-np.sum(w * (y * np.log(p) + (1 - y) * np.log(1 - p))) / np.sum(w))


def auc(y, p, w):
    return float(roc_auc_score(y, p, sample_weight=w))


def partial_auc(y, p, w, max_background=0.05):
    """The area under the ROC up to a background efficiency of max_background, divided by it (1 = perfect)."""
    fpr, tpr, _ = roc_curve(y, p, sample_weight=w)
    grid = np.linspace(0, max_background, 501)
    return float(np.trapezoid(np.interp(grid, fpr, tpr), grid) / max_background)


def background_at(y, p, w):
    """The background efficiency at each signal efficiency of SIGNAL_EFFICIENCIES."""
    s, b = y == 1, y == 0
    order = np.argsort(p[s])
    quantile = np.cumsum(w[s][order]) / np.sum(w[s])
    return {f"{e:g}": float(np.sum(w[b] * (p[b] >= np.interp(1 - e, quantile, p[s][order]))) / np.sum(w[b])) for e in SIGNAL_EFFICIENCIES}


def ks(a, b, wa, wb):
    """Weighted Kolmogorov-Smirnov distance of two samples and its p-value (with their effective sizes)."""
    grid = np.sort(np.concatenate([a, b]))
    cdfs = []
    for x, w in ((a, wa), (b, wb)):
        order = np.argsort(x)
        cdfs.append(np.concatenate([[0.0], np.cumsum(w[order])])[np.searchsorted(x[order], grid, side="right")] / np.sum(w))
    distance = float(np.max(np.abs(cdfs[0] - cdfs[1])))
    na, nb = (np.sum(w) ** 2 / np.sum(w ** 2) for w in (wa, wb))
    return distance, float(kolmogorov(np.sqrt(na * nb / (na + nb)) * distance))


def calibration(y, p, w, bins=20):
    """(mean score, weighted fraction of label 1, weight) per score bin."""
    index = np.clip((p * bins).astype(int), 0, bins - 1)
    weight = np.bincount(index, w, bins)
    return np.bincount(index, w * p, bins) / weight, np.bincount(index, w * y, bins) / weight, weight


def importance(predict, x, y, w, seed):
    """Permutation importance per input: (BCE increase, AUC drop) when that input is shuffled."""
    rng = np.random.default_rng(seed)
    p = predict(x)
    out = []
    for j in range(x.shape[1]):
        shuffled = x.copy()
        shuffled[:, j] = rng.permutation(shuffled[:, j])
        q = predict(shuffled)
        out.append((bce(y, q, w) - bce(y, p, w), auc(y, p, w) - auc(y, q, w)))
    return out


def mass_learning(score, mass, c, efficiency=0.1):
    """Sideband DATA efficiency in the inner half of the sidebands over the outer half, at the cut keeping efficiency of
    all sidebands: 1 when the score does not depend on the mass there, above 1 when it favours masses near the peak.
    Returns the ratio, its Poisson error (from the passing counts) and the passing counts inner and outer."""
    sideband = regions(c, mass)[1]
    inner = np.abs(mass - c["peak"]) < c["punzi_sideband_start"] + c["punzi_sideband_width"] / 2
    passed = score >= np.quantile(score[sideband], 1 - efficiency)
    n_inner, n_outer = passed[sideband & inner].sum(), passed[sideband & ~inner].sum()
    ratio = (n_inner / np.sum(sideband & inner)) / (n_outer / np.sum(sideband & ~inner))
    return {"ratio": float(ratio), "error": float(ratio * np.sqrt(1 / n_inner + 1 / n_outer)), "inner": int(n_inner), "outer": int(n_outer)}


def z_scan(score, mass, c, points=300):
    """DATA only, along cuts keeping 100 % down to 1e-6 of the sideband DATA (in practice the maxima stop where too few
    sideband candidates pass: B >= 10 for Z, PUNZI_MIN_BACKGROUND for the Punzi FOM): the signal-region count N passing, the
    background B = r x the passing sideband count with r = N/N_sidebands before the cut, and Z = (N - B) / sqrt(B (1 + r)),
    the variance of B included. Its maximum over the cuts is biased upward: for a score with no information it is about
    1.5 (90 % quantile 2.5, 99 % 3.3-3.9, from toys at the ppRef and PbPb2326 sizes)."""
    region, sideband = regions(c, mass)
    efficiency = np.logspace(0, -6, points)
    sr, sb = np.sort(score[region]), np.sort(score[sideband])
    threshold = np.quantile(sb, 1 - efficiency)
    n = len(sr) - np.searchsorted(sr, threshold)
    r = len(sr) / len(sb)
    b = (len(sb) - np.searchsorted(sb, threshold)) * r
    return {"sideband_efficiency": efficiency, "threshold": threshold, "signal_region": n, "background": b, "z": (n - b) / np.sqrt(b * (1 + r))}
