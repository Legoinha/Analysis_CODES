"""The Punzi figure of merit and the mass-sculpting check of a classifier score, for the experts (experts/train.py).

- window_background: the background in the Punzi signal window before any classifier cut, from the DATA in the Punzi sidebands,
- punzi_curve: the Punzi FOM e_S / S_min(B) (a = settings.PUNZI_A, b = settings.PUNZI_B) versus the score threshold,
- sculpting: the background efficiency versus mass on DATA, the check that a cut does not shape the mass spectrum.

optimalCUT_X_punzi.C uses the same Punzi definition (window, sidebands, S_min, PUNZI_MIN_BACKGROUND) on the scored samples.
The mass regions are those of the case dict c (ml_samples.case): peak, punzi_half_width, punzi_sideband_start,
punzi_sideband_width, punzi_sides (-1 below the peak, +1 above) and the sculpting_* regions.
"""
import sys
from pathlib import Path

import numpy as np

# settings.py is in ML_selection/.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import settings


def window_background(bmass, c):
    """Background expected in the Punzi signal window from DATA candidates after the pre-ML cut:
    the count in the Punzi sidebands next to the window (on the punzi_sides of the peak), scaled to its
    width. The same estimate as optimalCUT_X_punzi.C without a classifier cut."""
    offset = np.asarray(bmass, dtype=np.float64) - c["peak"]
    start, width, sides = c["punzi_sideband_start"], c["punzi_sideband_width"], c["punzi_sides"]
    in_sidebands = np.any([(side * offset > start) & (side * offset < start + width) for side in sides], axis=0)
    return float(np.sum(in_sidebands)) * c["punzi_half_width"] / width * 2 / len(sides)


def punzi_curve(y, score, w, bmass, window_bkg, c, thresholds):
    """The Punzi FOM of optimalCUT_X_punzi.C at the given thresholds (score >= threshold): the signal efficiency
    (y = 1, weights w), and B = the background (y = 0) candidates of the Punzi sidebands of case c that pass, scaled
    to the window. window_bkg is B before the cut (window_background), so B = window_bkg x the passing fraction of
    the sideband background; with all DATA as the background this is exactly the count of optimalCUT_X_punzi.C.
    Returns that fraction, the signal efficiency, the thresholds and the FOM, NaN where fewer than
    PUNZI_MIN_BACKGROUND sideband candidates pass (B would rest on a handful of candidates)."""
    y, score, w = (np.asarray(a, np.float64) for a in (y, score, w))
    offset = np.asarray(bmass, np.float64) - c["peak"]
    start, width = c["punzi_sideband_start"], c["punzi_sideband_width"]
    signal = y == 1
    sideband = (y == 0) & np.any([(side * offset > start) & (side * offset < start + width) for side in c["punzi_sides"]], axis=0)
    # Weighted fraction of the signal (sideband) candidates with score >= each threshold.
    fractions = []
    for mask, weight in ((signal, w[signal]), (sideband, np.ones(sideband.sum()))):
        order = np.argsort(score[mask])
        cumulative = np.concatenate([[0.0], np.cumsum(weight[order])])
        fractions.append((cumulative[-1] - cumulative[np.searchsorted(score[mask][order], thresholds, side="left")]) / cumulative[-1])
    efficiency, passing = fractions
    background = window_bkg * passing
    sqrt_b = np.sqrt(background)
    a, b = settings.PUNZI_A, settings.PUNZI_B
    s_min = b**2 / 2.0 + a * sqrt_b + b / 2.0 * np.sqrt(b**2 + 4.0 * a * sqrt_b + 4.0 * background)
    fom = np.where(passing * sideband.sum() >= settings.PUNZI_MIN_BACKGROUND, efficiency / s_min, np.nan)
    return passing, efficiency, thresholds, fom


def sculpting(bmass, score, thresholds, c):
    """Background efficiency versus mass on DATA, each candidate scored by a model that did not train on it.

    For each threshold (thresholds: {name: threshold}): a straight line fitted to the efficiency in sculpting_bin bins over
    sculpting_range outside sculpting_excluded (slope relative to the mean efficiency per 100 MeV,
    and chi2/ndf), and the ratio R of the efficiency measured in the gaps (sculpting_gap off the peak
    to the excluded edges, the primary local test) and in the Punzi sidebands to the line's
    prediction there. R = 1 and a small slope mean the classifier keeps the same fraction of
    background next to the peak as far from it. A crosscheck: it is recorded, it rejects nothing.
    """
    bmass = np.asarray(bmass, np.float64)
    score = np.asarray(score, np.float64)
    peak = c["peak"]
    low_edge, high_edge = c["sculpting_excluded"]
    distance = np.abs(bmass - peak)
    start, width = c["punzi_sideband_start"], c["punzi_sideband_width"]
    regions = {
        "gap": (distance > c["sculpting_gap"]) & (bmass > low_edge) & (bmass < high_edge),
        "punzi_sidebands": np.any([(side * (bmass - peak) > start) & (side * (bmass - peak) < start + width)
                                   for side in c["punzi_sides"]], axis=0),
    }
    width = c["sculpting_bin"]
    edges = np.concatenate([np.arange(c["sculpting_range"][0], low_edge + 1e-9, width), np.arange(high_edge, c["sculpting_range"][1] + 1e-9, width)])
    bins = [(lo, hi) for lo, hi in zip(edges[:-1], edges[1:]) if not (lo >= low_edge and hi <= high_edge)]
    result = {}
    for name, threshold in thresholds.items():
        passed = score >= threshold
        centers, effs, errs = [], [], []
        for lo, hi in bins:
            inside = (bmass >= lo) & (bmass < hi)
            if inside.sum() < 20:
                continue
            eff = passed[inside].sum() / inside.sum()
            centers.append(0.5 * (lo + hi)); effs.append(eff)
            errs.append(np.sqrt(max(eff * (1.0 - eff), 1.0 / inside.sum()) / inside.sum()))
        centers, effs, errs = map(np.asarray, (centers, effs, errs))
        coeffs, cov = np.polyfit(centers - peak, effs, 1, w=1.0 / errs, cov="unscaled")
        chi2 = float(np.sum(((np.polyval(coeffs, centers - peak) - effs) / errs) ** 2))
        mean_eff = float(np.average(effs, weights=1.0 / errs ** 2))
        entry = {
            "threshold": float(threshold),
            "background_efficiency": mean_eff,
            "slope_per_100MeV_relative": float(coeffs[0] * 0.1 / mean_eff),
            "slope_per_100MeV_relative_error": float(np.sqrt(cov[0, 0]) * 0.1 / mean_eff),
            "chi2_ndf": chi2 / max(len(centers) - 2, 1),
            "fit_bins": int(len(centers)),
            "line": [float(v) for v in coeffs],   # efficiency = line[0] * (m - peak) + line[1]
        }
        for region, mask in regions.items():
            prediction = float(np.mean(np.polyval(coeffs, bmass[mask] - peak)))
            gradient = np.stack([np.mean(bmass[mask] - peak), 1.0])
            prediction_error = float(np.sqrt(gradient @ cov @ gradient))
            eff = passed[mask].sum() / mask.sum()
            err = np.sqrt(max(eff * (1.0 - eff), 1.0 / mask.sum()) / mask.sum())
            ratio = eff / prediction
            entry[f"R_{region}"] = float(ratio)
            # Propagated without dividing by eff: a region with no passing background (a narrow gap at a tight
            # working point) has R = 0 with the binomial error, not a zero error.
            entry[f"R_{region}_error"] = float(np.hypot(err, ratio * prediction_error) / prediction)
            entry[f"{region}_entries"] = int(mask.sum())
        result[name] = entry
    return result
