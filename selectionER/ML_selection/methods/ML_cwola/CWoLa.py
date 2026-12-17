"""CWoLa (classification without labels, arXiv:1902.02634): the selection of a case trained on DATA alone.

The classifier separates the DATA of the signal window of the target (the signal region, SR: class 1) from the DATA of the
sidebands (class 0), with the methods, the loss, the scan and the k-fold training of the feature strategy (ml_scan.py,
ml_train.py), on the same candidates and mass regions (ml_samples.case). If the background looks the same in the two regions,
the only difference to learn is the signal. No MC enters the training, the scan or the cut: it is scored afterwards, as a
reference.

Where the background inputs depend on the mass, the classifier can separate the regions without any signal. Recorded for every
trial of the scan and for the final models, and only flagged: mass_enrichment, how much the inner half of the sidebands is
enriched over the outer half (0 if the score does not know the mass; mass_flag above CWOLA_MASS_FLAG), and R_gap.

The cut, from the DATA alone (cross_fit): for each fold, the fraction of the sideband DATA to keep is chosen where the counting
Z = (N - B) / sqrt(B) of the other folds is maximal, B being the sideband DATA passing the cut times the SR / sideband ratio
before it; N and B are then summed over the folds. Its counting Z is calibrated with background-only toys (null_toys), and the
excess quoted is that of a fit of the mass spectrum with the SR masked (background_fit, significance). Where the background score
depends on the mass, the counting Z and the toys are wrong (they call it an excess) and only the fit holds. The figures and the
common metrics use one cut for all folds, at the median of the fold fractions.

    python CWoLa.py scan    --case ntmix/<case> --method xgb --features <inputs> --out <folder of the scan> [--trials 3]
    python CWoLa.py train   --case ntmix/<case> --method xgb --scan <folder of the scan> --out <folder>
    python CWoLa.py measure --case ntmix/<case> --out <folder>        the metrics and plots again, from scores.root

Outputs of train: those of ml_train.py, with
  metrics.json            ml_fom.study_metrics (signal MC against sideband DATA) at the cut, and "cwola": the SR-sideband BCE and
                          AUC of every fold model, the mass enrichment, the working point, the excess at CWOLA_SB_EFFICIENCIES
  score_distributions.pdf SR and sideband DATA, training and test, and the MC, on the fraction of the sidebands each score keeps
  punzi.pdf               the counting Z of the DATA, the Punzi FOM of the signal MC (reference) and the efficiencies along the scan
  data_excess.pdf         the mass spectrum at several cuts and its efficiency per mass bin (flat: no mass dependence; a narrow
                          peak: the resonance; a hump around the SR: the mass learned), and the toys
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from scipy.stats import norm
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ML_common"))   # batch jobs get every module next to this file
import ml_fom
import ml_plots
import ml_samples
import ml_scan
import ml_train
from ml_plots import BACKGROUND, GRAY, SIGNAL
from ml_samples import settings

LABELS = ("signal-region DATA", "sideband DATA")


def training_candidates(data, maximum):
    """The candidates of the training, the SR and sideband DATA (data: ml_samples.read_sample), a random subset of at most
    maximum, with the class weights: x, y (1: SR), w, bmass, bpt, fold and idx (the skim entry)."""
    rows = np.flatnonzero(data["window"] | data["sideband"])
    if len(rows) > maximum:
        rows = np.sort(np.random.default_rng(ml_train.SEED).choice(rows, maximum, replace=False))
    y = data["window"][rows]
    w = np.empty(len(rows), np.float32)
    w[y], w[~y] = ml_samples.class_weights(np.ones(y.sum()), np.ones((~y).sum()))
    return {**{key: data[key][rows] for key in ("x", "bmass", "bpt", "fold")}, "y": y.astype(np.float32), "w": w, "idx": rows}


NO_SEPARATION = float(np.log(settings.SIGNAL_WEIGHT + 1.0) - settings.SIGNAL_WEIGHT / (settings.SIGNAL_WEIGHT + 1.0) * np.log(settings.SIGNAL_WEIGHT))   # the BCE of a constant score


def bce_gain(part):
    """How much lower the BCE of the scores is than that of the best constant score (NO_SEPARATION), with its statistical error.
    A gain within its error: nothing to tell the two regions apart was learned."""
    y, w = np.asarray(part["y"], np.float64), np.asarray(part["w"], np.float64)
    p, p0 = np.clip(np.asarray(part["score"], np.float64), 1e-7, 1.0 - 1e-7), np.sum(w * y) / np.sum(w)
    gain = np.where(y == 1, np.log(p / p0), np.log((1.0 - p) / (1.0 - p0)))
    mean = np.sum(w * gain) / np.sum(w)
    return float(mean), float(np.sqrt(np.sum((w * (gain - mean)) ** 2)) / np.sum(w))


def enrichment(score, inside, outside):
    """How much more the candidates inside than outside pass the cuts keeping the fractions CWOLA_ENRICHMENT_RANGE of the outside
    ones: (N_in - r N_out) / sqrt(r N_out), r = N_in / N_out before the cut, its mean over 20 cuts. 0 when the score does not
    tell the two apart."""
    s_in, s_out = np.sort(score[inside]), np.sort(score[outside])
    thresholds = np.quantile(s_out, 1.0 - np.geomspace(*settings.CWOLA_ENRICHMENT_RANGE, 20))
    n_in, n_out = (len(values) - np.searchsorted(values, thresholds, side="left") for values in (s_in, s_out))
    r = len(s_in) / len(s_out)
    return float(np.mean((n_in - r * n_out) / np.sqrt(r * n_out)))


def mass_checks(bmass, score, c):
    """The enrichment of the SR over the sidebands, and of the inner half of the sidebands over the outer half (mass_enrichment)."""
    offset = np.abs(bmass - c["peak"])
    start, width = c["punzi_sideband_start"], c["punzi_sideband_width"]
    inner, outer = (offset > start) & (offset < start + 0.5 * width), (offset >= start + 0.5 * width) & (offset < start + width)
    mass = enrichment(score, inner, outer)
    return {"enrichment": enrichment(score, offset < c["punzi_half_width"], inner | outer), "mass_enrichment": mass, "mass_flag": bool(mass > settings.CWOLA_MASS_FLAG)}


# =============================================================================
# Cut and excess
# =============================================================================

def sideband_table(score, fold, sideband, folds, grid):
    """The cuts of a scan on the DATA of folds: the thresholds keeping each fraction of grid of its sideband DATA (1: no cut),
    and the sideband candidates each keeps."""
    values = np.sort(score[sideband & np.isin(fold, folds)])
    thresholds = np.where(grid >= 1.0, 0.0, np.quantile(values, 1.0 - grid))
    return {"folds": folds, "efficiency": grid, "threshold": thresholds, "passing": len(values) - np.searchsorted(values, thresholds, side="left"), "sideband": len(values)}


def z_scan(table, sr):
    """The excess in the SR at every cut of table (sideband_table); sr: the sorted SR scores of each fold. N, the background B =
    the passing sideband DATA times the SR / sideband ratio before the cut, with its error, N - B and Z = (N - B) / sqrt(B) (NaN
    where B is below CWOLA_MIN_BACKGROUND). B is unbiased for any shape of the mass spectrum as long as the background score does not depend on the mass; a
    signal S in the SR gives S (e_S - e_B): 0 with no cut."""
    n = np.sum([len(sr[f]) - np.searchsorted(sr[f], table["threshold"], side="left") for f in table["folds"]], axis=0).astype(np.float64)
    ratio = sum(len(sr[f]) for f in table["folds"]) / table["sideband"]
    b = ratio * table["passing"]
    return {"sb_efficiency": table["efficiency"], "threshold": table["threshold"], "sr_entries": n, "background": b, "background_error": ratio * np.sqrt(table["passing"]),
            "excess": n - b, "significance": np.divide(n - b, np.sqrt(b), out=np.full_like(b, np.nan), where=b >= settings.CWOLA_MIN_BACKGROUND)}


def scan_tables(score, fold, sideband, grid):
    """The tables of the scan: of all folds ("all"), of the other folds of each fold ("others") and of each fold alone ("own")."""
    folds = range(settings.K_FOLDS)
    return {"all": sideband_table(score, fold, sideband, list(folds), grid),
            "others": [sideband_table(score, fold, sideband, [f for f in folds if f != k], grid) for k in folds],
            "own": [sideband_table(score, fold, sideband, [k], grid) for k in folds]}


def cross_fit(tables, sr):
    """The working point: each fold cut at the fraction of the grid where the counting Z of the other folds is maximal, so that no candidate is counted with a cut chosen on it. Returns the point of every fold and
    the sums over the folds."""
    points = []
    for others, own in zip(tables["others"], tables["own"]):
        chosen = int(np.nanargmax(z_scan(others, sr)["significance"]))
        points.append({key: float(values[chosen]) for key, values in z_scan(own, sr).items()})
    n, b = (sum(p[key] for p in points) for key in ("sr_entries", "background"))
    return {"folds": points, "sr_entries": n, "background": b, "background_error": float(np.sqrt(sum(p["background_error"] ** 2 for p in points))),
            "excess": n - b, "significance": (n - b) / np.sqrt(b)}


def null_toys(score, fold, sideband, sr, tables):
    """CWOLA_TOYS pseudo-datasets without a signal: the sideband DATA as it is, the SR of each fold replaced by Poisson(N)
    candidates (N: its SR count) with scores drawn from the sideband DATA of the fold. Returns the counting Z of the working point
    and the maximum of the scan of every toy: what the procedure gives when there is nothing."""
    rng = np.random.default_rng(2)
    pools = [score[sideband & (fold == k)] for k in range(settings.K_FOLDS)]
    cross, maximum = [], []
    for _ in range(settings.CWOLA_TOYS):
        toy = [np.sort(rng.choice(pool, rng.poisson(len(values)))) for pool, values in zip(pools, sr)]
        cross.append(cross_fit(tables, toy)["significance"])
        maximum.append(np.nanmax(z_scan(tables["all"], toy)["significance"]))
    return {"cross_fit": np.array(cross), "scan_maximum": np.array(maximum)}


def background_fit(bmass, c):
    """The background in the SR of case c from the DATA mass spectrum bmass (the candidates passing a cut) over the
    sculpting range of the target with the SR masked: a binned Poisson likelihood fit (Newton, the Fisher information as
    the Hessian) of exp(polynomial of degree CWOLA_FIT_DEGREE in (m - target) / 0.1 GeV), in bins of CWOLA_FIT_BIN from the
    SR edges outward, integrated over the SR. Returns B, its error from the covariance of the fit (the inverse Fisher
    information) and the Poisson deviance over the degrees of freedom."""
    peak, half, width = c["peak"], c["punzi_half_width"], settings.CWOLA_FIT_BIN
    low, high = c["sculpting_range"]
    edges = (np.sort(peak - half - width * np.arange(int((peak - half - low) / width) + 1)),
             peak + half + width * np.arange(int((high - peak - half) / width) + 1))
    counts = np.concatenate([np.histogram(bmass, e)[0] for e in edges]).astype(np.float64)
    design = np.vander((np.concatenate([0.5 * (e[1:] + e[:-1]) for e in edges]) - peak) / 0.1, settings.CWOLA_FIT_DEGREE + 1, increasing=True)
    beta = np.zeros(design.shape[1])
    beta[0] = np.log(counts.mean() / width)
    for _ in range(50):
        mu = width * np.exp(design @ beta)
        beta += np.linalg.solve(design.T @ (mu[:, None] * design), design.T @ (counts - mu))
    mu = width * np.exp(design @ beta)
    covariance = np.linalg.inv(design.T @ (mu[:, None] * design))
    step = 2 * half / 200
    sr = np.vander((peak - half + step * (np.arange(200) + 0.5) - peak) / 0.1, settings.CWOLA_FIT_DEGREE + 1, increasing=True)
    density = np.exp(sr @ beta)
    gradient = step * (sr * density[:, None]).sum(axis=0)
    deviance = 2 * np.sum(counts * np.log(np.where(counts > 0, counts, 1) / mu) - (counts - mu))
    return float(step * density.sum()), float(np.sqrt(gradient @ covariance @ gradient)), float(deviance / (len(counts) - len(beta)))


def significance(n, b, sigma):
    """Z of n observed over a background b +- sigma, signed (negative below b): the profile likelihood ratio of a count
    with an uncertain background (G. Cowan, "Discovery sensitivity for a counting experiment with background
    uncertainty", 2012); sqrt(2 (n ln(n / b) - (n - b))) for sigma -> 0."""
    s2 = sigma ** 2
    z2 = 2 * (n * np.log(n * (b + s2) / (b ** 2 + n * s2)) - b ** 2 / s2 * np.log(1 + s2 * (n - b) / (b * (b + s2))))
    return float(np.sign(n - b) * np.sqrt(z2))


def toy_p_value(toys, observed):
    """The p-value of observed among the toys (the fraction at or above it, counting the observation: at least
    1 / (CWOLA_TOYS + 1), its Z then a lower bound), its one-sided Z, and the distance of observed from the toy mean in toy
    standard deviations (z_gauss: beyond the reach of the toys, assuming a Gaussian tail)."""
    p = (1 + np.sum(toys >= observed)) / (1 + len(toys))
    mean, std = float(np.mean(toys)), float(np.std(toys))
    return {"p_value": float(p), "z": float(norm.isf(p)), "toy_mean": mean, "toy_std": std, "z_gauss": (float(observed) - mean) / std}


def excess(bmass, score, table, sr, c):
    """The excess at the only cut of table: z_scan and the fit of the passing DATA (background_fit, significance)."""
    point = {key: float(values[0]) for key, values in z_scan(table, sr).items()}
    b, error, deviance = background_fit(bmass[score >= point["threshold"]], c)
    return {**point, "fit_background": b, "fit_background_error": error, "fit_deviance_ndf": deviance, "fit_significance": significance(point["sr_entries"], b, error)}


# =============================================================================
# Figures
# =============================================================================

def mass_plots(out, c, bmass, score, sb_score, efficiency):
    """mass_punzi_cut.pdf: the DATA mass spectrum (ml_plots.mass_pages) at the cut keeping efficiency of the sideband DATA
    (sb_score); mass_punzi_cut_1percent_cut.pdf: the same first, then CWOLA_FINE_STEPS steps per decade of that fraction, from 2x
    looser to the last cut that keeps a sideband candidate."""
    steps = settings.CWOLA_FINE_STEPS
    exponents = np.arange(-round(steps * np.log10(2.0)), int(np.floor(steps * np.log10(efficiency * len(sb_score)))) + 1)
    fractions = efficiency * 10.0 ** (-np.concatenate([[0], exponents[exponents != 0]]) / steps)
    cuts = [(f, float(np.quantile(sb_score, 1.0 - f))) for f in fractions if f <= 1.0]
    pages = [(cut, f"score >= {cut:.4f}: {100 * f:.3g}% of the sideband DATA" + ("" if f == efficiency else f"\n(shown cut: {100 * efficiency:.3g}%)")) for f, cut in cuts]
    ml_plots.mass_pages(bmass, score, pages[:1], out / "mass_punzi_cut.pdf", c)
    ml_plots.mass_pages(bmass, score, pages, out / "mass_punzi_cut_1percent_cut.pdf", c)


def plot_scan(path, c, scan, wp, maximum, best, punzi):
    """punzi.pdf of CWoLa: along the scan (the fraction of the sideband DATA kept, the cuts tightening to the right), the
    counting Z of the DATA in the SR where B >= CWOLA_MIN_BACKGROUND with its maximum (maximum, local: a diagnostic) and
    the cuts of the working point (wp of cross_fit, each chosen on the other folds), the Punzi FOM of the signal MC with
    its maximum (best; a reference, MC sets no cut), and the efficiencies of the signal MC, of the SR DATA and of the sideband DATA. punzi: the signal MC efficiency
    and FOM of ml_fom.punzi_curve."""
    efficiency = scan["sb_efficiency"]
    valid = scan["background"] >= settings.CWOLA_MIN_BACKGROUND
    signal_eff, fom = punzi
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(9, 8), gridspec_kw={"height_ratios": [1.4, 1]})
    top.plot(efficiency, fom, color=SIGNAL, lw=1, label="Punzi FOM of the signal MC (reference)")
    top.axvline(efficiency[best], color=SIGNAL, ls=":", lw=1, label=f"its maximum: {100 * efficiency[best]:.3g}% of the sidebands")
    top.set_ylabel(f"e_S / S_min(B), a = {settings.PUNZI_A:g}, b = {settings.PUNZI_B:g}", color=SIGNAL)
    twin = top.twinx()
    twin.plot(efficiency[valid], scan["significance"][valid], color="black", lw=1.5, label="DATA: (N - B) / sqrt(B) in the SR")
    twin.axvline(efficiency[maximum], color="black", ls=":", lw=1,
                 label=f"its maximum: {100 * efficiency[maximum]:.3g}% of the sidebands, local Z = {scan['significance'][maximum]:.1f}, "
                       f"{wp['toys']['scan_maximum']['z']:.1f} from the toys ({wp['toys']['scan_maximum']['z_gauss']:.1f} Gaussian)")
    for k, point in enumerate(wp["folds"]):
        twin.axvline(point["sb_efficiency"], color=GRAY, ls="--", lw=1,
                     label=f"working point: fold cuts chosen on the other folds, Z = {wp['fit_significance']:.1f} (fit), "
                           f"{wp['toys']['cross_fit']['z']:.1f} from the toys ({wp['toys']['cross_fit']['z_gauss']:.1f} Gaussian)" if k == 0 else None)
    twin.set_ylabel("Z of the DATA (B: sidebands x SR / sidebands before the cut)")
    twin.set_ylim(top=1.6 * np.nanmax(scan["significance"]))
    top.set_ylim(0.0, 1.6 * np.nanmax(fom))
    handles, labels = top.get_legend_handles_labels()
    twin_handles, twin_labels = twin.get_legend_handles_labels()
    top.legend(handles + twin_handles, labels + twin_labels, fontsize=9, loc="upper left")
    top.grid(alpha=0.3)
    bottom.plot(efficiency, signal_eff, color=SIGNAL, lw=1.5, label="signal MC")
    bottom.plot(efficiency, scan["sr_entries"] / scan["sr_entries"][0], color="black", lw=1.5, label="SR DATA")
    bottom.plot(efficiency, efficiency, color=BACKGROUND, lw=1.5, label="sideband DATA")
    bottom.set_xscale("log")
    bottom.set_yscale("log")
    bottom.set_xlim(efficiency[0], efficiency[-1])
    bottom.set_ylim(0.3 * efficiency[-1], 1.5)
    bottom.set_xlabel("fraction of the sideband DATA kept by the cut")
    bottom.set_ylabel("efficiency")
    bottom.grid(alpha=0.3)
    bottom.legend(fontsize=9, loc="lower left")
    fig.tight_layout()
    ml_plots.label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def plot_data_excess(path, c, bmass, selections, toys, wp):
    """data_excess.pdf (see the module doc); selections: label -> (mask of the passing DATA, excess), the working point last; toys: the
    Z of null_toys; wp: the working point (cross_fit)."""
    peak, half, width = c["peak"], c["punzi_half_width"], settings.CWOLA_FIT_BIN
    edges = np.arange(*c["sculpting_range"], width)
    centers = 0.5 * (edges[:-1] + edges[1:])
    total = np.histogram(bmass, edges)[0]
    with PdfPages(path) as pdf:
        fig, (top, bottom) = plt.subplots(2, 1, figsize=(9, 9), sharex=True, gridspec_kw={"height_ratios": [3, 2]})
        colors = dict(zip(selections, ("0.7", *plt.cm.viridis([0.75, 0.45, 0.15]), "black")))
        for name, (selected, point) in selections.items():
            passed = np.histogram(bmass[selected], edges)[0]
            top.step(centers, passed / point["sb_efficiency"], where="mid", color=colors[name],
                     label=f"{name}: {100 * point['sb_efficiency']:.3g}% of the sidebands kept, Z = {point['fit_significance']:.1f} (fit)")
            bottom.errorbar(centers, passed / np.maximum(total, 1) / point["sb_efficiency"],
                            np.sqrt(passed) / np.maximum(total, 1) / point["sb_efficiency"], fmt=".", ms=3, color=colors[name])
        for axis in (top, bottom):
            axis.axvspan(peak - half, peak + half, color=SIGNAL, alpha=0.12, lw=0, label="SR" if axis is top else None)
            for i, (low, high) in enumerate(c["training_sidebands"]):
                axis.axvspan(low, high, color=BACKGROUND, alpha=0.08, lw=0, label="sidebands" if axis is top and i == 0 else None)
        top.set_ylabel(f"DATA / {1000 * width:g} MeV / sideband efficiency")
        top.set_yscale("log")
        top.legend(fontsize=8)
        top.set_title("DATA: mass spectrum at the working point and at fixed sideband efficiencies", fontsize=10)
        bottom.axhline(1, color="black", lw=0.8)
        bottom.set_ylim(0, 3)
        bottom.set_ylabel("efficiency / sideband efficiency")
        bottom.set_xlabel("Bmass [GeV]")
        fig.tight_layout()
        ml_plots.label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
        for axis, (key, title) in zip(axes, (("cross_fit", "working point (cross-fitted), counting Z"),
                                             ("scan_maximum", "maximum of the scan, counting Z"))):
            calibration = wp["toys"][key]
            axis.hist(toys[key], bins=40, histtype="stepfilled", color=GRAY, alpha=0.4, label=f"{len(toys[key])} background-only toys")
            axis.axvline(calibration["observed"], color="black", lw=1.5,
                         label=f"DATA: {calibration['observed']:.2f}, p = {calibration['p_value']:.3g} (Z = {calibration['z']:.2f}; "
                               f"{calibration['z_gauss']:.2f} Gaussian)")
            axis.set_xlabel(title)
            axis.set_yscale("log")
            axis.legend(fontsize=8)
            axis.grid(alpha=0.3)
        fig.tight_layout()
        ml_plots.label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)


def score_distributions(path, c, train, test, samples, working_point):
    """score_distributions.pdf of CWoLa: the score axis as the fraction of the test sideband DATA each score keeps (log,
    10 bins per decade from 1 to CWOLA_SCAN_MIN_EFFICIENCY, the cuts tightening to the right), every sample as its
    fraction per bin over the width of the bin, i.e. over the fraction of the test sideband DATA there (flat at 1 by
    construction): how many times more often than the background each sample sits in that score slice. SR and
    sideband DATA, train (lines) and test (filled sidebands, SR points), and samples (label: (score, w), MC); below,
    test - train (the overtraining), with the weighted KS distances of the scores; dashed, the working point
    (working_point: the fraction of the sideband DATA it keeps)."""
    sb_test = test["score"][test["y"] == 0]
    fractions = np.logspace(0.0, np.log10(settings.CWOLA_SCAN_MIN_EFFICIENCY), 31)
    edges = np.quantile(sb_test, 1.0 - fractions)
    edges[0] = -1.0   # every score (0 to 1) below the cut keeping 100%
    width = fractions[:-1] - fractions[1:]
    centers = np.sqrt(fractions[:-1] * fractions[1:])
    data = {(name, split): (part["score"][part["y"] == label], part["w"][part["y"] == label])
            for name, label in (("SR", 1), ("sideband", 0)) for split, part in (("train", train), ("test", test))}
    density = {}
    for key, (score, w) in {**data, **samples}.items():
        counts, squares = (np.histogram(score, edges, weights=weights)[0] for weights in (w, w ** 2))
        density[key] = (counts / w.sum() / width, np.sqrt(squares) / w.sum() / width)
    fig, (ax, ax_diff) = plt.subplots(2, 1, figsize=(7, 7), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    for name, color in (("sideband", BACKGROUND), ("SR", "black")):
        (train_score, train_w), (test_score, test_w) = data[name, "train"], data[name, "test"]
        ks = ml_fom.ks_statistic(train_score, test_score, train_w, test_w)
        ax.stairs(density[name, "train"][0][::-1], fractions[::-1], lw=1.5, color=color, label=f"{name} DATA train (KS {ks:.4f})")
        if name == "sideband":
            ax.stairs(density[name, "test"][0][::-1], fractions[::-1], fill=True, alpha=0.25, color=color, label=f"{name} DATA test")
        else:
            ax.errorbar(centers, *density[name, "test"], fmt="o", ms=3, color=color, label=f"{name} DATA test")
        train_density = density[name, "train"][0]
        ax_diff.plot(centers, 100.0 * (density[name, "test"][0] - train_density) / np.where(train_density > 0, train_density, np.nan),
                     marker="o", ms=3, lw=1.2, color=color, label=name)
    for (label, _), (color, style) in zip(samples.items(), ((SIGNAL, "-"), (GRAY, "--"))):
        ax.stairs(density[label][0][::-1], fractions[::-1], lw=2, ls=style, color=color, label=label)
    for axis in (ax, ax_diff):
        axis.axvline(working_point, color="black", ls="--", lw=1,
                     label=f"working point: {100 * working_point:.3g}% of the sidebands" if axis is ax else None)
    thresholds = np.quantile(sb_test, [0.9, 0.99, 0.999])
    ax.text(0.98, 0.03, "score at 10%, 1%, 0.1%: " + ", ".join(f"{t:.4f}" for t in thresholds), transform=ax.transAxes,
            ha="right", va="bottom", fontsize=8)
    ax.set_xscale("log")
    ax.set_xlim(fractions[0], fractions[-1])
    ax.set_yscale("log")
    ax.set_ylabel("fraction per bin / sideband fraction per bin")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    ax_diff.axhline(0.0, color="gray", lw=1)
    ax_diff.set_xlabel("fraction of the test sideband DATA kept by a cut at the score")
    ax_diff.set_ylabel("(test-train)/train [%]")
    ax_diff.grid(alpha=0.3)
    ax_diff.legend(fontsize=8, loc="best")
    fig.tight_layout()
    ml_plots.label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def measure(c, out):
    """metrics.json and the plots of a CWoLa training from its scores.root."""
    scores = ml_fom.read_scores(out / "scores.root")
    card, sculpt, train, test = json.loads((out / "model_card.json").read_text()), scores["sculpt"], scores["cwola_train"], scores["cwola_test"]
    bmass, score, fold = sculpt["bmass"], sculpt["score"], sculpt["fold"].astype(np.int64)
    in_sr = np.abs(bmass - c["peak"]) < c["punzi_half_width"]
    sideband = np.any([(bmass > low) & (bmass < high) for low, high in c["training_sidebands"]], axis=0)
    sr = [np.sort(score[in_sr & (fold == k)]) for k in range(settings.K_FOLDS)]
    grid = np.geomspace(1.0, settings.CWOLA_SCAN_MIN_EFFICIENCY, settings.CWOLA_SCAN_POINTS)

    # The working point: the cross-fitted scan of the DATA, calibrated with the toys.
    tables = scan_tables(score, fold, sideband, grid)
    scan, wp = z_scan(tables["all"], sr), cross_fit(tables, sr)
    maximum = int(np.nanargmax(scan["significance"]))
    selected = score >= np.array([point["threshold"] for point in wp["folds"]])[fold]
    b, error, deviance = background_fit(bmass[selected], c)
    wp.update({"sb_efficiency": float(selected[sideband].mean()), "fit_background": b, "fit_background_error": error, "fit_deviance_ndf": deviance,
               "fit_significance": significance(wp["sr_entries"], b, error)})
    toys = null_toys(score, fold, sideband, sr, tables)
    wp["toys"] = {key: {"observed": float(observed), **toy_p_value(toys[key], observed)}
                  for key, observed in (("cross_fit", wp["significance"]), ("scan_maximum", scan["significance"][maximum]))}
    mc = {key: scores["test"][key][scores["test"]["y"] == 1] for key in ("score", "w", "model")}
    wp["signal_mc_efficiency"] = float(np.average(mc["score"] >= np.array([point["threshold"] for point in wp["folds"]])[mc["model"]], weights=mc["w"]))
    points = {name: excess(bmass, score, sideband_table(score, fold, sideband, list(range(settings.K_FOLDS)), np.array([e])), sr, c)
              for name, e in {"no cut": 1.0, **{f"{100 * e:g}%": e for e in settings.CWOLA_SB_EFFICIENCIES}}.items()}

    # The figures and the metrics shared with the feature strategy: one cut, at the median of the fold fractions.
    shown = float(np.median([point["sb_efficiency"] for point in wp["folds"]]))
    metrics = ml_fom.study_metrics(scores, c, float(np.quantile(score[sideband], 1.0 - shown)))
    _, signal_eff, _, punzi = ml_fom.punzi_curve(*ml_fom.full_sample(scores), metrics["window_background"], c, scan["threshold"])
    best = int(np.nanargmax(punzi))
    models = [{f"{name}_{role}": float(function(*(part[key][part["model"] == k] for key in ("y", "score", "w"))))
               for role, part in (("train", train), ("validation", scores["cwola_validation"]), ("test", test))
               for name, function in (("bce", lambda y, s, w: ml_fom.bce(y, s, w)[0]), ("auc", lambda y, s, w: roc_auc_score(y, s, sample_weight=w)))}
              for k in range(settings.K_FOLDS)]
    value, error = ml_fom.bce(test["y"], test["score"], test["w"])
    metrics["cwola"] = {"labels": LABELS, "sr_entries": int(in_sr.sum()), "sideband_entries": int(sideband.sum()), "models": models,
                        "test_bce": value, "test_bce_error": error, "no_separation_bce": NO_SEPARATION,
                        "bce_gain": bce_gain(test), **mass_checks(bmass, score, c), "working_point": wp, "shown_sb_efficiency": shown, "data_excess": points,
                        "punzi_reference": {"sb_efficiency": float(grid[best]), "punzi": float(punzi[best]), "signal_eff": float(signal_eff[best])},
                        "scan_maximum": {key: float(values[maximum]) for key, values in scan.items()}, "scan": {key: values.tolist() for key, values in scan.items()}}
    (out / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    cw, toy = metrics["cwola"], wp["toys"]["cross_fit"]
    print(f"BCE gain over no separation {cw['bce_gain'][0]:.2e} +- {cw['bce_gain'][1]:.1e}, enrichment {cw['enrichment']:.2f}, mass enrichment {cw['mass_enrichment']:.2f}"
          f"{' (FLAGGED)' if cw['mass_flag'] else ''}\nworking point ({', '.join(f'{100 * p['sb_efficiency']:.3g}%' for p in wp['folds'])} of the sidebands): N {wp['sr_entries']:.0f}, "
          f"B {wp['fit_background']:.1f} +- {wp['fit_background_error']:.1f}, Z {wp['fit_significance']:.2f} (counting {wp['significance']:.2f}; toys p {toy['p_value']:.3g}, Z {toy['z']:.2f}), "
          f"signal MC efficiency {wp['signal_mc_efficiency']:.3f}, R_gap {metrics['sculpting']['working_point']['R_gap']:.3f}\n"
          + ", ".join(f"{name}: Z {point['fit_significance']:.2f}" for name, point in points.items()), flush=True)

    threshold = metrics["working_point"]["threshold"]
    samples = {"prompt signal MC": (mc["score"], mc["w"]), c["inputs"]["spectator"]["label"]: (scores["spectator_spectator"]["score"], scores["spectator_spectator"]["w"])}
    score_distributions(out / "score_distributions.pdf", c, train, test, samples, shown)
    ml_plots.roc_curve(test, out / "roc_curve.pdf", c, LABELS)
    ml_plots.confusion_matrix(test, threshold, out / "confusion_matrix.pdf", c, LABELS)
    ml_plots.sculpting(bmass, score, metrics["sculpting"], out / "sculpting.pdf", "DATA, each candidate by the model of its fold", c)
    mass_plots(out, c, bmass, score, score[sideband], shown)
    plot_scan(out / "punzi.pdf", c, scan, wp, maximum, best, (signal_eff, punzi))
    ml_plots.pt_dependence(metrics, out / "pt_dependence.pdf", "efficiencies at the working point", c)
    ml_plots.score_vs_mass(bmass, score, threshold, out / "score_vs_mass.pdf", "score of the DATA vs Bmass", c)
    plot_data_excess(out / "data_excess.pdf", c, bmass, {**{name: (score >= point["threshold"], point) for name, point in points.items()}, "working point": (selected, wp)}, toys, wp)
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=("scan", "train", "measure"))
    parser.add_argument("--case", choices=ml_samples.CASES, required=True)
    parser.add_argument("--method", choices=ml_train.MODULES)
    parser.add_argument("--features", help="scan: comma-separated inputs")
    parser.add_argument("--scan", type=Path, help="train: the folder of the scan")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--trials", type=int, help="default: settings.TRIALS")
    parser.add_argument("--max-candidates", type=int, help="a quick test: at most this many SR and sideband candidates, and MC")
    args = parser.parse_args()
    c = ml_samples.case(args.case)
    c["label"] = f"CWoLa {c['label']}"
    if args.stage == "measure":
        measure(c, args.out)
        return
    used = args.max_candidates or settings.CWOLA_MAX_USED[args.method]

    if args.stage == "scan":
        features = args.features.split(",")
        data = ml_samples.read_sample(c, "data", features)
        train, validation, _ = ml_fom.fold_splits(training_candidates(data, used), 0)
        # Every DATA candidate of the validation fold in the two regions, as many as a training may have.
        rows = np.random.default_rng(ml_train.SEED).permutation(np.flatnonzero((data["fold"] == 1) & (data["window"] | data["sideband"])))[:used]
        print(f"{c['label']}, {args.method}, {features}: {len(train['y'])} training and {len(validation['y'])} validation candidates", flush=True)

        def checks(model, predict):
            auc = {name: roc_auc_score(part["y"], predict(model, part["x"]), sample_weight=part["w"]) for name, part in (("train", train), ("validation", validation))}
            gain, error = bce_gain({**validation, "score": predict(model, validation["x"])})
            return {"auc": auc["validation"], "auc_gap": auc["train"] - auc["validation"], "bce_gain": gain, "bce_gain_error": error,
                    **mass_checks(data["bmass"][rows], predict(model, data["x"][rows]), c)}

        ml_scan.scan(args.method, features, train, validation, checks, args.out, f"CWoLa {args.method}", args.trials)
        return

    summary = json.loads((args.scan / "summary.json").read_text())
    features = summary["features"]
    ml_plots.scan_history(summary, args.scan / "scan_history.pdf", c)
    # The signal MC and the sideband DATA of the feature strategy, to measure the selection with the same numbers.
    evaluation = ml_samples.load_training_data(c, features, args.max_candidates or settings.MAX_SIGNAL[args.method],
                                               args.max_candidates or settings.MAX_BACKGROUND[args.method], ml_train.SEED, with_spectators=True)
    candidates = training_candidates(evaluation["data"], used)
    print(f"{c['label']}, {args.method}, {features}: {int(candidates['y'].sum())} SR and {int((1 - candidates['y']).sum())} sideband candidates", flush=True)
    module, models, card = ml_train.train_folds(c, args.method, features, summary, candidates, args.out, evaluation["pre_cut"], LABELS)
    ml_train.save_scores(module, models, evaluation["candidates"], evaluation["data"], evaluation["spectators"],
                         {**card, "strategy": "cwola", "window_background": evaluation["window_background"], "sample_statistics": evaluation["stats"]}, args.out, candidates)
    measure(c, args.out)


if __name__ == "__main__":
    main()
