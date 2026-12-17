"""Figures of the trainings and of their checks, the same for every method. Colours: signal orange, background blue, the DATA and
every other magnitude gray or black.

- scan_history: the trials of a scan (ml_scan.py).
- training_history, feature_importance, roc_curve, score_distributions, confusion_matrix: the training.
- sculpting: the mass spectrum of the DATA before and after the cut, and the background efficiency versus Bmass with the line
  of ml_fom.sculpting, with the mass regions of the case shaded.
- punzi_mass: the DATA mass spectrum around the target after the Punzi-optimal cut (page 1) and after the cuts around it
  (MASS_CUT_VARIATIONS, or fine_variations: 1% steps up to the tightest cut that keeps a DATA candidate), with the DATA excess
  N - B: an excess only at the optimal cut is a fluctuation of the few candidates left at high threshold.
- punzi: the Punzi FOM and the signal and background efficiencies versus the threshold.
- score_vs_mass: the score of the DATA versus Bmass.
- pt_dependence: the efficiencies at the working point versus Bpt.
"""
import numpy as np
from matplotlib.ticker import MaxNLocator
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm
from sklearn.metrics import confusion_matrix as weighted_confusion, roc_curve as weighted_roc

import ml_fom
from ml_samples import settings

SIGNAL, BACKGROUND, GRAY = "#f47230", "#257de0", "#6b6b6b"
FOLDS = plt.cm.viridis(np.linspace(0.0, 0.9, settings.K_FOLDS))
THRESHOLD_COLORS = {"looser": "#b0b0b0", "working_point": "black", "tighter": "#6b6b6b"}
MASS_CUT_VARIATIONS = (0.05, -0.05, -0.10, -0.15, -0.20)   # punzi_mass, pages 2-6: threshold + f |threshold|


def label_sample(fig, label):
    """The case in a box at the top left corner of the figure, above the axes and their titles (call it after tight_layout)."""
    fig.subplots_adjust(top=fig.subplotpars.top - 0.3 / fig.get_figheight())
    fig.text(0.004, 1.0 - 0.02 / fig.get_figheight(), label, ha="left", va="top", fontsize=10, fontweight="bold",
             bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "0.5"})


def shade_regions(ax, labels, c):
    """The signal window, the sidebands (of the training and of the Punzi background) and the near-peak background of R_gap
    (from sculpting_gap off the peak to the edges of the line fit)."""
    m, w, gap = c["peak"], c["punzi_half_width"], c["sculpting_gap"]
    low, high = c["sculpting_excluded"]
    spans = [((m - w, m + w), SIGNAL, "signal window"), ((low, m - gap), "0.4", "near-peak background (R_gap)"), ((m + gap, high), "0.4", None)]
    spans += [(band, BACKGROUND, None if i else "sidebands") for i, band in enumerate(c["training_sidebands"])]
    for (a, b), color, label in spans:
        ax.axvspan(a, b, color=color, alpha=0.15, lw=0, label=label if labels else None)


def sculpting(bmass, score, result, path, title, c):
    """result: ml_fom.sculpting of these candidates, one entry per threshold. The spectrum and the
    efficiency share the sculpting_bin bins of the line fit."""
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(9, 9), gridspec_kw={"height_ratios": [2, 1.4]})
    width = c["sculpting_bin"]
    edges = np.arange(c["sculpting_range"][0], c["sculpting_range"][1] + 1e-9, width)
    centers = 0.5 * (edges[:-1] + edges[1:])
    in_fit = (centers < c["sculpting_excluded"][0]) | (centers > c["sculpting_excluded"][1])
    shade_regions(top, True, c)
    shade_regions(bottom, False, c)
    before = np.histogram(bmass, edges)[0]
    top.stairs(before, edges, color="black", lw=1.5, label="before the cut")
    highest = before.max()
    total = before
    used = total >= 20   # as the fit of ml_fom.sculpting
    for i, (name, entry) in enumerate(result.items()):
        color, mean = THRESHOLD_COLORS[name], entry["background_efficiency"]
        passed = score >= entry["threshold"]
        if name == "working_point":
            scaled = np.histogram(bmass[passed], edges)[0] / mean
            top.stairs(scaled, edges, color=color, lw=1.2, label=f"after the working-point cut, scaled by 1 / background eff. ({mean:.4f})")
            highest = max(highest, scaled.max())
        eff = np.histogram(bmass[passed], edges)[0][used] / total[used]
        err = np.sqrt(np.maximum(eff * (1 - eff), 1.0 / total[used]) / total[used])
        x = centers[used] + (i - 1) * 0.16 * width
        fit = in_fit[used]
        bottom.errorbar(x[fit], eff[fit] / mean, err[fit] / mean, fmt="o", ms=3, color=color)
        bottom.errorbar(x[~fit], eff[~fit] / mean, err[~fit] / mean, fmt="o", ms=4, mfc="white", color=color,
                        label=f"{name.replace('_', ' ')}: R_gap {entry['R_gap']:.3f} ± {entry['R_gap_error']:.3f}, "
                              f"slope {100 * entry['slope_per_100MeV_relative']:+.1f} ± "
                              f"{100 * entry['slope_per_100MeV_relative_error']:.1f}% / 100 MeV")
        line = np.polyval(entry["line"], edges - c["peak"]) / mean
        bottom.plot(edges, line, color=color, lw=1)
    top.set_ylabel(f"candidates / {1000 * width:g} MeV")
    top.set_ylim(0, 1.8 * highest)
    top.set_title(title, fontsize=10)
    top.legend(fontsize=10, loc="upper right")
    bottom.axhline(1.0, color="grey", lw=0.8, ls=":")
    bottom.set_ylabel("background eff. / mean")
    bottom.set_xlabel("Bmass [GeV]   (open markers: not in the line fit; the signal window holds signal)")
    bottom.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def punzi(scores, window_background, threshold, path, title, c):
    """scores: a scores file (ml_fom.read_scores); threshold: the working point. The Punzi FOM
    (ml_fom.punzi_curve) on all candidates (which picks the working point), on the validation split
    and on the training split, on one threshold grid; the grey band is the bootstrap +-1 sigma of
    the validation curve, so a training curve inside it differs by statistics only."""
    samples = {"all": ml_fom.full_sample(scores),
               **{name: tuple(scores[name][k] for k in ("y", "score", "w", "bmass")) for name in ("validation", "train")}}
    grid = ml_fom.punzi_curve(*samples["all"], window_background, c)[2]
    y, score, w, bmass = samples["validation"]
    rng = np.random.default_rng(1)
    band = []
    for _ in range(ml_fom.N_BOOTSTRAP):
        pick = rng.integers(0, len(y), len(y))
        band.append(ml_fom.punzi_curve(y[pick], score[pick], w[pick], bmass[pick], window_background, c, grid)[3])
    band = np.array(band)
    filled = np.all(np.isfinite(band), axis=0)
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(9, 8), gridspec_kw={"height_ratios": [1.4, 1]})
    top.fill_between(grid[filled], *np.percentile(band[:, filled], [16, 84], axis=0), color="grey", alpha=0.3, lw=0,
                     label="validation ±1σ")
    for (name, arrays), style, width in zip(samples.items(), ("-", "--", ":"), (2.0, 1.2, 1.2)):
        label = {"train": "training"}.get(name, name)
        background, signal, _, fom = ml_fom.punzi_curve(*arrays, window_background, c, grid)
        top.plot(grid, fom, ls=style, lw=width, marker=".", ms=3, color="black", label=f"Punzi FOM, {label}")
        bottom.plot(grid, signal, ls=style, lw=width, color=SIGNAL, label=f"signal eff., {label}")
        bottom.plot(grid, background, ls=style, lw=width, color=BACKGROUND, label=f"background eff., {label}")
        if name == "all":
            point = np.argmin(np.abs(grid - threshold))
            working_point = (f"working point {threshold:.3f} (all): signal eff. {signal[point]:.3f}, "
                             f"background eff. {background[point]:.2e}")
    for ax in (top, bottom):
        ax.axvline(threshold, color="grey", ls="--", lw=1, label=working_point)
    top.set_ylabel(f"e_S / S_min(B), a = {ml_fom.settings.PUNZI_A:g}, b = {ml_fom.settings.PUNZI_B:g}")
    top.set_title(title, fontsize=10)
    top.legend(fontsize=10)
    bottom.set_yscale("log")
    bottom.set_ylim(1e-4, 1.2)
    bottom.set_ylabel("efficiency")
    bottom.set_xlabel("classifier threshold (score >= threshold)")
    bottom.legend(fontsize=9, loc="lower left")
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def fine_variations(score, threshold):
    """punzi_mass variations in 1% steps of |threshold| (of the score range when the Punzi optimum is no cut,
    threshold 0): from 5% looser up to the last cut that keeps a DATA candidate (score >= cut), so a loose
    working point is followed until the DATA runs out."""
    last = int(np.floor((np.max(score) - threshold) / (0.01 * (abs(threshold) or 1.0))))
    return tuple(round(0.01 * k, 2) for k in range(-5, last + 1) if k)


def punzi_mass(bmass, score, threshold, path, c, variations=MASS_CUT_VARIATIONS):
    """mass_pages at the Punzi-optimal threshold, then at one threshold per variation f: threshold + f |threshold| (threshold +
    f when the Punzi optimum is no cut, threshold 0)."""
    scale = abs(threshold) or 1.0
    unit = "" if threshold else " of the score range"
    mass_pages(bmass, score, [(threshold, f"score >= {threshold:.4f}")] + [
        (threshold + f * scale, f"score >= {threshold + f * scale:.4f}\n(optimal score: {threshold:.4f}, "
                                f"{abs(100 * f):g}%{unit} {'tighter' if f > 0 else 'looser'})") for f in variations], path, c)


def mass_pages(bmass, score, pages, path, c):
    """One page per (cut, text) of pages: the DATA in 10 MeV bins in the mass_window of the target, after score >= cut (top)
    with N in the signal window, B = the sideband DATA scaled to it, the excess N - B and Z = (N - B) / sqrt(B), and before the
    cut (bottom)."""
    (low, high), m, w = c["mass_window"], c["peak"], c["punzi_half_width"]
    edges = np.arange(low, high + 1e-9, 0.010)
    with PdfPages(path) as pdf:
        for cut, text in pages:
            passed = score >= cut
            n, b = np.sum(passed & (np.abs(bmass - m) < w)), ml_fom.window_background(bmass[passed], c)
            b_error = np.sqrt(b * w / c["punzi_sideband_width"] * 2 / len(c["punzi_sides"]))
            fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(8, 7.5), gridspec_kw={"height_ratios": [2, 0.8]})
            for ax, values in ((top, bmass[passed]), (bottom, bmass)):
                ax.axvspan(m - w, m + w, color=SIGNAL, alpha=0.2, lw=0, label="signal window")
                for i, (lo, hi) in enumerate(c["training_sidebands"]):
                    ax.axvspan(lo, hi, color=BACKGROUND, alpha=0.12, lw=0, label=None if i else "sidebands")
                counts = np.histogram(values, edges)[0]
                ax.stairs(counts + np.sqrt(counts), edges, baseline=counts - np.sqrt(counts), fill=True, color="grey", alpha=0.35, lw=0,
                          label="statistical uncertainty")
                ax.stairs(counts, edges, color="black", lw=1.2, label="DATA")
                ax.set_ylim(0, 1.5 * max((counts + np.sqrt(counts)).max(), 1))
                ax.set_ylabel("candidates / 10 MeV")
            top.text(0.03, 0.97, f"{text}\nN = {n}, B = {b:.1f} $\\pm$ {b_error:.1f}, excess {n - b:.1f}, Z = {(n - b) / np.sqrt(b):.1f}",
                     transform=top.transAxes, ha="left", va="top", fontsize=10, bbox={"facecolor": "white", "edgecolor": "0.7", "alpha": 0.9})
            top.legend(fontsize=8, loc="upper right")
            bottom.text(0.03, 0.92, "before the cut", transform=bottom.transAxes, ha="left", va="top", fontsize=10)
            bottom.set_xlim(low, high)
            bottom.set_xlabel("Bmass [GeV]")
            fig.tight_layout()
            label_sample(fig, c["label"])
            pdf.savefig(fig)
            plt.close(fig)


def score_vs_mass(bmass, score, threshold, path, title, c):
    """How the score depends on the mass, on all DATA (each candidate by the model of its fold) in 10 MeV bins: the 2D
    distribution of score and Bmass with the working point, the mean score per bin, and the efficiency of the working-point cut
    per bin, with the mass regions of the case. On the DATA of the training sidebands: the linear correlation coefficient r of
    score and Bmass, and the squared distance correlation dCor^2 (0 only for independent variables), the mean of 10 random
    subsets of 2000 candidates with its error, and the same with the mass shuffled: the level of no dependence (dCor^2 of finite
    samples is positive)."""
    edges = np.arange(c["data_range"][0], c["data_range"][1] + 1e-9, 0.010)
    centers = 0.5 * (edges[:-1] + edges[1:])
    sideband = np.any([(bmass > low) & (bmass < high) for low, high in c["training_sidebands"]], axis=0)
    r = np.corrcoef(score[sideband], bmass[sideband])[0, 1]
    rng = np.random.default_rng(1)
    dcor, shuffled = [], []
    for _ in range(10):
        pick = rng.choice(np.flatnonzero(sideband), min(2000, int(sideband.sum())), replace=False)
        # Double-centred distance matrices of the score and of the mass.
        distances = (np.abs(v[pick, None] - v[None, pick]) for v in (score, bmass))
        a, b = (d - d.mean(axis=0) - d.mean(axis=1)[:, None] + d.mean() for d in distances)
        norm = np.sqrt(np.mean(a * a) * np.mean(b * b))
        order = rng.permutation(len(pick))
        dcor.append(np.mean(a * b) / norm)
        shuffled.append(np.mean(a * b[np.ix_(order, order)]) / norm)
    passed = score >= threshold
    total = np.histogram(bmass, edges)[0]
    mean = np.histogram(bmass, edges, weights=score)[0] / total
    spread = np.sqrt(np.histogram(bmass, edges, weights=score ** 2)[0] / total - mean ** 2)
    eff = np.histogram(bmass[passed], edges)[0] / total
    err = np.sqrt(np.maximum(eff * (1 - eff), 1.0 / total) / total)
    fig = plt.figure(figsize=(9, 12))
    grid = fig.add_gridspec(3, 2, width_ratios=(40, 1), height_ratios=(2, 1.3, 1.3))
    top = fig.add_subplot(grid[0, 0])
    middle, bottom = (fig.add_subplot(grid[k, 0], sharex=top) for k in (1, 2))
    score_edges = np.linspace(score.min(), score.max(), 51)
    counts = np.histogram2d(bmass, score, (edges, score_edges))[0]
    mesh = top.pcolormesh(edges, score_edges, np.ma.masked_equal(counts.T, 0), norm=LogNorm(), cmap="Greys", rasterized=True)
    fig.colorbar(mesh, cax=fig.add_subplot(grid[0, 1]), label="candidates")
    top.axhline(threshold, color="black", ls="--", lw=1.2, label=f"working point {threshold:.4f}")
    top.set_xlim(*c["data_range"])
    top.set_ylabel("score")
    top.set_title(title, fontsize=10, loc="right")
    top.legend(fontsize=9, loc="upper right")
    shade_regions(middle, True, c)
    shade_regions(bottom, False, c)
    for ax in (top, middle, bottom):
        for (name, mass), color in zip(c["marks"].items(), ("0.2", "0.5")):
            ax.axvline(mass, color=color, ls=":", lw=0.8, label=name if ax is bottom else None)
    middle.errorbar(centers, mean, spread / np.sqrt(total), xerr=0.005, fmt="o", ms=3, color="black", label="mean score")
    middle.set_ylabel("mean score")
    middle.set_title(f"DATA of the training sidebands ({int(sideband.sum())}): r(score, Bmass) {r:+.4f}, dCor$^2$ {np.mean(dcor):.5f} "
                     f"± {np.std(dcor) / np.sqrt(10):.5f} (Bmass shuffled {np.mean(shuffled):.5f} ± {np.std(shuffled) / np.sqrt(10):.5f})", fontsize=9)
    middle.legend(fontsize=8, loc="best")
    bottom.errorbar(centers, eff, err, xerr=0.005, fmt="o", ms=3, color="black")
    bottom.axhline(passed[sideband].mean(), color="grey", ls="--", lw=1, label=f"training sidebands: {passed[sideband].mean():.4f}")
    bottom.set_yscale("log")
    bottom.set_ylabel(f"efficiency of score >= {threshold:.4f}")
    bottom.set_xlabel("Bmass [GeV]")
    bottom.legend(fontsize=8, loc="best")
    top.tick_params(labelbottom=False)
    middle.tick_params(labelbottom=False)
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def pt_dependence(metrics, path, title, c):
    """The efficiencies at the working point of metrics (ml_fom.study_metrics) in its Bpt bins: the prompt signal MC, the prompt MC
    of the other particle and the sideband DATA. Those of the nonprompt MC are in metrics.json."""
    dependence = metrics["pt_dependence"]
    edges = np.array(dependence["edges"])
    centers, half = 0.5 * (edges[:-1] + edges[1:]), 0.5 * np.diff(edges)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for shift, (name, label, color) in enumerate((("signal", c["inputs"]["signal"]["label"], SIGNAL), ("background", "sideband DATA", BACKGROUND),
                                                  ("spectator", c["inputs"]["spectator"]["label"], GRAY))):
        eff, err = np.array(dependence[name]).T
        ax.errorbar(centers + 0.08 * (shift - 1) * half, eff, err, xerr=half, fmt="o", ms=4, color=color, label=label)
    ax.set_yscale("log")
    ax.set_xlabel("Bpt [GeV]")
    ax.set_ylabel(f"efficiency, score >= {metrics['working_point']['threshold']:.3f}")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


# scan_history, page 2: (the recorded number of a trial, its error, its label); a scan shows those its trials have.
SCAN_METRICS = (("kept_step", None, "epoch / round kept"), ("bce_gap", None, "BCE, validation - training"), ("auc", None, "validation AUC"),
                ("punzi", None, "validation Punzi FOM"), ("bce_gain", "bce_gain_error", "BCE gain over no separation"), ("auc_gap", "auc_gap_error", "AUC gap (training - validation)"), ("R_gap", "R_gap_error", "R_gap (sculpting)"),
                ("enrichment", None, "enrichment of the signal region\nover the sidebands"), ("mass_enrichment", None, "enrichment of the inner\nover the outer sidebands"))


def scan_history(summary, path, c):
    """The scan of a candidate (the summary.json of ml_scan.py). Page 1: the validation BCE of the completed trials in the order
    they ran with its statistical error, the best so far, and the pruned trials as ticks: more trials help only while the best
    still falls. The trials share the validation candidates, so their differences are more precise than the errors. Page 2: the
    recorded numbers of every trial. Page 3: the BCE against every scanned parameter, with its share of the variance of the BCE
    (fANOVA), the best trial starred."""
    trials = summary["trials"]
    completed = [t for t in trials if t["state"] == "COMPLETE"]
    for t in completed:
        t["attrs"]["bce_gap"] = t["value"] - t["attrs"]["train_bce"]
    number, value, error = (np.array(v) for v in ([t["number"] for t in completed], [t["value"] for t in completed], [t["attrs"]["bce_error"] for t in completed]))
    best = int(np.argmin(value))
    ceiling = np.quantile(value, 0.9) + 0.2 * np.ptp(value[value <= np.quantile(value, 0.9)])   # the few very bad trials off the axis
    with PdfPages(path) as pdf:
        fig, ax = plt.subplots(figsize=(9, 5.5))
        ax.errorbar(number, value, error, fmt="o", ms=4, color=GRAY, label="completed trial, statistical error")
        ax.step(number, np.minimum.accumulate(value), where="post", color="black", lw=1.5, label="best so far")
        ax.plot([t["number"] for t in trials if t["state"] == "PRUNED"], np.full(summary["n_pruned"], value.min() - error[best]), "|", ms=12, color="0.6", label="pruned")
        ax.plot(number[best], value[best], "*", ms=14, color="gold", mec="black", zorder=3, label="best")
        ax.set_ylim(top=max(ceiling, value[best] + 3 * error[best]))
        ax.set_xlabel("trial")
        ax.set_ylabel("validation BCE (weighted)")
        ax.set_title(f"{summary['title']}: best trial {summary['best_trial']} of {summary['n_trials']}, BCE {value[best]:.5f} $\\pm$ {error[best]:.5f}"
                     f"\nat the edge of its range: {', '.join(summary['at_edge']) or 'none'}", fontsize=9)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        shown = [item for item in SCAN_METRICS if item[0] in completed[0]["attrs"]]
        fig, axes = plt.subplots((len(shown) + 2) // 2, 2, figsize=(11, 2.8 * ((len(shown) + 2) // 2)), sharex=True)
        for ax, (key, error_key, label) in zip(axes.flat, shown + [("", None, "trial duration [min]")]):
            y = np.array([t["attrs"][key] if key else t["duration_s"] / 60.0 for t in completed])
            ax.errorbar(number, y, [t["attrs"][error_key] for t in completed] if error_key in completed[0]["attrs"] else None, fmt="o", ms=4, color=GRAY)
            ax.plot(number[best], y[best], "*", ms=14, color="gold", mec="black", zorder=3)
            if key == "R_gap":
                ax.axhline(1.0, color="black", lw=1)
            ax.set_ylabel(label, fontsize=9)
            ax.grid(alpha=0.3)
        for ax in axes.flat[len(shown) + 1:]:
            ax.axis("off")
        for ax in axes[-1]:
            ax.set_xlabel("trial (star: the best)")
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        names = list(dict.fromkeys(name for t in trials for name in t["params"]))
        rows = int(np.ceil(len(names) / 3))
        fig, axes = plt.subplots(rows, 3, figsize=(12, 3.2 * rows), squeeze=False)
        for ax, name in zip(axes.flat, names):
            mine = np.array([name in t["params"] for t in completed])
            x = [t["params"][name] for t in completed if name in t["params"]]
            if isinstance(x[0], (str, bool)):
                levels = sorted({str(v) for v in x})
                ax.set_xticks(range(len(levels)), levels, fontsize=8)
                x = [levels.index(str(v)) for v in x]
            elif min(x) > 0 and max(x) > 10 * min(x):
                ax.set_xscale("log")
            ax.plot(x, value[mine], "o", ms=4, color=GRAY)
            if mine[best]:
                ax.plot(x[np.sum(mine[:best])], value[best], "*", ms=14, color="gold", mec="black")
            ax.set_ylim(value.min() - 0.1 * (ceiling - value.min()), ceiling)
            ax.set_xlabel(name + (f" ({100 * summary['importance'][name]:.0f}% of the variance)" if name in summary["importance"] else ""), fontsize=9)
            ax.set_ylabel("validation BCE", fontsize=8)
            ax.grid(alpha=0.3)
        for ax in axes.flat[len(names):]:
            ax.axis("off")
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)


def training_history(histories, path, c):
    """The BCE (the loss, the training metric) and the AUC per epoch or round of every fold model: training solid, validation
    dashed, the step kept dotted."""
    fig, axes = plt.subplots(2, 1, figsize=(8, 8), sharex=True)
    for k, history in enumerate(histories):
        kept = history["kept"] - 1
        for ax, name in zip(axes, ("bce", "auc")):
            gap = history[f"train_{name}"][kept] - history[f"validation_{name}"][kept]
            ax.plot(history["step"], history[f"train_{name}"], lw=1.2, color=FOLDS[k], label=f"model {k}: step {kept + 1} kept, training - validation {gap:+.4f}")
            ax.plot(history["step"], history[f"validation_{name}"], lw=1.2, ls="--", color=FOLDS[k])
            ax.axvline(kept + 1, color=FOLDS[k], ls=":", lw=1)
    for ax, name in zip(axes, ("weighted BCE", "AUC")):
        ax.set_ylabel(f"{name} (training solid, validation dashed)")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    axes[1].set_xlabel("epoch / boosting round")
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def feature_importance(importances, features, method, path, c):
    """The importance share of every input (bars: the mean of the fold models, their spread as the error) and the cumulative one."""
    shares = np.array([100.0 * i / i.sum() for i in importances])
    order = np.argsort(-shares.mean(axis=0))
    names = [features[i] for i in order]
    fig, ax = plt.subplots(figsize=(7, 1.5 + 0.5 * len(names)))
    ax.barh(names, shares.mean(axis=0)[order], xerr=shares.std(axis=0)[order], color=GRAY, label="share, spread over the fold models")
    ax.plot(np.cumsum(shares.mean(axis=0)[order]), names, "o-", color="black", ms=4, lw=1, label="cumulative")
    ax.invert_yaxis()
    ax.set_xlabel(f"importance [%]: {method}")
    ax.grid(axis="x", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def roc_curve(test, path, c, labels):
    """The ROC curve of the test candidates (labels: the names of class 1 and class 0), of every fold model, with the BCE and AUC."""
    fig, ax = plt.subplots(figsize=(7, 6))
    for k in range(settings.K_FOLDS):
        y, score, w = (test[key][test["model"] == k] for key in ("y", "score", "w"))
        fpr, tpr, _ = weighted_roc(y, score, sample_weight=w)
        ax.plot(tpr, fpr, lw=1.2, color=FOLDS[k], label=f"model {k}: AUC {np.trapezoid(tpr, fpr):.4f}, BCE {ml_fom.bce(y, score, w)[0]:.4f}")
    ax.plot([0, 1], [0, 1], color=GRAY, ls=":", lw=1, label="no separation")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 1.0)
    ax.set_xlabel(f"efficiency, {labels[0]}")
    ax.set_ylabel(f"efficiency, {labels[1]}")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def score_distributions(scores, threshold, path, c):
    """The normalized scores of the signal MC and of the sideband DATA, training (lines) and test (filled), with the prompt MC of
    the other particle and the working point; below, the test over training difference, with the weighted KS distances."""
    edges = np.linspace(0.0, 1.0, 41)
    centers = 0.5 * (edges[1:] + edges[:-1])
    fig, (ax, ax_diff) = plt.subplots(2, 1, figsize=(7, 7), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    for name, label, color in (("signal", 1, SIGNAL), ("background", 0, BACKGROUND)):
        (s_train, w_train), (s_test, w_test) = ((scores[role]["score"][scores[role]["y"] == label], scores[role]["w"][scores[role]["y"] == label]) for role in ("train", "test"))
        train, test = (np.histogram(s, edges, weights=w / w.sum())[0] for s, w in ((s_train, w_train), (s_test, w_test)))
        ax.stairs(train, edges, lw=1.5, color=color, label=f"{name}, training (KS {ml_fom.ks_statistic(s_train, s_test, w_train, w_test):.4f})")
        ax.stairs(test, edges, fill=True, alpha=0.25, color=color, label=f"{name}, test")
        ax_diff.plot(centers, 100.0 * (test - train) / np.where(train > 0, train, np.nan), "o-", ms=3, lw=1, color=color)
    other = scores["spectator_spectator"]
    ax.stairs(np.histogram(other["score"], edges, weights=other["w"] / other["w"].sum())[0], edges, lw=1.5, ls="--", color=GRAY, label=c["inputs"]["spectator"]["label"])
    for axis in (ax, ax_diff):
        axis.axvline(threshold, color="black", ls="--", lw=1, label=f"working point: score >= {threshold:.4f}")
        axis.grid(alpha=0.3)
    ax.set_yscale("log")
    ax.set_ylabel("fraction of the candidates")
    ax.legend(fontsize=9)
    ax_diff.axhline(0.0, color="gray", lw=1)
    ax_diff.set_ylim(-50, 50)
    ax_diff.set_xlabel("score")
    ax_diff.set_ylabel("(test - training) / training [%]")
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def confusion_matrix(test, threshold, path, c, labels):
    """The fractions of the test candidates of the two classes (labels) below and above the working point."""
    fractions = weighted_confusion(test["y"], test["score"] >= threshold, sample_weight=test["w"], labels=[0, 1], normalize="true")
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.imshow(fractions, cmap="Greys", vmin=0.0, vmax=1.0)
    ax.set_xticks([0, 1], ["rejected", "selected"])
    ax.set_yticks([0, 1], labels[::-1])
    for (i, j), value in np.ndenumerate(fractions):
        ax.text(j, i, f"{value:.4g}", ha="center", va="center", color="white" if value > 0.5 else "black")
    ax.set_title(f"score >= {threshold:.4f}", fontsize=10)
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)
