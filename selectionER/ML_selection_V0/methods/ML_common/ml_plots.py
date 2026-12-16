"""Figures of the ML selection checks.

- sculpting: made by feature_study.py for every trained candidate, from its scores file. The mass
  spectrum of the untrained DATA before and after the cut, and the background efficiency versus
  Bmass with the line of ml_fom.sculpting, both in its bins, with the mass regions of the
  analysis shaded.
- punzi_mass: also for every trained candidate. The DATA mass spectrum after the
  Punzi-optimal cut (page 1; a target inside the mass_windows of the case in those windows side by side,
  with the DATA excess N - B over the Punzi sidebands of each peak, and before the cut below them; the
  null target over the whole data_range) and after the cuts of MASS_CUT_VARIATIONS around it (5% tighter, 5%,
  10%, 15% and 20% looser): an excess only at the optimal cut is a fluctuation of the few candidates
  left at high threshold. Again in 1% steps (fine_variations), from 5% looser up to the tightest cut that
  still keeps a DATA candidate. A Punzi optimum at no cut (threshold 0) takes the steps in the score
  range instead.
- punzi: also for every trained candidate. The Punzi FOM and the signal and Punzi-sideband
  background efficiencies versus the threshold, on all candidates, validation and training.
- pt_dependence: also for every trained candidate. The efficiencies at the working point versus Bpt
  (ml_fom.study_metrics) of the signal, the spectators and the sideband DATA, and the nonprompt over
  prompt ratios: a selection without pT dependence is flat, and prompt and nonprompt alike.
- scan_history: for every scanned candidate (feature_study.py), from its scan summaries: the validation FOM of every
  trial in the order they ran with the best so far and its error (whether more trials would help), the other metrics
  of every trial (AUC, pAUC, sigeff, training loss, AUC gap, R_gap, kept step, duration) and the FOM against every
  hyperparameter.
- score_vs_mass: also for every trained candidate. How the score of the DATA depends on Bmass: the 2D
  distribution, the mean score and the working-point efficiency per mass bin, with the linear and the
  distance correlation of score and Bmass in the training sidebands.
Every figure carries its case in a box at its top left corner (label_sample). c is the case dict of
ml_samples.case: its mass regions (ML_selection/settings.py MASS) set the shading and the ranges.
"""
import numpy as np
from matplotlib.ticker import MaxNLocator
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm

import ml_fom

THRESHOLD_COLORS = {"looser": "tab:blue", "working_point": "tab:red", "tighter": "tab:green"}
MASS_CUT_VARIATIONS = (0.05, -0.05, -0.10, -0.15, -0.20)   # punzi_mass, pages 2-6: threshold + f |threshold|


def label_sample(fig, label):
    """The case (ntmix PbPb23, ntKp ppRef, ...) in a box at the top left corner of the figure, outside the
    axes, so that no page of any study can be read without it."""
    fig.text(0.004, 0.996, label, ha="left", va="top", fontsize=10, fontweight="bold",
             bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": "0.5"})


def shade_regions(ax, labels, c):
    """Signal window, training sidebands, the near-peak background of R_gap (from sculpting_gap off the
    peak to the edges of the line fit) and, hatched as they may overlap the training sidebands, the
    Punzi sidebands."""
    m, w, s0 = c["peak"], c["punzi_half_width"], c["punzi_sideband_start"]
    s1, gap = s0 + c["punzi_sideband_width"], c["sculpting_gap"]
    low, high = c["sculpting_excluded"]
    spans = [((m - w, m + w), "tab:red", "signal window")]
    spans += [((low, m - gap), "tab:green", "near-peak background (R_gap)"), ((m + gap, high), "tab:green", None)]
    spans += [(band, "tab:blue", "training sidebands" if i == 0 else None)
              for i, band in enumerate(c["training_sidebands"])]
    for (a, b), color, label in spans:
        ax.axvspan(a, b, color=color, alpha=0.12, lw=0, label=label if labels else None)
    for i, side in enumerate(c["punzi_sides"]):
        a, b = sorted((m + side * s0, m + side * s1))
        ax.axvspan(a, b, facecolor="none", edgecolor="tab:orange", hatch="//", lw=0,
                   label="Punzi sidebands" if labels and i == 0 else None)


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
    # The spectra count the thinned DATA as often as it was thinned; the efficiencies are within bins.
    weights = ml_fom.data_weights(bmass, c)
    before = np.histogram(bmass, edges, weights=weights)[0]
    top.stairs(before, edges, color="black", lw=1.5, label="before the cut")
    highest = before.max()
    total = np.histogram(bmass, edges)[0]
    used = total >= 20   # as the fit of ml_fom.sculpting
    for i, (name, entry) in enumerate(result.items()):
        color, mean = THRESHOLD_COLORS[name], entry["background_efficiency"]
        passed = score >= entry["threshold"]
        if name == "working_point":
            scaled = np.histogram(bmass[passed], edges, weights=weights[passed])[0] / mean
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
    top.set_title(title + "\n(in the training sidebands only the candidates not used for training)", fontsize=10)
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
        band.append(ml_fom.punzi_curve(y[pick], score[pick], w[pick], bmass[pick], window_background, c, grid, sidebands=False)[3])
    band = np.array(band)
    filled = np.all(np.isfinite(band), axis=0)
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(9, 8), gridspec_kw={"height_ratios": [1.4, 1]})
    top.fill_between(grid[filled], *np.percentile(band[:, filled], [16, 84], axis=0), color="grey", alpha=0.3, lw=0,
                     label="validation ±1σ")
    for (name, arrays), style, width in zip(samples.items(), ("-", "--", ":"), (2.0, 1.2, 1.2)):
        label = {"train": "training"}.get(name, name)
        background, signal, _, fom = ml_fom.punzi_curve(*arrays, window_background, c, grid, sidebands=name == "all")
        top.plot(grid, fom, ls=style, lw=width, marker=".", ms=3, color="black", label=f"Punzi FOM, {label}")
        bottom.plot(grid, signal, ls=style, lw=width, color="tab:red", label=f"signal eff., {label}")
        bottom.plot(grid, background, ls=style, lw=width, color="tab:blue", label=f"background eff., {label}")
        if name == "all":
            point = np.argmin(np.abs(grid - threshold))
            working_point = (f"working point {threshold:.2f} (all): signal eff. {signal[point]:.3f}, "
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
    """The DATA after the pre-cut in 10 MeV bins, after the cut (top) and before it (bottom): page 1 at the
    Punzi-optimal threshold, then one page per variation f of the threshold, threshold + f |threshold| (threshold + f
    when the Punzi optimum is no cut, threshold 0). A target inside one of the mass_windows of the case (ntmix: the
    psi(2S) and X(3872) ones) is drawn in those windows side by side (mass_in_windows), any other (the null target)
    over the whole data_range (mass_after_cut)."""
    scale = abs(threshold) or 1.0
    unit = "" if threshold else " of the score range"
    mass_pages(bmass, score, [(threshold, f"score >= {threshold:.4f}")] + [
        (threshold + f * scale, f"score >= {threshold + f * scale:.4f}\n(optimal score: {threshold:.4f}, "
                                f"{abs(100 * f):g}%{unit} {'tighter' if f > 0 else 'looser'})") for f in variations], path, c)


def mass_pages(bmass, score, pages, path, c):
    """The pages of punzi_mass, one per (cut, text) of pages: the DATA with score >= cut, the cut as text writes it
    (lines; CWoLa builds its own)."""
    windowed = any(low < c["peak"] < high for low, high in c["mass_windows"])
    with PdfPages(path) as pdf:
        for cut, text in pages:
            fig = (mass_in_windows if windowed else mass_after_cut)(bmass, score, cut, text, c)
            label_sample(fig, c["label"])
            pdf.savefig(fig)
            plt.close(fig)


def mass_after_cut(bmass, score, threshold, text, c):
    """One page of punzi_mass over the whole data_range, with the Punzi window and sidebands of the target."""
    m, w, s0, width = c["peak"], c["punzi_half_width"], c["punzi_sideband_start"], c["punzi_sideband_width"]
    edges = np.arange(c["data_range"][0], c["data_range"][1] + 1e-9, 0.010)
    passed = score >= threshold
    weights = ml_fom.data_weights(bmass, c)   # the thinned DATA counted as often as it was thinned
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(9, 9), gridspec_kw={"height_ratios": [2, 1.2]})
    for ax, keep, label in ((top, passed, text),
                            (bottom, np.ones_like(passed), "before the cut")):
        ax.axvspan(m - w, m + w, color="tab:red", alpha=0.15, lw=0, label="Punzi window")
        for i, side in enumerate(c["punzi_sides"]):
            ax.axvspan(m + side * s0, m + side * (s0 + width), color="tab:orange", alpha=0.15, lw=0,
                       label="Punzi sidebands" if i == 0 else None)
        for (name, mass), color in zip(c["marks"].items(), ("tab:red", "tab:purple")):
            ax.axvline(mass, color=color, ls="--", lw=0.8, label=name)
        counts = np.histogram(bmass[keep], edges, weights=weights[keep])[0]
        ax.stairs(counts, edges, color="black", lw=1.2, label=label)
        ax.set_ylim(0, 1.45 * max(counts.max(), 1))
        ax.set_ylabel("candidates / 10 MeV")
        ax.legend(fontsize=10, loc="upper right")
    bottom.set_xlabel("Bmass [GeV]")
    fig.tight_layout()
    return fig


def mass_in_windows(bmass, score, threshold, text, c):
    """One page of punzi_mass in the mass_windows of the case side by side, each with its mark (marks): after the
    cut (top) with the excess of the window of every mark, N - B (its signal window: punzi_half_width for the
    target, half_widths for the others; B: the DATA of the Punzi sidebands around it scaled to the window, as
    ml_fom.window_background) and Z = (N - B) / sqrt(B), and before the cut (bottom, half as high, the one legend). Only
    the window and sidebands of the target, those of the optimization, are shaded."""
    passed = score >= threshold
    weights = ml_fom.data_weights(bmass, c)   # the thinned DATA counted as often as it was thinned
    s0, width, sides = c["punzi_sideband_start"], c["punzi_sideband_width"], c["punzi_sides"]
    half = {**c["half_widths"], c["peak"]: c["punzi_half_width"]}
    fig, axes = plt.subplots(2, len(c["mass_windows"]), sharex="col", figsize=(10, 7.5), gridspec_kw={"height_ratios": [2, 0.6]})
    fig.subplots_adjust(left=0.08, right=0.92, top=0.94, bottom=0.08, wspace=0.03, hspace=0.05)
    handles = {}
    for column, ((low, high), (top, bottom)) in enumerate(zip(c["mass_windows"], axes.T)):
        marks = [(name, mass, color) for (name, mass), color in zip(c["marks"].items(), ("tab:red", "tab:purple"))
                 if low < mass < high]
        edges = np.arange(low, high + 1e-9, 0.010)
        for ax, keep in ((top, passed), (bottom, np.ones_like(passed))):
            for name, mass, color in marks:
                if mass == c["peak"]:   # the Punzi window and sidebands of the optimization: the target's only
                    ax.axvspan(mass - half[mass], mass + half[mass], color="tab:red", alpha=0.15, lw=0, label="Punzi window")
                    for i, side in enumerate(sides):
                        ax.axvspan(mass + side * s0, mass + side * (s0 + width), color="tab:orange", alpha=0.15, lw=0,
                                   label="Punzi sidebands" if i == 0 else None)
                ax.axvline(mass, color=color, ls="--", lw=0.8, label=name)
            counts = np.histogram(bmass[keep], edges, weights=weights[keep])[0]
            error = np.sqrt(np.histogram(bmass[keep], edges, weights=weights[keep] ** 2)[0])
            ax.stairs(counts + error, edges, baseline=counts - error, fill=True, color="grey", alpha=0.35, lw=0,
                      label="statistical uncertainty")
            ax.stairs(counts, edges, color="black", lw=1.2, label="before the cut")
            ax.set_ylim(0, (1.6 if ax is top else 2.3) * max((counts + error).max(), 1))
            ax.set_xlim(low, high)
            if column:
                ax.yaxis.tick_right()
        lines = text.split("\n") if column == 0 else []
        for name, mass, _ in marks:
            offset = bmass[passed] - mass
            n = weights[passed][np.abs(offset) < half[mass]].sum()
            in_sidebands = np.any([(side * offset > s0) & (side * offset < s0 + width) for side in sides], axis=0)
            scale = half[mass] / width * 2 / len(sides)
            b, b_error = scale * weights[passed][in_sidebands].sum(), scale * np.sqrt(np.sum(weights[passed][in_sidebands] ** 2))
            lines.append(f"{name}: N = {n:.0f}, B = {b:.1f} $\\pm$ {b_error:.1f}, excess {n - b:.1f}, "
                         f"Z = {(n - b) / np.sqrt(b):.1f}")
        top.text(0.03, 0.97, "\n".join(lines), transform=top.transAxes, ha="left", va="top", fontsize=9,
                 bbox={"facecolor": "white", "edgecolor": "0.7", "alpha": 0.9})
        bottom.set_xlabel("Bmass [GeV]")
        handles.update(zip(*reversed(bottom.get_legend_handles_labels())))
    axes[0, 0].set_ylabel("candidates / 10 MeV")
    axes[1, 0].set_ylabel("candidates / 10 MeV")
    axes[1, -1].legend(handles.values(), handles.keys(), fontsize=7, ncol=2, loc="upper right")
    return fig


def score_vs_mass(bmass, score, threshold, path, title, c):
    """How the score depends on the mass, on all DATA (each candidate by the model of its fold) of data_range in
    10 MeV bins: the 2D distribution of score and Bmass (log colour; the thinned DATA counted as often as it was
    thinned) with the working point, the mean score per bin, and the efficiency of the working-point cut per bin
    (the thinning is the same within a bin, so these two count the candidates as they are), with the mass
    regions of the case shaded (shade_regions) and its marks. On the DATA of the training sidebands (never
    thinned): the linear correlation coefficient r of score and Bmass, and the squared distance correlation
    dCor^2 (the quantity of the NN mass penalty, 0 only for independent variables), the mean of 10 random
    subsets of 2000 candidates with its error, and the same with the mass shuffled: the level of no dependence
    (dCor^2 of finite samples is positive)."""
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
    counts = np.histogram2d(bmass, score, (edges, score_edges), weights=ml_fom.data_weights(bmass, c))[0]
    mesh = top.pcolormesh(edges, score_edges, np.ma.masked_equal(counts.T, 0), norm=LogNorm(), cmap="viridis", rasterized=True)
    fig.colorbar(mesh, cax=fig.add_subplot(grid[0, 1]), label="candidates")
    top.axhline(threshold, color="tab:red", ls="--", lw=1.2, label=f"working point {threshold:.4f}")
    top.set_xlim(*c["data_range"])
    top.set_ylabel("score")
    top.set_title(title, fontsize=10, loc="right")
    top.legend(fontsize=9, loc="upper right")
    shade_regions(middle, True, c)
    shade_regions(bottom, False, c)
    for ax in (top, middle, bottom):
        for (name, mass), color in zip(c["marks"].items(), ("tab:red", "tab:purple")):
            ax.axvline(mass, color=color, ls=":", lw=0.8, label=name if ax is bottom else None)
    middle.errorbar(centers, mean, spread / np.sqrt(total), xerr=0.005, fmt="o", ms=3, color="black", label="mean score")
    middle.set_ylabel("mean score")
    middle.set_title(f"DATA of the training sidebands ({int(sideband.sum())}): r(score, Bmass) {r:+.4f}, dCor$^2$ {np.mean(dcor):.5f} "
                     f"± {np.std(dcor) / np.sqrt(10):.5f} (Bmass shuffled {np.mean(shuffled):.5f} ± {np.std(shuffled) / np.sqrt(10):.5f})", fontsize=9)
    middle.legend(fontsize=8, loc="best")
    bottom.errorbar(centers, eff, err, xerr=0.005, fmt="o", ms=3, color="tab:red")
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
    """metrics: ml_fom.study_metrics of one training. Top: the efficiencies at the working point in its Bpt bins
    of the signal, the spectators and the DATA of the training sidebands; bottom: nonprompt over prompt, X(3872)
    and psi(2S) (the inputs with a nonprompt partner)."""
    dependence = metrics["pt_dependence"]
    edges = np.array(dependence["edges"])
    centers, half = 0.5 * (edges[:-1] + edges[1:]), 0.5 * np.diff(edges)
    labels = {"signal": c["inputs"]["signal"]["label"], "background": "DATA, training sidebands",
              **{key: c["inputs"][key]["label"] for key in c["spectators"]}}
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(9, 8), gridspec_kw={"height_ratios": [1.6, 1]})
    for k, (name, label) in enumerate(labels.items()):
        eff, err = np.array(dependence[name]).T
        top.errorbar(centers + 0.08 * (k - 2) * half, eff, err, xerr=half, fmt="o", ms=4, label=label,
                     color="black" if name == "background" else None)
    top.set_yscale("log")
    top.set_ylabel(f"efficiency at the working point {metrics['working_point']['threshold']:.2f}")
    top.set_title(title, fontsize=10)
    top.legend(fontsize=8)
    for prompt, nonprompt in (("signal", "signal_nonprompt"), ("spectator", "spectator_nonprompt")):
        if nonprompt in dependence:
            (a, da), (b, db) = (np.array(dependence[key]).T for key in (nonprompt, prompt))
            bottom.errorbar(centers, a / b, a / b * np.hypot(da / a, db / b), xerr=half, fmt="o", ms=4,
                            label=f"{labels[nonprompt]} / {labels[prompt]}")
    bottom.axhline(1.0, color="grey", ls="--", lw=1)
    bottom.set_ylabel("nonprompt / prompt")
    bottom.set_xlabel("Bpt [GeV]")
    bottom.legend(fontsize=8)
    fig.tight_layout()
    label_sample(fig, c["label"])
    fig.savefig(path)
    plt.close(fig)


def trimming(comparison, scores_full, scores_trimmed, path, title, c):
    """fullPOOL/<name>/trimmed/comparison.pdf: the importance of the full set <name> with the trimming rule,
    the metrics of the full set and of its trimmed version side by side, their DATA mass spectra at their
    working points, and their Punzi curves (comparison: the content of comparison.json)."""
    rule, full_name = comparison["rule"], comparison["set"]
    runs = {full_name: (comparison["full"], scores_full), f"{full_name}/trimmed": (comparison["trimmed"], scores_trimmed)}
    colors = dict(zip(runs, ("tab:blue", "tab:red")))
    with PdfPages(path) as pdf:
        ranked = sorted(comparison["importance"].items(), key=lambda item: -item[1])
        names, shares = [n for n, _ in ranked], np.array([s for _, s in ranked])
        y = np.arange(len(names))
        fig, ax = plt.subplots(figsize=(9, 0.5 * len(names) + 2.5))
        ax.barh(y, shares, color=["tab:green" if n in comparison["kept"] else "lightgrey" for n in names],
                label="individual (green: kept)")
        ax.plot(np.cumsum(shares), y, "o-", color="black", label="cumulative")
        ax.axvline(rule["cumulative"], color="tab:purple", ls="--", label=f"{100 * rule['cumulative']:g}% cumulative")
        ax.set_yticks(y)
        ax.set_yticklabels(names)
        ax.invert_yaxis()
        ax.set_xlim(0.0, 1.05)
        ax.set_xlabel(f"importance share in {full_name} ({comparison['full']['importance_method']})")
        ax.set_title(f"{title}: trimming")
        ax.legend(fontsize=8, loc="lower right")
        fig.tight_layout()
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        fig, axes = plt.subplots(2, 3, figsize=(14, 8))
        entries = [entry for entry, _ in runs.values()]
        panels = [(f"validation {f}", [(e["validation"][f], e["errors"][f]) for e in entries]) for f in ml_fom.FOMS]
        panels += [("Punzi FOM at the working point", [(e["working_point"]["punzi"], 0.0) for e in entries]),
                   ("R_gap at the working point", [(e["sculpting"]["R_gap"], e["sculpting"]["R_gap_error"]) for e in entries])]
        for ax, (label, values) in zip(axes.flat, panels):
            for k, (name, (v, e)) in enumerate(zip(runs, values)):
                ax.errorbar(k, v, e, fmt="o", color=colors[name], ms=7)
            ax.set_xticks(range(len(runs)))
            ax.set_xticklabels([f"{n} ({len(e['features'])})" for n, (e, _) in runs.items()])
            ax.set_xlim(-0.5, len(runs) - 0.5)
            ax.set_title(label, fontsize=10)
            ax.grid(axis="y", alpha=0.3)
        gain = comparison["trimmed_minus_full"]
        fig.suptitle(f"{title}: {full_name}/trimmed minus {full_name} (paired): " + ", ".join(
            f"{f} {gain[f]['gain']:+.4f} ± {gain[f]['sigma']:.4f}" for f in ml_fom.FOMS), fontsize=10)
        fig.tight_layout()
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        edges = np.arange(c["data_range"][0], c["data_range"][1] + 1e-9, 0.010)
        fig, ax = plt.subplots(figsize=(9, 6))
        m, w, s0, width, sides = c["peak"], c["punzi_half_width"], c["punzi_sideband_start"], c["punzi_sideband_width"], c["punzi_sides"]
        ax.axvspan(m - w, m + w, color="tab:red", alpha=0.12, lw=0)
        for side in sides:
            ax.axvspan(m + side * s0, m + side * (s0 + width), color="tab:orange", alpha=0.12, lw=0)
        for mass in c["marks"].values():
            ax.axvline(mass, color="tab:purple", ls="--", lw=0.8)
        highest = 0.0
        for name, (entry, scores) in runs.items():
            bmass, score = scores["sculpt"]["bmass"], scores["sculpt"]["score"]
            weights = ml_fom.data_weights(bmass, c)
            passed = score >= entry["working_point"]["threshold"]
            counts = np.histogram(bmass[passed], edges, weights=weights[passed])[0]
            ax.stairs(counts, edges, color=colors[name], lw=1.5, label=name)
            highest = max(highest, counts.max())
        ax.set_ylim(0, 1.45 * highest)
        ax.set_xlabel("Bmass [GeV]")
        ax.set_ylabel("candidates / 10 MeV")
        ax.set_title(f"{title}: DATA at each working point", fontsize=10)
        ax.legend(fontsize=10, loc="upper right")
        fig.tight_layout()
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(9, 5))
        for name, (entry, scores) in runs.items():
            full = ml_fom.full_sample(scores)
            _, _, grid, fom = ml_fom.punzi_curve(*full, ml_fom.window_background(full[3][full[0] == 0], c), c)
            ax.plot(grid, fom, marker=".", ms=3, color=colors[name], label=f"{name}, working point {entry['working_point']['threshold']:.2f}")
            ax.axvline(entry["working_point"]["threshold"], color=colors[name], ls="--", lw=0.8)
        ax.set_xlabel("classifier threshold (score >= threshold)")
        ax.set_ylabel(f"e_S / S_min(B), a = {ml_fom.settings.PUNZI_A:g}, b = {ml_fom.settings.PUNZI_B:g}")
        ax.set_title(f"{title}: Punzi FOM", fontsize=10)
        ax.legend(fontsize=8)
        fig.tight_layout()
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)


# scan_history, page 2: (user attribute of a trial, where its error is: "errors" its bootstrap error, or the attribute
# holding it, or None, its label) of every panel but the last, the trial duration.
SCAN_METRICS = (("auc", "errors", "validation AUC"), ("pauc", "errors", "validation pAUC"), ("sigeff", "errors", "validation sigeff"),
                ("validation_loss", None, "loss at the kept step\n(validation; training: open)"),
                ("auc_gap", "auc_gap_error", "AUC gap (train - val.)\n(its limit: dash)"),
                ("R_gap", "R_gap_error", "R_gap (sculpting)"), ("kept_step", None, "epoch / round kept"))


def scan_history(trials, fom, path, title, c):
    """scan_history.pdf of a scanned candidate: its trials in the order they ran (job after job; the first 10 of a job are
    TPE's random start-up trials). Trials that finished: completed (dots, with the bootstrap error of their validation
    FOM) and rejected by the overtraining test (crosses); pruned or failed ones (no metrics) as ticks at the bottom.
    Page 1: the validation FOM `fom` (the objective), the best so far with its error band, and the gain of the best over
    the best of the first half of the trials in units of its error: more trials help only while the best still rises
    by more than its error. Page 2: the other metrics of every trial (SCAN_METRICS). Page 3: the FOM against every
    scanned hyperparameter (log axis for those spanning more than a decade), the best trial starred."""
    position = np.arange(1, len(trials) + 1)
    measured = np.array([fom in t["user_attrs"] for t in trials])
    completed = np.array([t["state"] == "COMPLETE" for t in trials])
    rejected = measured & ~completed
    value = np.array([t["user_attrs"][fom] if m else np.nan for t, m in zip(trials, measured)])
    error = np.array([t["user_attrs"]["errors"][fom] if m else np.nan for t, m in zip(trials, measured)])
    # The best completed trial after each trial (none before the first one).
    best_index, best = [], None
    for i in range(len(trials)):
        best = i if completed[i] and (best is None or value[i] > value[best]) else best
        best_index.append(best)
    best_so_far = np.array([np.nan if b is None else value[b] for b in best_index])
    best_error = np.array([np.nan if b is None else error[b] for b in best_index])
    gain = (best_so_far[-1] - best_so_far[len(trials) // 2 - 1]) / error[best]
    with PdfPages(path) as pdf:
        fig, ax = plt.subplots(figsize=(9, 5.5))
        ax.errorbar(position[completed], value[completed], error[completed], fmt="o", ms=4, color="tab:blue", label="completed trial")
        ax.plot(position[rejected], value[rejected], "x", color="tab:red", label="rejected: overtrained (AUC gap)")
        ax.step(position, best_so_far, where="post", color="black", lw=1.5, label="best so far")
        ax.fill_between(position, best_so_far - best_error, best_so_far + best_error, step="post", color="black",
                        alpha=0.12, lw=0, label="its bootstrap error")
        low = np.nanmin(value - error) if measured.any() else 0.0
        ax.plot(position[~measured], np.full((~measured).sum(), low), "|", ms=12, color="gray", label="pruned or failed")
        ax.axvline(len(trials) // 2 + 0.5, color="gray", ls=":", lw=1)
        ax.set_xlabel("trial (in the order they ran)")
        ax.set_ylabel(f"validation {fom}")
        ax.set_title(f"{title}: best trial {best + 1} of {len(trials)}, {fom} {value[best]:.5g} +- {error[best]:.2g}; gain over the "
                     f"best of the first {len(trials) // 2}: {gain:+.1f} sigma", fontsize=9)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        fig, axes = plt.subplots(4, 2, figsize=(11, 12), sharex=True)
        attrs = [t["user_attrs"] for t in trials]
        for ax, (key, source, label) in zip(axes.flat, SCAN_METRICS):
            y = np.array([a[key] if m else np.nan for a, m in zip(attrs, measured)])
            yerr = np.array([(a["errors"][key] if source == "errors" else a[source]) if m and source else np.nan
                             for a, m in zip(attrs, measured)])
            for mask, marker, color in ((completed, "o", "tab:blue"), (rejected, "x", "tab:red")):
                ax.errorbar(position[mask], y[mask], yerr[mask], fmt=marker, ms=4, color=color)
            if key == "validation_loss":
                ax.plot(position[measured], [a["train_loss"] for a, m in zip(attrs, measured) if m], "o", mfc="none", ms=5, color="tab:blue")
            if key == "auc_gap":
                ax.plot(position[measured], [a["auc_gap_limit"] for a, m in zip(attrs, measured) if m], "_", ms=10, color="tab:red")
            if key == "R_gap":
                ax.axhline(1.0, color="gray", lw=1)
            ax.plot(best + 1, y[best], "*", ms=14, color="gold", mec="black", zorder=3)
        duration = np.array([t["duration_s"] / 60.0 for t in trials])
        axes.flat[-1].plot(position, duration, "o", ms=4, color="tab:blue")
        axes.flat[-1].plot(best + 1, duration[best], "*", ms=14, color="gold", mec="black", zorder=3)
        for ax, label in zip(axes.flat, [label for *_, label in SCAN_METRICS] + ["trial duration [min]"]):
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            ax.set_ylabel(label, fontsize=9)
            ax.grid(alpha=0.3)
        for ax in axes[-1]:
            ax.set_xlabel("trial (in the order they ran; star: the best)")
        fig.tight_layout(rect=(0.015, 0, 1, 0.98))
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        names = list(dict.fromkeys(name for t in trials for name in t["params"]))
        fig, axes = plt.subplots(int(np.ceil(len(names) / 3)), 3, figsize=(12, 3.2 * np.ceil(len(names) / 3)), squeeze=False)
        for ax, name in zip(axes.flat, names):
            raw = [t["params"].get(name) for t in trials]
            categorical = any(isinstance(v, str) for v in raw)
            levels = sorted({str(v) for v in raw}) if categorical else None
            x = np.array([levels.index(str(v)) if categorical else (np.nan if v is None else v) for v in raw], dtype=np.float64)
            for mask, marker, color in ((completed, "o", "tab:blue"), (rejected, "x", "tab:red")):
                ax.plot(x[mask], value[mask], marker, ms=4, ls="none", color=color)
            ax.plot(x[best], value[best], "*", ms=14, color="gold", mec="black")
            if categorical:
                ax.set_xticks(range(len(levels)), levels, fontsize=8)
            elif np.nanmin(x) > 0 and np.nanmax(x) > 10 * np.nanmin(x):
                ax.set_xscale("log")
            ax.set_xlabel(name)
            ax.set_ylabel(f"validation {fom}", fontsize=8)
            ax.grid(alpha=0.3)
        for ax in axes.flat[len(names):]:
            ax.axis("off")
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)
