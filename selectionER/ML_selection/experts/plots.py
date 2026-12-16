"""Every plot of the experts, one function per PDF. Colours: signal (label 1) orange, background (label 0) blue,
magnitudes gray; folds on a viridis ramp; the cuts of the checks (feature: the Punzi working point of each pT bin; CWoLa: 10 %, 1 %,
0.1 % of the sideband DATA) from dark to light gray. In CWoLa plots the MC is drawn dashed and labelled "comparison only". The backend is set by MPLBACKEND=Agg
(job.sh)."""
import matplotlib.pyplot as plt
import numpy as np
import optuna
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm
from optuna.visualization import matplotlib as optuna_plots
from sklearn.metrics import roc_curve

from experts import common, metrics

SIGNAL, BACKGROUND, GRAY = "#f47230", "#257de0", "#6b6b6b"
FOLDS = plt.cm.viridis(np.linspace(0, 0.9, common.K))
plt.rcParams.update({"figure.figsize": (11, 7), "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white", "axes.grid": True,
                     "grid.alpha": 0.3, "font.size": 10})


def save(pdf, fig, title):
    fig.suptitle(title, x=0.01, ha="left", fontsize=10, color=GRAY)
    pdf.savefig(fig)
    plt.close(fig)


def labels(strategy):
    return ("signal MC", "sideband DATA") if strategy == "feature" else ("signal-region DATA", "sideband DATA")


def tuning(path, study, title):
    """The Optuna study: history, pruning curves, importances, slices, parallel coordinates, the contour of the two
    most important parameters, the timeline, and the recorded metrics of every trial."""
    complete = [t for t in study.trials if t.state == optuna.trial.TrialState.COMPLETE]
    order = list(optuna.importance.get_param_importances(study))
    with PdfPages(path) as pdf:
        for plot in (optuna_plots.plot_optimization_history, optuna_plots.plot_intermediate_values, optuna_plots.plot_param_importances,
                     optuna_plots.plot_slice, optuna_plots.plot_parallel_coordinate, optuna_plots.plot_timeline, optuna_plots.plot_edf,
                     lambda s: optuna_plots.plot_contour(s, params=order[:2])):
            with plt.rc_context():  # Optuna's plots switch to the ggplot style: keep it inside them
                fig = np.ravel(plot(study))[0].figure
            fig.set_size_inches(14, 7)
            save(pdf, fig, title)
        fig, axes = plt.subplots(2, 3, figsize=(14, 8), layout="constrained")
        number = [t.number for t in complete]
        for ax, key in zip(axes.flat, ("valid_auc", "train_auc", "bce_gap", "mass_learning", "size", "seconds")):
            ax.scatter(number, [t.user_attrs[key] for t in complete], c=[t.value for t in complete], cmap="Greys_r", edgecolors=GRAY, linewidths=0.5, s=14)
            ax.scatter([study.best_trial.number], [study.best_trial.user_attrs[key]], marker="*", s=180, color="#1b1b1b", label="best")
            ax.set(xlabel="trial", ylabel=key)
        axes.flat[3].axhline(1, color=GRAY, ls=":")
        axes.flat[0].legend()
        save(pdf, fig, f"{title} — per trial (colour: validation BCE, darker = better)")


def training(path, histories, features, title):
    """Per fold: the training curves (NN per epoch, XGB per round), the XGB importances, the QSVM kernel diagnostics,
    or the combiner's coefficients."""
    with PdfPages(path) as pdf:
        if "curve" in histories[0]:
            keys = [key for key in histories[0]["curve"][0] if key not in ("epoch", "round") and not key.startswith("valid_")]
            fig, axes = plt.subplots(2, (len(keys) + 1) // 2, figsize=(14, 8), layout="constrained", squeeze=False)
            for ax, key in zip(axes.flat, keys):
                for k, h in enumerate(histories):
                    x = np.arange(1, len(h["curve"]) + 1)
                    ax.plot(x, [r[key] for r in h["curve"]], color=FOLDS[k], label=f"fold {k} train" if key.startswith("train_") else f"fold {k}")
                    if key.startswith("train_"):
                        ax.plot(x, [r[key.replace("train_", "valid_")] for r in h["curve"]], color=FOLDS[k], ls="--")
                    ax.axvline(h["size"], color=FOLDS[k], ls=":", lw=0.8)
                ax.set(xlabel="epoch / round", ylabel=key.replace("train_", "") + (" (solid train, dashed validation)" if key.startswith("train_") else ""))
                if key in ("lr", "grad_norm"):
                    ax.set_yscale("log")
            axes.flat[0].legend(fontsize=8)
            save(pdf, fig, f"{title} — training curves (dotted: kept epoch/round)")
        if "importance" in histories[0]:
            fig, axes = plt.subplots(1, 2, layout="constrained")
            for ax, key in zip(axes, ("gain", "shap")):
                values = np.array([h["importance"][key] for h in histories])
                values = values / values.sum(axis=1, keepdims=True)
                ax.barh(features, values.mean(0), xerr=values.std(0), color=GRAY)
                ax.set(xlabel=f"{key} share (mean ± std over folds)")
            save(pdf, fig, f"{title} — XGB importance")
        if "diagnostics" in histories[0]:
            fig, axes = plt.subplots(2, 3, figsize=(14, 8), layout="constrained")
            edges = np.linspace(0, 1, 51)
            for k, h in enumerate(histories):
                d = h["diagnostics"]
                for ax, name, color in zip(axes[0], ("SS", "BB", "SB"), (SIGNAL, BACKGROUND, GRAY)):
                    ax.stairs(np.array(d[f"kernel_{name}"]["histogram"]) / np.sum(d[f"kernel_{name}"]["histogram"]), edges, color=color, alpha=0.4 + 0.12 * k)
                    ax.set(xlabel=f"kernel value, {name} pairs", yscale="log")
                axes[1, 0].plot(d["eigenvalues"][:200], color=FOLDS[k], label=f"fold {k}: dim {d['effective_dimension']:.1f}, KTA {d['alignment']:.3f}")
            axes[1, 0].set(yscale="log", xlabel="eigenvalue index", ylabel="eigenvalue / trace")
            axes[1, 0].legend(fontsize=8)
            h = histories[0]["decision"]
            for part, ls in (("train", "-"), ("valid", "--")):
                axes[1, 1].stairs(h[f"{part}_signal"], h["edges"], color=SIGNAL, ls=ls, label=f"{part} label 1")
                axes[1, 1].stairs(h[f"{part}_background"], h["edges"], color=BACKGROUND, ls=ls, label=f"{part} label 0")
            axes[1, 1].set(xlabel="SVC decision (fold 0)", yscale="log")
            axes[1, 1].legend(fontsize=8)
            text = "\n".join(f"fold {k}: SV {h['diagnostics']['support_signal']}+{h['diagnostics']['support_background']}, at bound "
                             f"{h['diagnostics']['support_at_bound']:.2f}, fit {h['seconds_fit']:.0f} s, QSVC-Aer {h['check_qsvc_vs_aer']:.1e}, "
                             f"Platt {h['platt'][0]:.2f} {h['platt'][1]:+.2f}" for k, h in enumerate(histories))
            axes[1, 2].text(0, 1, text, va="top", fontsize=8, family="monospace")
            axes[1, 2].axis("off")
            save(pdf, fig, f"{title} — QSVM kernel and support vectors")
        if "coefficients" in histories[0]:
            fig, ax = plt.subplots(layout="constrained")
            values = np.array([h["coefficients"] for h in histories])
            names = histories[0]["names"]
            for k in range(len(values)):
                ax.scatter(names, values[k], color=FOLDS[k], label=f"fold {k}")
            ax.set(ylabel="coefficient on logit(score) (standardized)")
            ax.legend()
            save(pdf, fig, f"{title} — stacking coefficients")


def performance(path, c, table, p, own, importance, samples, scores, strategy, features, title):
    """ROC per fold, train-vs-test score distributions with KS, calibration, permutation importance and the score
    distributions of the DATA and the prompt MC."""
    y, w, fold = table["y"], table["w"], table["fold"]
    one, zero = labels(strategy)
    with PdfPages(path) as pdf:
        fig, ax = plt.subplots(figsize=(9, 6), layout="constrained")
        for k in range(common.K):
            test = fold == k
            fpr, tpr, _ = roc_curve(y[test], p[test], sample_weight=w[test])
            ax.plot(tpr, fpr, color=FOLDS[k], label=f"fold {k}: AUC {metrics.auc(y[test], p[test], w[test]):.4f}, BCE {metrics.bce(y[test], p[test], w[test]):.4f}")
        ax.set(xlabel=f"efficiency of {one}", ylabel=f"efficiency of {zero}", yscale="log", ylim=(1e-4, 1))
        ax.legend(fontsize=8)
        save(pdf, fig, f"{title} — ROC of the test folds")
        if own is not None:
            fig, axes = plt.subplots(2, common.K, figsize=(16, 7), layout="constrained", sharex=True, gridspec_kw={"height_ratios": [3, 1]})
            edges = np.linspace(0, 1, 41)
            for k, (rows, s) in enumerate(own):
                test = fold == k
                for label, color in ((1, SIGNAL), (0, BACKGROUND)):
                    a, b = y[rows] == label, test & (y == label)
                    h_train = np.histogram(s[a], edges, weights=w[rows][a] / w[rows][a].sum())[0]
                    h_test = np.histogram(p[b], edges, weights=w[b] / w[b].sum())[0]
                    distance, pvalue = metrics.ks(s[a], p[b], w[rows][a], w[b])
                    axes[0, k].stairs(h_train, edges, color=color, label=f"label {label} train")
                    axes[0, k].stairs(h_test, edges, color=color, ls="--", label=f"test, KS {distance:.3f} p {pvalue:.2f}")
                    axes[1, k].plot(0.5 * (edges[1:] + edges[:-1]), h_test / np.where(h_train > 0, h_train, np.nan), color=color)
                axes[0, k].set(yscale="log", title=f"fold {k}")
                axes[0, k].legend(fontsize=7)
                axes[1, k].set(xlabel="score", ylim=(0.5, 1.5))
            axes[1, 0].set_ylabel("test / train")
            save(pdf, fig, f"{title} — overtraining: each model on its training rows (solid) and its test fold (dashed)")
        fig, axes = plt.subplots(1, 2, figsize=(14, 6), layout="constrained")
        mean, fraction, weight = metrics.calibration(y, p, w)
        axes[0].plot([0, 1], [0, 1], color=GRAY, ls=":")
        axes[0].plot(mean, fraction, "o-", color=GRAY)
        axes[0].set(xlabel="mean score in the bin", ylabel="weighted fraction of label 1", title="calibration (out-of-fold)")
        axes[1].bar(np.arange(len(weight)) / len(weight), weight / weight.sum(), width=1 / len(weight), align="edge", color=GRAY)
        axes[1].set(xlabel="score", ylabel="weight fraction", yscale="log")
        save(pdf, fig, f"{title} — calibration")
        if importance is not None:
            fig, axes = plt.subplots(1, 2, layout="constrained")
            for ax, j, text in ((axes[0], 0, "BCE increase"), (axes[1], 1, "AUC drop")):
                ax.barh(features, importance[:, :, j].mean(0), xerr=importance[:, :, j].std(0), color=GRAY)
                ax.set(xlabel=f"{text} when the input is shuffled (mean ± std over folds)")
            save(pdf, fig, f"{title} — permutation importance on the test folds")
        fig, ax = plt.subplots(layout="constrained")
        edges = np.linspace(0, 1, 51)
        data = samples["data"]
        region, sideband = common.regions(c, data["mass"])
        for mask, color, text in ((data["cut"] & region, SIGNAL, "DATA signal region"), (data["cut"] & sideband, BACKGROUND, "DATA sidebands")):
            ax.stairs(np.histogram(scores["data"][mask], edges)[0] / mask.sum(), edges, color=color, label=text)
        for kind, color, ls in (("signal", SIGNAL, "--"), ("spectator", GRAY, ":")):
            s = samples[kind]
            mine = s["cut"]
            ax.stairs(np.histogram(scores[kind][mine], edges, weights=s["w"][mine] / s["w"][mine].sum())[0], edges, color=color, ls=ls,
                      label=c["inputs"][kind]["label"] + (" (comparison only)" if strategy == "cwola" else ""))
        ax.set(xlabel="score (out-of-fold)", ylabel="fraction", yscale="log")
        ax.legend(fontsize=8)
        save(pdf, fig, f"{title} — scores after the pre-cut")


def physics(path, c, strategy, samples, scores, margins, main, names, scans, punzis, inclusive, title):
    """The Punzi scan in each pT bin (signal MC against the Punzi-sideband DATA; for CWoLa a comparison only); CWoLa only:
    the signal-region excess Z along its pT-inclusive cuts (DATA only, inclusive: metrics.z_scan); the background
    efficiency and spectra versus mass at the cuts, the score versus mass, the efficiencies versus pT, centrality and year
    at the main cut. margins: per cut and input, the score minus the threshold of the candidate's pT bin."""
    data, signal = samples["data"], samples["signal"]
    keep = data["cut"]
    mass, score = data["mass"][keep], scores["data"][keep]
    region, sideband = common.regions(c, mass)
    mc = " (comparison only)" if strategy == "cwola" else ""
    colors = dict(zip(margins, ("#1b1b1b", "#6b6b6b", "#b0b0b0")))
    with PdfPages(path) as pdf:
        fig, axes = plt.subplots(len(names), 2, figsize=(14, 4 * len(names)), layout="constrained", squeeze=False)
        for row, name, scan, punzi in zip(axes, names, scans, punzis):
            t, top = scan["threshold"], punzi["top"]
            row[0].plot(t, punzi["fom"], color=GRAY)
            row[1].plot(t, punzi["signal_mc"], color=SIGNAL, ls="--" if mc else "-", label="signal MC" + mc)
            row[1].plot(t, punzi["sidebands"], color=BACKGROUND, label="DATA in the Punzi sidebands")
            for ax in row:
                ax.axvline(t[top], color="#1b1b1b", ls=":", label=f"maximum: score >= {t[top]:.4f}")
            row[0].set(xlabel="score threshold", ylabel="Punzi FOM" + mc, title=f"pT {name} GeV")
            row[1].set(xlabel="score threshold", ylabel="efficiency", yscale="log", title=f"pT {name} GeV")
            row[0].legend(fontsize=8)
            row[1].legend(fontsize=8)
        save(pdf, fig, f"{title} — Punzi scan per pT bin (signal efficiency / S_min(B))")
        if strategy == "cwola":
            fig, axes = plt.subplots(1, 3, figsize=(15, 5), layout="constrained")
            e = inclusive["sideband_efficiency"]
            axes[0].plot(e, inclusive["z"], color=GRAY)
            axes[0].set(xscale="log", xlabel="sideband DATA efficiency", ylabel="Z = (N - B) / sqrt(B (1 + r)), signal region")
            axes[1].plot(e, inclusive["signal_region"], color=SIGNAL, label="signal-region DATA N")
            axes[1].plot(e, inclusive["background"], color=BACKGROUND, label="B from the sidebands")
            axes[1].set(xscale="log", yscale="log", xlabel="sideband DATA efficiency")
            axes[1].legend()
            mc_w, mc_score = signal["w"][signal["cut"]], scores["signal"][signal["cut"]]
            axes[2].plot(e, [np.sum(mc_w * (mc_score >= t)) / np.sum(mc_w) for t in inclusive["threshold"]], color=SIGNAL, ls="--", label="signal MC" + mc)
            axes[2].plot(e, inclusive["signal_region"] / inclusive["signal_region"][0], "o", ms=2, color=SIGNAL, label="signal-region DATA")
            axes[2].plot(e, e, color=BACKGROUND, label="sideband DATA")
            axes[2].set(xscale="log", yscale="log", xlabel="sideband DATA efficiency", ylabel="efficiency")
            axes[2].legend(fontsize=8)
            save(pdf, fig, f"{title} — DATA signal-region excess along the pT-inclusive cuts")
        edges = np.arange(c["data_range"][0], c["data_range"][1] + 1e-9, 0.005)
        centres = 0.5 * (edges[1:] + edges[:-1])
        total = np.histogram(mass, edges)[0]
        fig, axes = plt.subplots(2, 1, figsize=(11, 9), layout="constrained", sharex=True)
        for text, margin in margins.items():
            passed = margin["data"][keep] >= 0
            counts = np.histogram(mass[passed], edges)[0]
            e = np.mean(passed[sideband])
            efficiency = counts / np.where(total > 0, total, np.nan)
            axes[0].errorbar(centres, efficiency / e, np.sqrt(counts) / np.where(total > 0, total, np.nan) / e, fmt="o", ms=3, color=colors[text],
                             label=f"{text} cut (sideband efficiency {e:.2g})")
            axes[1].stairs(counts / counts.sum(), edges, color=colors[text], label=f"after the {text} cut")
        axes[1].stairs(total / total.sum(), edges, color=BACKGROUND, label="before")
        for ax in axes:
            ax.axvspan(c["peak"] - c["punzi_half_width"], c["peak"] + c["punzi_half_width"], color=SIGNAL, alpha=0.15)
            for lo, hi in c["training_sidebands"]:
                ax.axvspan(lo, hi, color=BACKGROUND, alpha=0.1)
        axes[0].axhline(1, color=GRAY, ls=":")
        axes[0].set(ylabel="DATA efficiency / sideband efficiency")
        axes[1].set(xlabel="Bmass [GeV]", ylabel="fraction of DATA", yscale="log")
        axes[0].legend(fontsize=8)
        axes[1].legend(fontsize=8)
        save(pdf, fig, f"{title} — DATA versus mass (flat ratio = no sculpting; orange: signal region, blue: sidebands)")
        fig, axes = plt.subplots(1, 2, figsize=(14, 6), layout="constrained")
        image = axes[0].hist2d(mass, score, bins=[edges, np.linspace(0, 1, 51)], cmap="Greys", norm=LogNorm())[3]
        fig.colorbar(image, ax=axes[0])
        axes[0].set(xlabel="Bmass [GeV]", ylabel="score")
        index = np.clip(np.digitize(mass, edges) - 1, 0, len(centres) - 1)
        axes[1].plot(centres, np.bincount(index, score, len(centres)) / np.bincount(index, None, len(centres)), "o", ms=3, color=GRAY)
        axes[1].set(xlabel="Bmass [GeV]", ylabel="mean DATA score")
        save(pdf, fig, f"{title} — DATA score versus mass")
        data_passed, mc_passed = margins[main]["data"][keep] >= 0, margins[main]["signal"] >= 0
        fig, axes = plt.subplots(1, 3, figsize=(15, 5), layout="constrained")
        for ax, key, bins in ((axes[0], "pt", np.linspace(c["pt_bins"][0], c["pt_bins"][-1], 21)), (axes[1], "cent", np.linspace(0, 100, 21)), (axes[2], "year", None)):
            values = data[key][keep]
            bins = np.arange(values.min() - 0.5, values.max() + 1.5) if bins is None else bins
            for mask, color, text in ((sideband, BACKGROUND, "sideband DATA"), (region, SIGNAL, "signal-region DATA")):
                n, passed = np.histogram(values[mask], bins)[0], np.histogram(values[mask & data_passed], bins)[0]
                ax.plot(0.5 * (bins[1:] + bins[:-1]), passed / np.where(n > 0, n, np.nan), "o-", ms=3, color=color, label=text)
            s = signal["cut"]
            mc_values = np.unique(data["year"])[signal["year"]] if key == "year" else signal[key]  # MCsample: the index of the MC year
            n = np.histogram(mc_values[s], bins, weights=signal["w"][s])[0]
            passed = np.histogram(mc_values[s & mc_passed], bins, weights=signal["w"][s & mc_passed])[0]
            ax.plot(0.5 * (bins[1:] + bins[:-1]), passed / np.where(n > 0, n, np.nan), "s--" if mc else "s-", ms=3, color=SIGNAL, alpha=0.6, label="signal MC" + mc)
            ax.set(xlabel={"pt": "Bpt [GeV]", "cent": "CentBin", "year": "year"}[key], ylabel=f"efficiency at the {main} cut", yscale="log")
        for edge in c["pt_bins"][1:-1]:
            axes[0].axvline(edge, color=GRAY, ls=":")
        axes[0].legend(fontsize=8)
        save(pdf, fig, f"{title} — efficiencies at the {main} cut")


def inputs(path, table, passed, main, strategy, features, title):
    """Each input for label 1 and label 0, before and after the main cut (passed: the table rows passing it, out-of-fold scores)."""
    one, zero = labels(strategy)
    y, w = table["y"], table["w"]
    with PdfPages(path) as pdf:
        fig, axes = plt.subplots(2, 3, figsize=(15, 8), layout="constrained")
        for j, (ax, feature) in enumerate(zip(axes.flat, features)):
            x = table["x"][:, j]
            edges = np.linspace(*np.quantile(x, [0.001, 0.999]), 51)
            for label, color, text in ((1, SIGNAL, one), (0, BACKGROUND, zero)):
                mine = y == label
                ax.stairs(np.histogram(x[mine], edges, weights=w[mine] / w[mine].sum())[0], edges, color=color, label=text)
                ax.stairs(np.histogram(x[mine & passed], edges, weights=w[mine & passed] / w[mine & passed].sum())[0], edges, color=color, ls="--",
                          label=f"{text}, {main} cut")
            ax.set(xlabel=feature, yscale="log")
        axes.flat[0].legend(fontsize=8)
        for ax in axes.flat[len(features):]:
            ax.axis("off")
        save(pdf, fig, f"{title} — inputs (each normalized)")


def punzi_mass(path, c, mass, score, threshold, strategy, title):
    """The DATA after the pre-cut, its mass spectrum after the cut (top) and before it (bottom), at the Punzi threshold
    (threshold: per candidate, that of its pT bin) and at threshold x (1 + f): f from -5 % to -1 %, and in +1 % steps up
    to the last cut that keeps a DATA candidate (an excess seen at one cut only is a fluctuation of the few candidates left there)."""
    scale = np.where(threshold != 0, threshold, 1.0)  # a Punzi optimum at no cut steps in the score range
    edges = np.arange(c["data_range"][0], c["data_range"][1] + 1e-9, 0.010)
    before = np.histogram(mass, edges)[0]
    mc = " (Punzi from the MC: comparison only)" if strategy == "cwola" else ""
    with PdfPages(path) as pdf:
        for k in range(-5, int(np.floor(np.max((score - threshold) / (0.01 * scale)))) + 1):
            cut = threshold + 0.01 * k * scale
            fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(9, 9), layout="constrained", gridspec_kw={"height_ratios": [2, 1.2]})
            thresholds = ", ".join(f"{t:.4f}" for t in np.unique(cut))
            for ax, counts, label in ((top, np.histogram(mass[score >= cut], edges)[0], f"after score >= {thresholds}: {np.sum(score >= cut)} candidates"),
                                      (bottom, before, "before the cut")):
                ax.axvspan(c["peak"] - c["punzi_half_width"], c["peak"] + c["punzi_half_width"], color=SIGNAL, alpha=0.15, lw=0, label="Punzi window")
                for i, side in enumerate(c["punzi_sides"]):
                    lo, hi = sorted((c["peak"] + side * c["punzi_sideband_start"], c["peak"] + side * (c["punzi_sideband_start"] + c["punzi_sideband_width"])))
                    ax.axvspan(lo, hi, color=BACKGROUND, alpha=0.15, lw=0, label="Punzi sidebands" if i == 0 else None)
                ax.stairs(counts, edges, color="#1b1b1b", lw=1.2, label=label)
                ax.set(ylabel="DATA candidates / 10 MeV", ylim=(0, 1.45 * max(counts.max(), 1)))
                ax.legend(fontsize=9, loc="upper right")
            bottom.set_xlabel("Bmass [GeV]")
            save(pdf, fig, f"{title} — {'Punzi working point' if k == 0 else f'{k:+d} % of the Punzi threshold'}{mc}")
