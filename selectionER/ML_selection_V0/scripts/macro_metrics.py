#!/usr/bin/env python3
"""Year-by-year comparison of the feature-study candidates of the ntmix cases, written to
feature_study/ntmix/macro_metrics/.

A PbPb case <year>_<pre-cut> (PbPb23_10pt_y24_5chi2P_Mmumu005, PbPb18_15pt_y16_10chi2P_Mmumu005, ...) belongs to
the group of its pre-cut, the phase space (10pt_y24_5chi2P_Mmumu005, ...). Within a group, every candidate of every
method (fullPOOL/<set> and fullPOOL/<set>/trimmed) is compared across the years that have measured it (metrics.json
and refit/scores.root, feature_study.py); a year that has not is left out. Incremental: every run writes the
summaries again and draws a candidate only when the metrics.json of one of its years changed since its last
drawing (plotted.json in its folder), so it is run again and again while the studies go on.

macro_metrics/<pre-cut>/<method>/
  summary.json, summary.txt   per candidate and year: the validation AUC (with its bootstrap error), the best
                              Punzi FOM, its threshold and the inclusive signal efficiency there (all signal MC,
                              the working point of ml_fom.study_metrics), and the status of the refit
                              (no_passing_trial: no scan trial passed, no refit, left out of the plots)
  summary.pdf                 the same as a plot: AUC, best Punzi FOM and signal efficiency per candidate, one
                              color per year
  <set>[/trimmed]/
    pt_dependence.pdf         one panel per year: the efficiencies at the working point versus Bpt of the DATA
                              of the training sidebands, the prompt X(3872) and psi(2S) MC and their nonprompt
                              partners (open markers)
    roc_curve.pdf             the validation ROC curve of every year, its working point marked
    scores_mass.pdf           one page per year: the score distributions of the trainers' score_distributions.pdf
                              with the Punzi FOM of ml_plots.punzi (top), and the DATA mass spectrum at
                              the Punzi-optimal cut (bottom); last page: the single years stacked, each at its
                              own cut (Run 3 only), and the merged-years model (PbPb2325) and PbPb18 on top
                              of them, not added
    feature_importance.pdf    one page per year
    plotted.json              the metrics.json modification time of every year drawn

Usage, in the LCG view, from ML_selection/scripts/:
  ./macro_metrics.py
"""
import json
import multiprocessing
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from sklearn.metrics import roc_curve

SELECTION_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SELECTION_DIR / "methods" / "ML_common"))
import ml_fom
import ml_plots
import ml_samples
from ml_samples import settings

TREE = "ntmix"
STUDY = SELECTION_DIR / "feature_study" / TREE
OUTPUT = STUDY / "macro_metrics"
METHODS = settings.ML_METHODS[TREE]
WORKERS = 6
CASE_NAME = re.compile(r"^(PbPb\d+)_(.+)$")   # year, pre-cut
SINGLE_YEAR = re.compile(r"^PbPb2\d$")        # the Run 3 years stacked: PbPb23, not the merged PbPb2325 nor PbPb18
ROC_GRID = np.logspace(-5, 0, 400)            # background efficiencies of the ROC curves
SCORE_BINS = np.linspace(0.0, 1.0, 21)        # as the trainers' score_distributions.pdf
SPECTATOR_STYLES = (("gold", "--"), ("tab:purple", ":"), ("tab:green", "-."))
# pt_dependence: DATA first, then the prompt X(3872) and psi(2S) MC, then their nonprompt partners (open markers).
PT_SERIES = (("background", "black", True), ("signal", "tab:red", True), ("spectator", "tab:blue", True),
             ("signal_nonprompt", "tab:red", False), ("spectator_nonprompt", "tab:blue", False))


def measured_candidates():
    """{(pre-cut, method, candidate): {year: (case name, candidate folder, metrics.json)}} of every candidate
    with a metrics.json (one without a passing scan trial has no refit and no "metrics" in it), the years in
    the order PbPb23, PbPb24, ..., then the merged ones (PbPb2325)."""
    found = {}
    cases = [(d, CASE_NAME.match(d.name)) for d in STUDY.iterdir() if d.name in settings.CASES[TREE]]
    for case_dir, match in sorted((c for c in cases if c[1]), key=lambda c: (len(c[1][1]), c[1][1])):
        year, pre_cut = match.groups()
        for method in METHODS:
            pool = case_dir / method / "fullPOOL"
            for metrics in sorted(pool.glob("**/metrics.json")):
                candidate = str(metrics.parent.relative_to(pool))
                found.setdefault((pre_cut, method, candidate), {})[year] = (case_dir.name, metrics.parent,
                                                                            json.loads(metrics.read_text()))
    return found


def summarize(found):
    """summary.json and summary.txt of every <pre-cut>/<method> folder."""
    tables = {}
    for (pre_cut, method, candidate), years in found.items():
        table = tables.setdefault((pre_cut, method), {})
        for year, (case_name, path, m) in years.items():
            entry = table.setdefault(candidate, {})[year] = {"case": case_name, "status": m["status"], "features": m["features"]}
            if "metrics" in m:
                wp, v = m["metrics"]["working_point"], m["metrics"]["validation"]
                entry.update({"auc": v["auc"], "auc_error": v["errors"]["auc"], "punzi": wp["punzi"],
                              "punzi_threshold": wp["threshold"], "signal_eff": wp["signal_eff"],
                              "background_eff": wp["background_eff"], "excess": wp["excess"], "excess_error": wp["excess_error"]})
    for (pre_cut, method), table in tables.items():
        folder = OUTPUT / pre_cut / method
        folder.mkdir(parents=True, exist_ok=True)
        table = dict(sorted(table.items()))
        (folder / "summary.json").write_text(json.dumps(table, indent=1))
        years = sorted({year for entry in table.values() for year in entry}, key=lambda y: (len(y), y))
        width = max(len(name) for name in table) + 2
        lines = [f"{TREE} {pre_cut}, {method}: validation AUC, best Punzi FOM (x 1e3), the inclusive signal efficiency "
                 "at it and the DATA excess in the Punzi window there (window - B), per year (* refit overtrained, - not measured yet)",
                 " " * width + "".join(f"| {year:<38}" for year in years),
                 " " * width + "| AUC     Punzi  sig.eff.  excess       " * len(years)]
        for name, entry in table.items():
            cells = []
            for year in years:
                e = entry.get(year, {"status": "-"})
                cells.append(f"| {e['auc']:.4f}  {1e3 * e['punzi']:.3f}  {e['signal_eff']:.3f}{'*' if e['status'] != 'ok' else ' '} "
                             f"{e['excess']:>5.0f} +- {e['excess_error']:<4.0f} " if "auc" in e else f"| {e['status']:<38}")
            lines.append(f"{name:<{width}}" + "".join(cells))
        (folder / "summary.txt").write_text("\n".join(lines) + "\n")

        # summary.pdf, as the studies' summary.pdf: one row per candidate, one color per year.
        measured = {name: entry for name, entry in table.items() if any("auc" in e for e in entry.values())}
        fig, axes = plt.subplots(1, 4, figsize=(20, 3 + 0.35 * len(measured)), sharey=True)
        for i, year in enumerate(years):
            offset = 0.15 * (i - (len(years) - 1) / 2)
            for k, entry in enumerate(measured.values()):
                e = entry.get(year, {})
                if "auc" in e:
                    style = {"fmt": "o", "ms": 5, "color": f"C{i}", "mfc": f"C{i}" if e["status"] == "ok" else "white"}
                    axes[0].errorbar(e["auc"], k + offset, xerr=e["auc_error"], **style)
                    axes[1].errorbar(e["punzi"], k + offset, **style)
                    axes[2].errorbar(e["signal_eff"], k + offset, **style)
                    axes[3].errorbar(e["excess"], k + offset, xerr=e["excess_error"], **style)
        axes[3].axvline(0.0, color="grey", lw=0.8)
        for ax, xlabel in zip(axes, ("validation AUC", "best Punzi FOM", "inclusive signal eff. at the best Punzi FOM",
                                     "DATA excess in the Punzi window (window - B)")):
            ax.set_xlabel(xlabel)
            ax.grid(axis="x", alpha=0.3)
            for k in range(len(measured) - 1):
                ax.axhline(k + 0.5, color="0.85", lw=0.6)
        axes[0].set_yticks(np.arange(len(measured)))
        axes[0].set_yticklabels(list(measured), fontsize=9)
        axes[0].set_ylim(len(measured) - 0.5, -0.5)
        fig.legend(handles=[Line2D([], [], marker="o", ls="none", color=f"C{i}", label=year) for i, year in enumerate(years)],
                   fontsize=9, loc="upper right", ncol=len(years))
        fig.suptitle(f"{method} {TREE} {pre_cut}: candidates per year (open: refit fails the overtraining test)", x=0.4)
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        ml_plots.label_sample(fig, f"{TREE} {pre_cut}, {method}")
        fig.savefig(folder / "summary.pdf")
        plt.close(fig)
        print(f"  {folder / 'summary.txt'}")


def year_results(case_name, path, metrics):
    """What the plots need from one year's candidate: its metrics and the reduced contents of its scores file."""
    c = ml_samples.case(f"{TREE}/{case_name}")
    m = metrics["metrics"]
    scores = ml_fom.read_scores(path / "refit" / "scores.root")
    v = scores["validation"]
    fpr, tpr, _ = roc_curve(v["y"], v["score"], sample_weight=v["w"])
    # As the trainers' score_distributions.pdf: train and test of signal and background, each normalized, the
    # weighted KS between them, and the prompt spectator MC.
    hists, ks = {}, {}
    for name, label in (("signal", 1), ("background", 0)):
        train, test = (scores[split]["y"] == label for split in ("train", "test"))
        for split, mask in (("train", train), ("test", test)):
            part = scores[split]
            hists[name, split] = np.histogram(part["score"][mask], SCORE_BINS, weights=part["w"][mask] / np.sum(part["w"][mask]))[0]
        ks[name] = ml_fom.ks_statistic(scores["train"]["score"][train], scores["test"]["score"][test],
                                       scores["train"]["w"][train], scores["test"]["w"][test])
    spectators = {key: np.histogram(scores[f"spectator_{key}"]["score"], SCORE_BINS,
                                    weights=scores[f"spectator_{key}"]["w"] / np.sum(scores[f"spectator_{key}"]["w"]))[0]
                  for key in c["spectators"] if not key.endswith("_nonprompt")}
    # As ml_plots.punzi: the Punzi FOM on all candidates (the working point), on validation and on training.
    samples = {"all": ml_fom.full_sample(scores),
               **{name: tuple(scores[name][k] for k in ("y", "score", "w", "bmass")) for name in ("validation", "train")}}
    grid = ml_fom.punzi_curve(*samples["all"], m["window_background"], c)[2]
    punzi = {name: ml_fom.punzi_curve(*arrays, m["window_background"], c, grid, sidebands=name == "all")[3] for name, arrays in samples.items()}
    bmass, score = scores["sculpt"]["bmass"], scores["sculpt"]["score"]
    passed = score >= m["working_point"]["threshold"]
    mass_edges = np.arange(c["data_range"][0], c["data_range"][1] + 1e-9, 0.010)
    return {
        "c": c, "metrics": metrics,
        "roc": np.interp(ROC_GRID, fpr, tpr),
        "hists": hists, "ks": ks, "spectators": spectators,
        "punzi_grid": grid, "punzi": punzi,
        "mass_edges": mass_edges,
        "mass": np.histogram(bmass[passed], mass_edges, weights=ml_fom.data_weights(bmass[passed], c))[0],
    }


def mass_regions(ax, c):
    """The Punzi window and sidebands and the X(3872) and psi(2S) masses on a DATA mass spectrum."""
    m, w, s0, width = c["peak"], c["punzi_half_width"], c["punzi_sideband_start"], c["punzi_sideband_width"]
    ax.axvspan(m - w, m + w, color="tab:red", alpha=0.15, lw=0, label="Punzi window")
    for i, side in enumerate(c["punzi_sides"]):
        ax.axvspan(m + side * s0, m + side * (s0 + width), color="tab:orange", alpha=0.15, lw=0,
                   label="Punzi sidebands" if i == 0 else None)
    for (name, mass), color in zip(c["marks"].items(), ("tab:red", "tab:purple")):
        ax.axvline(mass, color=color, ls="--", lw=0.8, label=name)


def plot_candidate(pre_cut, method, candidate, years, stamp):
    """The four PDFs of one candidate in macro_metrics/<pre-cut>/<method>/<candidate>/, then its plotted.json."""
    folder = OUTPUT / pre_cut / method / candidate
    folder.mkdir(parents=True, exist_ok=True)
    results = {year: year_results(case_name, path, m) for year, (case_name, path, m) in years.items()}
    label = f"{TREE} {pre_cut}, {method}, {candidate}"

    fig, axes = plt.subplots(1, len(results), figsize=(4.8 * len(results) + 0.6, 5.2), sharey=True, squeeze=False)
    for ax, (year, r) in zip(axes[0], results.items()):
        dependence, c = r["metrics"]["metrics"]["pt_dependence"], r["c"]
        edges = np.array(dependence["edges"])
        centers, half = 0.5 * (edges[:-1] + edges[1:]), 0.5 * np.diff(edges)
        for k, (key, color, filled) in enumerate(s for s in PT_SERIES if s[0] in dependence):
            eff, err = np.array(dependence[key]).T
            ax.errorbar(centers + 0.08 * (k - 2) * half, eff, err, xerr=half, fmt="o", ms=4, color=color,
                        mfc=color if filled else "white",
                        label="DATA, training sidebands" if key == "background" else c["inputs"][key]["label"])
        ax.set_yscale("log")
        ax.set_xlabel("Bpt [GeV]")
        ax.set_title(f"{year}, working point {r['metrics']['metrics']['working_point']['threshold']:.2f}", fontsize=10)
        ax.grid(alpha=0.3)
    axes[0][0].set_ylabel("efficiency at the Punzi working point")
    axes[0][0].legend(fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    ml_plots.label_sample(fig, label)
    fig.savefig(folder / "pt_dependence.pdf")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 6.5))
    ax.plot(ROC_GRID, ROC_GRID, color="grey", ls=":", lw=1, label="random")
    for year, r in results.items():
        v = r["metrics"]["metrics"]["validation"]
        line = ax.plot(ROC_GRID, r["roc"], lw=1.5, label=f"{year}: AUC {v['auc']:.4f} ± {v['errors']['auc']:.4f}")[0]
        ax.plot(v["background_eff"], v["signal_eff"], "o", color=line.get_color(), ms=6)
    ax.set_xscale("log")
    ax.set_xlim(ROC_GRID[0], 1.0)
    ax.set_ylim(0.0, 1.02)
    ax.set_xlabel("background efficiency (DATA, training sidebands)")
    ax.set_ylabel("signal efficiency (prompt X(3872) MC)")
    ax.set_title(f"{label}: validation ROC curves (markers: the Punzi working point)", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=9, loc="upper left")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    ml_plots.label_sample(fig, label)
    fig.savefig(folder / "roc_curve.pdf")
    plt.close(fig)

    with PdfPages(folder / "scores_mass.pdf") as pdf:
        for year, r in results.items():
            c, wp = r["c"], r["metrics"]["metrics"]["working_point"]
            fig, (top, bottom) = plt.subplots(2, 1, figsize=(9, 11))
            for name, color in (("signal", "tab:orange"), ("background", "tab:blue")):
                top.stairs(r["hists"][name, "train"], SCORE_BINS, lw=2, color=color, label=f"{name.capitalize()} train")
                top.stairs(r["hists"][name, "test"], SCORE_BINS, fill=True, alpha=0.25, color=color, label=f"{name.capitalize()} test")
            for (key, hist), (color, style) in zip(r["spectators"].items(), SPECTATOR_STYLES):
                top.stairs(hist, SCORE_BINS, lw=2, ls=style, color=color, label=c["inputs"][key]["label"])
            top.set_xlabel(f"{method.upper()} score")
            top.set_ylabel("Normalized entries")
            top.grid(alpha=0.3)
            top.add_artist(top.legend(fontsize=8, loc="upper left"))
            top.legend(handles=[Line2D([], [], ls="none", label=f"Signal: {r['ks']['signal']:.4f}"),
                                Line2D([], [], ls="none", label=f"Background: {r['ks']['background']:.4f}")],
                       fontsize=8, title="Weighted KS", title_fontsize=8, loc="upper left", bbox_to_anchor=(0.27, 1.0),
                       handlelength=0, handletextpad=0)
            right = top.twinx()
            for (name, fom), style, width in zip(r["punzi"].items(), ("-", "--", ":"), (2.0, 1.2, 1.2)):
                right.plot(r["punzi_grid"], fom, ls=style, lw=width, marker=".", ms=3, color="black",
                           label=f"Punzi FOM, {'training' if name == 'train' else name}")
            right.axvline(wp["threshold"], color="grey", ls="--", lw=1,
                          label=f"working point {wp['threshold']:.2f} (all): signal eff. {wp['signal_eff']:.3f}, "
                                f"background eff. {wp['background_eff']:.2e}")
            right.set_ylabel(f"e_S / S_min(B), a = {settings.PUNZI_A:g}, b = {settings.PUNZI_B:g}")
            right.legend(fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 0.62))
            top.set_title(f"{year}: best Punzi FOM {wp['punzi']:.3e} at score >= {wp['threshold']:.2f}, "
                          f"signal eff. {wp['signal_eff']:.3f}, background eff. {wp['background_eff']:.2e}", fontsize=10)
            mass_regions(bottom, c)
            bottom.stairs(r["mass"], r["mass_edges"], color="black", lw=1.2,
                          label=f"DATA, score >= {wp['threshold']:.2f} ({r['mass'].sum():.0f} candidates)")
            bottom.set_ylim(0, 1.45 * max(r["mass"].max(), 1))
            bottom.set_xlabel("Bmass [GeV]")
            bottom.set_ylabel("candidates / 10 MeV")
            bottom.legend(fontsize=9, loc="upper right")
            fig.tight_layout(rect=(0, 0, 1, 0.96))
            ml_plots.label_sample(fig, label)
            pdf.savefig(fig)
            plt.close(fig)

        # Last page: the single Run 3 years stacked, each at its own Punzi-optimal cut; a merged-years model
        # (PbPb2325) scored the same events, so it is drawn on top for comparison, not added, as PbPb18 (kept apart).
        single = {year: r for year, r in results.items() if SINGLE_YEAR.match(year)}
        if len(single) > 1:
            fig, ax = plt.subplots(figsize=(9, 7))
            mass_regions(ax, next(iter(single.values()))["c"])
            total = 0.0
            for year, r in single.items():
                ax.stairs(total + r["mass"], r["mass_edges"], baseline=total, fill=True, alpha=0.5,
                          label=f"{year}, score >= {r['metrics']['metrics']['working_point']['threshold']:.2f} "
                                f"({r['mass'].sum():.0f})")
                total = total + r["mass"]
            ax.stairs(total, r["mass_edges"], color="black", lw=1.4, label=f"sum of {' + '.join(single)} ({total.sum():.0f})")
            highest = total.max()
            for year, r in results.items():
                if year not in single:
                    ax.stairs(r["mass"], r["mass_edges"], color="tab:brown", lw=1.6, ls="--",
                              label=f"{year} model, score >= {r['metrics']['metrics']['working_point']['threshold']:.2f} "
                                    f"({r['mass'].sum():.0f})")
                    highest = max(highest, r["mass"].max())
            ax.set_ylim(0, 1.45 * highest)
            ax.set_xlabel("Bmass [GeV]")
            ax.set_ylabel("candidates / 10 MeV")
            ax.set_title("DATA of the Run 3 years, each at its Punzi-optimal cut", fontsize=10)
            ax.legend(fontsize=8, loc="upper right")
            fig.tight_layout(rect=(0, 0, 1, 0.96))
            ml_plots.label_sample(fig, label)
            pdf.savefig(fig)
            plt.close(fig)

    with PdfPages(folder / "feature_importance.pdf") as pdf:
        for year, r in results.items():
            metadata = r["metrics"]["metrics"]["metadata"]
            ranked = sorted(metadata["importance"].items(), key=lambda item: -item[1])
            fig, ax = plt.subplots(figsize=(9, 0.45 * len(ranked) + 2.5))
            ax.barh(np.arange(len(ranked)), [share for _, share in ranked], color="tab:blue")
            ax.set_yticks(np.arange(len(ranked)))
            ax.set_yticklabels([name for name, _ in ranked])
            ax.invert_yaxis()
            ax.set_xlabel(f"importance share ({metadata['importance_method']})")
            ax.set_title(f"{year}: feature importance", fontsize=10)
            ax.grid(axis="x", alpha=0.3)
            fig.tight_layout(rect=(0, 0, 1, 0.96))
            ml_plots.label_sample(fig, label)
            pdf.savefig(fig)
            plt.close(fig)
    (folder / "plotted.json").write_text(json.dumps(stamp, indent=1))
    print(f"  {folder}", flush=True)


def main():
    found = measured_candidates()
    summarize(found)
    todo = []
    for key, years in found.items():
        refitted = {year: entry for year, entry in years.items() if "metrics" in entry[2]}
        stamp = {year: (path / "metrics.json").stat().st_mtime for year, (_, path, _) in refitted.items()}
        plotted = OUTPUT.joinpath(*key) / "plotted.json"
        if refitted and (not plotted.exists() or json.loads(plotted.read_text()) != stamp):
            todo.append((*key, refitted, stamp))
    print(f"{len(todo)} candidates to draw")
    with multiprocessing.Pool(WORKERS) as pool:
        pool.starmap(plot_candidate, todo)


if __name__ == "__main__":
    main()
