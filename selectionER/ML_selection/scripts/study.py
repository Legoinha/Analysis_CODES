#!/usr/bin/env python3
"""The condor jobs, the state and the summaries of the feature study and, with --strategy cwola, of its second plan, CWoLa: every
method of settings.METHODS (or those named with --method) on every input set of every case (settings.CASES). Nothing is submitted
without --submit, and no existing result is ever removed.

A candidate is one (case, method, set), in <strategy folder>/<tree>/<case>/<method>/<set>/, the strategy folder being
ML_selection/feature_study or ML_selection/cwola:
  setup.json    the settings its results rest on; when settings.py no longer matches, the candidate is reported and left alone
                (move the study away to start again)
  scan/         the Optuna scan (ml_scan.py): journal.log, summary.json, scan_history.pdf
  refit/        the K_FOLDS final models, their drawings, scores.root, metrics.json and the plots (ml_train.py, CWoLa.py)
  jobs.json, logs/   its condor jobs
and per case summary.json and summary.pdf: every method and set side by side, and the hyperparameters found.

A scan job runs for settings.SCAN_HOURS and brings its journal back; the next pass continues it until settings.TRIALS are done,
then submits the final training. A job that brings nothing new is submitted again MAX_LOST times.

From ML_selection/scripts/, in the LCG view (--case, --method and --set narrow every command, --strategy cwola switches it):
  ./study.py advance [--case PbPb2326_10pt_y24_5chi2P_Q015]   what the next pass would submit, with its submit files
  ./study.py advance --submit                                 one pass
  ./study.py run --submit                                     in tmux: a pass every POLL_MINUTES until all is done
  ./study.py status
  ./study.py measure                                          metrics and plots again, from the stored scores
  ./study.py summary                                          every method with results, the named ones only with --method
The skims must exist (make_skims.py).
"""
import argparse
import json
import re
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from XRootD import client

METHODS_DIR = Path(re.sub(r"^/eos/home-(\w)/", r"/eos/user/\1/", str(Path(__file__).resolve().parents[1] / "methods")))   # condor paths
sys.path[:0] = [str(METHODS_DIR / name) for name in ("ML_common", "ML_cwola")]
import CWoLa
import ml_plots
import ml_samples
import ml_train
from ml_plots import GRAY
from ml_samples import settings

ROOTS = {"feature": Path(ml_samples.ML_SELECTION) / "feature_study", "cwola": Path(ml_samples.ML_SELECTION) / "cwola"}
CODE = [METHODS_DIR.parent / "settings.py", *(METHODS_DIR / name for name in (
    "ML_common/ml_fom.py", "ML_common/ml_samples.py", "ML_common/ml_plots.py", "ML_common/ml_model_plots.py", "ML_common/ml_scan.py",
    "ML_common/ml_train.py", "ML_xgboost/XGB_model.py", "ML_pytorch/NN_model.py", "ML_qml/QSVM_model.py", "ML_cwola/CWoLa.py"))]
# The networks: one trial of the largest takes hours on the full PbPb sample. Started just before SCAN_HOURS it would pass the
# limit of "tomorrow" (24 h), and a killed job brings nothing back; the same for the K_FOLDS final trainings.
FLAVOUR = {"xgb": "tomorrow", "nn": "testmatch", "qsvm": "testmatch"}
CPUS, MEMORY = 4, "12 GB"
MAX_LOST = 2
POLL_MINUTES = 10
CONDOR = "module load lxbatch/eossubmit >/dev/null 2>&1; "


def read_eos(path):
    """The text of a file that a job wrote, None if there is none: read from the server, as the /eos mount shows it late."""
    with client.File() as f:
        status, _ = f.open(f"root://eosuser.cern.ch/{path}")
        if status.errno == 3011:   # no such file
            return None
        if not status.ok:
            raise OSError(f"{path}: {status.message}")
        return f.read()[1].decode(errors="replace")


class Candidate:
    def __init__(self, strategy, case, method, set_name):
        self.strategy, self.case, self.method, self.set_name = strategy, case, method, set_name
        self.features = settings.FEATURE_SETS[set_name]
        self.path = ROOTS[strategy] / case / method / set_name
        self.jobs = json.loads((self.path / "jobs.json").read_text()) if (self.path / "jobs.json").exists() else []

    def setup(self):
        """The settings the results of the candidate rest on."""
        c = ml_samples.case(self.case)
        cap = {"max_used": settings.CWOLA_MAX_USED[self.method]} if self.strategy == "cwola" else {"max_signal": settings.MAX_SIGNAL[self.method], "max_background": settings.MAX_BACKGROUND[self.method]}
        return json.loads(json.dumps({"features": self.features, "log_features": [f for f in self.features if f in settings.LOG_FEATURES], **cap,
                                      **{key: c[key] for key in ("files", "pre_cut", "peak", "punzi_half_width", "training_sidebands")},
                                      "signal_weight": settings.SIGNAL_WEIGHT, "k_folds": settings.K_FOLDS, "max_steps": settings.MAX_STEPS[self.method],
                                      "early_stopping": settings.EARLY_STOPPING[self.method]}))

    def changed(self):
        """The settings that changed since the candidate started."""
        if not (self.path / "setup.json").exists():
            return []
        old = json.loads((self.path / "setup.json").read_text())
        return [key for key, value in self.setup().items() if old.get(key) != value]

    def trials(self):
        text = read_eos(self.path / "scan" / "summary.json")
        return json.loads(text)["n_trials"] if text else 0

    def state(self):
        """(stage, state): the stage it is in, scan or train, "done" or "changed"; the state todo, running or lost."""
        if self.changed():
            return "changed", ", ".join(self.changed())
        # The log first: the results of a job that ended are there.
        log = read_eos(self.path / "logs" / "condor.log") or ""
        ended = re.findall(r"^(?:005|009) \((\d+)\.(\d+)\.", log, re.M)
        if read_eos(self.path / "refit" / "metrics.json"):
            return "done", ""
        trials = self.trials()
        stage = "scan" if trials < settings.TRIALS[self.method] else "train"
        mine = [job for job in self.jobs if job["stage"] == stage]
        if mine and (str(mine[-1]["cluster"]), f"{mine[-1]['proc']:03d}") not in ended:
            return stage, "running"
        # Jobs since the last one that added trials.
        lost = len([job for job in mine if stage == "train" or job["trials"] == trials])
        return stage, "lost" if lost > MAX_LOST else "todo"


def candidates(args, methods=settings.METHODS):
    return [Candidate(args.strategy, case, method, set_name) for case in ml_samples.CASES for method in args.method or methods for set_name in settings.FEATURE_SETS
            if (not args.case or case.split("/")[1] in args.case) and (not args.set or set_name in args.set)]


def submit(stage, jobs, do_submit):
    """One cluster with the jobs of one stage and method. The submit file and its list of jobs stay in the strategy folder."""
    first = jobs[0]
    folder = ROOTS[first.strategy] / "submit"
    folder.mkdir(parents=True, exist_ok=True)
    name = f"{stage}_{first.method}_{datetime.now():%Y%m%d_%H%M%S}"
    script = {"feature": {"scan": "ml_scan.py", "train": "ml_train.py"}, "cwola": {"scan": "CWoLa.py scan", "train": "CWoLa.py train"}}[first.strategy][stage]
    arguments = f"{script} --case $(case) --method {first.method} " + ("--features $(features) --out scan" if stage == "scan" else "--scan scan --out refit")
    # The last variable takes the rest of the line, with the commas of the inputs.
    (folder / f"{name}.jobs").write_text("".join(f"{job.path} {job.case} {','.join(job.features)}\n" for job in jobs))
    (folder / f"{name}.sub").write_text(f"""universe = vanilla
executable = {METHODS_DIR / 'ML_common' / 'run_batch.sh'}
arguments = {arguments}
initialdir = $(folder)
transfer_input_files = {', '.join(map(str, CODE))}, scan/{'journal.log' if stage == 'scan' else 'summary.json'}
transfer_output_files = {'scan' if stage == 'scan' else 'scan, refit'}
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
environment = "ML_USE_XROOTD=1 OMP_NUM_THREADS={CPUS}"
output = logs/{stage}.$(Cluster).out
error = logs/{stage}.$(Cluster).err
log = logs/condor.log
request_cpus = {CPUS}
request_memory = {MEMORY}
request_disk = 10 GB
requirements = (OpSysAndVer == "AlmaLinux9")
+JobFlavour = "{FLAVOUR[first.method]}"
periodic_remove = (JobStatus == 5) && ((time() - EnteredCurrentStatus) > 3600)
queue folder, case, features from {folder / f'{name}.jobs'}
""")
    print(f"{len(jobs)} {stage} jobs: {folder / f'{name}.sub'}")
    if not do_submit:
        return
    trials = [job.trials() for job in jobs]
    for job in jobs:
        for sub in ("scan", "logs"):
            (job.path / sub).mkdir(parents=True, exist_ok=True)
        if not job.jobs:   # eossubmit transfers files, not folders, and holds a job when one is missing
            (job.path / "scan" / "journal.log").touch()
        (job.path / "setup.json").write_text(json.dumps(job.setup(), indent=1))
    out = subprocess.run(["bash", "-lc", CONDOR + f"condor_submit {folder / f'{name}.sub'}"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    print(out.strip())
    submitted = re.search(r"submitted to cluster (\d+)", out)
    if not submitted:   # the scheduler did not answer: the next pass tries again
        return
    cluster = int(submitted.group(1))
    for proc, job in enumerate(jobs):
        job.jobs.append({"stage": stage, "cluster": cluster, "proc": proc, "trials": trials[proc], "submitted": f"{datetime.now():%Y-%m-%d %H:%M}"})
        (job.path / "jobs.json").write_text(json.dumps(job.jobs, indent=1))


def advance(args):
    """One pass: submits what can go on, makes the summary of the cases that are done. True when no job is running or left."""
    todo, states = {}, []
    for candidate in candidates(args):
        stage, state = candidate.state()
        states.append((stage, state))
        if state == "todo":
            todo.setdefault((stage, candidate.method), []).append(candidate)
        elif stage == "changed" or state == "lost":
            print(f"{candidate.path}: {stage} {state}")
    for (stage, _), jobs in todo.items():
        submit(stage, jobs, args.submit)
    counts = {key: sum(stage == key for stage, _ in states) for key in ("scan", "train", "done", "changed")}
    print(f"{datetime.now():%Y-%m-%d %H:%M} {args.strategy}: " + ", ".join(f"{n} {key}" for key, n in counts.items()), flush=True)
    return not todo and all(state != "running" for _, state in states)


def status(args):
    for candidate in candidates(args):
        stage, state = candidate.state()
        text = f"{stage} {state}"
        if stage in ("scan", "train"):
            text += f", {candidate.trials()}/{settings.TRIALS[candidate.method]} trials"
        print(f"{candidate.case} {candidate.method} {candidate.set_name}: {text}")


def summary(args):
    """summary.json and summary.pdf of every case with a measured candidate."""
    measured = [candidate for candidate in candidates(args, ml_train.MODULES) if read_eos(candidate.path / "refit" / "metrics.json")]
    for case in dict.fromkeys(candidate.case for candidate in measured):
        entries = {f"{candidate.method} {candidate.set_name}": entry(candidate) for candidate in measured if candidate.case == case}
        folder = ROOTS[args.strategy] / case
        (folder / "summary.json").write_text(json.dumps({"case": case, "strategy": args.strategy, "candidates": entries}, indent=1))
        plot_summary(args.strategy, case, entries, folder / "summary.pdf")
        print(f"summary: {folder / 'summary.pdf'}")


def entry(candidate):
    """The numbers of a measured candidate in the summary."""
    m, card = (json.loads(read_eos(candidate.path / "refit" / name)) for name in ("metrics.json", "model_card.json"))
    v, wp, gap = m["validation"], m["working_point"], m["sculpting"]["working_point"]
    numbers = {"features": candidate.features, "params": card["params"], "at_edge": card["scan"]["at_edge"], "n_trials": card["scan"]["n_trials"],
               "R_gap": [gap["R_gap"], gap["R_gap_error"]], "overtraining_passed": m["overtraining"]["passed"], "auc_gap": m["overtraining"]["auc_gap"]}
    if candidate.strategy == "cwola":
        cw, point = m["cwola"], m["cwola"]["working_point"]
        numbers.update({"bce_gain": cw["bce_gain"], "enrichment": cw["enrichment"], "mass_enrichment": cw["mass_enrichment"], "mass_flag": cw["mass_flag"],
                        "excess": [point["sr_entries"] - point["fit_background"], float(np.hypot(np.sqrt(point["sr_entries"]), point["fit_background_error"]))],
                        "significance": point["fit_significance"], "toy_z": point["toys"]["cross_fit"]["z"]})
    else:
        numbers.update({"bce": [v["bce"], v["errors"]["bce"]], "punzi": [v["punzi"], v["errors"]["punzi"]], "signal_eff": wp["signal_eff"], "threshold": wp["threshold"],
                        "excess": [wp["excess"], wp["excess_error"]], "significance": wp["significance"], "other_peaks": wp["other_peaks"]})
    return numbers


def plot_summary(strategy, case, entries, path):
    """Page 1: the numbers of every candidate; page 2: the hyperparameters each scan found (* at the edge of its range)."""
    c, rows = ml_samples.case(case), np.arange(len(entries))
    values = list(entries.values())
    panels = ((("bce", "validation BCE (weighted)"), ("punzi", "validation Punzi FOM"), ("R_gap", "R_gap at the working point"), ("excess", "DATA excess at the working point")) if strategy == "feature" else
              (("bce_gain", "BCE gain over no separation"), ("mass_enrichment", "enrichment: signal region (black),\ninner sidebands (gray: the mass learned)"), ("R_gap", "R_gap at the cut"),
               ("excess", "DATA excess of the fit at the working point")))
    with PdfPages(path) as pdf:
        fig, axes = plt.subplots(1, 4, figsize=(19, 2.5 + 0.42 * len(entries)), sharey=True)
        for ax, (key, label) in zip(axes, panels):
            if key == "mass_enrichment":
                ax.plot([e["enrichment"] for e in values], rows, "o", color="black")
                ax.plot([e[key] for e in values], rows, "s", color=GRAY)
                ax.axvline(settings.CWOLA_MASS_FLAG, color=GRAY, ls="--", lw=1, label="flag")
                ax.legend(fontsize=8)
            else:
                ax.errorbar([e[key][0] for e in values], rows, xerr=[e[key][1] for e in values], fmt="o", color="black")
            ax.set_xlabel(label)
            ax.grid(alpha=0.3)
        axes[2].axvline(1.0, color=GRAY, lw=1)
        axes[3].axvline(0.0, color=GRAY, lw=1)
        for row, e in enumerate(values):
            text = f"Z = {e['significance']:.1f}" + (f" (toys {e['toy_z']:.1f})" if strategy == "cwola" else "")
            axes[3].annotate(text, (e["excess"][0] + e["excess"][1], row), xytext=(5, 0), textcoords="offset points", va="center", fontsize=8)
            if not e["overtraining_passed"]:
                axes[0].annotate("AUC gap flagged", (values[row][panels[0][0]][0], row), xytext=(5, 6), textcoords="offset points", fontsize=7)
        axes[3].margins(x=0.3)
        axes[0].set_yticks(rows, [f"{name} ({len(e['features'])} inputs)" for name, e in entries.items()])
        axes[0].invert_yaxis()
        fig.tight_layout()
        ml_plots.label_sample(fig, f"{strategy}: {c['label']}")
        pdf.savefig(fig)
        plt.close(fig)

        methods = dict.fromkeys(name.split()[0] for name in entries)
        fig, axes = plt.subplots(len(methods), 1, figsize=(19, 1.0 + 2.2 * len(methods)), squeeze=False)
        for ax, method in zip(axes[:, 0], methods):
            mine = {name: e for name, e in entries.items() if name.startswith(f"{method} ")}
            names = list(dict.fromkeys(p for e in mine.values() for p in e["params"]))
            cells = [[(f"{v:.3g}" if isinstance(v, float) else str(v)) + ("*" if p in e["at_edge"] else "") for p in names for v in [e["params"].get(p, "-")]] for e in mine.values()]
            table = ax.table(cells, rowLabels=[f"{name} ({e['n_trials']} trials)" for name, e in mine.items()], colLabels=names, loc="center", cellLoc="center")
            table.auto_set_font_size(False)
            table.set_fontsize(7)
            ax.axis("off")
        fig.suptitle("hyperparameters of the best trials (*: within 5% of the edge of the scanned range)", fontsize=11)
        fig.tight_layout(rect=(0.06, 0, 1, 0.97))
        ml_plots.label_sample(fig, f"{strategy}: {c['label']}")
        pdf.savefig(fig)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("advance", "run", "status", "measure", "summary"))
    parser.add_argument("--strategy", choices=ROOTS, default="feature", help="default: feature")
    parser.add_argument("--case", nargs="+", help="cases without their tree (default: all)")
    parser.add_argument("--method", nargs="+", choices=ml_train.MODULES, help="default: settings.METHODS")
    parser.add_argument("--set", nargs="+", choices=settings.FEATURE_SETS)
    parser.add_argument("--submit", action="store_true", help="advance, run: submit the jobs (default: only write the submit files)")
    args = parser.parse_args()
    if args.command == "measure":
        for candidate in candidates(args, ml_train.MODULES):
            if (candidate.path / "refit" / "scores.root").exists():
                c = ml_samples.case(candidate.case)
                if args.strategy == "cwola":
                    c["label"] = f"CWoLa {c['label']}"
                (CWoLa if args.strategy == "cwola" else ml_train).measure(c, candidate.path / "refit")
    elif args.command == "status":
        status(args)
    elif args.command in ("advance", "run"):
        finished = False
        while not finished:
            try:
                finished = advance(args) or args.command == "advance" or not args.submit
            except OSError as error:   # an EOS server error: the next pass goes on
                print(error, flush=True)
            if not finished:
                time.sleep(60 * POLL_MINUTES)
    if args.command != "status":
        summary(args)


if __name__ == "__main__":
    main()
