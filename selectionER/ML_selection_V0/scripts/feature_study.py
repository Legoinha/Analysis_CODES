#!/usr/bin/env python3
"""Feature study for the classifiers of every case (ML_selection/settings.py): fixed input sets, each with
its trimmed version.

A study is one method (xgb, nn, or nn_<loss>: the NN with another training loss, settings.NN_LOSSES, or svm, qsvm, vqc:
the networks of methods/ML_qml, settings.QML_METHODS) on one case
"<tree>/<year>" (ntmix/PbPb23, ntKp/ppRef, ...). The
central figure of merit (CENTRAL_FOM = punzi, or --fom: auc, sigeff, pauc or punzi) tunes every candidate; all
four FOMs are recorded for every model. The studies live in ML_selection/feature_study/<tree>/<year>/<method>/
(--study-dir for another folder); with ML_VARIANT=<variant> (methods/ML_common/ml_samples.py) a test
variant's studies live in <tree>/<year>_<variant>/ and read the skims of skims/<tree>/<year>_<variant>/.

A candidate is one set of inputs, tuned by N_JOBS condor jobs of N_TRIALS Optuna trials each (scan_history.pdf: every
trial, and whether more would help); in a case with
fixed_training (settings.py: the per-year X(3872) rounds of 2026-12-04 to 2026-12-06) there is no scan,
and every candidate is the refit of the fixed training of its method (settings.FIXED_XGB / FIXED_NN, the models of
CWoLa), on the mass-decorrelated inputs of the case. Its best passing trial (the overtraining test, the AUC gap of ml_fom.evaluate; since 2026-12-02 the
KS p-values and the sculpting of a trial are only recorded) is refitted
once as settings.K_FOLDS fold models, and ml_fom.study_metrics measures the refit from its scores file, with
the importance of every input (XGB: mean |SHAP|, NN: the validation AUC drop when the input is
shuffled). The NN trains with the mass penalty (settings.DISCO_LAMBDAS, its lambda scanned and chosen by the
FOM; 0 since 2026-12-07), XGBoost without. A measured candidate is ok, or refit_overtrained when a fold model of its refit fails the
AUC gap against its validation and test folds; no_passing_trial when every trial failed the AUC gap, refit_failed
when the refit job was lost. The sculpting is a crosscheck (sculpting.pdf, score_vs_mass.pdf, "sculpting flag" in
status), as are the KS p-values.

fullPOOL, the candidates
  all              every feature of the pool of the case at once (none when the case has no pool)
  production       the production inputs (settings.FEATURES of the case), the reference, unless they are the
                   inputs of all (not in a pT-bin study)
  <set>            every fixed input set of the case (settings.FEATURE_SETS of the tree, or the case's sets)
  <name>/trimmed   for each of them once its refit is measured: its inputs in decreasing importance up to the
                   one that reaches IMPORTANCE_CUMULATIVE of it (none when that keeps every input);
                   comparison.json and comparison.pdf compare it with the full set (advance and run
                   --no-trim: no trimmed versions; existing ones are left as they are and not advanced)
pT bins (--ml-pt-bins 10,15,25,50 when a study starts, kept in <method>/pt_bins.json): one study per bin
in <method>/pt<low>to<high>/, everything above with only the candidates of the bin, [low, high) in Bpt
(signal MC, DATA of the training, of the Punzi sidebands and of the sculpting check, spectators), and
without the production reference. The jobs of all bins of a study go into one cluster per pass.

When the setup changes (pool, sets, production inputs, folds, mass penalty, budget, pre-cut, skims, training
sidebands, overtraining test: MAX_AUC_GAP, AUC_GAP_SIGMA), a study removes its jobs and results and starts again. A
change of the trimming rule alone keeps the full sets: every <name>/trimmed whose inputs change starts again. New sets
alone (the existing ones unchanged) keep every candidate and only add theirs. A change of the FOM
settings (KS_PVALUE_MIN included) or of SCULPT_SIGMA only measures the candidates again from their stored scores.

Layout: feature_study/<tree>/<year>/<method>/ (pT bins: pt_bins.json, and all of it in pt<low>to<high>/)
  study.json                  settings
  fullPOOL/<name>/            a candidate: candidate.json, scan/, best.json, refit/, metrics.json
                              refit/: the fold models, training_report.root, scores.root, the trainer's plots
                              (ROC, scores, importance, history), sculpting.pdf, mass_punzi_cut.pdf,
                              mass_punzi_cut_1percent_cut.pdf, punzi.pdf, pt_dependence.pdf, score_vs_mass.pdf
  fullPOOL/<name>/trimmed/    its trimmed version, the same, with comparison.json and comparison.pdf
  summary.json, summary.pdf   every candidate and its trimmed version side by side

Usage, in the LCG view, from ML_selection/scripts/. --method, --tree and --year narrow a command to
some of the studies (every method of every case by default); --campaign FILE takes them from a file
("method tree/year" per line). --fom auc|sigeff|pauc|punzi picks the central FOM (default CENTRAL_FOM);
a study keeps the FOM it was started with.
  ./feature_study.py advance   [--method xgb] [--tree ntKp] [--year PbPb23] [--ml-pt-bins 10,15,25,50] [--dry-run]
                               one pass: collect, submit
  ./feature_study.py run       [--tree ntKp] [--ml-pt-bins 10,15,25,50] [--no-trim] [--dry-run]   in tmux: a pass every POLL_MINUTES
  ./feature_study.py status    [--method xgb] [--year PbPb23]
  ./feature_study.py candidate --method xgb --tree ntmix --year PbPb18 --features BtrkLeadPt,BtrkMaxdR [--condor]
                               one candidate outside any study, in feature_study/<tree>/<year>/local/
                               (with --ml-pt-bins one per bin, in local/<method>/pt<low>to<high>/)
                               (locally with --jobs 2 --trials 3 by default; --close-scan: stop waiting
                               for scan jobs)
  ./feature_study.py replot    [--method xgb] [--tree ntmix]            redraw all plots from stored results
  ./feature_study.py adopt     --method xgb --tree ntKp --year PbPb23 --selection qtrack/trimmed
                               the inputs of a fullPOOL candidate become the FEATURES of the tree in settings.py
  ./feature_study.py compact   [--tree ntmix]   per-job scan results into scan/trials.json, job logs removed
                               (done automatically after every measurement)
--study-dir NAME works on ML_selection/NAME instead of feature_study (a round kept for reference); it
must hold the setup of the current skims, or the next advance starts its studies again, and its central
FOM must be the --fom one.
--dry-run writes the submit files of what would be submitted, and submits nothing.
"""
import argparse
import json
import multiprocessing
import os
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import uproot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ML_selection/, with condor paths in the /eos/user/<initial>/<user> form, like the other submit files.
SELECTION_DIR = Path(re.sub(r"^/eos/home-(\w)/", r"/eos/user/\1/", str(Path(__file__).resolve().parents[1])))
sys.path.insert(0, str(SELECTION_DIR / "methods" / "ML_common"))
import ml_fom
import ml_plots
import ml_samples
from ml_samples import settings


# =============================================================================
# Settings
# =============================================================================

# The pool, the production inputs and the sets of each tree are in settings.py (POOL, FEATURES,
# FEATURE_SETS, or the case's own), with the folds, the mass penalty and SCULPT_SIGMA.
CENTRAL_FOM = "punzi"          # default of --fom: auc, sigeff, pauc or punzi (ml_fom.FOMS); punzi since 2026-12-07 (user):
                               # the trials are chosen by the FOM that chooses the cut
IMPORTANCE_CUMULATIVE = 0.90 # <name>/trimmed: the inputs of <name> in decreasing importance up to the one
                             # reaching 90% of it
TRIM = True                  # <name>/trimmed candidates; --no-trim (advance, run) turns them off
N_JOBS = 1                   # scan jobs per candidate
N_TRIALS = 50                # Optuna trials per job (user 2026-12-07: 50, 25 at first; 100 jobs x 1 trial before): one TPE
                             # study per candidate, its first 10 trials random, then guided, the NN pruning the trials
                             # whose validation FOM falls below the median of the others at the same epoch;
                             # scan_history.pdf shows whether more trials would help
MEASURE_WORKERS = 8          # candidates measured in parallel when the FOM settings change
MAX_RESUBMITS = 1            # a job that ends without output is resubmitted this many times
STALE_HOURS = 72             # a job still without output or end event after this is taken as lost
POLL_MINUTES = 10            # run: time between two passes
STUDY_DIR = SELECTION_DIR / "feature_study"
# The fixed training of a method (settings.py; the cases with fixed_training): the hyperparameters of its every candidate.
FIXED = {"xgb": {**settings.FIXED_XGB, "n_rounds": settings.FIXED_XGB_ROUNDS, "early_stopping": settings.FIXED_XGB_EARLY_STOPPING},
         "nn": {**settings.FIXED_NN, "max_epochs": settings.FIXED_NN_EPOCHS, "monitor": "loss"}}
CONDOR_SETUP = "module load lxbatch/eossubmit >/dev/null 2>&1; "

COMMON_FILES = [SELECTION_DIR / "methods" / "ML_common" / name
                for name in ("ml_fom.py", "ml_samples.py", "ml_plots.py")] + [SELECTION_DIR / "settings.py"]
METHODS = {
    "xgb": {
        "dir": SELECTION_DIR / "methods" / "ML_xgboost", "executable": "run_optuna_batch.sh",
        "scan": "XGB_optuna.py", "train": "XGB_train.py", "summary": "summary_{seed}.json",
        "scan_args": ["--timeout-hours", "20"],   # the job still writes its summary inside "tomorrow" (24 h)
        "cpus": 4, "memory": "8 GB", "flavour": "tomorrow",
    },
    # The NN once per training loss (settings.NN_LOSSES): nn (bce) and nn_<loss>; the refit reads the loss from the summary.
    **{"nn" if loss == "bce" else f"nn_{loss}": {
        "dir": SELECTION_DIR / "methods" / "ML_pytorch", "executable": "run_nn_batch.sh",
        "scan": "NN_optuna.py", "train": "NN_train.py", "summary": "summary_{seed}.json",
        "scan_args": ["--timeout-hours", "20", "--loss", loss],   # the job still writes its summary inside "tomorrow" (24 h)
        "cpus": 4, "memory": "8 GB", "flavour": "tomorrow",
    } for loss in settings.NN_LOSSES},
    # The networks of ML_qml (settings.QML_METHODS), scanned and refitted by the NN scripts with --architecture, with Qiskit
    # from the venv of ML_qml/run_qml_batch.sh; their jobs also get ML_qml/qml_architectures.py (modules).
    **{method: {
        "dir": SELECTION_DIR / "methods" / "ML_pytorch", "executable": SELECTION_DIR / "methods" / "ML_qml" / "run_qml_batch.sh",
        "scan": "NN_optuna.py", "train": "NN_train.py", "summary": "summary_{seed}.json",
        "scan_args": ["--timeout-hours", "20", "--architecture", method],
        "modules": [SELECTION_DIR / "methods" / "ML_qml" / "qml_architectures.py"],
        # 8 GB: the largest VQC trains a batch of 16384 in 2.6 GB since the malloc fix of run_qml_batch.sh (2026-12-07; it
        # took 16.8 GB and more before, 24 GB were requested for a day).
        "cpus": 4, "memory": "8 GB", "flavour": "tomorrow",
    } for method in settings.QML_METHODS},
}


# =============================================================================
# Small helpers
# =============================================================================

def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def to_json(value):
    if isinstance(value, dict):
        return {str(k): to_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [to_json(v) for v in value]
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.ndarray):
        return to_json(value.tolist())
    return value


def read_json(path, default=None):
    path = Path(path)
    return json.loads(path.read_text()) if path.exists() else default


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(to_json(value), indent=2, sort_keys=True))


def terminated_jobs(log_path):
    """(cluster, proc) of every job whose end (005 terminated, 009 aborted) is in a condor user log."""
    if not Path(log_path).exists():
        return set()
    pattern = re.compile(r"^(?:005|009) \((\d+)\.(\d+)\.\d+\)", re.M)
    return {(int(c), int(p)) for c, p in pattern.findall(Path(log_path).read_text(errors="replace"))}


def condor_submit(submit_file):
    out = subprocess.run(["bash", "-lc", CONDOR_SETUP + f"condor_submit {submit_file}"],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    print(out.strip())
    return int(re.search(r"submitted to cluster (\d+)", out).group(1))


def job_states(keys, done, submissions, log_path, closed=False):
    """Keys (scan seeds) by the state of their jobs: done (output written and no job
    of the key still running), lost (ended or stale without output, resubmits used up, or the scan
    closed), retry (ended without output, may be resubmitted), pending, unsubmitted.
    submissions: [{"cluster", "procs": {proc: key}, "submitted_utc"}]."""
    ended = terminated_jobs(log_path)
    tries = {}
    for sub in submissions:
        for proc, key in sub["procs"].items():
            age = (datetime.now(timezone.utc) - datetime.fromisoformat(sub["submitted_utc"])).total_seconds() / 3600.0
            finished = (sub["cluster"], int(proc)) in ended or age > STALE_HOURS
            tries.setdefault(key, []).append(finished)
    state = {"done": [], "lost": [], "retry": [], "pending": [], "unsubmitted": []}
    for key in keys:
        if key not in tries:
            state["done" if done(key) else "lost" if closed else "unsubmitted"].append(key)
        elif not all(tries[key]):
            state["pending"].append(key)
        elif done(key):
            state["done"].append(key)
        elif closed or len(tries[key]) > MAX_RESUBMITS:
            state["lost"].append(key)
        else:
            state["retry"].append(key)
    return state


def record_cluster(cluster, jobs, submissions_path):
    """Appends a submitted cluster to the submissions file of each of its candidates, with the
    candidate's procs: jobs are (candidate, key) pairs in proc order."""
    by_candidate = {}
    for proc, (cand, key) in enumerate(jobs):
        by_candidate.setdefault(cand.path, (cand, {}))[1][str(proc)] = key
    for cand, procs in by_candidate.values():
        submissions = read_json(submissions_path(cand), [])
        submissions.append({"cluster": cluster, "procs": procs, "submitted_utc": now()})
        write_json(submissions_path(cand), submissions)


# =============================================================================
# Candidates
# =============================================================================

def measure_again(path):
    """Metrics and plots of a measured candidate from its stored scores (a multiprocessing task)."""
    cand = Candidate(path)
    cand.measure(cand.metrics["best"], cand.metrics["scan"])


class Candidate:
    """One feature set: scan jobs, best trial, refit and metrics, all in one folder."""

    def __init__(self, path):
        self.path = Path(path)
        self.info = read_json(self.path / "candidate.json")
        self.method, self.sample = self.info["method"], self.info["sample"]
        self.case = ml_samples.case(self.sample, pt_range=self.info.get("pt_range"))
        self.name, self.features = self.info["name"], self.info["features"]
        self.scan_dir = self.path / "scan"

    @staticmethod
    def create(path, method, sample, name, base, role,
               jobs=N_JOBS, trials=N_TRIALS, max_signal=None, max_background=None, pt_range=None):
        path = Path(path)
        if not (path / "candidate.json").exists():
            write_json(path / "candidate.json", {
                "name": name, "method": method, "sample": sample, "pt_range": pt_range, "role": role,
                "base_features": list(base), "features": list(base),
                "fom": CENTRAL_FOM,
                "jobs": jobs, "trials": trials, "max_signal": max_signal, "max_background": max_background,
                "created_utc": now(),
            })
        for sub in ("scan/logs", "logs"):
            (path / sub).mkdir(parents=True, exist_ok=True)
        return Candidate(path)

    # ---- scan -----------------------------------------------------------------
    def scan_status(self):
        """Seeds by the state of their scan jobs (job_states; done: summary written)."""
        return job_states(range(self.info["jobs"]), lambda seed: (self.scan_dir / METHODS[self.method]["summary"].format(seed=seed)).exists(),
                          read_json(self.scan_dir / "submissions.json", []), self.scan_dir / "condor.log",
                          (self.scan_dir / "closed.json").exists())

    def close_scan(self):
        """Stops waiting for the scan: its jobs still in condor are removed, and the candidate goes
        on with the jobs that have written their summary."""
        pending = self.scan_status()["pending"]
        procs = [f"{sub['cluster']}.{proc}" for sub in read_json(self.scan_dir / "submissions.json", [])
                 for proc, seed in sub["procs"].items() if seed in pending]
        write_json(self.scan_dir / "closed.json", {"closed_utc": now(), "removed": procs})
        if procs:
            subprocess.run(["bash", "-lc", CONDOR_SETUP + "condor_rm " + " ".join(procs)], check=True)
        print(f"  scan closed: {len(procs)} running jobs removed")

    def best_trial(self):
        """Best passing trial over the finished scan jobs (None if none passed), and totals. A case with fixed_training
        has no scan (0 jobs): its trial is the fixed training of the method (settings.FIXED_XGB / FIXED_NN)."""
        best, totals = None, {"jobs_with_output": 0, "trials": 0, "rejected_overtraining": 0}
        if self.case["fixed_training"]:
            return {"job": None, "summary": None, "value": None, "params": FIXED[self.method]}, totals
        for seed in range(self.info["jobs"]):
            path = self.scan_dir / METHODS[self.method]["summary"].format(seed=seed)
            if not path.exists():
                continue
            totals["jobs_with_output"] += 1
            summary = read_json(path)
            totals["trials"] += summary["n_trials"]
            totals["rejected_overtraining"] += summary["n_rejected_overtraining"]
            if summary["best_value"] is not None and (best is None or summary["best_value"] > best["value"]):
                best = {"job": seed, "summary": path.name, "value": summary["best_value"], "params": summary["best_params"]}
        return best, totals

    # ---- refit ----------------------------------------------------------------
    def refit_status(self):
        """done (scores written), retry, lost, pending or unsubmitted."""
        if (self.path / "refit" / "scores.root").exists():
            return "done"
        submissions = read_json(self.path / "refit_submissions.json", [])
        if not submissions:
            return "unsubmitted"
        ended = terminated_jobs(self.path / "refit.log")
        if not all((s["cluster"], s["proc"]) in ended or
                   (datetime.now(timezone.utc) - datetime.fromisoformat(s["submitted_utc"])).total_seconds() / 3600.0 > STALE_HOURS
                   for s in submissions):
            return "pending"
        return "retry" if len(submissions) <= MAX_RESUBMITS else "lost"

    # ---- metrics --------------------------------------------------------------
    @property
    def metrics(self):
        return read_json(self.path / "metrics.json")

    def measure(self, best, totals):
        """metrics.json and the plots from the refit's scores file; scan_history.pdf from the scan (none for the fixed
        training)."""
        refit = self.path / "refit"
        scores = ml_fom.read_scores(refit / "scores.root")
        metrics = ml_fom.study_metrics(scores, self.case)
        status = "ok" if metrics["overtraining"]["passed"] else "refit_overtrained"
        write_json(self.path / "metrics.json", {**self.record(status, best, totals), "metrics": metrics})
        self.plot(scores, metrics)
        if best["summary"]:
            trials = self.scan_trials()
            ml_plots.scan_history(trials, self.info["fom"], self.path / "scan_history.pdf",
                                  f"{self.name}, {self.method}: {len(trials)} trials", self.case)

    def scan_trials(self):
        """Every trial of the scan in the order they ran, job after job: from scan/trials.json once compacted, else from
        the job summaries."""
        compacted = self.scan_dir / "trials.json"
        jobs = (list(read_json(compacted).values()) if compacted.exists() else
                [read_json(path) for seed in range(self.info["jobs"])
                 if (path := self.scan_dir / METHODS[self.method]["summary"].format(seed=seed)).exists()])
        return [trial for job in jobs for trial in job["trials"]]

    def compact_scan(self):
        """After the measurement only the best scan job is needed (the refit reads its summary): the results
        of every job go into scan/trials.json, and the other summaries, the job logs and the condor log are
        removed. Done once per candidate."""
        if (self.scan_dir / "trials.json").exists():
            return
        best = read_json(self.path / "best.json")
        trials = {}
        for seed in range(self.info["jobs"]):
            path = self.scan_dir / METHODS[self.method]["summary"].format(seed=seed)
            if not path.exists():
                continue
            summary = read_json(path)
            trials[seed] = {k: summary[k] for k in ("best_value", "best_params", "n_trials", "trials")}
            if best is None or path.name != best["summary"]:
                path.unlink()
        write_json(self.scan_dir / "trials.json", trials)
        shutil.rmtree(self.scan_dir / "logs", ignore_errors=True)
        (self.scan_dir / "condor.log").unlink(missing_ok=True)

    def plot(self, scores, metrics):
        """refit/sculpting.pdf, mass_punzi_cut.pdf, mass_punzi_cut_1percent_cut.pdf, punzi.pdf, pt_dependence.pdf and
        score_vs_mass.pdf (ML_common/ml_plots.py)."""
        refit = self.path / "refit"
        data = scores["sculpt"]["bmass"], scores["sculpt"]["score"]
        ml_plots.sculpting(*data, metrics["sculpting"], refit / "sculpting.pdf", "DATA, each candidate by the model of its fold", self.case)
        v, wp = metrics["validation"], metrics["working_point"]
        ml_plots.punzi_mass(*data, v["working_point"], refit / "mass_punzi_cut.pdf", self.case)
        ml_plots.punzi_mass(*data, v["working_point"], refit / "mass_punzi_cut_1percent_cut.pdf", self.case,
                            ml_plots.fine_variations(data[1], v["working_point"]))
        ml_plots.punzi(scores, metrics["window_background"], v["working_point"], refit / "punzi.pdf",
                       f"Punzi FOM {wp['punzi']:.5f}", self.case)
        ml_plots.pt_dependence(metrics, refit / "pt_dependence.pdf", f"{self.name}: efficiencies at the working point", self.case)
        ml_plots.score_vs_mass(*data, v["working_point"], refit / "score_vs_mass.pdf", f"{self.name}: score of the DATA vs Bmass", self.case)

    def record(self, status, best, totals):
        return {"name": self.name, "features": self.features, "base_features": self.info["base_features"],
                "status": status, "best": best, "scan": totals, "measured_utc": now()}

    def importance(self):
        """Importance shares of the refit's inputs, by feature name."""
        return self.metrics["metrics"]["metadata"]["importance"]

    def sculpting_pull(self):
        s = self.metrics["metrics"]["sculpting"]["working_point"]
        return abs(s["R_gap"] - 1.0) / s["R_gap_error"]

    def sculpts(self):
        """R_gap at the working point more than SCULPT_SIGMA sigma or SCULPT_MAX_DEVIATION from 1: a flag in status,
        it rejects nothing."""
        r_gap = self.metrics["metrics"]["sculpting"]["working_point"]["R_gap"]
        return self.sculpting_pull() > settings.SCULPT_SIGMA or abs(r_gap - 1.0) > settings.SCULPT_MAX_DEVIATION

    def describe(self):
        m = self.metrics
        if m is not None:
            if m["status"] != "ok":
                return m["status"]
            text = f"{CENTRAL_FOM} {m['metrics']['validation'][CENTRAL_FOM]:.4g} +- {m['metrics']['validation']['errors'][CENTRAL_FOM]:.2g}"
            wp = m["metrics"]["working_point"]
            text += f", excess {wp['excess']:.0f} +- {wp['excess_error']:.0f}"
            return text + ", sculpting flag" if self.sculpts() else text
        scan = self.scan_status()
        text = f"scan {len(scan['done'])}/{self.info['jobs']}"
        if scan["lost"]:
            text += f" ({len(scan['lost'])} lost)"
        if not (scan["pending"] or scan["unsubmitted"] or scan["retry"]):
            text += ", refit " + self.refit_status()
        return text


# =============================================================================
# Commands for the scan and refit jobs
# =============================================================================

def scan_command(cand, seed, local):
    """(argv, extra environment) of one scan job. A local job gets absolute paths and the
    candidate's values; a batch job the queue variables of submit_scans."""
    m = METHODS[cand.method]
    if local:
        script, summary = str(m["dir"] / m["scan"]), str(cand.scan_dir / m["summary"].format(seed=seed))
        seed_text, trials, features = str(seed), str(cand.info["trials"]), ",".join(cand.features)
    else:
        script, summary = m["scan"], m["summary"].format(seed="$(seed)")
        seed_text, trials, features = "$(seed)", "$(trials)", "$(features)"
    argv = [script, "--case", cand.sample, "--fom", cand.info["fom"], "--trials", trials, "--seed", seed_text,
            "--features", features, "--summary-path", summary] + m["scan_args"]
    if cand.info["pt_range"]:
        argv += ["--pt-range"] + (["{:g}".format(b) for b in cand.info["pt_range"]] if local else ["$(pt_low)", "$(pt_high)"])
    if local and cand.info["max_signal"]:
        argv += ["--max-signal", str(cand.info["max_signal"]), "--max-background", str(cand.info["max_background"])]
    return ([sys.executable] + argv if local else argv), {}


def refit_command(cand, best, local):
    m = METHODS[cand.method]
    script = str(m["dir"] / m["train"]) if local else m["train"]
    refit = str(cand.path / "refit") if local else "refit"
    features = ",".join(cand.features) if local else "$(features)"
    # The summary of the best scan job; none for the fixed training, which the trainer takes from the case.
    params = ([] if cand.case["fixed_training"] else
              ["--params-json", str(cand.scan_dir / best["summary"]) if local else "$(params)"])
    argv = [script, "--case", cand.sample, "--fom", cand.info["fom"], "--features", features] + params + ["--output-dir", refit]
    if cand.info["pt_range"]:
        argv += ["--pt-range"] + (["{:g}".format(b) for b in cand.info["pt_range"]] if local else ["$(pt_low)", "$(pt_high)"])
    if local and cand.info["max_signal"]:
        argv += ["--max-signal", str(cand.info["max_signal"]), "--max-background", str(cand.info["max_background"])]
    return ([sys.executable] + argv if local else argv), {}


def submit_file(method, argv, env, inputs, outputs, initialdir, log, output, error):
    """Submit description without its queue line; batch jobs read the skims through XRootD."""
    m = METHODS[method]
    env = {**env, "ML_USE_XROOTD": "1", "ML_VARIANT": ml_samples.VARIANT}
    lines = [
        "universe = vanilla",
        f"executable = {m['dir'] / m['executable']}",
        f"initialdir = {initialdir}",
        "arguments = " + " ".join(argv),
        'environment = "' + " ".join(f"{k}={v}" for k, v in env.items()) + '"',
        f"transfer_input_files = {', '.join(inputs)}",
        f"transfer_output_files = {outputs}",
        f"output = {output}",
        f"error = {error}",
        f"log = {log}",
        "getenv = False",
        "should_transfer_files = YES",
        "when_to_transfer_output = ON_EXIT",
        f"request_cpus = {m['cpus']}",
        f"request_memory = {m['memory']}",
        "request_disk = 4 GB",
        'requirements = (OpSysAndVer == "AlmaLinux9")',
        f'+JobFlavour = "{m["flavour"]}"',
        # Held jobs are removed after an hour; the driver then resubmits them once.
        "periodic_remove = (JobStatus == 5) && ((time() - EnteredCurrentStatus) > 3600)",
    ]
    return "\n".join(lines) + "\n"


def method_inputs(method, script):
    """The files a job of `script` needs: with the trainer that the scan imports, ML_common and the modules of the method."""
    m = METHODS[method]
    scripts = [script] + ([m["train"]] if script != m["train"] else [])
    return [str(m["dir"] / s) for s in scripts] + [str(p) for p in COMMON_FILES + m.get("modules", [])]


def submit_scans(folder, jobs, dry_run):
    """One cluster for (candidate, seed) pairs of one method; returns the number of jobs."""
    if not jobs:
        return 0
    method = jobs[0][0].method
    tag = datetime.now().strftime("%Y%m%d_%H%M%S")
    items = folder / f"scan_{tag}.jobs"
    # features last: condor gives the last variable the rest of the line, commas included.
    # pT-bin candidates have their bin edges (two items: condor splits the items at commas too).
    binned = jobs[0][0].info["pt_range"] is not None
    pt_range = (lambda c: "{:g} {:g} ".format(*c.info["pt_range"])) if binned else (lambda c: "")
    items.write_text("".join(f"{c.path} {seed} {c.info['trials']} {pt_range(c)}{','.join(c.features)}\n" for c, seed in jobs))
    argv, env = scan_command(jobs[0][0], 0, local=False)
    m = METHODS[method]
    # The job logs are kept only until the candidate is measured (Candidate.compact_scan). EOS-submit schedds
    # refuse output = /dev/null (every absolute path must be in /eos).
    text = submit_file(method, argv, env, method_inputs(method, m["scan"]), m["summary"].format(seed="$(seed)"),
                       "$(cand_dir)/scan", "condor.log", "logs/scan_$(seed).out", "logs/scan_$(seed).err")
    text += f"queue cand_dir, seed, trials, {'pt_low, pt_high, ' if binned else ''}features from {items}\n"
    sub = folder / f"scan_{tag}.sub"
    sub.write_text(text)
    print(f"  {len(jobs)} scan jobs: {sub}")
    if dry_run:
        return len(jobs)
    record_cluster(condor_submit(sub), jobs, lambda cand: cand.scan_dir / "submissions.json")
    sub.unlink()
    items.unlink()
    return len(jobs)


def submit_refits(folder, refits, dry_run):
    """One cluster for the refits of one method: (candidate, best trial) pairs."""
    if not refits:
        return 0
    method = refits[0][0].method
    m = METHODS[method]
    tag = datetime.now().strftime("%Y%m%d_%H%M%S")
    items = folder / f"refit_{tag}.jobs"
    # Every refit gets the summary of its best scan job; NN and XGB read it with --params-json. The fixed training
    # (fixed_training, every candidate of the study alike) has none.
    binned = refits[0][0].info["pt_range"] is not None
    fixed = refits[0][0].case["fixed_training"]
    pt_range = (lambda c: "{:g} {:g} ".format(*c.info["pt_range"])) if binned else (lambda c: "")
    items.write_text("".join(f"{c.path} {'' if fixed else b['summary'] + ' '}{pt_range(c)}{','.join(c.features)}\n" for c, b in refits))
    argv, env = refit_command(refits[0][0], refits[0][1], local=False)
    text = submit_file(method, argv, env, method_inputs(method, m["train"]) + ([] if fixed else ["scan/$(params)"]),
                       "refit", "$(cand_dir)", "refit.log", "logs/refit.out", "logs/refit.err")
    text += f"queue cand_dir, {'' if fixed else 'params, '}{'pt_low, pt_high, ' if binned else ''}features from {items}\n"
    sub = folder / f"refit_{tag}.sub"
    sub.write_text(text)
    print(f"  {len(refits)} refits: {sub}")
    if dry_run:
        return len(refits)
    cluster = condor_submit(sub)
    for proc, (cand, _) in enumerate(refits):
        submissions = read_json(cand.path / "refit_submissions.json", [])
        submissions.append({"cluster": cluster, "proc": proc, "submitted_utc": now()})
        write_json(cand.path / "refit_submissions.json", submissions)
    sub.unlink()
    items.unlink()
    return len(refits)


def progress(candidates, folder, dry_run, pending=None):
    """Moves every candidate as far as it can go now; True when all are measured. With pending (a pass of a
    study, with its other pT bins) the jobs are added to pending["scans"] and pending["refits"] and submitted
    later, together."""
    scans, refits = [], []
    for cand in candidates:
        if cand.metrics is not None:
            continue
        scan = cand.scan_status()
        if scan["unsubmitted"] or scan["retry"]:
            scans += [(cand, seed) for seed in scan["unsubmitted"] + scan["retry"]]
            continue
        if scan["pending"]:
            continue
        best, totals = cand.best_trial()
        if best is None:
            write_json(cand.path / "metrics.json", cand.record("no_passing_trial", None, totals))
            continue
        write_json(cand.path / "best.json", {**best, "scan": totals})
        state = cand.refit_status()
        if state == "done":
            print(f"  measuring {cand.path}")
            cand.measure(best, totals)
            cand.compact_scan()
        elif state in ("unsubmitted", "retry"):
            refits.append((cand, best))
        elif state == "lost":
            write_json(cand.path / "metrics.json", cand.record("refit_failed", best, totals))
    if pending is None:
        submit_scans(folder, scans, dry_run)
        submit_refits(folder, refits, dry_run)
    else:
        pending["scans"] += scans
        pending["refits"] += refits
    return all(c.metrics is not None for c in candidates)


# =============================================================================
# Studies
# =============================================================================

def trim(importance):
    """The inputs kept by trimming a set: in decreasing importance up to the one that brings the cumulative
    share to IMPORTANCE_CUMULATIVE."""
    kept, cumulative = [], 0.0
    for name, share in sorted(importance.items(), key=lambda item: -item[1]):
        kept.append(name)
        cumulative += share
        if cumulative >= IMPORTANCE_CUMULATIVE:
            break
    return kept


def remove_jobs(paths):
    """condor_rm of every cluster recorded under the given folders."""
    clusters = sorted({s["cluster"] for p in paths for f in p.glob("**/*submissions.json") for s in read_json(f)})
    if clusters:
        # Finished clusters are no longer in the queue, so condor_rm reports them as not found.
        subprocess.run(["bash", "-lc", CONDOR_SETUP + "condor_rm " + " ".join(map(str, clusters))])


def brief(cand):
    """The numbers of one candidate that the comparisons and summaries show."""
    m = cand.metrics
    entry = {"path": str(cand.path), "features": cand.info["base_features"], "status": m["status"]}
    if "metrics" in m:
        v, o = m["metrics"]["validation"], m["metrics"]["overtraining"]
        entry.update({
            "validation": {f: v[f] for f in ml_fom.FOMS}, "errors": v["errors"], "auc_gap": o["auc_gap"],
            "ks_pvalues": [o["ks_signal_pvalue"], o["ks_background_pvalue"]], "passed": o["passed"],
            "test_auc": m["metrics"]["test"]["auc"], "working_point": m["metrics"]["working_point"],
            "sculpting": m["metrics"]["sculpting"]["working_point"],
            "spectators": {k: s["efficiency"] for k, s in m["metrics"]["spectators"].items()},
            "pt_dependence": m["metrics"]["pt_dependence"],
            "importance": m["metrics"]["metadata"]["importance"],
            "importance_method": m["metrics"]["metadata"]["importance_method"],
        })
    return entry


class Study:
    def __init__(self, method, sample, pt_range=None):
        """A study of one method and case; with pt_range, the study of that pT bin, in <method>/<pt_label>/."""
        self.method, self.sample = method, sample
        self.case = ml_samples.case(sample, pt_range=pt_range)
        variant = f"_{ml_samples.VARIANT}" if ml_samples.VARIANT else ""
        self.folder = STUDY_DIR / self.case["tree"] / (self.case["year"] + variant) / method
        self.path = self.folder / self.case["pt_label"]
        self.settings = read_json(self.path / "study.json")
        self._paired = None
        self.pending = None   # the pT bins of a study: their jobs, submitted together (advance_all)
        if self.settings is not None and self.settings["central_fom"] != CENTRAL_FOM:
            sys.exit(f"{self.path} is a {self.settings['central_fom']} study: use --fom {self.settings['central_fom']}")

    def setup(self):
        """What defines the candidates: when any of it changes, the study starts again from nothing (except a new
        trimming rule, retrim, and new sets, add_sets)."""
        c = self.case
        with uproot.open(ml_samples.XROOTD + c["inputs"]["data"]["skim"]) as skim:
            pre_cut, created = str(skim["metadata/pre_cut"]), str(skim["metadata/created_utc"])
        fixed = c["fixed_training"]
        return to_json({
            "pool": c["pool"], "k_folds": settings.K_FOLDS,
            # The mass penalty of the NN (lambdas scanned, batch). The sculpting of the trials is only recorded (since 2026-12-02).
            **({"disco_lambdas": settings.DISCO_LAMBDAS, "disco_batch": settings.DISCO_BATCH} if self.method.startswith("nn") and not fixed else {}),
            # A pT-bin study has no production reference: the production inputs are not part of its setup.
            **({} if c["pt_range"] else {"production_features": c["features"]}),
            # The fixed training (no scan) and the mass decorrelation of the inputs, when the case has them.
            **({"fixed_training": FIXED[self.method]} if fixed else {}),
            **({"decorrelation": c["decorrelation"]} if c["decorrelation"] else {}),
            "jobs": 0 if fixed else N_JOBS, "trials": 0 if fixed else N_TRIALS, "importance_cumulative": IMPORTANCE_CUMULATIVE,
            "pre_cut": pre_cut, "skims_created_utc": created,
            "training_sidebands": c["training_sidebands"],
            # The test every scan trial must pass: trials judged by another rule are not comparable. The AUC gap only:
            # the KS p-values gate no trial since 2026-12-02.
            "overtraining": {"max_auc_gap": settings.MAX_AUC_GAP, "auc_gap_sigma": c["auc_gap_sigma"]},
            # Only when set, so that the studies without them keep their setup.
            **({"sets": c["sets"]} if c["sets"] else {}),
            **({"pt_range": c["pt_range"]} if c["pt_range"] else {}),
        })

    def init(self):
        setup = self.setup()
        if self.settings is not None and self.settings.get("setup") != setup:
            old = self.settings["setup"]
            if ({k: v for k, v in old.items() if k != "importance_cumulative"}
                    == {k: v for k, v in setup.items() if k != "importance_cumulative"}):
                self.retrim(setup)
            elif ({k: v for k, v in old.items() if k != "sets"} == {k: v for k, v in setup.items() if k != "sets"}
                  and all(setup.get("sets", {}).get(name) == features for name, features in old.get("sets", {}).items())):
                self.add_sets(setup)
            else:
                print(f"  new setup: the study starts again, {self.path} is removed")
                self.remove()
        if self.settings is None:
            self.settings = {"method": self.method, "sample": self.sample, "central_fom": CENTRAL_FOM, "setup": setup,
                             "sculpt_sigma": settings.SCULPT_SIGMA, "sculpt_max_deviation": settings.SCULPT_MAX_DEVIATION, "fom_settings": ml_fom.fom_settings(self.case), "created_utc": now()}
            write_json(self.path / "study.json", self.settings)
            print(f"Created {self.path}")
        return self

    def remove(self):
        """Its jobs still in condor and all its results."""
        remove_jobs([self.path])
        shutil.rmtree(self.path)
        self.settings, self._paired = None, None

    def retrim(self, setup):
        """A new trimming rule: every <name>/trimmed whose inputs change is removed (jobs and results), with the
        summary; the full sets are kept, and the next pass trims them again."""
        for info in sorted((self.path / "fullPOOL").glob("*/trimmed/candidate.json")):
            trimmed = Candidate(info.parent)
            if trim(Candidate(trimmed.path.parent).importance()) != trimmed.features:
                print(f"  new trimming rule: {trimmed.name} {trimmed.features} starts again")
                remove_jobs([trimmed.path])
                shutil.rmtree(trimmed.path)
        for name in ("summary.json", "summary.pdf"):
            (self.path / name).unlink(missing_ok=True)
        self.settings["setup"] = setup
        write_json(self.path / "study.json", self.settings)

    def add_sets(self, setup):
        """New sets, the existing ones unchanged: every candidate is kept, the summary is removed, and the next
        pass trains the new sets."""
        print(f"  new sets: {sorted(set(setup['sets']) - set(self.settings['setup'].get('sets', {})))} are added")
        for name in ("summary.json", "summary.pdf"):
            (self.path / name).unlink(missing_ok=True)
        self.settings["setup"] = setup
        write_json(self.path / "study.json", self.settings)

    def candidate(self, path, name, features, role):
        s = self.settings["setup"]
        return Candidate.create(path, self.method, self.sample, name, features, role,
                                s["jobs"], s["trials"], pt_range=self.case["pt_range"])

    def candidates(self):
        """Every candidate of fullPOOL: the full sets and their trimmed versions."""
        folder = self.path / "fullPOOL"
        return [Candidate(info.parent) for info in sorted([*folder.glob("*/candidate.json"), *folder.glob("*/trimmed/candidate.json")])]

    # ---- fullPOOL -----------------------------------------------------------------
    def full_sets(self):
        """The full sets by name: all (the pool; none when the case has no pool), production (not in a pT-bin
        study, nor when it is all) and the fixed sets of the case."""
        s, folder = self.settings["setup"], self.path / "fullPOOL"
        full = {"all": self.candidate(folder / "all", "all", s["pool"], "pool")} if s["pool"] else {}
        if not self.case["pt_range"] and sorted(s["production_features"]) != sorted(s["pool"]):
            full["production"] = self.candidate(folder / "production", "production", s["production_features"], "production")
        full.update({name: self.candidate(folder / name, name, features, "set") for name, features in self.case["sets"].items()})
        return full

    def trimmed(self, full):
        """<name>/trimmed of a measured full set, or None when the trimming keeps all its inputs."""
        kept = trim(full.importance())
        if len(kept) == len(full.features):
            return None
        return self.candidate(full.path / "trimmed", f"{full.name}/trimmed", kept, "trimmed")

    def compare_trimmed(self, trimmed):
        """<name>/trimmed/comparison.json and comparison.pdf: what the trimming dropped, and all the metrics of
        the full set and of its trimmed version side by side, with their paired differences (none, and no
        comparison.pdf, when no trial of the trimmed version passes the overtraining test)."""
        full = Candidate(trimmed.path.parent)
        trained = "metrics" in trimmed.metrics
        importance = full.importance()
        comparison = {
            "rule": {"cumulative": IMPORTANCE_CUMULATIVE}, "set": full.name,
            "importance": importance, "kept": trimmed.features,
            "dropped": [f for f in importance if f not in trimmed.features],
            "full": brief(full), "trimmed": brief(trimmed),
            "trimmed_minus_full": self.paired(trimmed.path, full.path) if trained else None,
        }
        write_json(trimmed.path / "comparison.json", comparison)
        if trained:
            ml_plots.trimming(comparison, ml_fom.read_scores(full.path / "refit" / "scores.root"),
                              ml_fom.read_scores(trimmed.path / "refit" / "scores.root"),
                              trimmed.path / "comparison.pdf", f"{self.method} {self.case['label']}", self.case)
        print(f"  {full.name}: trimmed to {comparison['kept']}, dropped {comparison['dropped']}")

    # ---- paired gains, cached per study -----------------------------------------
    def paired(self, new_path, old_path):
        """Paired validation gain of the refit in new_path over the one in old_path, every FOM. The
        cache holds the time stamps of both scores files, so a retrained candidate is recomputed."""
        cache_path = self.path / "paired_cache.json"
        if self._paired is None:
            self._paired = read_json(cache_path, {})
        new, old = Candidate(new_path), Candidate(old_path)
        key = f"{new.path.relative_to(self.path)}|{old.path.relative_to(self.path)}"
        stamps = [os.path.getmtime(c.path / "refit" / "scores.root") for c in (new, old)]
        entry = self._paired.get(key, {})
        fom_settings = ml_fom.fom_settings(self.case)
        if (entry.get("scores_mtime"), entry.get("fom_settings")) != (stamps, fom_settings):
            scores = ml_fom.read_scores(new.path / "refit" / "scores.root")
            gains, n_common = ml_fom.paired_gain(scores["validation"], ml_fom.read_scores(old.path / "refit" / "scores.root")["validation"],
                                                 ml_fom.window_background(scores["sculpt"]["bmass"], self.case), self.case)
            self._paired[key] = {**gains, "n_common": n_common, "scores_mtime": stamps, "fom_settings": fom_settings}
            write_json(cache_path, self._paired)
        return self._paired[key]

    # ---- summary ---------------------------------------------------------------
    def summarize(self, full):
        """summary.json and summary.pdf: every full set and, after it, its trimmed version (with what the
        trimming dropped and its paired gain over the full set). trimmed of a full set: the name of its trimmed
        version, "keeps every input", "not trimmed" (--no-trim), or None when its refit has no importance (no passing trial)."""
        summary = {"method": self.method, "sample": self.sample, "central_fom": CENTRAL_FOM, "updated_utc": now(), "candidates": {}}
        for name, cand in full.items():
            comparison = read_json(cand.path / "trimmed" / "comparison.json")
            measured = "metrics" in cand.metrics
            summary["candidates"][name] = {**brief(cand), "trimmed": (f"{name}/trimmed" if comparison else
                                                                     "not trimmed" if not TRIM else
                                                                     "keeps every input" if measured else None)}
            if comparison:
                summary["candidates"][f"{name}/trimmed"] = {**comparison["trimmed"], "dropped": comparison["dropped"],
                                                            "trimmed_minus_full": comparison["trimmed_minus_full"]}
        write_json(self.path / "summary.json", summary)
        self.plot_summary(summary)
        return summary

    def plot_summary(self, summary):
        """summary.pdf: the validation central FOM, the Punzi FOM and the DATA excess of every measured candidate,
        with its significance Z, at the working point in the window of the peak of the case and, below it in blue, at
        the same cut in that of the other peak of the case (ml_fom.peak_excess; ntmix: the X(3872) of a psi(2S) case
        and the reverse)."""
        measured = {n: c for n, c in summary["candidates"].items() if "validation" in c}
        y = np.arange(len(measured))
        fig, (left, middle, right) = plt.subplots(1, 3, figsize=(15, 4 + 0.3 * len(measured)))
        colors = ["tab:red" if n.endswith("/trimmed") else "black" for n in measured]
        own = next(name for name, mass in self.case["marks"].items() if mass == self.case["peak"])
        for k, (c, color) in enumerate(zip(measured.values(), colors)):
            fill = color if c["passed"] else "white"
            left.errorbar(c["validation"][CENTRAL_FOM], k, xerr=c["errors"][CENTRAL_FOM], fmt="o", color=color, mfc=fill)
            middle.plot(c["working_point"]["punzi"], k, "o", color=color, mfc=fill)
            peaks = [(c["working_point"], k, color, "o", fill),
                     *((p, k + 0.3, "tab:blue", "s", "tab:blue" if c["passed"] else "white") for p in c["working_point"]["other_peaks"].values())]
            for p, row, peak_color, marker, peak_fill in peaks:
                right.errorbar(p["excess"], row, xerr=p["excess_error"], fmt=marker, color=peak_color, mfc=peak_fill)
                right.annotate(f"Z = {p['significance']:.1f}", (p["excess"] + p["excess_error"], row), xytext=(4, 0),
                               textcoords="offset points", va="center", fontsize=8, color=peak_color)
        left.set_xlabel(f"validation {CENTRAL_FOM}")
        middle.set_xlabel("Punzi FOM at the working point")
        right.axvline(0.0, color="grey", lw=0.8)
        right.margins(x=0.15)
        right.legend(handles=[plt.Line2D([], [], color="black", marker="o", ls="", label=own),
                              *(plt.Line2D([], [], color="tab:blue", marker="s", ls="", label=f"{name}, same cut")
                                for name in self.case["marks"] if name != own)], fontsize=8, loc="best")
        right.set_xlabel("DATA excess in the Punzi window at the working point\n(window - B; Z = (N - B) / sqrt(B + var B))")
        labels = [f"{n} ({len(c['features'])})" for n, c in measured.items()]
        for ax in (left, middle, right):
            ax.set_yticks(y)
            ax.set_yticklabels(labels, fontsize=9)
            ax.invert_yaxis()
            ax.grid(axis="x", alpha=0.3)
        fig.suptitle(f"{self.method} {self.case['label']}: candidates (number of inputs; red: trimmed; "
                     "open: refit fails the overtraining test)")
        fig.tight_layout()
        ml_plots.label_sample(fig, self.case["label"])
        fig.savefig(self.path / "summary.pdf")
        plt.close(fig)

    # ---- metric settings changed during the study ------------------------------------
    def revise(self):
        """Brings a study to the current SCULPT_SIGMA and FOM settings (ml_fom.fom_settings), which change
        only metrics: every measured candidate is measured again from its stored scores (nothing is
        trained again), and the trimming comparisons and the summary are made again.
        The settings are written last: an interrupted revision is simply done again."""
        current = {"sculpt_sigma": settings.SCULPT_SIGMA, "sculpt_max_deviation": settings.SCULPT_MAX_DEVIATION,
                   "fom_settings": ml_fom.fom_settings(self.case)}
        changed = {k: v for k, v in current.items() if self.settings.get(k) != v}
        if not changed:
            return
        print(f"  revising the study to {changed}")
        self.settings.update(changed)
        stale = [cand.path for cand in self.candidates() if cand.metrics is not None and "metrics" in cand.metrics
                 and cand.metrics["metrics"].get("fom_settings") != current["fom_settings"]]
        if stale:
            print(f"  measuring {len(stale)} candidates again with the current FOM settings")
            with multiprocessing.Pool(MEASURE_WORKERS) as pool:
                pool.map(measure_again, stale)
        for path in [self.path / "summary.json", self.path / "summary.pdf",
                     *(self.path / "fullPOOL").glob("*/trimmed/comparison.*")]:
            path.unlink(missing_ok=True)
        write_json(self.path / "study.json", self.settings)

    # ---- one pass ---------------------------------------------------------------
    def advance(self, dry_run=False):
        """Collects what finished and submits what can start; returns True when the study is done. The jobs
        of the pass go into one scan and one refit cluster (with the other pT bins of the study, advance_all)."""
        self.init()
        print(f"== {self.method} {self.sample} {self.case['pt_label']}")
        self.revise()
        folder = self.path / "fullPOOL"
        pending = {"scans": [], "refits": []} if self.pending is None else self.pending
        full = self.full_sets()
        full_done = progress(list(full.values()), folder, dry_run, pending)
        trimmed = [t for t in (self.trimmed(cand) for cand in full.values()
                               if TRIM and cand.metrics is not None and "metrics" in cand.metrics) if t is not None]
        trimmed_done = progress(trimmed, folder, dry_run, pending)
        if self.pending is None:
            submit_scans(folder, pending["scans"], dry_run)
            submit_refits(folder, pending["refits"], dry_run)
        if not (full_done and trimmed_done):
            return False
        for cand in trimmed:
            if not (cand.path / "comparison.json").exists():
                self.compare_trimmed(cand)
        if not (self.path / "summary.json").exists():
            self.summarize(full)
            print(f"  done: {self.path / 'summary.json'}")
        return True

    def status(self):
        print(f"== {self.method} {self.sample} {self.case['pt_label']}: {self.path}")
        if self.settings is None:
            print("  not started")
            return
        for cand in self.candidates():
            print(f"    fullPOOL/{cand.name} {cand.features}: {cand.describe()}")
        if (self.path / "summary.json").exists():
            print(f"  finished: {self.path / 'summary.json'}")

# =============================================================================
# Command line
# =============================================================================

def one_candidate(args, pt_range=None):
    """One candidate end to end, outside any study: args.jobs scan jobs, the refit of the best
    passing trial, and the metrics. Locally the jobs run one after the other. With --condor the
    command does one pass like advance (submit the scan, then the refit, then measure), so it is
    rerun until the metrics are printed; condor jobs always use the full samples. pt_range: the
    candidate of one pT bin, in local/<method>/<pt_label>/<name>."""
    base = args.features.split(",")
    name = args.name or "set_" + "_".join(base)
    case_name = f"{args.tree[0]}/{args.year[0]}"
    variant = f"_{ml_samples.VARIANT}" if ml_samples.VARIANT else ""
    pt_label = ml_samples.case(case_name, pt_range=pt_range)["pt_label"]
    folder = Path(args.output_dir or STUDY_DIR / args.tree[0] / (args.year[0] + variant) / "local" / args.method / pt_label / name)
    fixed = ml_samples.case(case_name)["fixed_training"]
    jobs = 0 if fixed else args.jobs or (N_JOBS if args.condor else 2)
    trials = 0 if fixed else args.trials or (N_TRIALS if args.condor else 3)
    cand = Candidate.create(folder, args.method, case_name, name, base, "local",
                            jobs, trials, args.max_signal, args.max_background, pt_range)
    print(f"Candidate {name}: {cand.features}, {cand.info['jobs']} jobs x {cand.info['trials']} trials, in {folder}")
    if args.close_scan:
        cand.close_scan()
    if args.condor:
        if not progress([cand], cand.path.parent, args.dry_run):
            print(f"  {cand.describe()}. Rerun this command to collect and go on.")
            return
    else:
        # The scan jobs one after the other, then the refit of the best passing trial.
        for seed in range(cand.info["jobs"]):
            if not (cand.scan_dir / METHODS[cand.method]["summary"].format(seed=seed)).exists():
                argv, env = scan_command(cand, seed, local=True)
                log = cand.scan_dir / "logs" / f"scan_{seed}.log"
                print("  $", " ".join(argv), f"(log: {log})")
                with open(log, "w") as out:
                    subprocess.run(argv, cwd=cand.scan_dir, env={**os.environ, **env}, stdout=out, stderr=subprocess.STDOUT, check=True)
        best, totals = cand.best_trial()
        print(f"Scan: {totals}; best {best and best['value']}")
        if best is None:
            write_json(cand.path / "metrics.json", cand.record("no_passing_trial", None, totals))
        else:
            write_json(cand.path / "best.json", {**best, "scan": totals})
            if not (cand.path / "refit" / "scores.root").exists():
                argv, env = refit_command(cand, best, local=True)
                log = cand.path / "logs" / "refit.log"
                print("  $", " ".join(argv), f"(log: {log})")
                with open(log, "w") as out:
                    subprocess.run(argv, cwd=cand.path, env={**os.environ, **env}, stdout=out, stderr=subprocess.STDOUT, check=True)
            cand.measure(best, totals)
    m = cand.metrics
    print(f"Scan: {m['scan']}")
    if "metrics" not in m:
        print(f"Status {m['status']}")   # no_passing_trial or refit_failed
        return
    v = m["metrics"]["validation"]
    print(f"Status {m['status']}: " + ", ".join(f"{f} {v[f]:.4f} +- {v['errors'][f]:.4f}" for f in ml_fom.FOMS))
    for label, s in m["metrics"]["sculpting"].items():
        print(f"  sculpting {label}: R_gap {s['R_gap']:.3f} +- {s['R_gap_error']:.3f}, "
              f"slope {s['slope_per_100MeV_relative']:+.3f} +- {s['slope_per_100MeV_relative_error']:.3f} per 100 MeV")
    print(f"Metrics: {cand.path / 'metrics.json'}")


def adopt(study, selection):
    """The inputs of a fullPOOL candidate of a study (all, production, <set> or <name>/trimmed) become the
    production FEATURES of its tree in settings.py."""
    features = Candidate(study.path / "fullPOOL" / selection).features
    path = SELECTION_DIR / "settings.py"
    text = path.read_text()
    block = re.search(r"^FEATURES = \{\n.*?^\}", text, flags=re.M | re.S)
    line = f'    "{study.case["tree"]}": {json.dumps(features)},'
    new_block = re.sub(rf'^    "{study.case["tree"]}": \[.*\],$', line, block.group(0), flags=re.M)
    path.write_text(text[:block.start()] + new_block + text[block.end():])
    print(f"FEATURES of {study.case['tree']} in {path} set to {features} ({selection} of {study.path}):\n{line}")
    print("Next: ./fresh_ML_scan.sh --sync-only, then the scans as usual.")


def studies_from(args, existing_only):
    """The campaign file's studies, or every method of its tree (settings.ML_METHODS) x case, narrowed by
    --method, --tree and --year. A study with pT bins (its pt_bins.json, written from --ml-pt-bins when it
    starts) is one study per bin."""
    if args.campaign:
        lines = [l.split("#")[0].split() for l in Path(args.campaign).read_text().splitlines()]
        studies = [Study(*l) for l in lines if l]
    else:
        studies = [Study(m, name) for m in ([args.method] if args.method else METHODS) for name in ml_samples.CASES
                   if m in settings.ML_METHODS[name.split("/")[0]]
                   and (not args.tree or name.split("/")[0] in args.tree) and (not args.year or name.split("/")[1] in args.year)]
    expanded = []
    for study in studies:
        stored = read_json(study.folder / "pt_bins.json")
        if args.ml_pt_bins and stored not in (None, args.ml_pt_bins):
            sys.exit(f"{study.folder} has the pT bins {stored}: use --ml-pt-bins {','.join(f'{b:g}' for b in stored)}")
        bins = args.ml_pt_bins or stored
        if bins is None:
            expanded.append(study)
            continue
        if not existing_only:
            write_json(study.folder / "pt_bins.json", bins)
        expanded += [Study(study.method, study.sample, pt_range) for pt_range in zip(bins[:-1], bins[1:])]
    return [s for s in expanded if s.settings is not None] if existing_only else expanded


def advance_all(studies, dry_run):
    """One pass over the studies; True when all are done. The jobs of the pT bins of a study (one method
    and case) go into one scan and one refit cluster, submitted from the study's method folder."""
    pending = {}
    for study in studies:
        if study.case["pt_range"]:
            study.pending = pending.setdefault(study.folder, {"scans": [], "refits": []})
    done = [study.advance(dry_run) for study in studies]
    for folder, jobs in pending.items():
        submit_scans(folder, jobs["scans"], dry_run)
        submit_refits(folder, jobs["refits"], dry_run)
    return all(done)


def main():
    global CENTRAL_FOM, STUDY_DIR, TRIM
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("advance", "run", "status", "candidate", "replot", "adopt", "compact"))
    parser.add_argument("--method", choices=METHODS)
    parser.add_argument("--tree", action="append", help="Only these trees (ntmix, ntKp, ntphi, ntKstar); repeatable.")
    parser.add_argument("--year", action="append", help="Only these years (PbPb18, PbPb23, PbPb24, ppRef); repeatable.")
    parser.add_argument("--campaign", help="File with one 'method tree/year' per line.")
    parser.add_argument("--fom", choices=ml_fom.FOMS, default=CENTRAL_FOM,
                        help=f"Central FOM: tunes the candidates (default {CENTRAL_FOM}).")
    parser.add_argument("--study-dir", help="Folder of the studies, in ML_selection/ (default feature_study): "
                                            "a finished round renamed for reference is advanced or replotted there.")
    parser.add_argument("--dry-run", action="store_true", help="Write the submit files, submit nothing.")
    parser.add_argument("--no-trim", action="store_true",
                        help="advance, run: no <name>/trimmed candidates (made by default); a study is done with its full sets.")
    parser.add_argument("--ml-pt-bins", type=lambda text: [float(b) for b in text.split(",")],
                        help="Bin edges in Bpt, e.g. 10,15,25,50: one classifier per bin. Given when a study starts "
                             "(kept in <method>/pt_bins.json for every later pass); candidate: one per bin.")
    parser.add_argument("--features", help="candidate: comma-separated base features.")
    parser.add_argument("--selection", help="adopt: the fullPOOL candidate, e.g. qtrack or qtrack/trimmed.")
    parser.add_argument("--name", help="candidate: folder name.")
    parser.add_argument("--output-dir", help="candidate: folder (default feature_study/<tree>/<year>/local/<method>/<name>).")
    parser.add_argument("--condor", action="store_true", help="candidate: run the scan and refit as condor jobs.")
    parser.add_argument("--close-scan", action="store_true",
                        help="candidate: stop waiting for the last scan jobs (removes them) and go on with the rest.")
    parser.add_argument("--jobs", type=int, help=f"candidate: scan jobs (default 2 locally, {N_JOBS} on condor).")
    parser.add_argument("--trials", type=int, help=f"candidate: trials per job, xgb and nn (default 3 locally, {N_TRIALS} on condor).")
    parser.add_argument("--max-signal", type=int, help="candidate: fewer signal candidates for a quick test.")
    parser.add_argument("--max-background", type=int, help="candidate: fewer background candidates.")
    args = parser.parse_args()
    CENTRAL_FOM = args.fom
    TRIM = not args.no_trim
    STUDY_DIR = SELECTION_DIR / (args.study_dir or STUDY_DIR.name)
    if args.command in ("candidate", "adopt") and not (args.method and args.tree and args.year):
        parser.error(f"{args.command} needs --method, --tree and --year")
    if (args.command, args.selection) == ("adopt", None) or (args.command, args.features) == ("candidate", None):
        parser.error("adopt needs --selection, candidate needs --features")
    if args.command == "candidate" and args.condor and (args.max_signal or args.max_background):
        parser.error("condor jobs use the full samples; --max-signal and --max-background are local only")
    ml_samples.write_cpp_settings()
    if args.command == "candidate":
        if args.ml_pt_bins:
            for pt_range in zip(args.ml_pt_bins[:-1], args.ml_pt_bins[1:]):
                one_candidate(args, pt_range)
            return
        return one_candidate(args)
    studies = studies_from(args, existing_only=args.command in ("status", "replot", "adopt", "compact"))
    if args.command == "advance":
        advance_all(studies, args.dry_run)
    elif args.command == "run":
        while not advance_all(studies, args.dry_run) and not args.dry_run:
            print(f"-- next pass in {POLL_MINUTES} min ({now()})", flush=True)
            time.sleep(POLL_MINUTES * 60)
    elif args.command == "status":
        if not studies:
            print(f"No study in {STUDY_DIR} yet: ./feature_study.py advance (or run)")
        for study in studies:
            study.status()
    elif args.command == "replot":
        # After a change in methods/ML_common/ml_plots.py: every measured candidate's plots, from its stored
        # scores and metrics (nothing is trained or measured again), and the study summaries.
        for study in studies:
            for cand in study.candidates():
                if cand.metrics is not None and "metrics" in cand.metrics:
                    cand.plot(ml_fom.read_scores(cand.path / "refit" / "scores.root"), cand.metrics["metrics"])
                if (cand.path / "comparison.json").exists():
                    study.compare_trimmed(cand)
            if (study.path / "summary.json").exists():
                study.plot_summary(read_json(study.path / "summary.json"))
            print(f"{study.method} {study.sample}: plots redrawn")
    elif args.command == "adopt":
        adopt(studies[0], args.selection)
    elif args.command == "compact":
        # Studies made before the compaction existed: every measured candidate's scan folder, and the
        # submit files of finished passes.
        for study in studies:
            for info in sorted(study.path.glob("**/metrics.json")):
                Candidate(info.parent).compact_scan()
            for path in list(study.path.glob("**/*.sub")) + list(study.path.glob("**/*.jobs")):
                path.unlink()
            print(f"{study.method} {study.sample}: compacted")


if __name__ == "__main__":
    main()
