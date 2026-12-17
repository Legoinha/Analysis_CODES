"""The hyperparameter scan of every method, for both strategies (feature study, CWoLa): Optuna (TPE) on the weighted BCE of the
validation fold, minimized.

A trial trains model 0 of the folds (folds 2-4; fold 0, its test fold, is not used) and stops early on fold 1, where the
objective is evaluated. The networks (nn, qsvm) prune with the median rule on their validation BCE per epoch. Everything else
is recorded per trial and rejects nothing: the statistical error of the BCE, the other figures of merit (ml_fom.FOMS), the
overtraining test and the sculpting R_gap at the Punzi working point (feature strategy; CWoLa records its own, CWoLa.mass_checks).

The trials live in <out>/journal.log: a scan that stops (its SCAN_HOURS, the limit of its job) goes on from there when it is
started again, until settings.TRIALS are completed or pruned. After every trial <out>/summary.json holds the best one and all
of them.

    python ml_scan.py --case ntmix/<case> --method xgb --features BtrkLeadPt,... --out <folder> [--trials 3]
"""
import argparse
import importlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import optuna
from optuna.storages import JournalStorage
from optuna.storages.journal import JournalFileBackend

import ml_fom
import ml_samples
import ml_train
from ml_samples import settings

FINISHED = (optuna.trial.TrialState.COMPLETE, optuna.trial.TrialState.PRUNED)


def at_edge(trial):
    """The scanned parameters of a trial within 5% of an end of their range (in log for the log ranges)."""
    names = []
    for name, d in trial.distributions.items():
        if not isinstance(d, optuna.distributions.CategoricalDistribution):
            low, high, value = (np.log(v) if d.log else v for v in (d.low, d.high, trial.params[name]))
            if min(value - low, high - value) < 0.05 * (high - low):
                names.append(name)
    return names


def scan(method, features, train, validation, checks, out, title, trials=None):
    """The scan of method on train and validation (dicts of x, y, w), in the folder out; checks(model, predict) returns the
    recorded numbers of a trial. Returns the content of summary.json."""
    module = importlib.import_module(ml_train.MODULES[method])
    trials = trials or settings.TRIALS[method]
    out.mkdir(parents=True, exist_ok=True)
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    study = optuna.create_study(study_name="scan", storage=JournalStorage(JournalFileBackend(str(out / "journal.log"))), load_if_exists=True,
                                direction="minimize", pruner=optuna.pruners.MedianPruner(n_startup_trials=10, n_warmup_steps=10))
    for trial in study.get_trials(states=(optuna.trial.TrialState.RUNNING,)):   # cut by the end of an earlier job
        study.tell(trial.number, state=optuna.trial.TrialState.FAIL)
    # Seeded by the number of trials, so that a continued scan does not draw the start-up trials again.
    study.sampler = optuna.samplers.TPESampler(seed=ml_train.SEED + len(study.trials), n_startup_trials=20, multivariate=True, group=True)

    def objective(trial):
        params = module.suggest_params(trial, len(features))
        trial.set_user_attr("params", params)

        def report(step, value):
            trial.report(value, step)
            if trial.should_prune():
                raise optuna.TrialPruned()

        model, history = module.fit(train, validation, features, params, ml_train.SEED, report)
        value, error = ml_fom.bce(validation["y"], module.predict(model, validation["x"]), validation["w"])
        kept = history["kept"] - 1
        for name, number in {"bce_error": error, "kept_step": history["kept"], "steps": len(history["step"]), "train_bce": history["train_bce"][kept],
                             **checks(model, module.predict)}.items():
            trial.set_user_attr(name, number if isinstance(number, (bool, np.bool_)) else float(number))
        return value

    def save():
        done = [t for t in study.trials if t.state in FINISHED]
        completed = [t for t in done if t.state == FINISHED[0]]
        if not completed:
            return
        best = study.best_trial
        summary = {"title": title, "method": method, "features": features, "objective": "weighted BCE of the validation fold", "n_trials": len(done),
                   "target_trials": trials, "n_pruned": len(done) - len(completed), "n_failed": len(study.trials) - len(done),
                   "best_trial": best.number, "best_value": best.value, "best_params": best.user_attrs["params"], "best_attrs": best.user_attrs,
                   "at_edge": at_edge(best) + (["steps"] if best.user_attrs["kept_step"] > 0.95 * settings.MAX_STEPS[method] else []),
                   "importance": optuna.importance.get_param_importances(study) if len(completed) >= 20 else {},
                   "trials": [{"number": t.number, "state": t.state.name, "value": t.value, "params": t.params, "attrs": t.user_attrs,
                               "duration_s": t.duration.total_seconds()} for t in done]}
        (out / "summary.json").write_text(json.dumps(summary, indent=1))

    def finished(study, trial):
        print(f"trial {trial.number} {trial.state.name} in {trial.duration.total_seconds():.0f} s: BCE {trial.value}, {trial.user_attrs}", flush=True)
        save()

    save()   # a continued scan may have all its trials
    start = time.time()
    while (left := trials - sum(t.state in FINISHED for t in study.trials)) > 0 and time.time() - start < 3600 * settings.SCAN_HOURS:
        failed = len(study.trials)
        # A diverging trial (NaN scores) fails and is not counted.
        study.optimize(objective, n_trials=left, timeout=3600 * settings.SCAN_HOURS - (time.time() - start), catch=(ValueError,), callbacks=[finished])
        if all(t.state == optuna.trial.TrialState.FAIL for t in study.trials[failed:]):
            sys.exit(f"every new trial of {out} failed")
    return json.loads((out / "summary.json").read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", choices=ml_samples.CASES, required=True)
    parser.add_argument("--method", choices=ml_train.MODULES, required=True)
    parser.add_argument("--features", required=True, help="comma-separated inputs")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--trials", type=int, help="default: settings.TRIALS")
    parser.add_argument("--max-candidates", type=int, help="a quick test: at most this many signal and background candidates")
    args = parser.parse_args()
    c, features = ml_samples.case(args.case), args.features.split(",")
    data = ml_samples.load_training_data(c, features, args.max_candidates or settings.MAX_SIGNAL[args.method],
                                         args.max_candidates or settings.MAX_BACKGROUND[args.method], ml_train.SEED)
    train, validation, _ = ml_fom.fold_splits(data["candidates"], 0)
    # The DATA of the validation fold for R_gap, at most as many as the background of the training.
    rows = np.random.default_rng(ml_train.SEED).permutation(np.flatnonzero(data["data"]["fold"] == 1))[:settings.MAX_BACKGROUND[args.method]]
    print(f"{args.case}, {args.method}, {features}: {len(train['y'])} training and {len(validation['y'])} validation candidates", flush=True)

    def checks(model, predict):
        result = ml_fom.evaluate(*({**part, "score": predict(model, part["x"]), "model": np.zeros(len(part["y"]))} for part in (train, validation)),
                                 data["window_background"], c)
        gap = ml_fom.sculpting(data["data"]["bmass"][rows], predict(model, data["data"]["x"][rows]), {"working_point": result["punzi_threshold"]}, c)["working_point"]
        return {**{name: result[name] for name in ("auc", "sigeff", "pauc", "punzi", "auc_gap", "auc_gap_error", "auc_gap_limit", "passed", "ks_passed")},
                "R_gap": gap["R_gap"], "R_gap_error": gap["R_gap_error"]}

    scan(args.method, features, train, validation, checks, args.out, f"{args.method} {c['label']}", args.trials)


if __name__ == "__main__":
    main()
