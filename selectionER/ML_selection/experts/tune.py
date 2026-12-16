"""Optuna tuning of one expert: python -m experts.tune <case> <strategy> <target> <expert> [trials].

Model 0's split: train on folds 2-4, validate on fold 1 (fold 0 is not used until the final training). Objective: the
weighted validation BCE, minimized by TPE (settings.EXPERT_TRIALS trials, 20 random start-up trials); the NN prunes
with the median rule on its per-epoch validation BCE. Every trial also records the train and validation AUC, the train
BCE and its gap to the validation, the DATA mass-learning ratio (metrics.mass_learning on the validation sidebands), the
model size (epochs, rounds or support vectors) and its time. The study lives in a journal file, so a job that is
stopped resumes where it was: a trial it left running is closed as failed and run again, and the sampler is seeded by
the number of trials so that the random start-up trials are not repeated. Writes <run>/tuning/: journal.log, and after
every complete trial trials.csv and best.json (with the parameters at an edge of their range); tuning.pdf at the end."""
import importlib
import sys
import time

import numpy as np
import optuna
from optuna.storages import JournalStorage
from optuna.storages.journal import JournalFileBackend

from experts import common, metrics, plots
from experts.common import settings


def edges(trial):
    """The parameters of a trial within 5 % (of the range, in log for log ranges) of a bound of their range."""
    out = []
    for name, d in trial.distributions.items():
        if isinstance(d, (optuna.distributions.FloatDistribution, optuna.distributions.IntDistribution)):
            low, high, value = (np.log(v) if d.log else v for v in (d.low, d.high, trial.params[name]))
            if min(value - low, high - value) < 0.05 * (high - low):
                out.append(name)
    return out


def main(name, strategy, target, expert, trials=None):
    c, table, _ = common.load(name, strategy, target)
    train_rows, valid_rows, _ = common.split(table, 0)
    train, valid = common.rows(table, train_rows), common.rows(table, valid_rows)
    monitor = np.random.default_rng(common.SEED).choice(len(train["y"]), min(common.MONITOR_N, len(train["y"])), replace=False)
    module = importlib.import_module(f"experts.{expert}")
    out = common.run_dir(name, strategy, target, expert) / "tuning"
    out.mkdir(parents=True, exist_ok=True)
    study = optuna.create_study(study_name="tuning", storage=JournalStorage(JournalFileBackend(str(out / "journal.log"))), load_if_exists=True,
                                direction="minimize", pruner=optuna.pruners.MedianPruner(n_startup_trials=10, n_warmup_steps=10))
    for t in study.get_trials(states=(optuna.trial.TrialState.RUNNING,)):
        study.tell(t.number, state=optuna.trial.TrialState.FAIL)
    study.sampler = optuna.samplers.TPESampler(seed=common.SEED + len(study.trials), n_startup_trials=20)

    def objective(trial):
        start = time.time()
        model, history = module.fit(module.space(trial), train, valid, common.SEED, trial)
        pv, pt = module.predict(model, valid["x"]), module.predict(model, train["x"][monitor])
        valid_bce, train_bce = metrics.bce(valid["y"], pv, valid["w"]), metrics.bce(train["y"][monitor], pt, train["w"][monitor])
        background = valid["y"] == 0
        mass_learning = metrics.mass_learning(pv[background], valid["mass"][background], c)
        attrs = {"valid_auc": metrics.auc(valid["y"], pv, valid["w"]), "train_auc": metrics.auc(train["y"][monitor], pt, train["w"][monitor]),
                 "train_bce": train_bce, "bce_gap": valid_bce - train_bce, "mass_learning": mass_learning["ratio"], "mass_learning_error": mass_learning["error"],
                 "size": history["size"], "seconds": time.time() - start}
        for key, value in attrs.items():
            trial.set_user_attr(key, float(value))
        print(f"trial {trial.number}: valid BCE {valid_bce:.5f}, AUC {attrs['valid_auc']:.4f}, mass learning {attrs['mass_learning']:.3f}, "
              f"{attrs['seconds']:.0f} s", flush=True)
        return valid_bce

    def save(study, trial):
        if trial.state == optuna.trial.TrialState.COMPLETE:
            study.trials_dataframe().to_csv(out / "trials.csv", index=False)
            best = study.best_trial
            common.write_json(out / "best.json", {"params": best.params, "valid_bce": best.value, "trial": best.number, "user_attrs": best.user_attrs,
                                                  "at_edge": edges(best), "trials": len(study.trials), "features": settings.EXPERT_FEATURES[strategy]})

    done = sum(t.state in (optuna.trial.TrialState.COMPLETE, optuna.trial.TrialState.PRUNED) for t in study.trials)
    total = int(trials) if trials else settings.EXPERT_TRIALS[expert]
    study.optimize(objective, n_trials=max(total - done, 0), timeout=settings.EXPERT_TUNE_HOURS * 3600, catch=(ValueError, FloatingPointError, RuntimeError),
                   callbacks=[save])
    save(study, study.best_trial)
    plots.tuning(out / "tuning.pdf", study, common.title(name, strategy, target, expert))


if __name__ == "__main__":
    main(*sys.argv[1:])
