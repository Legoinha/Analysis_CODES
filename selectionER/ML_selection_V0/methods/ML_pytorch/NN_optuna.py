import argparse
import json
import os
from pathlib import Path

import numpy as np
import optuna
import torch

import NN_train as train_cfg
from NN_train import ml_fom, ml_samples, settings


# =============================================================================
# Configuration
# =============================================================================

# ML_selection/settings.py and ML_common/ml_samples.py are the single source of truth for cases,
# features and cuts; ML_common/ml_fom.py for the folds, the figures of merit, and the
# overtraining test. Training data come from the skims of ML_selection/scripts/make_skims.py.
# A trial trains model 0 of the folds (test fold 0, unused here; validation fold 1) with the loss of the job (--loss,
# settings.NN_LOSSES; its own parameters and batch sizes scanned, BATCH_SIZES), stopping early on the validation value of
# that loss, with the mass penalty lambda (settings.DISCO_LAMBDAS, 0 since 2026-12-07) on the DATA of its training folds
# in sculpting_range. It is rejected when it overtrains (the AUC gap, ml_fom.evaluate). Its sculpting, R_gap
# (ml_fom.sculpting at its validation working point, on the DATA of fold 1), is only recorded since 2026-12-02.
# The summary keeps every parameter of the best trial (best_params: those NN_train.py reads, with the loss).
# --architecture (settings.QML_METHODS: svm, qsvm, vqc) scans a network of ML_qml instead of the MLP: its search space
# and loss are those of qml_architectures.suggest_params (--loss unused), Qiskit from the venv of ML_qml/run_qml_batch.sh.
DEFAULT_N_TRIALS = 30
DEFAULT_RANDOM_STATE = 42
DEFAULT_MAX_EPOCHS = 100
DEFAULT_EARLY_STOPPING = 10
DEFAULT_NTHREAD = 4
OUTPUT_MODEL = "nn_X3872_vs_sideband.pt"
DEFAULT_SUMMARY_SUBDIR = "optuna_summaries"

# Learning-rate schedule settings kept fixed during the scan.
FIXED_NN_PARAMS = {"lr_factor": 0.5, "lr_patience": 4}
# Batch sizes of each loss: the pair losses and the Punzi loss need background in the tail of every batch (pauc with
# pauc_fraction 1%: ~20-70 background candidates per batch of 16384; punzi: a passing fraction of ~1%).
BATCH_SIZES = {"bce": [512, 1024, 2048, 4096, 8192], "focal": [512, 1024, 2048, 4096, 8192], "auc": [2048, 4096, 8192, 16384],
               "pauc": [4096, 8192, 16384], "punzi": [8192, 16384, 32768, 65536]}


# =============================================================================
# Optuna Objective
# =============================================================================

def suggest_params(trial, loss):
    params = {
        "activation": trial.suggest_categorical("activation", ["relu", "silu", "elu", "tanh"]),
        "batch_size": trial.suggest_categorical("batch_size", BATCH_SIZES[loss]),
        "dropout": trial.suggest_float("dropout", 0.0, 0.4),
        "hidden_layers": trial.suggest_int("hidden_layers", 1, 8),
        "hidden_units": trial.suggest_categorical("hidden_units", [16, 32, 64, 128, 256]),
        "learning_rate": trial.suggest_float("learning_rate", 1e-4, 3e-2, log=True),
        "weight_decay": trial.suggest_float("weight_decay", 1e-6, 1e-2, log=True),
        "disco_lambda": trial.suggest_categorical("disco_lambda", list(settings.DISCO_LAMBDAS)),
        "loss": loss,
        "pretrain_epochs": 0 if loss == "bce" else trial.suggest_int("pretrain_epochs", 0, 20),
        "monitor": "loss",
        **FIXED_NN_PARAMS,
    }
    if loss == "focal":
        params["focal_gamma"] = trial.suggest_float("focal_gamma", 0.5, 5.0)
    if loss == "pauc":
        params["pauc_fraction"] = trial.suggest_float("pauc_fraction", 0.005, 0.2, log=True)
    return params


def build_objective(data, features, fom, loss, architecture, max_epochs, early_stopping, seed, c):
    train, validation, _ = ml_fom.fold_splits(data["candidates"], 0)
    window_bkg, dat = data["window_background"], data["data"]
    x_train, y_train, w_train = train["x"], train["y"], train["w"]
    x_val, y_val, w_val = validation["x"], validation["y"], validation["w"]
    training_folds = (dat["fold"] > 1) & (dat["bmass"] > c["sculpting_range"][0]) & (dat["bmass"] < c["sculpting_range"][1])
    penalty = (dat["x"][training_folds], dat["bmass"][training_folds], dat["weight"][training_folds])
    if architecture != "mlp":
        import qml_architectures   # here: Qiskit, only for the networks of ML_qml

    def objective(trial):
        params = suggest_params(trial, loss) if architecture == "mlp" else qml_architectures.suggest_params(trial, architecture)
        trial.set_user_attr("params", params)

        # Prune on the selected FOM of the validation split, evaluated every epoch.
        def report_epoch(epoch, score_val):
            trial.report(ml_fom.figures_of_merit(y_val, score_val, w_val, validation["bmass"], window_bkg, c)[fom], epoch)
            if trial.should_prune():
                raise optuna.TrialPruned()

        model, history, best_epoch = train_cfg.train_network(
            x_train, y_train, w_train, x_val, y_val, w_val, penalty,
            params=params,
            max_epochs=max_epochs,
            early_stopping=early_stopping,
            feature_names=features,
            window_bkg=window_bkg,
            verbose_eval=0,
            seed=seed,
            epoch_callback=report_epoch,
        )

        score_val = train_cfg.predict_scores(model, x_val)
        result = ml_fom.evaluate(
            {**train, "score": train_cfg.predict_scores(model, x_train), "model": np.zeros(len(y_train))},
            {**validation, "score": score_val, "model": np.zeros(len(y_val))},
            window_bkg,
            c,
        )
        validation_fold = dat["fold"] == 1
        sculpting = ml_fom.sculpting(dat["bmass"][validation_fold], train_cfg.predict_scores(model, dat["x"][validation_fold]),
                                     {"working_point": result["punzi_threshold"]}, c)["working_point"]
        result["sculpting_pull"] = (sculpting["R_gap"] - 1.0) / sculpting["R_gap_error"]
        for name, value in {**result, "R_gap": sculpting["R_gap"], "R_gap_error": sculpting["R_gap_error"]}.items():
            trial.set_user_attr(name, value)
        trial.set_user_attr("best_epoch", int(best_epoch))
        trial.set_user_attr("epochs_run", int(len(history["epoch"])))
        # For scan_history.pdf (ml_plots.scan_history): the step kept, the training loss there (training and validation
        # folds) and the bootstrap errors of the validation FOMs.
        trial.set_user_attr("kept_step", int(best_epoch))
        trial.set_user_attr("train_loss", history["train_loss"][best_epoch - 1])
        trial.set_user_attr("validation_loss", history["validation_loss"][best_epoch - 1])
        trial.set_user_attr("errors", ml_fom.bootstrap_foms(y_val, score_val, w_val, validation["bmass"], window_bkg, c))
        trial.set_user_attr("disco", history["disco"][best_epoch - 1])
        # Overtraining (the AUC gap) is a pass/fail requirement: a failed trial never becomes the best one. The KS
        # p-values and the sculpting are only recorded.
        if not result["passed"]:
            raise optuna.TrialPruned()
        return result[fom]

    return objective


# =============================================================================
# Output Helpers
# =============================================================================

def build_summary(study, args, features, pre_cut, c):
    # All trials of a job can fail the overtraining test: the summary then has no best trial.
    completed = [t for t in study.trials if t.state == optuna.trial.TrialState.COMPLETE]
    best_trial = study.best_trial if completed else None
    n_rejected = len([t for t in study.trials if t.user_attrs.get("passed") is False])
    n_pruned = len([t for t in study.trials if t.state == optuna.trial.TrialState.PRUNED]) - n_rejected
    n_failed = len([t for t in study.trials if t.state == optuna.trial.TrialState.FAIL])
    return {
        "sample": args.case,
        "fom": args.fom,
        "seed": args.seed,
        "best_value": best_trial.value if best_trial else None,
        "best_params": best_trial.user_attrs["params"] if best_trial else None,
        "best_trial": {
            "number": best_trial.number,
            "params": best_trial.params,
            "user_attrs": best_trial.user_attrs,
        } if best_trial else None,
        "n_trials": len(study.trials),
        # Every trial, in order: the first ones of each job are TPE's random start-up trials.
        "trials": [{"number": t.number, "state": t.state.name, "value": t.value, "params": t.params,
                    "user_attrs": t.user_attrs, "duration_s": t.duration.total_seconds()} for t in study.trials],
        "n_rejected_overtraining": n_rejected,
        "n_pruned": n_pruned,
        "n_failed": n_failed,
        "config": {
            "case": args.case,
            "pt_range": c["pt_range"],
            "files": c["files"],
            "output_dir": f"nn_outputs/{c['tree']}/{c['year']}_{args.fom}",
            "trees": {key: part["tree"] for key, part in c["inputs"].items()},
            "features": features,
            "loss": args.loss,
            "architecture": args.architecture,
            "scan_tag": args.scan_tag,
            "summary_subdir": args.summary_subdir,
            "pre_cut": pre_cut,
            "mc_weight_branch": settings.MC_WEIGHT_BRANCH,
            "training_sidebands": [list(s) for s in c["training_sidebands"]],
            "max_signal": args.max_signal,
            "max_background": args.max_background,
            "random_state": DEFAULT_RANDOM_STATE,
            "fom_settings": ml_fom.fom_settings(c),
            "max_epochs": args.max_epochs,
            "early_stopping": args.early_stopping,
            "timeout_hours": args.timeout_hours,
            "output_model": OUTPUT_MODEL,
        },
    }


def save_summary(summary, c, summary_path=None):
    """The summary at summary_path (feature study), or in the summary folder of the run output folder,
    named after the case, FOM, scan tag and seed (submit_optuna.sub transfers that name back)."""
    if not summary_path:
        tag = summary["config"]["scan_tag"]
        summary_path = (Path(summary["config"]["output_dir"]) / summary["config"]["summary_subdir"] /
                        f"optuna_summary_{c['tree']}_{c['year']}_{summary['fom']}{'_' + tag if tag else ''}_seed{summary['seed']}.json")
    Path(summary_path).parent.mkdir(parents=True, exist_ok=True)
    Path(summary_path).write_text(json.dumps(summary, indent=2, sort_keys=True))
    print("Saved Optuna summary:", summary_path)


# =============================================================================
# Application Workflow
# =============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description="Tune NN_train.py hyperparameters with Optuna.")
    parser.add_argument("--case", choices=ml_samples.CASES, required=True, help="<tree>/<year>, e.g. ntKp/PbPb23.")
    parser.add_argument("--fom", choices=ml_fom.FOMS, required=True, help="Validation figure of merit to maximize.")
    parser.add_argument("--loss", choices=settings.NN_LOSSES, default="bce", help="Training loss (settings.NN_LOSSES).")
    parser.add_argument("--architecture", choices=("mlp",) + settings.QML_METHODS, default="mlp",
                        help="The MLP, or a network of ML_qml with its own search space and loss.")
    parser.add_argument("--trials", type=int, default=DEFAULT_N_TRIALS)
    parser.add_argument("--max-signal", type=int, default=settings.MAX_SIGNAL)
    parser.add_argument("--max-background", type=int, default=settings.MAX_BACKGROUND)
    parser.add_argument("--max-epochs", type=int, default=DEFAULT_MAX_EPOCHS)
    parser.add_argument("--early-stopping", type=int, default=DEFAULT_EARLY_STOPPING)
    parser.add_argument(
        "--timeout-hours",
        type=float,
        default=0.0,
        help="Stop starting new trials after this many hours (0 = no limit).",
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_RANDOM_STATE)
    parser.add_argument("--features", help="Comma-separated inputs (default: the production features of the tree).")
    parser.add_argument("--pt-range", nargs=2, type=float, metavar=("LOW", "HIGH"),
                        help="The model of one pT bin: only the candidates with LOW <= Bpt < HIGH.")
    parser.add_argument("--summary-path", help="Write the summary JSON here instead of the run output folder.")
    parser.add_argument("--scan-tag", default="", help="Optional tag inserted into the summary JSON filename.")
    parser.add_argument(
        "--summary-subdir",
        default=DEFAULT_SUMMARY_SUBDIR,
        help="Subdirectory of the run output folder for the summary JSON files.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    batch_quiet = os.environ.get("NN_BATCH_QUIET", "").lower() in {"1", "true", "yes"}
    if batch_quiet:
        optuna.logging.set_verbosity(optuna.logging.WARNING)
    torch.set_num_threads(DEFAULT_NTHREAD)

    c = ml_samples.case(args.case, pt_range=args.pt_range)
    features = args.features.split(",") if args.features else c["features"]
    data = ml_samples.load_training_data(c, features, args.max_signal, args.max_background, DEFAULT_RANDOM_STATE)
    print("Pre-cut of the skims:", data["pre_cut"])
    print("Signal / background candidates used:", data["stats"]["signal_used"]["entries"], "/", data["stats"]["background_used"])
    print("Background in the Punzi signal window:", data["window_background"])

    sampler = optuna.samplers.TPESampler(seed=args.seed)
    pruner = optuna.pruners.MedianPruner(n_startup_trials=5, n_warmup_steps=5)
    study = optuna.create_study(direction="maximize", sampler=sampler, pruner=pruner)
    study.optimize(
        build_objective(
            data, features, args.fom, args.loss, args.architecture,
            args.max_epochs, args.early_stopping, args.seed, c,
        ),
        n_trials=args.trials,
        timeout=args.timeout_hours * 3600.0 if args.timeout_hours > 0 else None,
        # A diverging trial (NaN scores) is marked FAIL instead of ending the job.
        catch=(ValueError, FloatingPointError),
        show_progress_bar=not batch_quiet,
    )

    summary = build_summary(study, args, features, data["pre_cut"], c)
    save_summary(summary, c, args.summary_path)
    if summary["best_trial"] is None:
        print("No trial passed: rejected by the overtraining test", summary["n_rejected_overtraining"], "of", summary["n_trials"])
        return
    best = study.best_trial.user_attrs
    print(f"Best validation {args.fom}:", study.best_value)
    print("Best parameters:", study.best_trial.params)
    print("Best validation AUC:", best["auc"], "train-validation AUC gap:", best["auc_gap"])
    print("Best KS p-values (crosscheck): signal", best["ks_signal_pvalue"], "background", best["ks_background_pvalue"])
    print("Best R_gap (crosscheck):", best["R_gap"], "+-", best["R_gap_error"], "with lambda", best["params"]["disco_lambda"])
    print("Trials rejected by the overtraining test:", summary["n_rejected_overtraining"], "of", summary["n_trials"])
    print("Pruned trials:", summary["n_pruned"], "of", summary["n_trials"])
    print("Failed trials:", summary["n_failed"], "of", summary["n_trials"])


# =============================================================================
# Script Entry Point
# =============================================================================

if __name__ == "__main__":
    main()
