import argparse
import json
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np
import torch
import uproot

import NN_train as train_cfg
from NN_train import ml_samples


SCRIPT_DIR = Path(__file__).resolve().parent
SCORE_BRANCH = "Prediction"
# selectionER/scored_samples/<tree>/<year>/flat_<tree>_<year>_<classifier>_<fom>_scored_<KIND>.root, the classifier nn for
# the MLPs and the architecture (svm, qsvm, vqc) for the networks of ML_qml
SCORED_SAMPLE_DIR = Path(__file__).resolve().parents[3] / "scored_samples"
KINDS = sorted({kind for inputs in ml_samples.settings.INPUTS.values() for _, kind, _ in inputs.values()})


def score_sample(models, part, output_path, step_size, metadata):
    """One flat file of the case with the NN scores added, one branch per training ({branch: (its
    K_FOLDS fold models, their features, the decorrelation map of the training or None)}), each on every candidate by the fold model of its event (EvtNo %
    K_FOLDS): the model that never saw the candidate, for the MC of the training as for every other sample. The
    derived and _log inputs are computed from the flat branches (ml_samples.add_computed_features), and mass-decorrelated
    with the map of the training when it has one (ml_samples.input_matrix). The scored tree keeps only the flat branches."""
    total_entries = 0
    print(f"Scoring {part['label']}: {part['file']}")
    # Written on local disk, then copied: uproot writing straight to the EOS fuse mount left corrupt baskets.
    local = Path(tempfile.mkdtemp()) / Path(output_path).name
    with uproot.open(ml_samples.XROOTD + part["file"]) as input_root:
        tree = input_root[part["tree"]]
        with uproot.recreate(local) as output_root:
            # Metadata first: written after a tree past 2 GB (PbPb23 DATA), uproot moves the
            # streamer record to the end of the file and overwrites its last bytes, which ROOT
            # then cannot read.
            for key, value in {**metadata, "kind": part["kind"], "tree": part["tree"], "input_file": part["file"]}.items():
                output_root[f"metadata/{key}"] = value

            for arrays in tree.iterate(step_size=step_size, library="np"):
                arrays = dict(arrays)
                inputs = dict(arrays)
                fold = (np.asarray(arrays["EvtNo"], np.uint64) % ml_samples.settings.K_FOLDS).astype(np.int64)
                for branch, (fold_models, feature_names, dc_map) in models.items():
                    ml_samples.add_computed_features(inputs, feature_names)
                    features = ml_samples.input_matrix(inputs, feature_names, dc_map)
                    score = np.empty(len(fold), np.float32)
                    for k, fold_model in enumerate(fold_models):
                        mine = fold == k
                        score[mine] = train_cfg.predict_scores(fold_model, features[mine])
                    arrays[branch] = score
                if total_entries == 0:
                    output_root.mktree(part["tree"], {name: array.dtype for name, array in arrays.items()})
                output_root[part["tree"]].extend(arrays)
                total_entries += len(arrays["Bmass"])
                print(f"  processed entries: {total_entries}")

    shutil.copy(local, f"{output_path}.new")
    os.replace(f"{output_path}.new", output_path)
    shutil.rmtree(local.parent)
    print(f"  saved: {output_path}")


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", choices=ml_samples.CASES, required=True, help="<tree>/<year>, e.g. ntKp/PbPb23.")
    parser.add_argument("--fom", choices=train_cfg.ml_fom.FOMS, required=True)
    parser.add_argument("--kind", choices=["all"] + KINDS, default="all")
    parser.add_argument("--step-size", default="250 MB")
    parser.add_argument("--output-dir", nargs="+",
                        help="Folder of the trained model (default: the run output folder); with --pt-bins one per bin, in order.")
    parser.add_argument("--pt-bins", type=lambda text: [float(b) for b in text.split(",")],
                        help="Bin edges in Bpt, e.g. 10,15,25,50: the models of the bins (--output-dir), each written to "
                             "its branch Prediction_pt<low>to<high> for every candidate.")
    parser.add_argument("--scored-dir", help="Folder of the scored files (default: scored_samples/<tree>/<year>).")
    return parser.parse_args()


def main():
    args = parse_args()
    torch.set_num_threads(train_cfg.NTHREAD)
    bins = list(zip(args.pt_bins[:-1], args.pt_bins[1:])) if args.pt_bins else [None]
    folders = args.output_dir or [None]
    print("Scoring case:", args.case)
    # One model per pT bin (one inclusive model without bins); the pre-ML cut is read from the report of the
    # training that wrote each model.
    models, metadata = {}, {"sample": args.case, "fom": args.fom, "score_min": "0", "score_max": "1",
                         "fold_rule": f"EvtNo % {ml_samples.settings.K_FOLDS}: the fold model that scores a candidate"}
    for pt_range, folder in zip(bins, folders, strict=True):
        train_cfg.configure_case(args.case, args.fom, output_dir=folder, pt_range=pt_range)
        c = train_cfg.CURRENT_CASE
        model_path = train_cfg.OUTPUT_DIR / train_cfg.OUTPUT_MODEL
        fold_models, checkpoints = zip(*(train_cfg.load_model(str(model_path).format(k)) for k in range(ml_samples.settings.K_FOLDS)))
        feature_names = checkpoints[0]["feature_names"]
        architecture = checkpoints[0]["nn_params"].get("architecture", "mlp")
        metadata["classifier"] = "nn" if architecture == "mlp" else architecture
        with uproot.open(train_cfg.OUTPUT_DIR / train_cfg.OUTPUT_REPORT) as report_file:
            report = json.loads(report_file["metadata_json"])
        print(f"Loaded models {c['pt_label']}:", model_path, "trained on", checkpoints[0]["sample"], "best epochs",
              [checkpoint["best_epoch"] for checkpoint in checkpoints], "features:", ", ".join(feature_names))
        tag = f"_{c['pt_label']}" if pt_range else ""
        dc_map = dict(np.load(train_cfg.OUTPUT_DIR / ml_samples.settings.DECORRELATION_FILE)) if c["decorrelation"] else None
        models[SCORE_BRANCH + tag] = (fold_models, feature_names, dc_map)
        metadata.update({
            f"model{tag}": str(model_path) if model_path.is_absolute() else f"ML_selection/methods/{SCRIPT_DIR.name}/{model_path}",
            f"features{tag}": ",".join(feature_names),
            # The fixed input set (settings.FEATURE_SETS) the model's inputs are, if any.
            f"feature_set{tag}": ",".join(name for name, features in c["sets"].items() if features == feature_names),
            f"pre_cut{tag}": report["signal_cut"],
            f"decorrelated{tag}": str(dc_map is not None),
            "mc_weight": report["mc_weight_branch"],
        })
    if args.pt_bins:
        # The pre-cut of the case; every branch holds the score of its bin's model on every candidate.
        metadata.update({"pre_cut": c["pre_cut"], "pt_bins": ",".join(f"{b:g}" for b in args.pt_bins),
                         "score_branches": ",".join(models)})
    else:
        metadata["score_branch"] = SCORE_BRANCH
    scored_dir = Path(args.scored_dir or SCORED_SAMPLE_DIR / c["tree"] / c["year"])
    scored_dir.mkdir(parents=True, exist_ok=True)

    for part in c["inputs"].values():
        if args.kind in ("all", part["kind"]):
            score_sample(models, part,
                         scored_dir / f"flat_{c['tree']}_{c['year']}_{metadata['classifier']}_{args.fom}_scored_{part['kind']}.root",
                         args.step_size, metadata)


if __name__ == "__main__":
    main()
