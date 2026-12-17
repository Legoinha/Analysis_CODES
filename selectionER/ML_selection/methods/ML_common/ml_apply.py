"""The score of a feature-strategy or CWoLa training added to the flat files of its case, as the branch Prediction: every candidate
by the fold model of its event (EvtNo % K_FOLDS), the one that never saw it. Every candidate of the flat file is scored, also
those outside the pre-cut, which is in the metadata of the output.

    ./run_batch.sh ml_apply.py --case ntmix/<case> --training <folder of the training> --tag xgb_set0plus [--kind DATA]

Output: selectionER/scored_samples/<tree>/<case>/flat_<tree>_<case>_<tag>_scored_<KIND>.root, for optimalCUT_X_punzi.C.
"""
import argparse
import importlib
import json
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np
import uproot

import ml_samples
import ml_train
from ml_samples import settings

SCORE_BRANCH = "Prediction"
SCORED_SAMPLE_DIR = Path(ml_samples.ML_SELECTION).parent / "scored_samples"


def score_sample(module, models, features, part, output_path, metadata):
    """One flat file of the case with the scores added. The derived inputs are computed, not stored."""
    total = 0
    print(f"Scoring {part['label']}: {part['file']}")
    # Written on local disk, then copied: uproot writing straight to the EOS fuse mount left corrupt baskets.
    with tempfile.TemporaryDirectory() as work:
        local = Path(work) / output_path.name
        with uproot.open(ml_samples.XROOTD + part["file"]) as input_root, uproot.recreate(local) as output_root:
            # Metadata first: written after a tree past 2 GB, uproot moves the streamer record to the end of the file and
            # overwrites its last bytes, which ROOT then cannot read.
            for key, value in {**metadata, "kind": part["kind"], "tree": part["tree"], "input_file": part["file"]}.items():
                output_root[f"metadata/{key}"] = value
            for arrays in input_root[part["tree"]].iterate(step_size="250 MB", library="np"):
                inputs = dict(arrays)
                ml_samples.add_computed_features(inputs, features)
                sample = {"x": np.column_stack([np.asarray(inputs[f], np.float32) for f in features]),
                          "fold": (np.asarray(arrays["EvtNo"], np.uint64) % settings.K_FOLDS).astype(np.int64)}
                arrays = {**arrays, SCORE_BRANCH: ml_train.scores_by_role(module, models, sample, "test")[0]}
                if total == 0:
                    output_root.mktree(part["tree"], {name: array.dtype for name, array in arrays.items()})
                output_root[part["tree"]].extend(arrays)
                total += len(sample["fold"])
        shutil.copy(local, f"{output_path}.new")
        os.replace(f"{output_path}.new", output_path)
    print(f"  {total} candidates: {output_path}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", choices=ml_samples.CASES, required=True)
    parser.add_argument("--training", type=Path, required=True)
    parser.add_argument("--tag", required=True, help="the classifier in the names of the scored files and of the record")
    parser.add_argument("--kind", default="all", help="one kind of settings.INPUTS (default: all)")
    args = parser.parse_args()
    c, card = ml_samples.case(args.case), json.loads((args.training / "model_card.json").read_text())
    module = importlib.import_module(ml_train.MODULES[card["method"]])
    models, features = zip(*(module.load(args.training / module.OUTPUT_MODEL.format(k)) for k in range(settings.K_FOLDS)))
    metadata = {"sample": args.case, "classifier": card["method"], "training": str(args.training), "features": ",".join(features[0]), "pre_cut": card["pre_cut"],
                "score_branch": SCORE_BRANCH, "mc_weight": settings.MC_WEIGHT_BRANCH, "fold_rule": f"EvtNo % {settings.K_FOLDS}: the fold model that scores a candidate"}
    folder = SCORED_SAMPLE_DIR / c["tree"] / c["year"]
    folder.mkdir(parents=True, exist_ok=True)
    for part in c["inputs"].values():
        if args.kind in ("all", part["kind"]):
            score_sample(module, models, features[0], part, folder / f"flat_{c['tree']}_{c['year']}_{args.tag}_scored_{part['kind']}.root", metadata)


if __name__ == "__main__":
    main()
