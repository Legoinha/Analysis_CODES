"""Scored samples and the Punzi scan: python -m experts.score <case> <strategy> <target> <expert>.

Every input file of the case is copied with the added branch Prediction (training/scores.npz: every candidate scored
by the model of its fold) to selectionER/scored_samples/ntmix/<case>/flat_ntmix_<case>_<tag>_scored_<KIND>.root, with
tag = <expert>_bce (feature strategy) or cwola_<expert>_bce (CWoLa), and the TDirectory metadata/ (one string per key).
Each file is written locally and then copied: uproot writing straight to the EOS mount can corrupt baskets.
Then optimalCUT_X_punzi.C (interpreted, from selectionER/, after ml_samples.write_cpp_settings refreshes ml_settings.h)
scans the DATA and the signal MC: the record selectionER/optimalCUT/ntmix/<case>/<tag>/punzi_summary.root of the fits."""
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import uproot

from experts import common
from experts.common import ml_samples, settings

SELECTION = common.ML.parent


def main(name, strategy, target, expert):
    c = common.case(name, target)
    tag = f"{expert}_bce" if strategy == "feature" else f"cwola_{expert}_bce"
    training = common.run_dir(name, strategy, target, expert) / "training"
    scores = np.load(training / "scores.npz")
    folder = SELECTION / "scored_samples" / "ntmix" / c["year"]
    folder.mkdir(parents=True, exist_ok=True)
    written = {}
    for kind in common.KINDS:
        source = c["inputs"][kind]
        path = folder / f"flat_ntmix_{c['year']}_{tag}_scored_{source['kind']}.root"
        metadata = {"sample": f"ntmix/{c['year']}", "strategy": strategy, "classifier": tag.removesuffix("_bce"), "fom": "bce", "score_branch": "Prediction",
                    "score_min": "0", "score_max": "1", "fold_rule": f"EvtNo % {common.K}: the fold model that scores a candidate",
                    "model": str(training / "model_fold{}.joblib"), "features": ",".join(settings.EXPERT_FEATURES[strategy]), "pre_cut": c["pre_cut"],
                    "mc_weight": settings.MC_WEIGHT_BRANCH, "kind": source["kind"], "tree": source["tree"], "input_file": source["file"]}
        with tempfile.TemporaryDirectory() as tmp:
            local = Path(tmp) / path.name
            with uproot.recreate(local) as out:
                for key, value in metadata.items():
                    out[f"metadata/{key}"] = value
                start = 0
                for chunk in uproot.iterate(f"{ml_samples.XROOTD}{source['file']}:{source['tree']}", step_size="250 MB", library="np",
                                            timeout=ml_samples.XROOTD_TIMEOUT_S):
                    chunk["Prediction"] = scores[kind][start:start + len(chunk["Bmass"])]
                    start += len(chunk["Bmass"])
                    if start == len(chunk["Bmass"]):
                        out.mktree(source["tree"], {key: value.dtype for key, value in chunk.items()})
                    out[source["tree"]].extend(chunk)
            shutil.copy(local, path.with_name(path.name + ".new"))
            os.replace(path.with_name(path.name + ".new"), path)
        written[kind] = path
        print(f"wrote {path} ({start} candidates)", flush=True)
    ml_samples.write_cpp_settings()
    macro = f'optimalCUT_X_punzi.C("ntmix/{c["year"]}", "{written["data"]}", "{written["signal"]}", "{c["pre_cut"]}", "{tag}")'
    subprocess.run(["root", "-l", "-b", "-q", macro], cwd=SELECTION, check=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
