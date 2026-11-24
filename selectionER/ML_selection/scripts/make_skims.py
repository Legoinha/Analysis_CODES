#!/usr/bin/env python3
"""Build the training skims of one or more cases.

For each case "<tree>/<year>" (default: every case of ML_selection/settings.py; --tree and --year
narrow them):
1. every flat tree of the case (DATA, signal MC and the spectator MC samples) after the case's
   pre-cut (DATA also inside data_range of the tree, the only DATA the selection uses: the training
   and Punzi sidebands, the NN mass penalty, the sculpting fit and the mass plots lie inside it),
   applied by ROOT, so the cut has exactly its ROOT meaning, with the branches the trainings read: the
   flat branches of the features of the case's universe (pool, production features and sets), Bmass, Bpt,
   EvtNo (the k-fold folds), CentBin, the branches of the pre-cut and, for MC, pThatreweight (ROOT then
   reads only these of the ~80 flat branches: the B0 DATA flat file holds 264M candidates in 35 GB);
2. every skim with these branches plus the derived and _log features of the universe
   (ml_samples.add_computed_features), and a metadata/ directory (sample, kind, pre-cut, source); the DATA
   skim keeps every candidate of the training sidebands and 1 in DATA_THINNING of the others (settings.py:
   B mesons 10, X(3872) 1).

Output in ML_selection/skims/<tree>/<year>/ (<year>_<variant> with ML_VARIANT, see ml_samples.py):
skim_<tree>_<year>_<KIND>.root. Every file is written on local disk and then copied to EOS: uproot
writing straight to the EOS fuse mount left corrupt baskets.

    python3 make_skims.py                                   # all cases
    python3 make_skims.py --tree ntKp                       # every year of ntKp
    python3 make_skims.py --tree ntmix --year PbPb23_pt10y16 --year PbPb23_pt10y16_noQ
"""
import argparse
import os
import shutil
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import uproot
import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "methods" / "ML_common"))
import ml_fom
import ml_samples

ROOT.gErrorIgnoreLevel = ROOT.kWarning


def make_skims(c):
    """Steps 1 and 2."""
    universe = c["universe"]
    Path(c["skim_dir"]).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as work:
        counts = {}
        cut_branches = [name for name in ml_samples.CUT_NAMES.findall(c["pre_cut"]) if name not in ml_samples.CUT_FUNCTIONS]
        for key, part in c["inputs"].items():
            infile = ROOT.TFile.Open(part["file"])
            tree = infile.Get(part["tree"])
            tree.SetBranchStatus("*", 0)
            for name in dict.fromkeys(ml_samples.source_branches(universe) + ["Bmass", "Bpt", "EvtNo", "CentBin"] + cut_branches
                                      + ([] if key == "data" else [ml_samples.MC_WEIGHT_BRANCH])):
                tree.SetBranchStatus(name, 1)
            outfile = ROOT.TFile(os.path.join(work, f"{key}.root"), "RECREATE")
            skim = tree.CopyTree(part["skim_cut"])
            counts[key] = (int(tree.GetEntries()), int(skim.GetEntries()))
            skim.Write()
            outfile.Close()
            infile.Close()
            print(f"  {key:20s} {counts[key][1]:>9d} of {counts[key][0]:>10d} entries pass {part['skim_cut']}")

        for key, part in c["inputs"].items():
            local_skim = os.path.join(work, f"skim_{key}.root")
            with uproot.open(os.path.join(work, f"{key}.root")) as f, uproot.recreate(local_skim) as out:
                # Metadata first: written after a tree past 2 GB, uproot moves the streamer record to the
                # end of the file and overwrites its last bytes, which ROOT then cannot read.
                for meta_key, value in {
                    "sample": c["name"], "kind": part["kind"], "pre_cut": c["pre_cut"], "skim_cut": part["skim_cut"],
                    "source_file": part["file"], "source_tree": part["tree"],
                    "source_entries": counts[key][0], "entries": counts[key][1],
                    "features": ",".join(universe),
                    "data_thinning": c["data_thinning"] if key == "data" else 1,
                    "created_utc": datetime.now(timezone.utc).isoformat(),
                }.items():
                    out[f"metadata/{meta_key}"] = str(value)
                # In chunks: the B0 DATA holds ~55M candidates. DATA: every candidate of the training
                # sidebands, 1 in data_thinning of the others (ml_fom.data_weights).
                entry = 0
                for chunk, arrays in enumerate(f[part["tree"]].iterate(step_size="200 MB", library="np")):
                    if key == "data":
                        index = entry + np.arange(len(arrays["Bmass"]))
                        entry += len(index)
                        keep = (ml_fom.data_weights(arrays["Bmass"], c) == 1) | (index % c["data_thinning"] == 0)
                        arrays = {name: values[keep] for name, values in arrays.items()}
                    ml_samples.add_computed_features(arrays, universe)
                    if chunk == 0:
                        out.mktree(part["tree"], {name: array.dtype for name, array in arrays.items()})
                    out[part["tree"]].extend(arrays)
            shutil.copy(local_skim, part["skim"] + ".new")
            os.replace(part["skim"] + ".new", part["skim"])
            print(f"  wrote {part['skim']} ({os.path.getsize(part['skim']) / 1e6:.0f} MB)")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tree", action="append", help="Only these trees (ntmix, ntKp, ntphi, ntKstar).")
    parser.add_argument("--year", action="append", help="Only these years (PbPb18, PbPb23, PbPb24, ppRef).")
    args = parser.parse_args()
    ml_samples.write_cpp_settings()
    for name in ml_samples.CASES:
        c = ml_samples.case(name)
        if (args.tree and c["tree"] not in args.tree) or (args.year and c["year"] not in args.year):
            continue
        print(f"=== {name}: pre-cut {c['pre_cut']}")
        make_skims(c)


if __name__ == "__main__":
    main()
