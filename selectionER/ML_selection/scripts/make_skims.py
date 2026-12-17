#!/usr/bin/env python3
"""Build the training skims of one or more cases.

For each case "<tree>/<case>" (default: every case of ML_selection/settings.py): every flat tree of the case (DATA, signal MC and
the spectator MC samples) after its pre-cut (the DATA also inside data_range), applied by ROOT, so the cut has exactly its ROOT
meaning, with the flat branches of the inputs of settings.FEATURE_SETS, their derived inputs (ml_samples.DERIVED), Bmass, Bpt,
EvtNo (the folds), CentBin, the branches of the pre-cut and, for MC, pThatreweight, and a metadata/ directory.

Output in ML_selection/skims/<tree>/<case>/: skim_<tree>_<case>_<KIND>.root. Every file is written on local disk and then copied
to EOS: uproot writing straight to the EOS fuse mount left corrupt baskets.

    python3 make_skims.py                                                  # every case
    python3 make_skims.py PbPb2326_10pt_y24_5chi2P_Q015 ppRef_10pt_y24_5chi2P_Q015
"""
import argparse
import os
import shutil
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import uproot
import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "methods" / "ML_common"))
import ml_samples

ROOT.gErrorIgnoreLevel = ROOT.kWarning


def make_skims(c):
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
                    "created_utc": datetime.now(timezone.utc).isoformat(),
                }.items():
                    out[f"metadata/{meta_key}"] = str(value)
                for chunk, arrays in enumerate(f[part["tree"]].iterate(step_size="200 MB", library="np")):
                    ml_samples.add_computed_features(arrays, universe)
                    if chunk == 0:
                        out.mktree(part["tree"], {name: array.dtype for name, array in arrays.items()})
                    out[part["tree"]].extend(arrays)
            shutil.copy(local_skim, part["skim"] + ".new")
            os.replace(part["skim"] + ".new", part["skim"])
            print(f"  wrote {part['skim']} ({os.path.getsize(part['skim']) / 1e6:.0f} MB)")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cases", nargs="*", help="cases of ntmix (default: all)")
    args = parser.parse_args()
    ml_samples.write_cpp_settings()
    for name in ml_samples.CASES:
        c = ml_samples.case(name)
        if args.cases and c["year"] not in args.cases:
            continue
        print(f"=== {name}: pre-cut {c['pre_cut']}", flush=True)
        make_skims(c)


if __name__ == "__main__":
    main()
