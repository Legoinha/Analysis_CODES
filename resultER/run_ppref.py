"""Run the nominal ppRef multiplicity analysis from a scored-sample manifest."""
import argparse
from contextlib import redirect_stdout
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "fitER"))
from ppref_ml import TREES, check_auxiliary, check_tree, resolve

BINS = [0, 20, 30, 50, 100]
LXY = 0.015  # cm
CATEGORIES = {"all": "", "zero": "Bdr5_mult == 0", "positive": "Bdr5_mult > 0"}


def macro(directory, source, *args):
    """Run each ROOT macro in a fresh process with its own output directory."""
    def argument(value):
        if isinstance(value, list):
            return "std::vector<double>{" + ",".join(map(str, value)) + "}"
        return json.dumps(value)

    command = str(REPO / source) + "(" + ",".join(map(argument, args)) + ")"
    print(directory, command, flush=True)
    subprocess.run(["root", "-l", "-b", "-q", command], cwd=directory, stdout=sys.stdout, stderr=subprocess.STDOUT, check=True)


def check_inputs(paths, selection, split):
    import ROOT
    for role, path in paths.items():
        with ROOT.TFile.Open(path) as source:
            tree = source.Get(TREES[role])
            check_tree(tree, role, selection)
            check_auxiliary(source, role)
            if split and role == "data" and not tree.GetBranch("Bdr5_mult"):
                raise ValueError("Missing DATA branch Bdr5_mult")


def analyze(run, category, paths, selection, pt_range):
    work = run / category
    fits = work / "fitER"
    eff = work / "effER"
    fits.mkdir(parents=True)
    eff.mkdir()
    for role in ("x", "psi", "x_np", "psi_np"):
        tree = TREES[role]
        displaced = role.endswith("_np")
        system = "ppRef_nonPrompt" if displaced else "ppRef"
        cut = selection + (f" && (BLxy*(Bmass/Bpt) > {LXY})" if displaced else "")
        inputs = [paths["data"], paths[role]]
        if category == "all":
            macro(run, "flatER/EventWeights.C", tree, system, *inputs)
            if not displaced:
                macro(fits, "fitER/roofitB.C", tree, 1, *inputs, "Bpt", cut, system,
                      pt_range, "pThatreweight", "", True, False, False)
        macro(fits, "fitER/roofitB.C", tree, 0, *inputs, "nChargedTracks", cut, system,
              BINS, "pThatXmult", CATEGORIES[category], True, False, False)
        if category == "all":
            macro(work, "plotER/nonPrompt_STUDY_lxy/ppRefDisplacement.C",
                  tree, paths[role], system, LXY)

    for tree in (TREES["x"], TREES["psi"]):
        if category == "all":
            for dim in ("2D", "1D", "0D"):
                macro(eff, "effER/accXeff_MAPS.C", tree, "ppRef", dim, "raw", True)
            macro(eff, "effER/Closure_methods.C", tree, "ppRef", "nChargedTracks", "inclusive", True)
        else:
            # Keep the DATA partitions independent of the MC map construction.
            path = Path("effER/output") / tree / "ppRef/ROOTs" / f"{tree}_ppRef_2Dmap_ACCxEFF_raw.root"
            (work / path).parent.mkdir(parents=True)
            shutil.copyfile(run / "all" / path, work / path)
        macro(fits, "plotER/Validation/ppRefSPlot.C", tree)
        macro(eff, "effER/accXeff_READ.C", tree, "ppRef", "nChargedTracks", "sPlot", "2D", "raw")
    macro(work, "resultER/ppRefRatio.C")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--split", action="store_true", help="Also fit the zero and positive DATA categories")
    parser.add_argument("--check", action="store_true", help="Check input files and cuts without fitting")
    parser.add_argument("--parent", type=Path, default=REPO.parent, help="Parent of ppref-results")
    parser.add_argument("--name", default="nominal", help="New run name under ppref-results")
    args = parser.parse_args()
    if args.name in ("", ".", "..") or Path(args.name).name != args.name:
        parser.error("Use a single directory name")
    doc = json.loads(args.manifest.read_text())
    paths, selection = resolve(doc)
    check_inputs(paths, selection, args.split)
    if args.check:
        print(selection)
        return
    run = args.parent.resolve() / "ppref-results" / args.name
    if run.parent.is_symlink():
        parser.error("ppref-results must be a real directory")
    run.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(args.manifest, run / "samples.json")
    weights = run / "weights"
    weights.mkdir()
    os.environ["PPREF_WEIGHTS"] = str(weights)
    for category in CATEGORIES if args.split else ["all"]:
        with (run / f"{category}.log").open("x") as log, redirect_stdout(log):
            print(f"Running {category}, see {log.name}", file=sys.stderr, flush=True)
            analyze(run, category, paths, selection, doc["pt_range"])


if __name__ == "__main__":
    main()
