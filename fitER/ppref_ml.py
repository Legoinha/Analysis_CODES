"""Read a ppRef X ML handoff. No fitting or working-point optimization."""
import argparse
import json
import math
from decimal import Decimal
from pathlib import Path

TREES = {"data": "ntmix", "x": "ntmix_X3872", "psi": "ntmix_PSI2S",
         "x_np": "ntmix_X3872", "psi_np": "ntmix_PSI2S"}


def number(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError("Expected a finite number")
    return format(Decimal(str(value)), "f")


def resolve(doc):
    if doc["schema"] != "ppc-ml-v1" or doc["score"] != "Prediction":
        raise ValueError("Unsupported schema or score")
    if not doc["train_tag"] or not doc["recipe"] or not doc["pre_cut"].strip():
        raise ValueError("Missing provenance or ROOT preselection")
    paths = {}
    for role, tree in TREES.items():
        item = doc["samples"][role]
        path = Path(item["path"])
        if item["tree"] != tree or not path.is_absolute() or not item["source"]:
            raise ValueError("Invalid sample: " + role)
        paths[role] = str(path)
    if len(set(paths.values())) != len(paths):
        raise ValueError("Duplicate scored sample path")
    terms = []
    last = None
    for row in doc["bins"]:
        low, high, wp = [number(row[k]) for k in ("low", "high", "working_point")]
        if row["low"] >= row["high"] or (last is not None and last != row["low"]):
            raise ValueError("Invalid or non-contiguous pT bins")
        if not 0 <= row["working_point"] <= 1:
            raise ValueError("Invalid working point")
        op = ">" if last is None else ">="
        terms.append(f"(Bpt {op} {low} && Bpt < {high} && Prediction > {wp})")
        last = row["high"]
    if not terms or [doc["bins"][0]["low"], last] != doc["pt_range"]:
        raise ValueError("Working points do not cover pt_range")
    return paths, "(" + doc["pre_cut"] + ") && (" + " || ".join(terms) + ")"


def check_tree(tree, role, cut):
    import ROOT
    if not tree or not tree.InheritsFrom("TTree") or not tree.GetEntries():
        raise ValueError("Missing or empty tree: " + role)
    needed = "EvtNo Bmass Bpt By BQvalue Bchi2Prob BLxy CentBin nChargedTracks Prediction".split()
    if role != "data":
        needed.extend(["Bgen", "pThatreweight"])
    missing = [key for key in needed if not tree.GetBranch(key)]
    if missing:
        raise ValueError(f"{role} missing {missing}")
    formula = ROOT.TTreeFormula("check_" + role, cut, tree)
    if formula.GetNdim() <= 0:
        raise ValueError("Invalid cut: " + role)
    return tree.GetEntries()


def check_auxiliary(source, role):
    """Validate the tree headers needed for event weights and acceptance."""
    tables = {"ntEvent": ["CentBin", "nChargedTracks"]}
    if role != "data":
        tables["ntEvent"] += ["pthat", "pThats", "pThatreweight"]
        tables["ntGen"] = ("pthat pThats pThatreweight Gpt Gy Gmu1pt Gmu1eta "
                           "Gmu2pt Gmu2eta Gtk1pt Gtk1eta Gtk2pt Gtk2eta").split()
    counts = {}
    for name, fields in tables.items():
        tree = source.Get(name)
        if not tree or not tree.InheritsFrom("TTree") or not tree.GetEntries():
            raise ValueError(f"{role} missing or empty {name}")
        missing = [b for b in fields if not tree.GetBranch(b)]
        if missing:
            raise ValueError(f"{role} {name} missing {missing}")
        counts[name] = tree.GetEntries()
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--check-root", action="store_true", help="Check trusted local ROOT inputs and compile the cut")
    parser.add_argument("--check-full", action="store_true",
                        help="Check full and compact ROOT headers and compile both selections")
    args = parser.parse_args()
    doc = json.loads(args.manifest.read_text())
    paths, cut = resolve(doc)
    counts = {}
    result = dict(train_tag=doc["train_tag"], paths=paths, cut=cut, entries=counts)
    if args.check_root or args.check_full:
        import ROOT
        compact = {}
        if args.check_full:
            compact = {role: doc["samples"][role]["compact_path"] for role in TREES}
            names = list(paths.values()) + list(compact.values())
            if not all(Path(p).is_absolute() for p in names) or len(set(names)) != len(names):
                raise ValueError("Expected distinct absolute full and compact paths")
            result.update(auxiliary={}, compact_entries={})
        for role, path in paths.items():
            source = ROOT.TFile.Open(path, "READ")
            try:
                counts[role] = check_tree(source.Get(TREES[role]), role, cut)
                if args.check_full:
                    result["auxiliary"][role] = check_auxiliary(source, role)
            finally:
                source.Close()
            if args.check_full:
                reduced = ROOT.TFile.Open(compact[role], "READ")
                try:
                    n = check_tree(reduced.Get(TREES[role]), role, cut)
                    if n > counts[role]:
                        raise ValueError(f"{role} compact tree exceeds full tree")
                    result["compact_entries"][role] = n
                finally:
                    reduced.Close()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
