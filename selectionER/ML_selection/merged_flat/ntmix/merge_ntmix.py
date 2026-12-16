#!/usr/bin/env python3
"""Merged ntmix flat files of the merged samples of settings.X_MERGES (PbPb1826: Run 2 + Run 3; PbPb2326: Run 3; ppRef;
see their comments in settings.py): per input role, the candidate tree of every year after the cut of the sample (DATA
inside the data_range of ntmix) and the extra cuts of the year (all rows, DATA rows); the branches every year has, with
DATAyear or MCsample (the index of the MC sample in mc_lumi). The MC by luminosity at generator level: each MC sample's
pThatreweight scaled so that its generated candidates in gen_fiducial (ntGen) sum to L_sample / sum L of the MC samples:
the reconstructed shares are then L_year x efficiency_year, whatever the cross section each sample carries (this fixes
the share of each sample, not the shape of its generated pT spectrum).
Run with LCG_109: python3 merge_ntmix.py PbPb2326 > merge_PbPb2326.log"""
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import uproot

ML = "/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection"
sys.path[:0] = [ML, f"{ML}/methods/ML_common"]
import settings
import ml_samples

spec = settings.X_MERGES[sys.argv[1]]
low, high = settings.MASS["ntmix"]["data_range"]
data_years, mc_lumi = list(spec["years"]), spec["mc_lumi"]
total = sum(mc_lumi.values())

for key, (tree, kind, label) in settings.INPUTS["ntmix"].items():
    sources = data_years if key == "data" else list(mc_lumi)
    files = {year: spec["years"][year][key] for year in sources}
    branches = sorted(set.intersection(*(set(uproot.open(path)[tree].keys()) for path in files.values())))
    merged = {name: [] for name in branches}
    merged["DATAyear" if key == "data" else "MCsample"] = []
    print(f"=== {key} ({tree}): {len(branches)} common branches", flush=True)
    for code, year in enumerate(sources):
        cut_all, cut_data = spec["extra"][year]
        cut = spec["cut"] + (f" && {cut_all}" if cut_all else "")
        if key == "data":
            cut += f" && (Bmass >= {low:.5f}) && (Bmass <= {high:.5f})" + (f" && {cut_data}" if cut_data else "")
        needed = sorted(set(branches) | {n for n in ml_samples.CUT_NAMES.findall(cut) if n not in ml_samples.CUT_FUNCTIONS})
        kept, weight = 0, 0.0
        if key != "data":
            gen = uproot.open(files[year])["ntGen"].arrays(["Gpt", "Gy", "pThatreweight"], library="np")
            scale = (mc_lumi[year] / total) / float(gen["pThatreweight"][ml_samples.cut_mask(gen, spec["gen_fiducial"])].sum())
        for chunk in uproot.open(files[year])[tree].iterate(needed, step_size="300 MB", library="np"):
            mask = ml_samples.cut_mask(chunk, cut)
            if key != "data":
                chunk["pThatreweight"] = chunk["pThatreweight"] * scale
                weight += float(chunk["pThatreweight"][mask].sum())
            for name in branches:
                merged[name].append(chunk[name][mask])
            kept += int(mask.sum())
        merged["DATAyear" if key == "data" else "MCsample"].append(np.full(kept, int("20" + year[-2:]) if key == "data" else code, np.int32))
        print(f"  {year}: {kept} candidates" + ("" if key == "data" else f", weight sum {weight:.4g}"), flush=True)
    out = {name: np.concatenate(parts) for name, parts in merged.items()}
    path = Path(spec["files"][key])
    path.parent.mkdir(parents=True, exist_ok=True)
    # Written on local disk, then copied: uproot writing straight to the EOS fuse mount left corrupt baskets.
    with tempfile.TemporaryDirectory() as work:
        with uproot.recreate(f"{work}/{path.name}") as f:
            f[tree] = out
        shutil.copy(f"{work}/{path.name}", f"{path}.new")
        os.replace(f"{path}.new", path)
    print(f"  -> {path}: {len(out['Bmass'])} candidates, {path.stat().st_size / 1e6:.0f} MB", flush=True)
