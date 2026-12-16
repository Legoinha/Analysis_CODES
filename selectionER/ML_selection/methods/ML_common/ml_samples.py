"""The cases of ML_selection/settings.py and the reading of their flat files, shared by experts/ and
merged_flat/ntmix/merge_ntmix.py.

A case is one candidate tree in one data set, "<tree>/<year>" (settings.CASES).
- case(name): its settings (mass regions, pre-cut, pT bins) and its inputs.
- read_branches: branches of one tree of a /eos/ file, through XRootD in batch jobs (ML_USE_XROOTD=1), with retries.
- cut_mask: a ROOT cut evaluated with NumPy.
- DERIVED, source_branches, add_computed_features: the inputs computed from flat branches.
- write_cpp_settings: ml_settings.h, the C++ copy of the cases and Punzi settings that optimalCUT_X_punzi.C includes.
"""
import os
import re
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import uproot

# settings.py is in ML_selection/.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import settings


# Batch jobs (ML_USE_XROOTD=1) read the /eos/ files through XRootD.
XROOTD = "root://eosuser.cern.ch/" if os.environ.get("ML_USE_XROOTD") == "1" else ""
# Names in a ROOT cut: the functions below (TTreeFormula's, as NumPy for cut_mask), every other one a branch.
CUT_NAMES = re.compile(r"\b[A-Za-z_]\w*")
CUT_FUNCTIONS = {"abs": np.abs, "sqrt": np.sqrt, "cos": np.cos, "cosh": np.cosh, "sinh": np.sinh}

# =============================================================================
# Derived inputs
# =============================================================================

# name -> (the flat branches it is computed from, the computation)
DERIVED = {
    # The larger |dxy| of the two tracks to the primary vertex (cm).
    "BtrkMaxDxy": (["Btrk1Dxy1", "Btrk2Dxy1"], lambda a: np.maximum(np.abs(a["Btrk1Dxy1"]), np.abs(a["Btrk2Dxy1"]))),
}


def source_branches(names):
    """The flat branches the features names are read or computed from."""
    return list(dict.fromkeys(b for name in names for b in (DERIVED[name][0] if name in DERIVED else [name])))


def add_computed_features(arrays, names):
    """arrays (flat branches, NumPy) gets every derived (DERIVED) feature of names."""
    for name in names:
        if name in DERIVED:
            arrays[name] = DERIVED[name][1](arrays).astype(np.float32)


# =============================================================================
# Cases
# =============================================================================

def case(name):
    """Settings of one case, "<tree>/<year>": settings.MASS of the tree and its settings.CASES entry (files, pre_cut,
    pt_bins and any per-tree setting it sets for itself), with name, tree, year and
      inputs   per input key (settings.INPUTS, or the case's own): its flat tree, kind, label and flat file"""
    tree, year = name.split("/")
    c = {**settings.MASS[tree], "inputs": settings.INPUTS[tree], **settings.CASES[tree][year]}
    c.update({"name": name, "tree": tree, "year": year})
    c["inputs"] = {key: {"tree": flat_tree, "kind": kind, "label": label, "file": c["files"][key]}
                   for key, (flat_tree, kind, label) in c["inputs"].items()}
    return c


# =============================================================================
# Reading
# =============================================================================

# XRootD reads can stall when many batch jobs read the same EOS file at once.
# uproot gives up after 30 s by default, so allow a longer wait and retry.
XROOTD_TIMEOUT_S = 600
READ_ATTEMPTS = 4


def read_branches(file_path, tree_name, branch_names):
    """(entries, {branch: array}) of one tree of a /eos/ file."""
    for attempt in range(1, READ_ATTEMPTS + 1):
        try:
            root_file = uproot.open(XROOTD + str(file_path), timeout=XROOTD_TIMEOUT_S)
            tree = root_file[tree_name]
            result = int(tree.num_entries), tree.arrays(list(dict.fromkeys(branch_names)), library="np")
        except (OSError, TimeoutError) as error:
            if attempt == READ_ATTEMPTS:
                raise
            wait = 60 * attempt
            print(f"Read of {file_path} failed ({error!r}); retry {attempt} of {READ_ATTEMPTS - 1} in {wait} s", file=sys.stderr, flush=True)
            time.sleep(wait)
            continue
        # All data is in memory now. A failed close on an overloaded EOS server
        # must not throw it away.
        try:
            root_file.close()
        except (OSError, TimeoutError) as error:
            print(f"Ignoring failed close of {file_path}: {error!r}", file=sys.stderr, flush=True)
        return result


def cut_mask(arrays, cut):
    """The entries passing a ROOT cut (&&, ||, CUT_FUNCTIONS), evaluated with NumPy in double precision like ROOT's
    TTreeFormula: with float32 branches NumPy would compare in float32 and treat entries at a
    float32-rounded cut value differently."""
    namespace = {name: np.asarray(arrays[name], dtype=np.float64) for name in CUT_NAMES.findall(cut) if name not in CUT_FUNCTIONS}
    namespace.update(CUT_FUNCTIONS)
    return np.asarray(eval(cut.replace("&&", "&").replace("||", "|"), {"__builtins__": {}}, namespace), dtype=bool)


# =============================================================================
# C++ copy of the settings
# =============================================================================

def write_cpp_settings():
    """methods/ML_common/ml_settings.h, the settings optimalCUT_X_punzi.C reads, written from settings.py: every case.
    The file is written only when its content changes."""
    cases = []
    for tree, years in settings.CASES.items():
        for year in years:
            c = case(f"{tree}/{year}")
            inputs = ",\n".join(f'       {{"{key}", {{"{part["tree"]}", "{part["label"]}"}}}}' for key, part in c["inputs"].items())
            pt_bins = ", ".join(repr(float(b)) for b in c["pt_bins"])
            sides = ", ".join(str(s) for s in c["punzi_sides"])
            cases.append(
                f'   {{"{c["name"]}",\n'
                f'    {{"{c["tree"]}", "{c["year"]}",\n'
                f'     {{\n{inputs}\n     }},\n'
                f'     {c["peak"]!r}, {c["punzi_half_width"]!r}, {c["punzi_sideband_start"]!r}, {c["punzi_sideband_width"]!r},\n'
                f'     {{{sides}}},\n'
                f'     {{{pt_bins}}}}}}}')
    text = f"""// Written from ML_selection/settings.py by ml_samples.write_cpp_settings(): edit settings.py, not this file.
// The settings of optimalCUT_X_punzi.C.
#ifndef ML_SETTINGS_H
#define ML_SETTINGS_H

#include <map>
#include <vector>

#include "TString.h"

namespace MLSettings {{

struct Input {{
   TString tree;    // in the flat file
   TString label;
}};

// One case, "<tree>/<year>": its inputs (data, signal and spectators), Punzi window and sidebands around the peak
// (GeV), the sides of these (-1 below the peak, +1 above) and the pT bins of optimalCUT_X_punzi.C.
struct Case {{
   TString tree;
   TString year;
   std::map<TString, Input> inputs;
   double peak;
   double punziHalfWidth;
   double punziSidebandStart;
   double punziSidebandWidth;
   std::vector<int> punziSides;
   std::vector<double> ptBins;
}};

static const std::map<TString, Case> CASES = {{
{(","+chr(10)).join(cases)}
}};

static const TString MC_WEIGHT_BRANCH = "{settings.MC_WEIGHT_BRANCH}";
static const double PUNZI_A = {settings.PUNZI_A!r};
static const double PUNZI_B = {settings.PUNZI_B!r};
static const double PUNZI_MIN_BACKGROUND = {settings.PUNZI_MIN_BACKGROUND!r};

}} // namespace MLSettings

#endif
"""
    path = Path(__file__).resolve().parent / "ml_settings.h"
    if not path.exists() or path.read_text() != text:
        # A new file renamed into place: score jobs running at once may read it while one of them writes it.
        new = Path(tempfile.mkstemp(dir=path.parent)[1])
        new.write_text(text)
        os.replace(new, path)
