"""Cases, skims and training data shared by every method, the feature study, CWoLa and the skims.

A case is one selection problem, "<tree>/<case>" (ML_selection/settings.py, CASES); case(name) gathers its settings and paths.
- Skims (scripts/make_skims.py): per case, the flat trees after the pre-cut with every input a model may use, a flat branch or
  a derived input of DERIVED. The trainings, the scans and CWoLa read the skims; scoring (ml_apply.py) reads the flat
  files.
- load_training_data: the candidates of a feature-strategy training (signal MC against the DATA sidebands) with their class
  weights and fold, every DATA candidate of the skim (the sculpting check, the mass plots) and the spectator MC.
- class_weights: the weights of the two classes in every loss, of both strategies.
- write_cpp_settings: ml_settings.h, the C++ copy of settings.py that optimalCUT_X_punzi.C includes.
"""
import copy
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
import uproot

# settings.py is in ML_selection/; batch jobs get it next to this file.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import settings
import ml_fom


ML_SELECTION = "/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection"
# Batch jobs (ML_USE_XROOTD=1) read the /eos/ files through XRootD.
XROOTD = "root://eosuser.cern.ch/" if os.environ.get("ML_USE_XROOTD") == "1" else ""
MC_WEIGHT_BRANCH = settings.MC_WEIGHT_BRANCH
# Names in a ROOT cut: the functions below (TTreeFormula's, as NumPy for cut_mask), every other one a branch.
CUT_NAMES = re.compile(r"\b[A-Za-z_]\w*")
CUT_FUNCTIONS = {"abs": np.abs, "sqrt": np.sqrt, "cos": np.cos, "cosh": np.cosh, "sinh": np.sinh}
CASES = [f"{tree}/{year}" for tree, years in settings.CASES.items() for year in years]

# =============================================================================
# Derived inputs
# =============================================================================

# name -> (the flat branches it is computed from, the computation). Every Delta R is to the J/psi.
DERIVED = {
    "BtktkdR": (["Btktketa", "Btktkphi", "Bujeta", "Bujphi"],
                lambda a: np.hypot(a["Btktketa"] - a["Bujeta"], np.angle(np.exp(1j * (a["Btktkphi"] - a["Bujphi"]))))),
    # The pT imbalance of the muons, as the flat BtrkPtimb of the tracks.
    "BmuPtimb": (["BmuLeadPt", "BmuSubPt"], lambda a: (a["BmuLeadPt"] - a["BmuSubPt"]) / (a["BmuLeadPt"] + a["BmuSubPt"])),
}


def source_branches(names):
    """The flat branches the inputs names are read or computed from."""
    return list(dict.fromkeys(b for name in names for b in (DERIVED[name][0] if name in DERIVED else [name])))


def add_computed_features(arrays, names):
    """arrays (flat branches, NumPy) gets every derived (DERIVED) input of names."""
    for name in names:
        if name in DERIVED:
            arrays[name] = DERIVED[name][1](arrays).astype(np.float32)


def case(name):
    """Settings and paths of one case, "<tree>/<case>": settings.MASS of the tree and its settings.CASES entry (files, pre_cut,
    pt_bins and any other setting it sets for itself), with
      inputs                  per input key (settings.INPUTS, or the case's own): its flat tree, kind, label, flat file, skim and
                              skim_cut (the pre-cut; DATA also inside data_range)
      spectators              the input keys other than data and signal
      universe                every input of settings.FEATURE_SETS: the skims carry each (and its flat branches)
      training_sideband_cut   the training sidebands as a ROOT cut
      skim_dir                the skims"""
    tree, year = name.split("/")
    c = copy.deepcopy({**settings.MASS[tree], "inputs": settings.INPUTS[tree], **settings.CASES[tree][year]})
    c.update({"name": name, "tree": tree, "year": year, "label": f"{tree} {year}", "skim_dir": f"{ML_SELECTION}/skims/{tree}/{year}"})
    low, high = c["data_range"]
    c["inputs"] = {key: {"tree": flat_tree, "kind": kind, "label": label, "file": c["files"][key],
                         "skim": f"{c['skim_dir']}/skim_{tree}_{year}_{kind}.root",
                         "skim_cut": f"({c['pre_cut']}) && (Bmass >= {low:.5f}) && (Bmass <= {high:.5f})" if key == "data" else c["pre_cut"]}
                   for key, (flat_tree, kind, label) in c["inputs"].items()}
    c["spectators"] = [key for key in c["inputs"] if key not in ("data", "signal")]
    c["universe"] = list(dict.fromkeys(f for features in settings.FEATURE_SETS.values() for f in features))
    c["training_sideband_cut"] = " || ".join(f"((Bmass > {low:.5f}) && (Bmass < {high:.5f}))" for low, high in c["training_sidebands"])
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
            print(f"Read of {file_path} failed ({error!r}); retry {attempt} of {READ_ATTEMPTS - 1} in {wait} s",
                  file=sys.stderr, flush=True)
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
# Training data
# =============================================================================

def weight_stats(weights):
    weights = np.asarray(weights, dtype=np.float64)
    return {
        "entries": int(len(weights)),
        "weight_sum": float(np.sum(weights)),
        "effective_entries": float(np.sum(weights) ** 2 / np.sum(weights ** 2)),
        "weight_min": float(np.min(weights)),
        "weight_max": float(np.max(weights)),
    }


def class_weights(w_signal, w_background):
    """The weights of the two classes of a training: those given (the pThatreweight of the MC, 1 for DATA) scaled so that the
    signal class sums to settings.SIGNAL_WEIGHT times the background one, with mean 1 over all the candidates."""
    w_signal, w_background = (np.asarray(w, np.float64) for w in (w_signal, w_background))
    unit = (len(w_signal) + len(w_background)) / (settings.SIGNAL_WEIGHT + 1.0)
    return ((w_signal * settings.SIGNAL_WEIGHT * unit / w_signal.sum()).astype(np.float32), (w_background * unit / w_background.sum()).astype(np.float32))


def read_sample(c, key, features):
    """One sample of case c (an INPUTS key) from its skim: x (features, float32), bmass, bpt, fold (EvtNo % K_FOLDS), w
    (MC_WEIGHT_BRANCH; 1 for the DATA), window (in the signal window) and sideband (in the training sidebands)."""
    branches = list(features) + ["Bmass", "Bpt", "EvtNo"] + ([] if key == "data" else [MC_WEIGHT_BRANCH])
    arrays = read_branches(c["inputs"][key]["skim"], c["inputs"][key]["tree"], branches)[1]
    bmass = np.asarray(arrays["Bmass"], np.float64)
    return {"x": np.column_stack([np.asarray(arrays[f], np.float32) for f in features]), "bmass": bmass, "bpt": np.asarray(arrays["Bpt"], np.float64),
            "fold": (np.asarray(arrays["EvtNo"], np.uint64) % settings.K_FOLDS).astype(np.int64),
            "w": np.ones(len(bmass)) if key == "data" else np.asarray(arrays[MC_WEIGHT_BRANCH], np.float64),
            "window": np.abs(bmass - c["peak"]) < c["punzi_half_width"],
            "sideband": np.any([(bmass > low) & (bmass < high) for low, high in c["training_sidebands"]], axis=0)}


def load_training_data(c, features, max_signal, max_background, random_state, with_spectators=False):
    """The data of a feature-strategy training of case c from its skims.

    candidates: the signal MC and the DATA of the training sidebands, at most max_signal and max_background of them, with
    the class weights (class_weights): x, y, w, bmass, bpt, idx (the skim entry, which with y identifies a candidate) and fold.
    data: every DATA candidate of the skim (read_sample). with_spectators also returns "spectators": every spectator MC sample."""
    signal, data = read_sample(c, "signal", features), read_sample(c, "data", features)
    sideband = np.flatnonzero(data["sideband"])
    sig_idx, bkg_idx = (rows if len(rows) <= maximum else np.sort(np.random.default_rng(random_state).choice(rows, size=maximum, replace=False))
                        for rows, maximum in ((np.arange(len(signal["bmass"])), max_signal), (sideband, max_background)))
    candidates = {key: np.concatenate([signal[key][sig_idx], data[key][bkg_idx]]) for key in ("x", "bmass", "bpt", "fold")}
    candidates.update({"y": np.concatenate([np.ones(len(sig_idx), np.float32), np.zeros(len(bkg_idx), np.float32)]),
                       "w": np.concatenate(class_weights(signal["w"][sig_idx], data["w"][bkg_idx])),
                       "idx": np.concatenate([sig_idx, bkg_idx]).astype(np.int64)})
    with uproot.open(XROOTD + c["inputs"]["data"]["skim"]) as skim:
        pre_cut = str(skim["metadata/pre_cut"])
    result = {"candidates": candidates, "data": data, "window_background": ml_fom.window_background(data["bmass"], c), "pre_cut": pre_cut,
              "stats": {"signal_selected": weight_stats(signal["w"]), "signal_used": weight_stats(signal["w"][sig_idx]),
                        "background_selected_sidebands": int(len(sideband)), "background_used": int(len(bkg_idx)), "data_entries": int(len(data["bmass"]))}}
    if with_spectators:
        result["spectators"] = {key: read_sample(c, key, features) for key in c["spectators"]}
    return result


# =============================================================================
# C++ copy of the settings
# =============================================================================

def write_cpp_settings():
    """methods/ML_common/ml_settings.h, the settings optimalCUT_X_punzi.C reads, written from settings.py: every case. The
    file is written only when its content changes."""
    cases = []
    for name in CASES:
        c = case(name)
        inputs = ",\n".join(f'       {{"{key}", {{"{part["tree"]}", "{part["label"]}"}}}}' for key, part in c["inputs"].items())
        cases.append(
            f'   {{"{name}",\n'
            f'    {{"{c["tree"]}", "{c["year"]}",\n'
            f'     {{\n{inputs}\n     }},\n'
            f'     {c["peak"]!r}, {c["punzi_half_width"]!r}, {c["punzi_sideband_start"]!r}, {c["punzi_sideband_width"]!r},\n'
            f'     {{{", ".join(str(s) for s in c["punzi_sides"])}}},\n'
            f'     {{{", ".join(repr(float(b)) for b in c["pt_bins"])}}}}}}}')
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

// One case, "<tree>/<case>": its inputs (data, signal and spectators), Punzi window and sidebands around the peak (GeV),
// the sides of these (-1 below the peak, +1 above) and the pT bins of optimalCUT_X_punzi.C.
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
        path.write_text(text)
