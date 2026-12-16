"""Cases, skims and the training data shared by ML_pytorch, ML_xgboost, the feature study and the skims.

A case is one candidate tree in one data set, "<tree>/<year>" (ML_selection/settings.py, CASES).
case(name) gathers everything about it: its settings, the test variant applied, and its paths.
- VARIANT (environment ML_VARIANT): a test variant of the cases of one tree, with its own skims and
  studies (skims/<tree>/<year>_<variant>/, feature_study/<tree>/<year>_<variant>/); everything else as
  standard (VARIANT_TREES):
    2018MCall  ntmix: PbPb23 and PbPb24 DATA with the PbPb18 MC (PbPb18 itself is the standard)
    dR035      ntmix: both pions within dR < 0.35 of the J/psi, in every pre-cut
    XJpsi      ntmix: pool + Bujeta, Bujpt, By, Bpt, with |By| < 2.4
    small      ntmix: pool BtrkLeadPt, BtrkSubPt, BtrkMaxdR
- Skims: ML_selection/scripts/make_skims.py writes, per case, the flat trees after the pre-cut, with every
  feature a model may use: a flat branch, <branch>_log (log10 of the flat branch) or a derived input of
  DERIVED, computed from flat branches (add_computed_features, also when scoring). All trainings and scans
  read the skims; scoring (the *_apply scripts) reads the full flat files.
- load_training_data: signal MC and DATA sidebands from the skims, subsampled and balanced, each candidate
  with its fold (EvtNo % settings.K_FOLDS, ml_fom.fold_splits), every DATA candidate of the skim (the NN
  mass penalty and the sculpting check) and the spectator MC samples (for their efficiencies).
- decorrelation_map, decorrelate, input_matrix: the mass decorrelation of the inputs (the cases with a decorrelation,
  CWoLa), every input replaced by its background quantile at the mass of the candidate.
- write_cpp_settings: the C++ copy of settings.py for optimalCUT_X_punzi.C.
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


ML_SELECTION = "/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection_V0"
VARIANT = os.environ.get("ML_VARIANT", "")
# Batch jobs (ML_USE_XROOTD=1) read the /eos/ files through XRootD.
XROOTD = "root://eosuser.cern.ch/" if os.environ.get("ML_USE_XROOTD") == "1" else ""
LOG_SUFFIX = "_log"
MC_WEIGHT_BRANCH = settings.MC_WEIGHT_BRANCH
# Names in a ROOT cut: the functions below (TTreeFormula's, as NumPy for cut_mask), every other one a branch.
CUT_NAMES = re.compile(r"\b[A-Za-z_]\w*")
CUT_FUNCTIONS = {"abs": np.abs, "sqrt": np.sqrt, "cos": np.cos, "cosh": np.cosh, "sinh": np.sinh}
# The tree of every test variant; with a variant, CASES holds only the cases it applies to.
VARIANT_TREES = {"2018MCall": "ntmix", "dR035": "ntmix", "XJpsi": "ntmix", "small": "ntmix"}
VARIANT_CASES = {variant: [f"{tree}/{year}" for tree, years in settings.CASES.items() for year in years
                           if tree == VARIANT_TREES.get(variant, tree) and not (variant == "2018MCall" and year == "PbPb18")]
                 for variant in [""] + list(VARIANT_TREES)}
CASES = VARIANT_CASES[VARIANT]

# =============================================================================
# Derived inputs
# =============================================================================

MUON_MASS = 0.1056584
PION_MASS = 0.1395704
# pT, eta, phi of mu1, mu2, pi1, pi2
DAUGHTERS = [f"Bmu{i}{v}" for i in (1, 2) for v in ("pt", "eta", "phi")] + [f"Btrk{i}{v}" for i in (1, 2) for v in ("Pt", "Eta", "Phi")]


def to_rest_frame(p, frame):
    """Four-momenta p, (px, py, pz, E) of shape (4, n), seen in the rest frame of the four-momenta frame."""
    beta = frame[:3] / frame[3]
    beta2 = np.sum(beta ** 2, axis=0)
    gamma = 1.0 / np.sqrt(1.0 - beta2)
    beta_p = np.sum(beta * p[:3], axis=0)
    return np.vstack([p[:3] + ((gamma - 1.0) * beta_p / beta2 - gamma * p[3]) * beta, gamma * (p[3] - beta_p)])


def helicity_cosine(a, first):
    """|cos| of the helicity angle of the pair (first, first + 1) of mu1, mu2, pi1, pi2 (0: the J/psi, 2: the pipi):
    the angle between the first particle in the rest frame of the pair and the pair in the rest frame of the
    candidate. |cos|: the flat trees hold no charges, and the index alone orders mu1, pi1."""
    p = []
    for i, mass in enumerate((MUON_MASS, MUON_MASS, PION_MASS, PION_MASS)):
        pt, eta, phi = (np.asarray(a[name], np.float64) for name in DAUGHTERS[3 * i:3 * i + 3])
        momentum = pt * np.stack([np.cos(phi), np.sin(phi), np.sinh(eta)])
        p.append(np.vstack([momentum, np.sqrt(np.sum(momentum ** 2, axis=0) + mass ** 2)]))
    candidate = p[0] + p[1] + p[2] + p[3]
    pair = to_rest_frame(p[first] + p[first + 1], candidate)
    daughter = to_rest_frame(to_rest_frame(p[first], candidate), pair)
    return np.abs(np.sum(daughter[:3] * pair[:3], axis=0) / np.sqrt(np.sum(daughter[:3] ** 2, axis=0) * np.sum(pair[:3] ** 2, axis=0)))


def muon_delta_r(a):
    """Delta R of muon 1 and of muon 2 to the J/psi (those of BmuMaxdR and BmuMindR in the flattening)."""
    return [np.hypot(a[f"Bmu{i}eta"] - a["Bujeta"], np.angle(np.exp(1j * (a[f"Bmu{i}phi"] - a["Bujphi"])))) for i in (1, 2)]


MUONS = ["Bmu1pt", "Bmu2pt", "Bmu1eta", "Bmu1phi", "Bmu2eta", "Bmu2phi", "Bujeta", "Bujphi"]
TRACKS = ["Btrk1Pt", "Btrk2Pt", "Btrk1dR", "Btrk2dR"]

# name -> (the flat branches it is computed from, the computation). Delta R x Bpt / m_X: the opening angle of a
# decay scales as m / pT, so these are the same at every pT for the signal (Delta R of a track, or of the pipi
# system, to the J/psi; the psi(2S)-driven cases use the same m_X, a constant factor that no classifier sees).
# Leading and subleading: in pT (of the tracks, of the muons); every Delta R is to the J/psi.
DERIVED = {
    "BtrkMaxdRScaled": (["BtrkMaxdR", "Bpt"], lambda a: a["BtrkMaxdR"] * a["Bpt"] / settings.X3872_MASS),
    "BtrkMindRScaled": (["BtrkMindR", "Bpt"], lambda a: a["BtrkMindR"] * a["Bpt"] / settings.X3872_MASS),
    "BtktkdRScaled": (["Btktketa", "Btktkphi", "Bujeta", "Bujphi", "Bpt"],
                      lambda a: np.hypot(a["Btktketa"] - a["Bujeta"], np.angle(np.exp(1j * (a["Btktkphi"] - a["Bujphi"]))))
                      * a["Bpt"] / settings.X3872_MASS),
    "BtktkPtFrac": (["Btktkpt", "Bpt"], lambda a: a["Btktkpt"] / a["Bpt"]),
    "BtktkdR": (["Btktketa", "Btktkphi", "Bujeta", "Bujphi"],
                lambda a: np.hypot(a["Btktketa"] - a["Bujeta"], np.angle(np.exp(1j * (a["Btktkphi"] - a["Bujphi"]))))),
    "BujPtFrac": (["Bujpt", "Bpt"], lambda a: a["Bujpt"] / a["Bpt"]),
    "BtktkUjPtRatio": (["Btktkpt", "Bujpt"], lambda a: a["Btktkpt"] / a["Bujpt"]),
    "BtrkLeaddR": (TRACKS, lambda a: np.where(a["Btrk1Pt"] >= a["Btrk2Pt"], a["Btrk1dR"], a["Btrk2dR"])),
    "BtrkLeadSubdRRatio": (TRACKS, lambda a: np.where(a["Btrk1Pt"] >= a["Btrk2Pt"], a["Btrk1dR"] / a["Btrk2dR"], a["Btrk2dR"] / a["Btrk1dR"])),
    "BmuLeaddR": (MUONS, lambda a: np.where(a["Bmu1pt"] >= a["Bmu2pt"], *muon_delta_r(a))),
    "Bmu2dR": (MUONS, lambda a: muon_delta_r(a)[1]),
    "BmuLeadSubdRRatio": (MUONS, lambda a: (lambda d: np.where(a["Bmu1pt"] >= a["Bmu2pt"], d[0] / d[1], d[1] / d[0]))(muon_delta_r(a))),
    "BtrkMuLeadPtRatio": (["BtrkLeadPt", "BmuLeadPt"], lambda a: a["BtrkLeadPt"] / a["BmuLeadPt"]),
    # The muon pT imbalance, as the flat BtrkPtimb of the tracks (2026-12-07, user's set1plus and set1extra).
    "BmuPtimb": (["BmuLeadPt", "BmuSubPt"], lambda a: (a["BmuLeadPt"] - a["BmuSubPt"]) / (a["BmuLeadPt"] + a["BmuSubPt"])),
    # The larger and smaller |dxy| of the two tracks to the primary vertex (cm; 2026-12-02, user's sets).
    "BtrkMaxDxy": (["Btrk1Dxy1", "Btrk2Dxy1"], lambda a: np.maximum(np.abs(a["Btrk1Dxy1"]), np.abs(a["Btrk2Dxy1"]))),
    "BtrkMinDxy": (["Btrk1Dxy1", "Btrk2Dxy1"], lambda a: np.minimum(np.abs(a["Btrk1Dxy1"]), np.abs(a["Btrk2Dxy1"]))),
    "BujCosHel": (DAUGHTERS, lambda a: helicity_cosine(a, 0)),
    "BtktkCosHel": (DAUGHTERS, lambda a: helicity_cosine(a, 2)),
}


def source_branches(names):
    """The flat branches the features names are read or computed from."""
    return list(dict.fromkeys(b for name in names for b in (DERIVED[name][0] if name in DERIVED else [name.removesuffix(LOG_SUFFIX)])))


def add_computed_features(arrays, names):
    """arrays (flat branches, NumPy) gets every derived (DERIVED) and <branch>_log (log10) feature of names."""
    for name in names:
        if name in DERIVED:
            arrays[name] = DERIVED[name][1](arrays).astype(np.float32)
        elif name.endswith(LOG_SUFFIX):
            arrays[name] = np.log10(arrays[name.removesuffix(LOG_SUFFIX)]).astype(np.float32)


def case(name, variant=VARIANT, pt_range=None):
    """Settings and paths of one case, "<tree>/<year>", in a test variant (default ML_VARIANT):
    settings.MASS and settings.CASES entries, the per-tree features, pool, fixed input sets, DATA thinning,
    XGBoost depth cap and min_child_weight range, Punzi threshold step and overtraining AUC-gap sigma, and
      pt_range, pt_label      a pT-bin model: [low, high) in Bpt, the only candidates its training, metrics
                              and Punzi working point use, and its tag pt<low>to<high> (folders, score branch);
                              None and "" for the inclusive model
      inputs                  per input key (settings.INPUTS, or the case's own): its flat tree, kind, label, flat file, skim and
                              skim_cut (the pre-cut; DATA also inside data_range, the only DATA the selection
                              uses; make_skims.py then thins it, settings.DATA_THINNING)
      spectators              the input keys other than data and signal
      universe                every feature a model may use (production, pool and sets): the skims carry each
                              (and the flat branches of the derived and _log ones)
      decorrelation           the mass decorrelation of the inputs (decorrelation_map), None without
      fixed_training          no hyperparameter scan: every training with settings.FIXED_XGB / FIXED_NN
      training_sideband_cut   the training sidebands as a ROOT cut
      skim_dir                the skims"""
    tree, year = name.split("/")
    # A CASES entry may set any of the per-tree settings for itself.
    c = copy.deepcopy({**settings.MASS[tree], "inputs": settings.INPUTS[tree],
                       "features": settings.FEATURES[tree], "pool": settings.POOL[tree],
                       "data_thinning": settings.DATA_THINNING[tree],
                       "xgb_max_depth": settings.XGB_MAX_DEPTH[tree], "xgb_min_child_weight": settings.XGB_MIN_CHILD_WEIGHT[tree],
                       "threshold_step": settings.THRESHOLD_STEP[tree], "auc_gap_sigma": settings.AUC_GAP_SIGMA[tree],
                       "sets": settings.FEATURE_SETS[tree], "decorrelation": None, "fixed_training": False,
                       **settings.CASES[tree][year]})
    c.update({"name": name, "tree": tree, "year": year, "label": f"{tree} {year}", "pt_range": None, "pt_label": ""})
    if pt_range:
        low, high = pt_range
        c.update({"pt_range": [float(low), float(high)], "pt_label": f"pt{low:g}to{high:g}".replace(".", "p"),
                  "label": f"{tree} {year}, {low:g} < pT < {high:g}"})
    if variant == "2018MCall":
        c["files"].update({key: path for key, path in settings.CASES["ntmix"]["PbPb18"]["files"].items() if key != "data"})
    elif variant == "dR035":
        c["pre_cut"] += " && (Btrk1dR < 0.35) && (Btrk2dR < 0.35)"
    elif variant == "XJpsi":
        c["pool"] += ["Bujeta", "Bujpt", "By", "Bpt"]
        c["pre_cut"] = c["pre_cut"].replace("abs(By) < 1.6", "abs(By) < 2.4")
    elif variant == "small":
        c["pool"] = ["BtrkLeadPt", "BtrkSubPt", "BtrkMaxdR"]
    c["skim_dir"] = f"{ML_SELECTION}/skims/{tree}/{year}" + (f"_{variant}" if variant else "")
    low, high = c["data_range"]
    c["inputs"] = {key: {"tree": flat_tree, "kind": kind, "label": label, "file": c["files"][key],
                         "skim": f"{c['skim_dir']}/skim_{tree}_{year}_{kind}.root",
                         "skim_cut": f"({c['pre_cut']}) && (Bmass >= {low:.5f}) && (Bmass <= {high:.5f})" if key == "data" else c["pre_cut"]}
                   for key, (flat_tree, kind, label) in c["inputs"].items()}
    c["spectators"] = [key for key in c["inputs"] if key not in ("data", "signal")]
    c["universe"] = list(dict.fromkeys(c["pool"] + c["features"] + [f for features in c["sets"].values() for f in features]))
    c["training_sideband_cut"] = " || ".join(f"((Bmass > {low:.5f}) && (Bmass < {high:.5f}))"
                                             for low, high in c["training_sidebands"])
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
# Mass decorrelation of the inputs
# =============================================================================

def decorrelation_map(arrays, features, dc):
    """The background quantiles of every input of features versus the mass, from arrays (DATA: the features and Bmass):
    at dc["levels"] in dc["bin"] mass bins of dc["range"] away from every mass of dc["excluded"] (+-dc["gap"]: no
    signal enters the map), a polynomial in the mass per level (dc["degree"]). Returns {"levels", "mass" (a 1 MeV grid
    over dc["grid"]), "range", feature: its polynomial coefficients (degree + 1 x levels)}, what decorrelate reads
    (saved with the models, settings.DECORRELATION_FILE)."""
    bmass = np.asarray(arrays["Bmass"], np.float64)
    low, high = dc["range"]
    edges = np.arange(low, high + 1e-9, dc["bin"])
    bins = [(lo, hi) for lo, hi in zip(edges[:-1], edges[1:]) if all(hi <= m - dc["gap"] or lo >= m + dc["gap"] for m in dc["excluded"])]
    centre = 0.5 * (low + high)
    result = {"levels": np.asarray(dc["levels"], np.float64), "mass": np.arange(dc["grid"][0], dc["grid"][1] + 1e-9, 0.001),
              "range": np.asarray(dc["range"], np.float64)}
    for f in features:
        values = np.asarray(arrays[f], np.float64)
        quantiles = np.array([np.quantile(values[(bmass >= lo) & (bmass < hi)], dc["levels"]) for lo, hi in bins])
        result[f] = np.polynomial.polynomial.polyfit([0.5 * (lo + hi) - centre for lo, hi in bins], quantiles, dc["degree"])
    return result


def decorrelate(dc_map, feature, values, bmass):
    """The level of every value of feature among the quantile curves of dc_map (decorrelation_map: the polynomials on
    its mass grid, outside its range those of the edges, kept increasing with the level) at the grid point of its mass
    (outside the grid the edge one), clamped to the outer levels: the background quantile, uniform for the background
    at every mass."""
    low, high = dc_map["range"]
    curves = np.polynomial.polynomial.polyval(np.clip(dc_map["mass"], low, high) - 0.5 * (low + high), dc_map[feature])
    curves = np.maximum.accumulate(curves.T, axis=1)
    slot = np.clip(np.rint((bmass - dc_map["mass"][0]) / 0.001).astype(np.int64), 0, len(curves) - 1)
    order = np.argsort(slot, kind="stable")
    bounds = np.searchsorted(slot[order], np.arange(len(curves) + 1))
    result = np.empty(len(values), np.float32)
    for i in range(len(curves)):
        entries = order[bounds[i]:bounds[i + 1]]
        result[entries] = np.interp(values[entries], curves[i], dc_map["levels"])
    return result


def input_matrix(arrays, features, dc_map=None):
    """The inputs features of arrays (flat branches with the computed features, add_computed_features), float32, one
    column each; with dc_map (decorrelation_map) every one replaced by its background quantile at the Bmass of the
    candidate."""
    if dc_map is None:
        return np.column_stack([np.asarray(arrays[f], np.float32) for f in features])
    bmass = np.asarray(arrays["Bmass"], np.float64)
    return np.column_stack([decorrelate(dc_map, f, np.asarray(arrays[f], np.float64), bmass) for f in features])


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


def load_training_data(c, features, max_signal, max_background, random_state, with_extras=False):
    """Training data of one case (case()) from its skims.

    candidates: the signal MC, weighted with pThatreweight, and the DATA of the training sidebands, unit
    weights, subsampled to max_signal / max_background and balanced to equal class sums; a dict of x, y, w,
    bmass, bpt, idx (the skim entry, which with y identifies a candidate) and fold (EvtNo % K_FOLDS; the
    splits of every model, ml_fom.fold_splits). data: every DATA candidate of the skim (data_range), a dict of
    x, bmass, bpt, fold and weight (ml_fom.data_weights: the thinned ones count DATA_THINNING times), for the NN
    mass penalty of the training folds and the sculpting check of the test fold. A pT-bin case (c["pt_range"])
    keeps only the candidates of its bin, of every sample: idx then counts the skim entries of the bin, and the
    pre-cut returned holds the bin.

    With c["decorrelation"], every input of every sample is its background quantile at the mass of the candidate
    (input_matrix), with the map fitted on the DATA of the skim (of the pT bin), returned as "decorrelation" (None
    without).

    with_extras also returns "spectators": x, w, bpt and fold of every spectator MC sample of the case.
    """
    features = list(features)
    signal = read_branches(c["inputs"]["signal"]["skim"], c["inputs"]["signal"]["tree"], features + ["Bmass", "Bpt", "EvtNo", MC_WEIGHT_BRANCH])[1]
    data = read_branches(c["inputs"]["data"]["skim"], c["inputs"]["data"]["tree"], features + ["Bmass", "Bpt", "EvtNo"])[1]
    if c["pt_range"]:
        low, high = c["pt_range"]
        masks = [(arrays["Bpt"] >= low) & (arrays["Bpt"] < high) for arrays in (signal, data)]
        signal, data = ({k: v[mask] for k, v in arrays.items()} for arrays, mask in zip((signal, data), masks))
    bmass = np.asarray(data["Bmass"], dtype=np.float64)
    sideband = np.any([(bmass > low) & (bmass < high) for low, high in c["training_sidebands"]], axis=0)
    dc_map = decorrelation_map(data, features, c["decorrelation"]) if c["decorrelation"] else None
    data_x = input_matrix(data, features, dc_map)
    data_fold = (np.asarray(data["EvtNo"], np.uint64) % settings.K_FOLDS).astype(np.int64)

    n_signal, n_sideband = len(signal["Bmass"]), int(sideband.sum())
    sig_idx = (np.arange(n_signal) if n_signal <= max_signal else
               np.sort(np.random.default_rng(random_state).choice(n_signal, size=max_signal, replace=False)))
    bkg_idx = np.flatnonzero(sideband)[np.arange(n_sideband) if n_sideband <= max_background else
                                       np.sort(np.random.default_rng(random_state).choice(n_sideband, size=max_background, replace=False))]
    # Both classes sum to half the candidates.
    target_class_sum = 0.5 * (len(sig_idx) + len(bkg_idx))
    w_sig = np.asarray(signal[MC_WEIGHT_BRANCH][sig_idx], dtype=np.float64)
    w_sig = (w_sig * (target_class_sum / np.sum(w_sig))).astype(np.float32)
    w_bkg = np.full(len(bkg_idx), target_class_sum / len(bkg_idx), dtype=np.float32)
    candidates = {
        "x": np.vstack([input_matrix(signal, features, dc_map)[sig_idx], data_x[bkg_idx]]),
        "y": np.concatenate([np.ones(len(sig_idx), np.float32), np.zeros(len(bkg_idx), np.float32)]),
        "w": np.concatenate([w_sig, w_bkg]),
        "bmass": np.concatenate([signal["Bmass"][sig_idx], bmass[bkg_idx]]).astype(np.float64),
        "bpt": np.concatenate([signal["Bpt"][sig_idx], data["Bpt"][bkg_idx]]).astype(np.float64),
        "idx": np.concatenate([sig_idx, bkg_idx]).astype(np.int64),
        "fold": np.concatenate([(np.asarray(signal["EvtNo"], np.uint64)[sig_idx] % settings.K_FOLDS).astype(np.int64),
                                data_fold[bkg_idx]]),
    }
    with uproot.open(XROOTD + c["inputs"]["data"]["skim"]) as skim:
        pre_cut = str(skim["metadata/pre_cut"])
    if c["pt_range"]:
        pre_cut += f" && (Bpt >= {low:g}) && (Bpt < {high:g})"

    result = {
        "candidates": candidates,
        "data": {"x": data_x, "bmass": bmass, "bpt": np.asarray(data["Bpt"], np.float64), "fold": data_fold,
                 "weight": ml_fom.data_weights(bmass, c).astype(np.float32)},
        "window_background": ml_fom.window_background(bmass, c),
        "pre_cut": pre_cut,
        "decorrelation": dc_map,
        "stats": {
            "signal_selected": weight_stats(signal[MC_WEIGHT_BRANCH]),
            "signal_used": weight_stats(signal[MC_WEIGHT_BRANCH][sig_idx]),
            "background_selected_sidebands": n_sideband,
            "background_used": int(len(bkg_idx)),
            "data_entries": int(len(bmass)),
        },
    }
    if with_extras:
        result["spectators"] = {}
        for key in c["spectators"]:
            spectator = read_branches(c["inputs"][key]["skim"], c["inputs"][key]["tree"], features + ["Bmass", "Bpt", "EvtNo", MC_WEIGHT_BRANCH])[1]
            if c["pt_range"]:
                mask = (spectator["Bpt"] >= low) & (spectator["Bpt"] < high)
                spectator = {k: v[mask] for k, v in spectator.items()}
            result["spectators"][key] = {"x": input_matrix(spectator, features, dc_map),
                                         "w": np.asarray(spectator[MC_WEIGHT_BRANCH], np.float64),
                                         "bpt": np.asarray(spectator["Bpt"], np.float64),
                                         "fold": (np.asarray(spectator["EvtNo"], np.uint64) % settings.K_FOLDS).astype(np.int64)}
    return result


# =============================================================================
# C++ copy of the settings
# =============================================================================

def write_cpp_settings():
    """methods/ML_common/ml_settings.h, the settings optimalCUT_X_punzi.C reads, written from settings.py: every
    case, and every case of every test variant under "<tree>/<year>:<variant>". The file is written only when its
    content changes."""
    cases = []
    for variant, names in VARIANT_CASES.items():
        for name in names:
            c = case(name, variant)
            inputs = ",\n".join(f'       {{"{key}", {{"{part["tree"]}", "{part["label"]}"}}}}' for key, part in c["inputs"].items())
            pt_bins = ", ".join(repr(float(b)) for b in c["pt_bins"])
            sides = ", ".join(str(s) for s in c["punzi_sides"])
            cases.append(
                f'   {{"{name}{":" + variant if variant else ""}",\n'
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

// One case, "<tree>/<year>" (in a test variant "<tree>/<year>:<variant>"): its inputs (data, signal and
// spectators), Punzi window and sidebands around the peak (GeV), the sides of these (-1 below the peak, +1
// above) and the pT bins of optimalCUT_X_punzi.C.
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
