"""CWoLa (Classification Without Labels) selection on DATA alone: the X(3872) (ntmix) and the B mesons (ntKp, ntphi,
ntKstar).

The settings of a tree are settings.CWOLA[tree] (CFG below). For each DATA set (data), Bpt range (pt_ranges, with
pre_cut), target (targets) and input set (sets, each input as it is or mass-decorrelated, decorrelation_curves), with each method of
CWOLA_METHODS (XGBoost, CWOLA_XGB; the NN of ML_pytorch/NN_train.train_network with its mass penalty, CWOLA_NN): a
classifier of the DATA of the signal region (SR, |Bmass - target| < sr_half_width) against the DATA of its sidebands
(sidebands, on the sides of the target), K_FOLDS models (model k tested on fold k = EvtNo % K_FOLDS, early-stopped on the SR-vs-sideband
AUC of fold k + 1, trained on the others). No MC enters the training (the NN mass penalty: DATA).

At most CWOLA_MAX_USED SR and sideband candidates
train (a random subset). The selection is then measured as every XGB and NN training is, with the MC of the target as
the signal (mc, scored by the fold models, evaluation only) and the DATA sidebands as the background: the scores file of
ml_fom.write_scores (train, validation and test splits of signal MC and sideband DATA, every DATA candidate of
mass_range by the model of its fold, the spectator MC), ml_fom.study_metrics and the plots of ml_plots and of
ML_xgboost/XGB_train.py or ML_pytorch/NN_train.py. In the CWoLa outputs:
  training_history.pdf      the SR-vs-sideband AUC per boosting round (epoch, with the BCE and dCor^2 of the NN) of
                            every fold model (what the training sees)
  score_distributions.pdf   "signal" and "background" are the SR and sideband DATA (train and test: the
                            overtraining), with the prompt MC of the target and of the other peak
  roc_curve.pdf, confusion_matrix.pdf, punzi.pdf, pt_dependence.pdf, training_report.root
                            signal MC against the sideband DATA, as for XGB and NN
  sculpting.pdf, mass_punzi_cut(_1percent_cut).pdf   DATA at the Punzi working point
  metrics.json              ml_fom.study_metrics, and "cwola": the SR-vs-sideband AUC of every fold model and the excess
                            of DATA in the SR (no MC) at the score keeping CWOLA_SB_EFFICIENCIES of the sidebands: the
                            SR count N, the background B of a straight line through the sideband counts (bins of bin),
                            S = N - B, Z = S / sqrt(B + sigma_B^2)
  data_excess.pdf           the same, MC-free: page 1 the DATA mass spectrum at the score keeping 100, 20, 5 and 1% of the
                            sideband DATA, each over that fraction (top), and its efficiency over the sideband one per
                            mass bin (bottom: flat at 1 = no mass dependence, a narrow peak at the target = the
                            resonance enriched, a broad hump around the SR = the mass learned); page 2 Z and
                            S / S(no cut) versus the sideband efficiency
The null target has no resonance: its selection must not make a peak (sculpting, data excess Z ~0); its working
point is that of the MC of the tree's peak.

Outputs in ML_selection/cwola/<tree>/<year>_pt<low>to<high>/<method>/<target>/<set>/.

    python3 CWoLa.py [--tree ntmix] [--years <data sets>] [--pt-low <pT from>] [--methods xgb nn] [--sets <sets>]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import uproot
import xgboost as xgb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ML_common"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ML_xgboost"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ML_pytorch"))
import ml_fom
import ml_plots
import ml_samples
import NN_train
import XGB_train
from ml_samples import settings


OUTPUT = f"{ml_samples.ML_SELECTION}/cwola"
CFG = None   # settings.CWOLA of the tree (main)
XGB_train.OUTPUT_MODEL = "xgb_cwola_fold{}.json"
NN_train.OUTPUT_MODEL = "nn_cwola_fold{}.pt"
METHODS = {"xgb": XGB_train, "nn": NN_train}
DRAWN = (1.0, 0.2, 0.05, 0.01)   # the sideband efficiencies of data_excess.pdf, page 1


def decorrelation_curves(values, bmass):
    """The background quantiles of an input versus the mass: at CWOLA_DC_LEVELS in dc_bin mass bins of dc_range away
    from every target (+-sidebands[0]), a polynomial in the mass per level (CWOLA_DC_DEGREE), on a 1 MeV grid over
    mass_range (outside dc_range the polynomial at its edges; kept increasing with the level)."""
    levels = np.asarray(settings.CWOLA_DC_LEVELS)
    low, high = CFG["dc_range"]
    edges = np.arange(low, high + 1e-9, CFG["dc_bin"])
    gap = CFG["sidebands"][0]
    bins = [(lo, hi) for lo, hi in zip(edges[:-1], edges[1:])
            if all(hi <= t[0] - gap or lo >= t[0] + gap for t in CFG["targets"].values())]
    quantiles = np.array([np.quantile(values[(bmass >= lo) & (bmass < hi)], levels) for lo, hi in bins])
    centre = 0.5 * (low + high)
    coefficients = np.polynomial.polynomial.polyfit([0.5 * (lo + hi) - centre for lo, hi in bins], quantiles,
                                                    settings.CWOLA_DC_DEGREE)
    grid = np.clip(np.arange(CFG["mass_range"][0], CFG["mass_range"][1] + 1e-9, 0.001), low, high)
    return np.maximum.accumulate(np.polynomial.polynomial.polyval(grid - centre, coefficients).T, axis=1)


def decorrelate(curves, values, bmass):
    """The level of every value among the curves at the grid point of its mass (outside mass_range the edge one),
    clamped to the outer levels: the background quantile, uniform for the background at every mass."""
    levels = np.asarray(settings.CWOLA_DC_LEVELS)
    slot = np.clip(np.rint((bmass - CFG["mass_range"][0]) / 0.001).astype(np.int64), 0, len(curves) - 1)
    order = np.argsort(slot, kind="stable")
    bounds = np.searchsorted(slot[order], np.arange(len(curves) + 1))
    result = np.empty(len(values), np.float32)
    for i in range(len(curves)):
        entries = order[bounds[i]:bounds[i + 1]]
        result[entries] = np.interp(values[entries], curves[i], levels)
    return result


def case(tree, year, low, high, target_name, set_name):
    """The case dict of ml_samples.case for one training: the mass regions of the tree (settings.MASS) around the
    target, with the SR as the Punzi window, the CWoLa sidebands as the training ones (cwola_sides: their sides), the
    sculpting line outside them, and the inputs of the target with their flat files ("skim": the flat file)."""
    peak, sculpting_range, inputs, sides = CFG["targets"][target_name]
    sb_low, sb_high = CFG["sidebands"]
    files = {"DATA": CFG["data"][year], **CFG["mc"][year]}
    c = {**settings.MASS[tree], "peak": peak, "punzi_half_width": CFG["sr_half_width"], "cwola_sides": sides,
         "training_sidebands": tuple(tuple(sorted((peak + side * sb_low, peak + side * sb_high))) for side in sides),
         "data_range": CFG["mass_range"], "sculpting_range": sculpting_range, "sculpting_excluded": (peak - sb_low, peak + sb_low),
         "data_thinning": 1, "threshold_step": settings.THRESHOLD_STEP[tree], "auc_gap_sigma": settings.AUC_GAP_SIGMA[tree],
         "name": f"{tree}/{year}", "tree": tree, "year": year, "pt_range": None, "pt_label": "",
         "label": f"CWoLa {year}, {low:g} < pT < {high:g}, {target_name}, {set_name}",
         "pre_cut": f"(Bpt > {low}) && (Bpt < {high}) && {CFG['pre_cut']}",
         "inputs": {key: {"tree": tree, "kind": kind, "label": label, "file": files[kind], "skim": files[kind]}
                    for key, (tree, kind, label) in inputs.items()}}
    c["spectators"] = [key for key in c["inputs"] if key not in ("data", "signal")]
    c["training_sideband_cut"] = " || ".join(f"((Bmass > {lo:.5f}) && (Bmass < {hi:.5f}))" for lo, hi in c["training_sidebands"])
    return c


def data_excess(bmass, score, c):
    """At the score keeping each of CWOLA_SB_EFFICIENCIES of the sideband DATA: the SR count, the background of a
    straight line fitted to the sideband counts in bins of bin, the excess and its significance, and the excess over
    the one before any cut."""
    peak = c["peak"]
    low, high = CFG["sidebands"]
    sr = np.abs(bmass - peak) < c["punzi_half_width"]
    sb = np.any([(bmass > lo) & (bmass < hi) for lo, hi in c["training_sidebands"]], axis=0)
    edges = peak + np.linspace(-high, high, int(round(2 * high / CFG["bin"])) + 1)
    centers = 0.5 * (edges[:-1] + edges[1:]) - peak
    in_sidebands = np.any([(side * centers > low) & (side * centers < high) for side in c["cwola_sides"]], axis=0)
    points = []
    for efficiency in settings.CWOLA_SB_EFFICIENCIES:
        threshold = float(np.quantile(score[sb], 1.0 - efficiency)) if efficiency < 1 else float(score.min())
        passed = score >= threshold
        counts = np.histogram(bmass[passed], edges)[0][in_sidebands]
        line, cov = np.polyfit(centers[in_sidebands], counts, 1, w=1.0 / np.sqrt(np.maximum(counts, 1)), cov="unscaled")
        # The line is the count per bin: its mean over the SR is its value at the peak.
        bins = 2 * c["punzi_half_width"] / CFG["bin"]
        background, background_error = line[1] * bins, np.sqrt(cov[1, 1]) * bins
        n = int((passed & sr).sum())
        points.append({"sb_efficiency": efficiency, "threshold": threshold, "sr_entries": n, "background": float(background),
                       "background_error": float(background_error), "excess": float(n - background),
                       "significance": float((n - background) / np.sqrt(background + background_error ** 2))})
    for point in points:
        point["excess_fraction"] = point["excess"] / points[0]["excess"]
    return points


def plot_data_excess(path, c, bmass, score, points):
    """data_excess.pdf (see the module doc)."""
    peak, half, width = c["peak"], c["punzi_half_width"], CFG["bin"]
    edges = np.arange(CFG["mass_range"][0], CFG["mass_range"][1] + 1e-9, width)
    centers = 0.5 * (edges[:-1] + edges[1:])
    total = np.histogram(bmass, edges)[0]
    with PdfPages(path) as pdf:
        fig, (top, bottom) = plt.subplots(2, 1, figsize=(9, 9), sharex=True, gridspec_kw={"height_ratios": [3, 2]})
        for point in points:
            if point["sb_efficiency"] not in DRAWN:
                continue
            passed = np.histogram(bmass[score >= point["threshold"]], edges)[0]
            top.step(centers, passed / point["sb_efficiency"], where="mid",
                     label=f"{100 * point['sb_efficiency']:g}% of the sidebands kept, Z = {point['significance']:.1f}")
            bottom.errorbar(centers, passed / np.maximum(total, 1) / point["sb_efficiency"],
                            np.sqrt(passed) / np.maximum(total, 1) / point["sb_efficiency"], fmt=".", ms=3)
        for axis in (top, bottom):
            axis.axvspan(peak - half, peak + half, color="tab:red", alpha=0.12, lw=0, label="SR" if axis is top else None)
            for i, (low, high) in enumerate(c["training_sidebands"]):
                axis.axvspan(low, high, color="tab:blue", alpha=0.08, lw=0, label="sidebands" if axis is top and i == 0 else None)
            for mass in c["marks"].values():
                axis.axvline(mass, color="gray", ls=":", lw=1)
        top.set_ylabel(f"DATA / {1000 * width:g} MeV / sideband efficiency")
        top.set_yscale("log")
        top.legend(fontsize=8)
        top.set_title("DATA (no MC): mass spectrum at fixed sideband efficiencies; dotted: " + ", ".join(c["marks"]), fontsize=10)
        bottom.axhline(1, color="black", lw=0.8)
        bottom.set_ylim(0, 3)
        bottom.set_ylabel("efficiency / sideband efficiency")
        bottom.set_xlabel("Bmass [GeV]")
        fig.tight_layout()
        ml_plots.label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)

        fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.5))
        efficiency = [p["sb_efficiency"] for p in points]
        left.plot(efficiency, [p["significance"] for p in points], "o-")
        right.plot(efficiency, [p["excess_fraction"] for p in points], "o-", label="SR excess / excess before the cut")
        right.plot(efficiency, efficiency, "k:", label="sidebands")
        for axis, label in ((left, "Z = S / sqrt(B + $\\sigma_B^2$), DATA in the SR"), (right, "efficiency")):
            axis.set_xscale("log")
            axis.set_xlabel("sideband efficiency")
            axis.set_ylabel(label)
            axis.grid(alpha=0.3)
        right.legend(fontsize=8)
        fig.tight_layout()
        ml_plots.label_sample(fig, c["label"])
        pdf.savefig(fig)
        plt.close(fig)


def run(c, method, features, dc, data, mc, out):
    """One CWoLa training of method (K_FOLDS models) and its measurement, in out."""
    out.mkdir(parents=True, exist_ok=True)
    module = METHODS[method]
    module.CURRENT_CASE, module.CURRENT_FOM, module.CURRENT_FEATURES, module.OUTPUT_DIR = c, "auc", features, out
    k_folds = settings.K_FOLDS
    bmass, fold = data["bmass"], data["fold"]
    sr = np.abs(bmass - c["peak"]) < c["punzi_half_width"]
    sb = np.any([(bmass > lo) & (bmass < hi) for lo, hi in c["training_sidebands"]], axis=0)
    used = sr | sb
    trained = used & (np.random.default_rng(1).random(len(bmass)) < settings.CWOLA_MAX_USED / used.sum())
    x = np.column_stack([data["x"][(f, dc)] for f in features])
    label = sr.astype(np.float32)
    # Both CWoLa classes weigh half of the used candidates; in the evaluation the signal MC (pThatreweight) and the
    # sideband DATA weigh half of theirs (ml_samples.load_training_data).
    weight = np.where(sr, 0.5 * used.sum() / sr.sum(), 0.5 * used.sum() / sb.sum()).astype(np.float32)
    samples = {key: mc[part["kind"]] for key, part in c["inputs"].items() if key != "data"}
    mc_x = {key: np.column_stack([part["x"][(f, dc)] for f in features]) for key, part in samples.items()}
    signal = samples["signal"]
    class_sum = 0.5 * (len(signal["w"]) + sb.sum())
    signal_w = signal["w"] * class_sum / signal["w"].sum()
    sideband_w = class_sum / sb.sum()
    print(f"  {c['label']}: SR {sr.sum()}, sidebands {sb.sum()}, signal MC {len(signal_w)}", flush=True)

    roles = {role: [] for role in ("train", "validation", "test")}
    cwola_roles = {role: [] for role in roles}
    sculpt, spectators = [], {key: [] for key in samples if key != "signal"}
    histories, best_iterations, importances, models = [], [], [], []
    for k in range(k_folds):
        training = trained & (fold != k) & (fold != (k + 1) % k_folds)
        validation = trained & (fold == (k + 1) % k_folds)
        if method == "xgb":
            dtrain, dval = (xgb.DMatrix(x[m], label=label[m], weight=weight[m], feature_names=features) for m in (training, validation))
            history = {}
            model = xgb.train(settings.CWOLA_XGB, dtrain, num_boost_round=settings.CWOLA_ROUNDS,
                              evals=[(dtrain, "train"), (dval, "validation")], early_stopping_rounds=settings.CWOLA_EARLY_STOPPING,
                              evals_result=history, verbose_eval=False)
            best_iteration = int(model.best_iteration)
            model = model[: best_iteration + 1]
            model.save_model(out / XGB_train.OUTPUT_MODEL.format(k))
            predict = lambda a: model.predict(xgb.DMatrix(a, feature_names=features))
            importances.append(np.mean(np.abs(model.predict(dval, pred_contribs=True)[:, :-1]), axis=0))
        else:
            # The mass penalty on the DATA of the training folds in the sculpting range of the target.
            low, high = c["sculpting_range"]
            penalty = (fold != k) & (fold != (k + 1) % k_folds) & (bmass > low) & (bmass < high)
            model, history, best_iteration = NN_train.train_network(
                x[training], label[training], weight[training], x[validation], label[validation], weight[validation],
                (x[penalty], bmass[penalty], np.ones(penalty.sum())), params=settings.CWOLA_NN,
                max_epochs=settings.CWOLA_NN_EPOCHS, early_stopping=settings.CWOLA_NN_EARLY_STOPPING,
                feature_names=features, seed=NN_train.RANDOM_STATE + k)
            NN_train.save_model(model, out / NN_train.OUTPUT_MODEL.format(k), settings.CWOLA_NN, features, best_iteration)
            predict = lambda a: NN_train.predict_scores(model, a)
            importances.append(NN_train.permutation_importance(model, x[validation], label[validation], weight[validation]))
        entry = {"best_iteration": best_iteration}
        # Every candidate once per role: test fold k, validation fold k + 1, train fold k + 2 (one of its training folds).
        for role, f in (("test", k), ("validation", (k + 1) % k_folds), ("train", (k + 2) % k_folds)):
            mine = fold == f
            score = predict(x[mine])
            in_used, in_sb = used[mine], sb[mine]
            cwola_roles[role].append({"y": label[mine][in_used], "w": weight[mine][in_used], "score": score[in_used]})
            entry[f"auc_{role}"] = float(roc_auc_score(label[mine][in_used], score[in_used], sample_weight=weight[mine][in_used]))
            mine_mc = signal["fold"] == f
            roles[role].append({"y": np.concatenate([np.ones(mine_mc.sum()), np.zeros(in_sb.sum())]),
                                "w": np.concatenate([signal_w[mine_mc], np.full(in_sb.sum(), sideband_w)]),
                                "score": np.concatenate([predict(mc_x["signal"][mine_mc]), score[in_sb]]),
                                "bmass": np.concatenate([signal["bmass"][mine_mc], bmass[mine][in_sb]]),
                                "bpt": np.concatenate([signal["bpt"][mine_mc], data["bpt"][mine][in_sb]]),
                                "idx": np.concatenate([np.flatnonzero(mine_mc), np.flatnonzero(mine & sb)]),
                                "model": np.full(mine_mc.sum() + in_sb.sum(), k)})
            if role == "test":
                sculpt.append({"bmass": bmass[mine], "bpt": data["bpt"][mine], "score": score})
                for key in spectators:
                    part = samples[key]
                    mine_mc = part["fold"] == k
                    spectators[key].append({"w": part["w"][mine_mc], "bpt": part["bpt"][mine_mc],
                                            "score": predict(mc_x[key][mine_mc])})
        histories.append(history)
        best_iterations.append(best_iteration)
        models.append(entry)
        print(f"    model {k}: best {'round' if method == 'xgb' else 'epoch'} {best_iteration}, SR-vs-sideband AUC train {entry['auc_train']:.4f} "
              f"validation {entry['auc_validation']:.4f} test {entry['auc_test']:.4f}", flush=True)
    joined = lambda parts: {name: np.concatenate([p[name] for p in parts]) for name in parts[0]}
    splits = {role: joined(parts) for role, parts in roles.items()}
    cwola_splits = {role: joined(parts) for role, parts in cwola_roles.items()}
    sculpt = joined(sculpt)
    spectators = {key: joined(parts) for key, parts in spectators.items()}
    importance = np.mean(importances, axis=0)
    window_bkg = ml_fom.window_background(bmass, c)

    ml_fom.write_scores(out / "scores.root", splits, sculpt, spectators, {
        "method": f"cwola_{method}", "sample": c["label"], "pt_range": None, "fom": "auc", "features": features,
        "decorrelated": dc, "window_background": window_bkg, "pre_cut": c["pre_cut"],
        "params": settings.CWOLA_XGB if method == "xgb" else settings.CWOLA_NN,
        "best_iterations": best_iterations, "k_folds": k_folds,
        "importance": dict(zip(features, (importance / importance.sum()).tolist())),
        "importance_method": ("SHAP (mean |SHAP|, validation fold)" if method == "xgb" else
                              "permutation (validation SR-vs-sideband AUC drop)") + ", mean of the fold models"})
    scores = ml_fom.read_scores(out / "scores.root")
    metrics = ml_fom.study_metrics(scores, c)
    metrics["cwola"] = {"features": features, "decorrelated": dc, "sr_entries": int(sr.sum()), "sideband_entries": int(sb.sum()),
                        "evaluation_signal": c["inputs"]["signal"]["label"], "models": models,
                        "data_excess": data_excess(sculpt["bmass"], sculpt["score"], c)}
    (out / "metrics.json").write_text(json.dumps(metrics, indent=1, default=float))
    wp = metrics["working_point"]
    print(f"    working point {wp['threshold']:.2f}: signal MC eff. {wp['signal_eff']:.3f}, background eff. "
          f"{wp['background_eff']:.4f}, Punzi {wp['punzi']:.5f}, R_gap {metrics['sculpting']['working_point']['R_gap']:.3f}; "
          "data excess Z " + " ".join(f"{p['significance']:.1f}" for p in metrics["cwola"]["data_excess"]), flush=True)

    # The plots of the feature study (scripts/feature_study.py, Candidate.plot).
    data_scores = sculpt["bmass"], sculpt["score"]
    ml_plots.sculpting(*data_scores, metrics["sculpting"], out / "sculpting.pdf", "DATA, each candidate by the model of its fold", c)
    title = (f"DATA at the Punzi-optimal cut (signal eff. {wp['signal_eff']:.3f}, "
             f"background eff. {wp['background_eff']:.4f})")
    threshold = metrics["validation"]["working_point"]
    ml_plots.punzi_mass(*data_scores, threshold, out / "mass_punzi_cut.pdf", title, c)
    ml_plots.punzi_mass(*data_scores, threshold, out / "mass_punzi_cut_1percent_cut.pdf", title, c,
                        ml_plots.fine_variations(data_scores[1], threshold))
    ml_plots.punzi(scores, metrics["window_background"], threshold, out / "punzi.pdf", f"Punzi FOM {wp['punzi']:.5f}", c)
    ml_plots.pt_dependence(metrics, out / "pt_dependence.pdf", f"{c['label']}: efficiencies at the working point", c)
    plot_data_excess(out / "data_excess.pdf", c, *data_scores, metrics["cwola"]["data_excess"])

    # The plots and report of an XGB or NN training (ML_xgboost/XGB_train.py, ML_pytorch/NN_train.py).
    tr, te = splits["train"], splits["test"]
    module.save_training_history(histories, best_iterations)
    module.save_roc_plot(te["y"], te["score"], te["w"])
    if method == "xgb":
        XGB_train.save_shap_importance(importance, features)
    else:
        NN_train.save_feature_importance(importance, features)
    module.save_score_distributions(cwola_splits["train"]["score"], cwola_splits["train"]["y"], cwola_splits["train"]["w"],
                                       cwola_splits["test"]["score"], cwola_splits["test"]["y"], cwola_splits["test"]["w"],
                                       {"signal": {"score": te["score"][te["y"] == 1], "w": te["w"][te["y"] == 1]}, **spectators})
    module.save_confusion_matrix_plot(te["y"], te["score"], threshold, te["w"])
    validation = ml_fom.evaluate(tr, splits["validation"], window_bkg, c)
    test = ml_fom.evaluate(tr, te, window_bkg, c, threshold=validation["punzi_threshold"])
    report = dict(importance=importance, score_train=tr["score"], y_train=tr["y"], w_train=tr["w"], score_test=te["score"],
                  y_test=te["y"], w_test=te["w"], spectators=spectators, validation=validation, test=test,
                  window_bkg=window_bkg, pre_cut=c["pre_cut"], max_signal=len(signal_w), max_background=int(sb.sum()),
                  sample_stats={"signal_mc": ml_samples.weight_stats(signal["w"]), "sr_entries": int(sr.sum()),
                                "sideband_entries": int(sb.sum()), "data_entries": int(len(bmass))})
    if method == "xgb":
        XGB_train.save_training_report(best_iterations=best_iterations, evals_results=histories, params=settings.CWOLA_XGB,
                                       n_rounds=settings.CWOLA_ROUNDS, early_stopping=settings.CWOLA_EARLY_STOPPING, **report)
    else:
        NN_train.save_training_report(model=model, histories=histories, best_epochs=best_iterations, params=settings.CWOLA_NN,
                                      max_epochs=settings.CWOLA_NN_EPOCHS, early_stopping=settings.CWOLA_NN_EARLY_STOPPING, **report)


def read(path, tree, features, cut, mc, fraction=1.0, curves=None):
    """The candidates of a flat file passing cut, of the fraction of its events kept ((EvtNo // K_FOLDS) % 1000 below
    1000 x fraction: whole events, independent of the fold), read in chunks: Bmass, Bpt, fold, w (pThatreweight of MC)
    and x, every input as it is and mass-decorrelated with curves ({feature: curves}; fitted here on these candidates
    when None)."""
    branches = (ml_samples.source_branches(features) + ["Bmass", "Bpt", "EvtNo"] + ([settings.MC_WEIGHT_BRANCH] if mc else [])
                + [name for name in ml_samples.CUT_NAMES.findall(cut) if name not in ml_samples.CUT_FUNCTIONS])
    parts = []
    for chunk in uproot.iterate({ml_samples.XROOTD + str(path): tree}, list(dict.fromkeys(branches)), step_size="500 MB", library="np"):
        keep = ml_samples.cut_mask(chunk, cut) & ((np.asarray(chunk["EvtNo"], np.uint64) // settings.K_FOLDS) % 1000 < 1000 * fraction)
        parts.append({k: v[keep] for k, v in chunk.items()})
    a = {k: np.concatenate([part[k] for part in parts]) for k in parts[0]}
    ml_samples.add_computed_features(a, features)
    bmass = np.asarray(a["Bmass"], np.float64)
    if curves is None:
        curves = {f: decorrelation_curves(np.asarray(a[f], np.float64), bmass) for f in features}
    x = {}
    for f in features:
        x[(f, False)] = np.asarray(a[f], np.float32)
        x[(f, True)] = decorrelate(curves[f], np.asarray(a[f], np.float64), bmass)
    return {"bmass": bmass, "bpt": np.asarray(a["Bpt"], np.float64), "x": x, "curves": curves,
            "fold": (np.asarray(a["EvtNo"], np.uint64) % settings.K_FOLDS).astype(np.int64),
            "w": np.asarray(a[settings.MC_WEIGHT_BRANCH], np.float64) if mc else None}


def main():
    global CFG
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tree", default="ntmix", choices=list(settings.CWOLA))
    parser.add_argument("--years", nargs="+", help="data sets of settings.CWOLA[tree] (default: all)")
    parser.add_argument("--pt-low", nargs="+", type=float, help="its pt_ranges to run, by their lower Bpt (default: all)")
    parser.add_argument("--methods", nargs="+", default=list(settings.CWOLA_METHODS), choices=list(settings.CWOLA_METHODS))
    parser.add_argument("--sets", nargs="+", help="its input sets (default: all)")
    args = parser.parse_args()
    CFG = settings.CWOLA[args.tree]
    NN_train.torch.set_num_threads(NN_train.NTHREAD)

    sets = args.sets or list(CFG["sets"])
    features = list(dict.fromkeys(f for name in sets for f in CFG["sets"][name][0]))
    inputs = settings.INPUTS[args.tree]
    trees = {kind: tree for tree, kind, _ in inputs.values()}
    for year in args.years or list(CFG["data"]):
        fraction = CFG["data_fraction"].get(year, 1.0)
        for low, high in CFG["pt_ranges"]:
            if low not in (args.pt_low or [low]):
                continue
            cut = f"(Bpt > {low}) && (Bpt < {high}) && {CFG['pre_cut']}"
            low_mass, high_mass = CFG["mass_range"]
            data = read(CFG["data"][year], inputs["data"][0], features, f"{cut} && (Bmass >= {low_mass}) && (Bmass <= {high_mass})",
                        False, fraction)
            # The MC with the decorrelation of the DATA background (the same map as the classifier sees in DATA).
            mc = {kind: read(path, trees[kind], features, cut, True, curves=data["curves"]) for kind, path in CFG["mc"][year].items()}
            print(f"{args.tree} {year} {low:g}-{high:g} GeV: {len(data['bmass'])} DATA candidates (fraction {fraction:g} of the "
                  "events), MC " + ", ".join(f"{kind} {len(part['bmass'])}" for kind, part in mc.items()), flush=True)
            for method in args.methods:
                for target_name in CFG["targets"]:
                    for set_name in sets:
                        set_features, dc = CFG["sets"][set_name]
                        run(case(args.tree, year, low, high, target_name, f"{set_name}, {method.upper()}"), method, set_features,
                            dc, data, mc, Path(OUTPUT) / args.tree / f"{year}_pt{low:g}to{high:g}".replace(".", "p") / method / target_name / set_name)


if __name__ == "__main__":
    main()
