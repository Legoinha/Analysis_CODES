"""Settings of the ML selection of X(3872) and psi(2S) (ntmix): the only file to edit by hand.

A case is one selection problem, named "ntmix/<case>" (CASES): a merged data set, its pre-cut (with the centrality or pT
range of the case) and its target, X(3872) or, with the suffix _psi2s, psi(2S). Every case is trained with two strategies:
  feature   the signal MC of the target against the DATA sidebands (methods/ML_common/ml_train.py)
  cwola     the DATA of the signal window against the DATA sidebands, no MC (methods/ML_cwola/CWoLa.py)
each with three methods (METHODS) on the input sets FEATURE_SETS. Every one of them has the same loss, the binary cross
entropy with the signal class weighing SIGNAL_WEIGHT times the background, and is tuned with Optuna on the same loss of
the validation fold.
"""

FLAT = "/eos/user/h/hmarques/RUN3_Data_MC_sharing"
# plotER/aux/masses.h
X3872_MASS = 3.87164
PSI2S_MASS = 3.68610

# =============================================================================
# Inputs and mass regions
# =============================================================================

# The samples of a case: key -> (tree in the flat file, kind, label). data: the DATA; signal: the MC of the target; the
# others, MC samples scored alongside (spectators). The kind tags the skims and the scored files. The psi(2S) cases swap the
# two particles (PSI2S).
INPUTS = {
    "ntmix": {
        "data": ("ntmix", "DATA", "DATA"),
        "signal": ("ntmix_X3872", "MC_X3872", "prompt X(3872) MC"),
        "signal_nonprompt": ("ntmix_X3872", "MC_X3872_NONPROMPT", "nonprompt X(3872) MC"),
        "spectator": ("ntmix_PSI2S", "MC_PSI2S", "prompt psi(2S) MC"),
        "spectator_nonprompt": ("ntmix_PSI2S", "MC_PSI2S_NONPROMPT", "nonprompt psi(2S) MC"),
    },
}

# The mass regions of a target, in GeV:
#   peak, punzi_half_width       the signal window |Bmass - peak| < punzi_half_width (the signal region of CWoLa)
#   punzi_sideband_start, _width the Punzi sidebands, from start to start + width off the peak on the sides punzi_sides
#   training_sidebands           the background of the training: the same DATA as the Punzi sidebands
#   data_range                   the DATA of the merged files and the skims
#   mass_window                  the range of the mass plots: the target alone
#   sculpting_range, _excluded,  the sculpting line is fitted to the background efficiency in bins of sculpting_bin over
#   _gap, _bin                   the range outside the excluded window; R_gap is the efficiency from sculpting_gap off the
#                                peak to the excluded edges over the prediction of the line
# Signal windows: X(3872) +-10 MeV (86% of the MC peak at pT > 10 GeV), psi(2S) +-7.5 MeV (87%).
SIDEBAND_START = 0.025
SIDEBAND_WIDTH = 0.050


def regions(peak, half_width, sculpting_range, sculpting_gap, mass_window):
    near, far = SIDEBAND_START, SIDEBAND_START + SIDEBAND_WIDTH
    return {"peak": peak, "punzi_half_width": half_width, "punzi_sideband_start": near, "punzi_sideband_width": SIDEBAND_WIDTH, "punzi_sides": (-1, 1),
            "training_sidebands": ((peak - far, peak - near), (peak + near, peak + far)),
            "sculpting_range": sculpting_range, "sculpting_excluded": (peak - near, peak + near), "sculpting_gap": sculpting_gap, "sculpting_bin": 0.005,
            "mass_window": mass_window, "data_range": (3.60, 4.00), "marks": {"X(3872)": X3872_MASS, "$\\psi$(2S)": PSI2S_MASS}}


REGIONS = {X3872_MASS: regions(X3872_MASS, 0.010, (3.75, 4.00), 0.020, (3.78, 3.96)),
           PSI2S_MASS: regions(PSI2S_MASS, 0.0075, (3.60, 3.80), 0.015, (3.60, 3.78))}
MASS = {"ntmix": REGIONS[X3872_MASS]}

# =============================================================================
# Input sets
# =============================================================================

# At most three, the same for both strategies. The derived inputs are in ML_common/ml_samples.py (DERIVED).
#   set0       the kinematics of the two pions: the minimum
#   set0plus   set0 with the vertex probability and the leading muon
#   set1extra  the pipi system instead of its pions, the J/psi, the pT imbalances and the vertex probability
# No track or vertex displacement: the fits take the inclusive signal and separate its nonprompt part afterwards, and the
# displacement, trained on the prompt MC, would remove the nonprompt signal.
FEATURE_SETS = {
    "set0": ["BtrkLeadPt", "BtrkSubPt", "BtrkMaxdR"],
    "set0plus": ["BtrkLeadPt", "BtrkSubPt", "BtrkMaxdR", "Bchi2Prob", "BmuLeadPt"],
    "set1extra": ["Btktkpt", "BtktkdR", "Bujpt", "Bchi2Prob", "BtrkPtimb", "BmuPtimb"],
}

# Heavy-tailed inputs, through log1p before the standardization of the networks.
LOG_FEATURES = ["BtrkLeadPt", "BtrkSubPt", "BmuLeadPt", "Bujpt", "Btktkpt"]

# =============================================================================
# Merged samples
# =============================================================================

# The flat files of each data set, by INPUTS key: flat_ntmix_<sample>_<suffix>.root, with the private MC in *_private.root
# and the PbPb23 official + private MC merged in merged_tmp/*_merged.root.
X_SUFFIXES = {"data": "DATA", "signal": "MC_X3872", "signal_nonprompt": "MC_X3872_nonPrompt", "spectator": "MC_PSI2S",
              "spectator_nonprompt": "MC_PSI2S_nonPrompt"}
X_FLAT_FILES = {
    "PbPb23": {key: f"{FLAT}/X3872/PbPb23/flat_ntmix_PbPb23_DATA.root" if key == "data" else
               f"{FLAT}/X3872/merged_tmp/flat_ntmix_PbPb23_{suffix}_merged.root" for key, suffix in X_SUFFIXES.items()},
    **{year: {key: f"{FLAT}/X3872/{year}/flat_ntmix_{year}_{suffix}{'' if key == 'data' else '_private'}.root" for key, suffix in X_SUFFIXES.items()}
       for year in ("PbPb24", "PbPb25", "PbPb26")},
    "ppRef24": {key: f"{FLAT}/X3872/ppRef24/flat_ntmix_ppRef_{suffix}{'' if key == 'data' else '_private'}.root" for key, suffix in X_SUFFIXES.items()},
}
X_MERGED_FLAT = "/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection/merged_flat/ntmix"
# The merged samples (merged_flat/ntmix/merge_ntmix.py <sample>), per INPUTS key the candidate tree of every year of
# years (its flat files) after cut, the loosest pre-cut of the cases that read the sample (the DATA also inside the
# data_range), and the extra cuts of the year (all rows, DATA rows), with the branches every year has and DATAyear or
# MCsample (the index of the MC sample in mc_lumi). The MC by luminosity at generator level: the pThatreweight of each MC
# sample scaled so that its generated candidates in gen_fiducial sum to L_year / sum L, with the recorded (muon)
# luminosities mc_lumi (/nb). files: the merged files.
X_MERGES = {
    "PbPb2326": {"cut": "((Bpt > 10) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.15)",
                 "files": {key: f"{X_MERGED_FLAT}/PbPb2326_10pt_y24_Q015/flat_ntmix_PbPb2326_{suffix}.root" for key, suffix in X_SUFFIXES.items()},
                 "years": {year: X_FLAT_FILES[year] for year in ("PbPb23", "PbPb24", "PbPb25", "PbPb26")},
                 "extra": {year: ("", "") for year in ("PbPb23", "PbPb24", "PbPb25", "PbPb26")},
                 "mc_lumi": {"PbPb23": 1.72, "PbPb24": 1.67, "PbPb25": 2.31, "PbPb26": 2.55},
                 "gen_fiducial": "(Gpt > 10) && (Gpt < 50) && (abs(Gy) < 2.4)"},
    "ppRef": {"cut": "((Bpt > 10) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.15)",
              "files": {key: f"{X_MERGED_FLAT}/ppRef_10pt_y24_Q015/flat_ntmix_ppRef_{suffix}.root" for key, suffix in X_SUFFIXES.items()},
              "years": {"ppRef24": X_FLAT_FILES["ppRef24"]}, "extra": {"ppRef24": ("", "")},
              "mc_lumi": {"ppRef24": 1.0}, "gen_fiducial": "(Gpt > 10) && (Gpt < 50) && (abs(Gy) < 2.4)"},
}

# =============================================================================
# Cases
# =============================================================================

# Per case: files; pre_cut (ROOT syntax), the candidates of every training, check and scored-sample cut, the same for both
# strategies: 10 < pT < 50 GeV, |y| < 2.4, Q = Bmass - m_J/psi - m_pipi < 0.15 GeV, Bchi2Prob > 0.05; pt_bins: the bins of
# the Punzi scan of optimalCUT_X_punzi.C, where the working point changes (the Acc x Eff maps keep them on edges,
# effER/aux/uti.h; the bins of the fits are in fitER/fit_inputs.sh).
PRE_CUT = "(Bpt > 10) && (Bpt < 50) && (abs(By) < 2.4) && (BQvalue < 0.15) && (Bchi2Prob > 0.05)"
PBPB, PPREF = "PbPb2326_10pt_y24_5chi2P_Q015", "ppRef_10pt_y24_5chi2P_Q015"
# The PbPb cases: inclusive, two centrality ranges (CentBin in %) and two pT ranges. suffix -> (extra cut, pt_bins)
PBPB_RANGES = {"": ("", [10.0, 15.0, 20.0, 50.0]),
               "_cent0to20": (" && (CentBin < 20)", [10.0, 15.0, 20.0, 50.0]),
               "_cent20to80": (" && (CentBin >= 20) && (CentBin < 80)", [10.0, 15.0, 20.0, 50.0]),
               "_pt10to20": (" && (Bpt < 20)", [10.0, 15.0, 20.0]),
               "_pt20to50": (" && (Bpt >= 20)", [20.0, 50.0])}
CASES = {"ntmix": {f"{PBPB}{suffix}": {"files": X_MERGES["PbPb2326"]["files"], "pre_cut": PRE_CUT + cut, "pt_bins": pt_bins}
                   for suffix, (cut, pt_bins) in PBPB_RANGES.items()}}
# The psi(2S) case of every PbPb case, <case>_psi2s: the same DATA with the psi(2S) MC as the signal and the mass regions of
# the psi(2S). ppRef has none: its selection is the one trained on the X(3872).
PSI2S = {"inputs": {"data": ("ntmix", "DATA", "DATA"), "signal": ("ntmix_PSI2S", "MC_PSI2S", "prompt psi(2S) MC"),
                    "signal_nonprompt": ("ntmix_PSI2S", "MC_PSI2S_NONPROMPT", "nonprompt psi(2S) MC"),
                    "spectator": ("ntmix_X3872", "MC_X3872", "prompt X(3872) MC"),
                    "spectator_nonprompt": ("ntmix_X3872", "MC_X3872_NONPROMPT", "nonprompt X(3872) MC")},
         **REGIONS[PSI2S_MASS]}
PSI2S_FILES = {"data": "data", "signal": "spectator", "signal_nonprompt": "spectator_nonprompt", "spectator": "signal",
               "spectator_nonprompt": "signal_nonprompt"}
CASES["ntmix"].update({f"{name}_psi2s": {**entry, **PSI2S, "files": {key: entry["files"][x_key] for key, x_key in PSI2S_FILES.items()}}
                       for name, entry in list(CASES["ntmix"].items())})
CASES["ntmix"][PPREF] = {"files": X_MERGES["ppRef"]["files"], "pre_cut": PRE_CUT, "pt_bins": [10.0, 15.0, 20.0, 50.0]}

# =============================================================================
# Training
# =============================================================================

MC_WEIGHT_BRANCH = "pThatreweight"
# The methods study.py runs; the qsvm runs only when named (--method qsvm).
METHODS = ("xgb", "nn")

# The candidates of a training per method: at most this many signal MC and sideband DATA (random subsets, the same in the scan
# and in the final training); CWoLa: at most this many signal-region and sideband DATA together. xgb and nn take them all;
# the exact simulation of the circuits of the qsvm (up to ~1 min per 100k candidates and epoch on 7 inputs) does not allow it.
MAX_SIGNAL = {"xgb": 3000000, "nn": 3000000, "qsvm": 200000}
MAX_BACKGROUND = {"xgb": 3000000, "nn": 3000000, "qsvm": 200000}
CWOLA_MAX_USED = {"xgb": 4000000, "nn": 4000000, "qsvm": 400000}

# The loss of every training and the objective of every scan: the weighted BCE, the weights of the signal class (signal MC
# with MC_WEIGHT_BRANCH; CWoLa: signal-region DATA) summing to this many times those of the background. It shifts the logit
# of the ideal classifier by log(SIGNAL_WEIGHT) and leaves the order of the candidates unchanged.
SIGNAL_WEIGHT = 2.0

# k-fold training: candidate fold = EvtNo % K_FOLDS (every candidate of an event in one fold). Model k is tested on fold
# k, validated (early stopping) on fold k + 1 and trained on the others; every candidate gets the score of the model that
# never saw it. The scans train model 0: folds 2-4, validated on fold 1.
K_FOLDS = 5

# The scans: Optuna trials per method (completed and pruned ones), and the hours after which a job starts no new trial. A
# scan keeps its trials in a journal: a job that ends early is continued by the next one.
TRIALS = {"xgb": 150, "nn": 100, "qsvm": 100}
SCAN_HOURS = 18
# A trial (and its refit) ends after this many epochs (rounds) or this many without a lower validation BCE.
MAX_STEPS = {"xgb": 10000, "nn": 200, "qsvm": 200}
EARLY_STOPPING = {"xgb": 100, "nn": 15, "qsvm": 15}

# =============================================================================
# Working point and checks
# =============================================================================

# The Punzi FOM e_S / S_min(B) of optimalCUT_X_punzi.C and ml_fom.punzi_curve, with a = PUNZI_A, b = PUNZI_B and B the
# background in the signal window estimated from the Punzi sidebands. The maximum is searched on multiples of THRESHOLD_STEP
# among the cuts that keep at least PUNZI_MIN_BACKGROUND sideband candidates: with fewer, B rests on a handful of candidates
# and an empty tail wins by chance.
PUNZI_A = 5.0
PUNZI_B = 2.0
PUNZI_MIN_BACKGROUND = 10.0
THRESHOLD_STEP = 0.002

# The other figures of merit, recorded: the signal efficiency at BKG_EFF_TARGET background efficiency and the partial AUC up
# to PAUC_MAX_BKG_EFF.
BKG_EFF_TARGET = 0.02
PAUC_MAX_BKG_EFF = 0.05

# Flags (they reject nothing): a model overtrains when its train - unseen AUC gap is above the larger of MAX_AUC_GAP and
# AUC_GAP_SIGMA times its error, or when a KS p-value is below KS_PVALUE_MIN / K_FOLDS; it sculpts the mass when R_gap is
# more than SCULPT_SIGMA sigma or SCULPT_MAX_DEVIATION from 1.
MAX_AUC_GAP = 0.03
AUC_GAP_SIGMA = 3.0
KS_PVALUE_MIN = 0.01
SCULPT_SIGMA = 3.0
SCULPT_MAX_DEVIATION = 0.2

# =============================================================================
# CWoLa
# =============================================================================

# The working point, from the DATA alone (CWoLa.cross_fit): CWOLA_SCAN_POINTS cuts keeping 100% down to
# CWOLA_SCAN_MIN_EFFICIENCY of the sideband DATA, with at least CWOLA_MIN_BACKGROUND background in the signal region, its
# counting Z calibrated by CWOLA_TOYS background-only toys; the background of the excess from a fit of exp(polynomial of
# degree CWOLA_FIT_DEGREE) in bins of CWOLA_FIT_BIN with the signal region masked. The excess is also given at the fixed
# sideband efficiencies CWOLA_SB_EFFICIENCIES of arXiv:1902.02634. mass_punzi_cut_1percent_cut.pdf steps the cut
# CWOLA_FINE_STEPS times per decade.
CWOLA_SB_EFFICIENCIES = (0.10, 0.02, 0.005)
CWOLA_SCAN_POINTS = 1000
CWOLA_SCAN_MIN_EFFICIENCY = 1e-3
CWOLA_MIN_BACKGROUND = 20.0
CWOLA_TOYS = 1000
CWOLA_FIT_DEGREE = 2
CWOLA_FIT_BIN = 0.0025
CWOLA_FINE_STEPS = 10
# Recorded per trial and model: the enrichment (CWoLa.enrichment) of the signal region over the sidebands and of the inner
# half of the sidebands over the outer half, over the cuts keeping this range of the sidebands. The second one is 0 unless
# the score learned the mass; it is flagged above CWOLA_MASS_FLAG.
CWOLA_ENRICHMENT_RANGE = (0.5, 0.01)
CWOLA_MASS_FLAG = 2.0
