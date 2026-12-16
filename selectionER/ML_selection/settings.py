"""Settings of the ML selection: the only file to edit by hand.

ML_selection/
  settings.py          this file
  experts/             the NN, XGB and QSVM experts: Optuna tuning, k-fold training, scoring and stacking (Experts below)
  methods/ML_common/   the shared code: ml_samples.py (the cases, reading, cuts, derived inputs), ml_fom.py (Punzi FOM,
                       sideband background, sculpting check) and ml_settings.h, the C++ copy of these settings that
                       optimalCUT_X_punzi.C includes (written by ml_samples.write_cpp_settings)
  merged_flat/         the merged flat files of X_MERGES (merged_flat/ntmix/merge_ntmix.py <sample>)
  results/             the outputs of the experts, results/<strategy>/<case>/<target>/<expert>/

A case is one candidate tree in one data set, named "<tree>/<year>": ntmix/PbPb2326_10pt_y24_5chi2P_Q015, ntKp/ppRef, ...
The settings below are keyed by tree (they hold for every year of it) or, in CASES, by tree and year. Only the cases
listed in CASES exist.
"""

FLAT = "/eos/user/h/hmarques/RUN3_Data_MC_sharing"
# plotER/aux/masses.h
X3872_MASS = 3.87164
PSI2S_MASS = 3.68610
BU_MASS = 5.27941
BD_MASS = 5.27963
BS_MASS = 5.36691
JPSI_MASS = 3.096916
MUON_MASS = 0.1056584

# =============================================================================
# Per tree
# =============================================================================

# The inputs of a case: key -> (tree in the flat file, kind, label). data: the DATA (its sidebands are the background);
# signal: the MC of the target; every other key, an MC sample scored alongside. The kind tags the scored files. The
# psi(2S) twins of the ntmix cases set their own (X_PSI2S).
INPUTS = {
    "ntmix": {
        "data": ("ntmix", "DATA", "DATA"),
        "signal": ("ntmix_X3872", "MC_X3872", "prompt X(3872) MC"),
        "signal_nonprompt": ("ntmix_X3872", "MC_X3872_NONPROMPT", "nonprompt X(3872) MC"),
        "spectator": ("ntmix_PSI2S", "MC_PSI2S", "prompt psi(2S) MC"),
        "spectator_nonprompt": ("ntmix_PSI2S", "MC_PSI2S_NONPROMPT", "nonprompt psi(2S) MC"),
    },
    "ntKp": {"data": ("ntKp", "DATA", "DATA"), "signal": ("ntKp", "MC", "B+ -> J/psi K+ MC")},
    "ntphi": {"data": ("ntphi", "DATA", "DATA"), "signal": ("ntphi", "MC", "Bs -> J/psi phi MC")},
    "ntKstar": {"data": ("ntKstar", "DATA", "DATA"), "signal": ("ntKstar", "MC", "B0 -> J/psi K*0 MC")},
}

# The mass regions of each tree, in GeV:
#   peak                    the signal mass
#   punzi_half_width        signal region (Punzi window) |Bmass - peak| < punzi_half_width
#   punzi_sideband_start,   its background: the DATA from start to start + width off the peak, on the
#   punzi_sideband_width,   sides of punzi_sides (-1 below the peak, +1 above), scaled to the window
#   punzi_sides
#   training_sidebands      the background candidates of the training (Bmass from, to)
#   data_range              the DATA of the merged files and of the mass plots
#   sculpting_range,        the sculpting line is fitted to the background efficiency in bins of
#   sculpting_excluded,     sculpting_bin over the range outside the excluded window; R_gap is the
#   sculpting_gap,          efficiency from sculpting_gap off the peak to the excluded edges over the
#   sculpting_bin           line's prediction
# X(3872): signal region +-10 MeV (86% of the MC peak at pT > 10 GeV), Punzi and training sidebands 25-50 MeV off the peak
# on both sides, where the background shares the m_pipi of the signal; the sculpting line over 3.75-4.00 GeV outside
# +-25 MeV, R_gap from 20 MeV. B mesons: the MC peak holds 68% within 20 MeV (B+, B0; Bs 14 MeV), so the window is about
# 2 sigma. Training sidebands 65-235 MeV off the peak: wide, for a smooth background with many candidates, and close, for
# a background like the one under the peak; the signal MC there (B+ 1.4%, Bs 0.6%, B0 3.7%) is negligible next to the
# DATA. The Punzi background comes from 100-200 MeV, where the signal MC is 0.27% (B+), 0.08% (Bs) and 1.16% (B0, its
# broad tail). B+: only the high side, for the training and for the Punzi background, because the low one holds
# partially reconstructed B decays (lost particles land below the peak).
MASS = {
    "ntmix": {
        "peak": X3872_MASS,
        "punzi_half_width": 0.010, "punzi_sideband_start": 0.025, "punzi_sideband_width": 0.025, "punzi_sides": (-1, 1),
        "training_sidebands": ((X3872_MASS - 0.050, X3872_MASS - 0.025), (X3872_MASS + 0.025, X3872_MASS + 0.050)),
        "data_range": (3.60, 4.00),
        "sculpting_range": (3.75, 4.00), "sculpting_excluded": (X3872_MASS - 0.025, X3872_MASS + 0.025), "sculpting_gap": 0.020,
        "sculpting_bin": 0.005,
    },
    "ntKp": {
        "peak": BU_MASS,
        "punzi_half_width": 0.040, "punzi_sideband_start": 0.10, "punzi_sideband_width": 0.10, "punzi_sides": (1,),
        "training_sidebands": ((BU_MASS + 0.065, BU_MASS + 0.235),),
        "data_range": (BU_MASS - 0.35, BU_MASS + 0.35),
        "sculpting_range": (BU_MASS - 0.35, BU_MASS + 0.35), "sculpting_excluded": (BU_MASS - 0.065, BU_MASS + 0.065),
        "sculpting_gap": 0.050, "sculpting_bin": 0.010,
    },
    "ntphi": {
        "peak": BS_MASS,
        "punzi_half_width": 0.025, "punzi_sideband_start": 0.10, "punzi_sideband_width": 0.10, "punzi_sides": (-1, 1),
        "training_sidebands": ((BS_MASS - 0.235, BS_MASS - 0.065), (BS_MASS + 0.065, BS_MASS + 0.235)),
        "data_range": (BS_MASS - 0.35, BS_MASS + 0.35),
        "sculpting_range": (BS_MASS - 0.35, BS_MASS + 0.35), "sculpting_excluded": (BS_MASS - 0.065, BS_MASS + 0.065),
        "sculpting_gap": 0.035, "sculpting_bin": 0.010,
    },
    "ntKstar": {
        "peak": BD_MASS,
        "punzi_half_width": 0.040, "punzi_sideband_start": 0.10, "punzi_sideband_width": 0.10, "punzi_sides": (-1, 1),
        "training_sidebands": ((BD_MASS - 0.235, BD_MASS - 0.065), (BD_MASS + 0.065, BD_MASS + 0.235)),
        "data_range": (BD_MASS - 0.35, BD_MASS + 0.35),
        "sculpting_range": (BD_MASS - 0.35, BD_MASS + 0.35), "sculpting_excluded": (BD_MASS - 0.065, BD_MASS + 0.065),
        "sculpting_gap": 0.050, "sculpting_bin": 0.010,
    },
}


# =============================================================================
# Merged samples
# =============================================================================

# The ntmix flat files of each data set, by INPUTS key: flat_ntmix_<sample>_<suffix>.root, with the private MC in
# *_private.root and the PbPb23 official + private MC merged in merged_tmp/*_merged.root. PbPb18: the legacy Run 2 flat
# files, with EvtNo added (the events counted in file order).
X_SUFFIXES = {"data": "DATA", "signal": "MC_X3872", "signal_nonprompt": "MC_X3872_nonPrompt", "spectator": "MC_PSI2S",
              "spectator_nonprompt": "MC_PSI2S_nonPrompt"}
X_FLAT_FILES = {
    "PbPb18": {key: f"{FLAT}/X3872/legacy_run2/REflated_EvtNo/flat_ntmix_PbPb18_{suffix}.root" for key, suffix in X_SUFFIXES.items()},
    "PbPb23": {key: f"{FLAT}/X3872/PbPb23/flat_ntmix_PbPb23_DATA.root" if key == "data" else
               f"{FLAT}/X3872/merged_tmp/flat_ntmix_PbPb23_{suffix}_merged.root" for key, suffix in X_SUFFIXES.items()},
    **{year: {key: f"{FLAT}/X3872/{year}/flat_ntmix_{year}_{suffix}{'' if key == 'data' else '_private'}.root" for key, suffix in X_SUFFIXES.items()}
       for year in ("PbPb24", "PbPb25", "PbPb26")},
    "ppRef24": {key: f"{FLAT}/X3872/ppRef24/flat_ntmix_ppRef_{suffix}{'' if key == 'data' else '_private'}.root" for key, suffix in X_SUFFIXES.items()},
}
X_MERGED_FLAT = "/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection/merged_flat/ntmix"

# The dimuon mass window of the 2018 preselection, |m_mumu - m_J/psi| < 0.05, on the invariant mass of the two muons
# built from them (E = sqrt(pT^2 cosh^2 eta + m_mu^2)) in the ROOT syntax of the cuts.
MUON_ENERGY = "sqrt(Bmu{i}pt*Bmu{i}pt*cosh(Bmu{i}eta)*cosh(Bmu{i}eta) + %.9f)" % MUON_MASS ** 2
MUMU_MASS = (f"sqrt(2*{MUON_MASS ** 2:.9f} + 2*({MUON_ENERGY.format(i=1)}*{MUON_ENERGY.format(i=2)}"
             " - Bmu1pt*Bmu2pt*(cos(Bmu1phi - Bmu2phi) + sinh(Bmu1eta)*sinh(Bmu2eta))))")
MUMU_CUT = f"(abs({MUMU_MASS} - {JPSI_MASS}) < 0.05)"
# PbPb1826 joins the PbPb18 flat files, which carry the 2018 preselection, to the Run 3 ones, whose rows get the parts of
# it the Run 3 flat files reproduce: the dimuon window MUMU_CUT (keeps ~88% of the DATA, ~91% of the MC at 15-50 GeV),
# soft muon ID (99.5%) and acceptance (100%) of both muons, and on the DATA only CentBin <= 90 (100%). Not reproducible:
# the trigger matching of both muons (Bmu isTriggered is always 0 in Run 3 PbPb) and the track hits >= 11 (Run 3 stores
# layers).
X_RUN2_CUTS_ON_RUN3 = f"{MUMU_CUT} && (Bmu1SoftMuID > 0) && (Bmu2SoftMuID > 0) && (Bmu1isAcc > 0) && (Bmu2isAcc > 0)"
# The merged samples (merged_flat/ntmix/merge_ntmix.py <sample>), per INPUTS key the candidate tree of every year of
# years (its flat files) after cut, the loosest pre-cut of the cases that read the sample (the DATA also inside the
# data_range of ntmix), and the extra cuts of the year (all rows, DATA rows), with the branches every year has and
# DATAyear or MCsample (the index of the MC sample in mc_lumi). The MC by luminosity at generator level: the
# pThatreweight of each MC sample scaled so that its generated candidates in gen_fiducial sum to L_year / sum L, with
# the recorded (muon) luminosities mc_lumi (/nb). files: the merged files.
X_MERGES = {
    "PbPb1826": {"cut": "((Bpt > 15) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.15) && (Bchi2Prob > 0.1)",
                 "files": {key: f"{X_MERGED_FLAT}/PbPb1826_15pt_y24_10chi2P_Q015/flat_ntmix_PbPb1826_{suffix}.root" for key, suffix in X_SUFFIXES.items()},
                 "years": {year: X_FLAT_FILES[year] for year in ("PbPb18", "PbPb23", "PbPb24", "PbPb25", "PbPb26")},
                 "extra": {"PbPb18": ("", ""), **{year: (X_RUN2_CUTS_ON_RUN3, "(CentBin <= 90)") for year in ("PbPb23", "PbPb24", "PbPb25", "PbPb26")}},
                 "mc_lumi": {"PbPb18": 1.7, "PbPb23": 1.72, "PbPb24": 1.67, "PbPb25": 2.31, "PbPb26": 2.55},
                 "gen_fiducial": "(Gpt > 15) && (Gpt < 50) && (abs(Gy) < 2.4)"},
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
# Per case
# =============================================================================

# files: the flat file of every input of the tree (INPUTS). pre_cut: ROOT syntax (&& for AND, || for OR), the candidates
# every training, check and scored-sample cut starts from. pt_bins: the pT bins of optimalCUT_X_punzi.C, inside the pT
# range of the pre-cut (the inclusive bin is always added). They set where the working point of the selection changes
# (every fit applies the working point of each bin in that bin, fitER/fit_inputs.sh), so the Acc x Eff maps keep them on
# edges (effER/aux/uti.h, GetAccEffSetup). They are not the analysis bins: the bins of the fits are defined in fitER
# (fit_inputs.sh, fit_bins). A case may also set any per-tree setting (MASS, inputs) for itself.
# ntmix: the merged samples (X_MERGES), |y| < 2.4, Q < 0.15 (BQvalue = Bmass - m_J/psi - m_pipi); PbPb2326 (Run 3) and
# ppRef at pT 10-50 GeV with Bchi2Prob > 0.05, PbPb1826 (Run 2 + Run 3) at pT 15-50 GeV with the Bchi2Prob > 0.10 of the
# 2018 flat files. B mesons: the DATA of each PbPb year with the PbPb23 MC and ppRef B+ with its own, scored by an
# external XGBoost (optimalCUT_X_punzi.C reads their files by path, tag xgb_external).
B_PRE_CUT = "((Bpt > 7.5) && (Bpt < 50)) && (abs(By) < 2.4) && (Bchi2Prob > 0.05)"
B_PT_BINS = [7.5, 12.5, 17.5, 22.5, 50.0]
CASES = {
    "ntmix": {
        "PbPb2326_10pt_y24_5chi2P_Q015": {"files": X_MERGES["PbPb2326"]["files"], "pt_bins": [10.0, 15.0, 20.0, 50.0],
                                          "pre_cut": "((Bpt > 10) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.15) && (Bchi2Prob > 0.05)"},
        "ppRef_10pt_y24_5chi2P_Q015": {"files": X_MERGES["ppRef"]["files"], "pt_bins": [10.0, 15.0, 20.0, 50.0],
                                       "pre_cut": "((Bpt > 10) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.15) && (Bchi2Prob > 0.05)"},
        "PbPb1826_15pt_y24_10chi2P_Q015": {"files": X_MERGES["PbPb1826"]["files"], "pt_bins": [15.0, 20.0, 50.0],
                                           "pre_cut": X_MERGES["PbPb1826"]["cut"]},
    },
    **{tree: {year: {"files": {"data": f"{FLAT}/Bmesons/{year}/flat_{tree}_{year}_DATA.root",
                               "signal": f"{FLAT}/Bmesons/PbPb23/flat_{tree}_PbPb23_MC.root"},
                     "pre_cut": B_PRE_CUT, "pt_bins": B_PT_BINS}
              for year in ("PbPb23", "PbPb24", "PbPb25", "PbPb26")}
       for tree in ("ntKp", "ntphi", "ntKstar")},
}
CASES["ntKp"]["ppRef"] = {"files": {"data": f"{FLAT}/Bmesons/ppRef/flat_ntKp_ppRef_DATA.root",
                                    "signal": f"{FLAT}/Bmesons/ppRef/flat_ntKp_ppRef_MC.root"},
                          "pre_cut": B_PRE_CUT, "pt_bins": B_PT_BINS}

# The psi(2S) twin of every ntmix case, <case>_psi2s: its DATA, pre-cut and pT bins, with the prompt psi(2S) MC as the
# signal (the X(3872) MC scored alongside) and the mass regions around the psi(2S): signal region +-7.5 MeV (87% of the
# MC peak at pT > 10 GeV), Punzi and training sidebands 25-50 MeV off the peak on both sides, the sculpting line over
# 3.60-3.80 GeV outside +-25 MeV, R_gap from 15 MeV.
X_PSI2S = {
    "inputs": {"data": ("ntmix", "DATA", "DATA"), "signal": ("ntmix_PSI2S", "MC_PSI2S", "prompt psi(2S) MC"),
               "signal_nonprompt": ("ntmix_PSI2S", "MC_PSI2S_NONPROMPT", "nonprompt psi(2S) MC"),
               "spectator": ("ntmix_X3872", "MC_X3872", "prompt X(3872) MC"),
               "spectator_nonprompt": ("ntmix_X3872", "MC_X3872_NONPROMPT", "nonprompt X(3872) MC")},
    "peak": PSI2S_MASS,
    "punzi_half_width": 0.0075,
    "training_sidebands": ((PSI2S_MASS - 0.050, PSI2S_MASS - 0.025), (PSI2S_MASS + 0.025, PSI2S_MASS + 0.050)),
    "sculpting_range": (3.60, 3.80), "sculpting_excluded": (PSI2S_MASS - 0.025, PSI2S_MASS + 0.025), "sculpting_gap": 0.015,
}
CASES["ntmix"].update({
    f"{name}_psi2s": {**entry, **X_PSI2S,
                      "files": {"data": entry["files"]["data"], "signal": entry["files"]["spectator"],
                                "signal_nonprompt": entry["files"]["spectator_nonprompt"],
                                "spectator": entry["files"]["signal"], "spectator_nonprompt": entry["files"]["signal_nonprompt"]}}
    for name, entry in list(CASES["ntmix"].items())})
# The psi(2S)-trained PbPb1826 selection takes one inclusive working point: at 15-20 GeV its Punzi FOM is flat, and the
# background of that bin swamps the fits of 15-50 GeV.
CASES["ntmix"]["PbPb1826_15pt_y24_10chi2P_Q015_psi2s"]["pt_bins"] = [15.0, 50.0]

# =============================================================================
# Shared by every case
# =============================================================================

MC_WEIGHT_BRANCH = "pThatreweight"

# k-fold training: candidate fold = EvtNo % K_FOLDS (every candidate of an event in one fold). Model k is tested on fold
# k, validated on fold k + 1 and trained on the others; every candidate gets the score of the model that never saw it.
K_FOLDS = 5

# The Punzi FOM e_S / S_min(B) of optimalCUT_X_punzi.C and ml_fom.punzi_curve, with a = PUNZI_A, b = PUNZI_B and B the
# background in the Punzi window estimated from its sidebands (MASS).
PUNZI_A = 5.0
PUNZI_B = 2.0
# The Punzi maximum is searched only among cuts that keep at least this many sideband candidates: with
# fewer, B rests on a handful of candidates and an empty tail wins by chance.
PUNZI_MIN_BACKGROUND = 10.0

# =============================================================================
# Experts (experts/): NN, XGB and QSVM, each tuned with Optuna and trained per case, strategy (feature: target MC
# against the target's DATA sidebands; cwola: the target's DATA signal region against its sidebands) and target
# (X3872, or PSI2S through the case's "_psi2s" twin)
# =============================================================================

EXPERT_CASES = ["PbPb2326_10pt_y24_5chi2P_Q015", "ppRef_10pt_y24_5chi2P_Q015"]
# The inputs of every expert, per strategy (BtrkMaxDxy: ml_samples.DERIVED). CWoLa goes without the track displacement:
# its signal region holds the prompt and the nonprompt signal, and with it the experts would select the nonprompt one.
EXPERT_FEATURES = {"feature": ["BtrkLeadPt", "BtrkSubPt", "BtrkMaxdR", "BtrkMaxDxy", "Bujpt"], "cwola": ["BtrkLeadPt", "BtrkSubPt", "BtrkMaxdR", "Bujpt"]}
# Label 1 weighs this many times label 0 in every loss and classifier metric (the weights have mean 1).
EXPERT_SIGNAL_WEIGHT = 2.0
# Optuna trials per expert, and the time limit of a tuning job (no new trial starts after it).
EXPERT_TRIALS = {"nn": 100, "xgb": 150, "qsvm": 100}
EXPERT_TUNE_HOURS = 18
# QSVM: training rows (the kernel costs N^2; half per class, the same N in the tuning and the final training) and
# the validation rows of its Platt scaling.
QSVM_TRAIN_N = 10000
QSVM_PLATT_N = 50000
# The experts the stacking (experts/combine.py) takes.
EXPERT_COMBINE = ["nn", "xgb", "qsvm"]
