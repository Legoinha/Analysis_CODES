"""Settings of the ML selection: the only file to edit by hand.

Every tool reads it: the skims (scripts/make_skims.py), the NN and XGB trainings and the figures of
merit (methods/ML_common), the feature study (scripts/feature_study.py), the scans
(scripts/fresh_ML_scan.sh, scripts/train_best_ML.sh) and correlations/correlation_dataMC.py. TMVA
and optimalCUT_X_punzi.C read its C++ copy, methods/ML_tmva/ml_settings.h, which make_skims.py,
feature_study.py, fresh_ML_scan.sh and train_best_ML.sh write again from this file when they start
(ml_samples.write_cpp_settings).

A case is one candidate tree in one data set, named "<tree>/<year>": ntmix/PbPb23, ntKp/ppRef, ...
Its skims, feature studies and scored samples live in <folder>/<tree>/<year>/. The settings below
are keyed by tree (they hold for every year of it) or, in CASES, by tree and year. Only the cases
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

# The inputs of a case: key -> (tree in the flat file, kind, label). The kind tags the skim and
# scored files. data: the background (DATA in the training sidebands) and every DATA check;
# signal: the MC the classifier is trained on (pThat-weighted); every other key is a spectator,
# an MC sample whose efficiency at the working point is reported. A case may set its own (the
# psi(2S)-driven cases).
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

# Production classifier inputs, one line per tree (feature_study.py adopt rewrites the line). A name
# ending in _log is log10 of the flat branch, and a name of ml_samples.DERIVED is computed from flat branches
# (ml_samples.add_computed_features, in the skims and when scoring). The B mesons use one set of inputs, the
# production features and the feature-study pool alike: the pointing angle, the vertex probability, the
# decay-length and track-1 impact-parameter significances, track-1 pT and Delta R, and the J/psi eta.
# Balpha, the decay-length significance and the track pT span 1-4 decades (Balpha: signal 0.0005-2.4
# rad, DATA up to pi): the NN takes them as log10; XGBoost bins every input by its quantiles, so log10
# changes nothing for it.
# Bnorm_trk1Dxy is signed (symmetric), so it stays as it is.
FEATURES = {
    "ntmix": ["Btrk1dR", "Btrk2Pt", "Bmu1pt", "Bmu2pt", "BtrkPtimb", "Bmu1eta", "Bmu2eta", "Bujeta", "Btktketa"],
    "ntKp": ["Balpha_log", "Bchi2Prob", "Bnorm_svpvDistance_2D_log", "Bnorm_trk1Dxy", "Btrk1Pt_log", "Bujeta", "Btrk1dR"],
    "ntphi": ["Balpha_log", "Bchi2Prob", "Bnorm_svpvDistance_2D_log", "Bnorm_trk1Dxy", "Btrk1Pt_log", "Bujeta", "Btrk1dR"],
    "ntKstar": ["Balpha_log", "Bchi2Prob", "Bnorm_svpvDistance_2D_log", "Bnorm_trk1Dxy", "Btrk1Pt_log", "Bujeta", "Btrk1dR"],
}

# Feature study: the inputs of fullPOOL/all (every one at once). The B mesons take their production set
# (FEATURES) with, for the two-track Bs and B0, the pT-leading track pT and the largest track Delta R instead
# of those of track 1; B+ has one track.
POOL = {
    "ntmix": ["BtrkLeadPt", "BtrkSubPt", "BtrkMaxdR", "BmuLeadPt", "Bpt", "BmuMaxdR"],
    "ntKp": ["Balpha_log", "Bchi2Prob", "Bnorm_svpvDistance_2D_log", "Bnorm_trk1Dxy", "Btrk1Pt_log", "Bujeta", "Btrk1dR"],
    "ntphi": ["Balpha_log", "Bchi2Prob", "Bnorm_svpvDistance_2D_log", "Bnorm_trk1Dxy", "BtrkLeadPt_log", "Bujeta", "BtrkMaxdR"],
    "ntKstar": ["Balpha_log", "Bchi2Prob", "Bnorm_svpvDistance_2D_log", "Bnorm_trk1Dxy", "BtrkLeadPt_log", "Bujeta", "BtrkMaxdR"],
}

# Feature study: the fixed input sets of each tree, the candidates the study trains, as fullPOOL/<name> next
# to fullPOOL/all (each with its trimmed version, fullPOOL/<name>/trimmed); the only place their inputs are
# written (the skims carry them: make the skims again after a change). X(3872), prompt selection: no
# displacement input (Balpha, decay length, impact parameters), which would separate the nonprompt signal from
# the prompt one; no vertex probability (Bchi2Prob: its MC modelling is not trusted). The J/psi side is the
# same in signal and background (a real J/psi with two tracks), so the inputs describe the pions and how they
# share the momentum. No input that is a function of others of its set: never BQvalue with Btktkmass (with
# the J/psi mass they give Bmass), never BtrkPtimb with both track pT or both track pT fractions (it is
# (Lead - Sub) / (Lead + Sub) of either).
#   prod    raw track Delta R and pT, the reference: a cut on them keeps far less signal at 10 GeV than at 20
#   ratio   dimensionless: track and pipi pT fractions, Delta R x Bpt / m_X (ml_samples.DERIVED)
#   phys    the decay: Q value (the rho line shape at the end of the pipi spectrum), J/psi helicity angle,
#           leading-track pT fraction, smaller track Delta R x Bpt / m_X
#   inter   the pipi system: Q value, its pT fraction, its Delta R to the J/psi x Bpt / m_X, the J/psi and
#           pipi helicity angles
#   legacy  track 1 Delta R, track 1 and track 2 pT: the inputs of earlier rounds that worked, kept as a reference
FEATURE_SETS = {
    "ntmix": {
        "prod": ["BtrkMaxdR", "BtrkMindR", "BtrkPtimb", "BtrkLeadPt"],
        "ratio": ["BtrkLeadPtFrac", "BtrkSubPtFrac", "BtktkPtFrac", "BtrkMaxdRScaled", "BtrkMindRScaled"],
        "phys": ["BQvalue", "BujCosHel", "BtrkLeadPtFrac", "BtrkMindRScaled"],
        "inter": ["BQvalue", "BtktkPtFrac", "BtktkdRScaled", "BujCosHel", "BtktkCosHel"],
        "legacy": ["Btrk1dR", "Btrk2Pt", "Btrk1Pt"],
    },
    "ntKp": {}, "ntphi": {}, "ntKstar": {},
}

# The classifiers of each tree (feature_study.py runs a study for each). No tree uses TMVA at present.
ML_METHODS = {"ntmix": ("xgb", "nn"), "ntKp": ("xgb", "nn"), "ntphi": ("xgb", "nn"), "ntKstar": ("xgb", "nn")}


# Largest max_depth of the XGBoost scans (XGB_optuna.py draws 2 .. this). The B mesons, with far more
# signal MC and sideband DATA than the X(3872), went to the old cap of 5 in most candidates.
# The range of min_child_weight (the smallest hessian sum of a leaf, log-uniform) of the scans. X(3872)
# at pT > 10: 1% of the signal MC carries half of its weight (training weight ~130-180 each, median 0.04),
# so one candidate gives a leaf a hessian up to ~40; with depth up to 5 and min_child_weight up to 20, 96%
# of the trials failed the overtraining test (train - validation AUC gap ~0.05). Depth 3 and a floor of 20
# keep the trees from isolating a few heavy candidates.
XGB_MAX_DEPTH = {"ntmix": 3, "ntKp": 8, "ntphi": 8, "ntKstar": 8}
XGB_MIN_CHILD_WEIGHT = {"ntmix": (20.0, 500.0), "ntKp": (0.5, 20.0), "ntphi": (0.5, 20.0), "ntKstar": (0.5, 20.0)}

# The mass regions of each tree, in GeV:
#   peak                    the signal mass
#   punzi_half_width        Punzi window |Bmass - peak| < punzi_half_width
#   punzi_sideband_start,   its background: the DATA from start to start + width off the peak, on the
#   punzi_sideband_width,   sides of punzi_sides (-1 below the peak, +1 above), scaled to the window
#   punzi_sides             (the background is counted on all DATA, as optimalCUT_X_punzi.C does)
#   training_sidebands      the background candidates of the training
#   data_range              the DATA of the skims: the sculpting check and the DATA mass plots
#   sculpting_range,        the sculpting line is fitted to the background efficiency in bins of
#   sculpting_excluded,     sculpting_bin over the range outside the excluded window; R_gap is the
#   sculpting_gap,          efficiency from sculpting_gap off the peak to the excluded edges over the
#   sculpting_bin           line's prediction
#   marks                   masses drawn on the DATA mass plots
# X(3872): the MC peak holds 68% within 6 MeV, so +-5 MeV keeps ~60% of it and 15-35 MeV lets only
# ~2% of the window signal into the sidebands. Its training sidebands span 20-100 MeV from the peak. B mesons: the MC peak holds 68% within 20 MeV (B+, B0;
# Bs 14 MeV): the window is about 2 sigma. The training sidebands span 65-235 MeV from the peak: wide, for
# a smooth background with many candidates, and close, for a background like the one under the peak
# (after a tight cut the B+ background falls ~10x from the peak to 200-300 MeV) that leaves less room to
# learn the mass (R_gap 1.43 +- 0.12, Bs XGB with 200-300 MeV); the signal MC there (B+ 1.4%, Bs 0.6%,
# B0 3.7%) is negligible next to the DATA before any cut. The Punzi background, counted after the cut
# when little background is left, comes from 100-200 MeV, where the signal MC is 0.27% (B+), 0.08% (Bs)
# and 1.16% (B0, its broad tail). The sculpting line excludes the gap between the training sidebands, as
# for the X(3872); R_gap is measured from sculpting_gap to it. B+: only the
# high side, for the training and for the Punzi background, because the low one holds partially
# reconstructed B decays (lost particles land below the peak).
MASS = {
    "ntmix": {
        "peak": X3872_MASS,
        "punzi_half_width": 0.005, "punzi_sideband_start": 0.015, "punzi_sideband_width": 0.02, "punzi_sides": (-1, 1),
        "training_sidebands": ((X3872_MASS - 0.100, X3872_MASS - 0.020), (X3872_MASS + 0.020, X3872_MASS + 0.100)),
        "data_range": (3.60, 4.00),
        "sculpting_range": (3.75, 4.00), "sculpting_excluded": (3.85, 3.89), "sculpting_gap": 0.011, "sculpting_bin": 0.005,
        "marks": {"X(3872)": X3872_MASS, "$\\psi$(2S)": PSI2S_MASS},
    },
    "ntKp": {
        "peak": BU_MASS,
        "punzi_half_width": 0.040, "punzi_sideband_start": 0.10, "punzi_sideband_width": 0.10, "punzi_sides": (1,),
        "training_sidebands": ((BU_MASS + 0.065, BU_MASS + 0.235),),
        "data_range": (BU_MASS - 0.35, BU_MASS + 0.35),
        "sculpting_range": (BU_MASS - 0.35, BU_MASS + 0.35), "sculpting_excluded": (BU_MASS - 0.065, BU_MASS + 0.065),
        "sculpting_gap": 0.050, "sculpting_bin": 0.010,
        "marks": {"B$^+$": BU_MASS},
    },
    "ntphi": {
        "peak": BS_MASS,
        "punzi_half_width": 0.025, "punzi_sideband_start": 0.10, "punzi_sideband_width": 0.10, "punzi_sides": (-1, 1),
        "training_sidebands": ((BS_MASS - 0.235, BS_MASS - 0.065), (BS_MASS + 0.065, BS_MASS + 0.235)),
        "data_range": (BS_MASS - 0.35, BS_MASS + 0.35),
        "sculpting_range": (BS_MASS - 0.35, BS_MASS + 0.35), "sculpting_excluded": (BS_MASS - 0.065, BS_MASS + 0.065),
        "sculpting_gap": 0.035, "sculpting_bin": 0.010,
        "marks": {"B$_s^0$": BS_MASS},
    },
    "ntKstar": {
        "peak": BD_MASS,
        "punzi_half_width": 0.040, "punzi_sideband_start": 0.10, "punzi_sideband_width": 0.10, "punzi_sides": (-1, 1),
        "training_sidebands": ((BD_MASS - 0.235, BD_MASS - 0.065), (BD_MASS + 0.065, BD_MASS + 0.235)),
        "data_range": (BD_MASS - 0.35, BD_MASS + 0.35),
        "sculpting_range": (BD_MASS - 0.35, BD_MASS + 0.35), "sculpting_excluded": (BD_MASS - 0.065, BD_MASS + 0.065),
        "sculpting_gap": 0.050, "sculpting_bin": 0.010,
        "marks": {"B$^0$": BD_MASS},
    },
}

# DATA in the skims: every candidate in the training sidebands (which hold the Punzi sidebands), and 1 in
# DATA_THINNING of the others inside data_range (the only DATA the selection uses). Training and the Punzi
# background use only the sidebands; the others serve the NN mass penalty, the sculpting check and the mass
# plots, which count each of them DATA_THINNING times (ml_fom.data_weights). The B0 DATA holds ~55M candidates
# per year in its +-350 MeV window, ~16M of them in the sidebands.
DATA_THINNING = {"ntmix": 1, "ntKp": 10, "ntphi": 10, "ntKstar": 10}

# =============================================================================
# Per case
# =============================================================================

# files: the flat file of every input of the tree (INPUTS). PbPb24 has no MC of its own: its DATA is
# paired with the PbPb23 MC. ppRef: only B+ so far (its Bs and B0 MC have no pThatreweight).
# ntmix Run 3: four regions, <year>_<region> (X_REGIONS), with the Q-value cut X_Q_CUT (BQvalue = Bmass -
# m_J/psi - m_pipi, so at the X(3872) peak m_pipi > 0.625 GeV: the rho, 99.6% of the X(3872) MC; the DATA
# background efficiency falls smoothly with the mass, no peak) and without it (<year>_<region>_noQ: BQvalue is
# then an input of the phys and inter sets). No Bchi2Prob cut beyond the flattening's 0.005:
#   PbPb23            PbPb23 DATA with the PbPb23 official + private MC merged
#   PbPb24, PbPb25,   the DATA of the year with its private MC
#   ppRef
#   PbPb26            PbPb26 DATA with the PbPb25 private MC (no 2026 MC)
#   <year>_mcall      PbPb23, PbPb24, PbPb25, PbPb26 DATA, each with every PbPb MC merged (PbPb23 official + private,
#                     PbPb24 and PbPb25 private)
#   PbPb2326          PbPb23, PbPb24, PbPb25 and PbPb26 DATA merged (after the loosest region pre-cut, inside the
#                     data_range, branch DATAyear), with the PbPb MC merged by luminosity: the pThatreweight
#                     of each year times L_year / sum L, with the recorded (muon) luminosities 1.72 (2023),
#                     1.67 (2024) and 2.31 + 2.55 (2025 MC, for 2025 and 2026) /nb
# Merged MC: in each pThat range pThatreweight = 1 / sum_s 1 / w_s (the luminosities add), branch MCsample.
# The merged files (X3872/merged_tmp/) are built by a scratch script and deleted once the skims are made, but for the
# PbPb23 ones: the scored PbPb23 samples point to them (input_file), the generator tree of Acc x Eff and the MC of the
# event weights (rebuilt 2026-11-22, identical to the scored candidates).
# All: production features X_INPUTS_2025, feature-study pool X_POOL_2025 (the inputs of the ratio, phys and
# inter sets), XGBoost limits X_XGB_2025.
# pre_cut: ROOT syntax (&& for AND, || for OR), the candidates every training, check and scored-sample
# cut starts from. The skims carry it: after a change, python3 scripts/make_skims.py --tree <tree>
# --year <year>. PbPb18: the legacy flat files hold only Bchi2Prob > 0.10; the cut is kept explicit. They hold no
# event number: REflated_EvtNo/ are copies with EvtNo, the events counted in file order (the candidates of one
# event are contiguous and share the primary vertex; 2026-11-14 scratch script).
# pt_bins: the pT bins of optimalCUT_X_punzi.C, inside the pT range of the pre-cut (the inclusive
# bin is always added). They set where the working point of the selection changes (every fit applies the working point
# of each bin in that bin, fitER/fit_inputs.sh), so the Acc x Eff maps keep them on edges (effER/aux/uti.h,
# GetAccEffSetup). They are not the analysis bins: the bins of the fits are defined in fitER (fit_inputs.sh, fit_bins).
# A case may also set any per-tree setting (features, pool, ...) for itself.
X_PbPb18 = f"{FLAT}/X3872/legacy_run2/REflated_EvtNo/flat_ntmix_PbPb18"
X_PbPb23_MC = f"{FLAT}/X3872/merged_tmp/flat_ntmix_PbPb23_MC"
X_PbPb23_MC_FILES = {"signal": f"{X_PbPb23_MC}_X3872_merged.root", "signal_nonprompt": f"{X_PbPb23_MC}_X3872_nonPrompt_merged.root",
                     "spectator": f"{X_PbPb23_MC}_PSI2S_merged.root", "spectator_nonprompt": f"{X_PbPb23_MC}_PSI2S_nonPrompt_merged.root"}
X_PbPb24_MC = f"{FLAT}/X3872/PbPb24/flat_ntmix_PbPb24_MC"
X_PbPb24_MC_FILES = {"signal": f"{X_PbPb24_MC}_X3872_private.root", "signal_nonprompt": f"{X_PbPb24_MC}_X3872_nonPrompt_private.root",
                     "spectator": f"{X_PbPb24_MC}_PSI2S_private.root", "spectator_nonprompt": f"{X_PbPb24_MC}_PSI2S_nonPrompt_private.root"}
X_PbPb25_MC = f"{FLAT}/X3872/PbPb25/flat_ntmix_PbPb25_MC"
X_PbPb25_MC_FILES = {"signal": f"{X_PbPb25_MC}_X3872_private.root", "signal_nonprompt": f"{X_PbPb25_MC}_X3872_nonPrompt_private.root",
                     "spectator": f"{X_PbPb25_MC}_PSI2S_private.root", "spectator_nonprompt": f"{X_PbPb25_MC}_PSI2S_nonPrompt_private.root"}
X_ppRef_MC = f"{FLAT}/X3872/ppRef24/flat_ntmix_ppRef_MC"
X_ppRef_MC_FILES = {"signal": f"{X_ppRef_MC}_X3872_private.root", "signal_nonprompt": f"{X_ppRef_MC}_X3872_nonPrompt_private.root",
                    "spectator": f"{X_ppRef_MC}_PSI2S_private.root", "spectator_nonprompt": f"{X_ppRef_MC}_PSI2S_nonPrompt_private.root"}
X_PbPbAll_MC = f"{FLAT}/X3872/merged_tmp/flat_ntmix_PbPbAll_MC"
X_PbPbAll_MC_FILES = {"signal": f"{X_PbPbAll_MC}_X3872_merged.root", "signal_nonprompt": f"{X_PbPbAll_MC}_X3872_nonPrompt_merged.root",
                      "spectator": f"{X_PbPbAll_MC}_PSI2S_merged.root", "spectator_nonprompt": f"{X_PbPbAll_MC}_PSI2S_nonPrompt_merged.root"}
X_PbPb2326 = f"{FLAT}/X3872/merged_tmp/flat_ntmix_PbPb2326"
X_PbPb2326_MC_FILES = {"signal": f"{X_PbPb2326}_MC_X3872_lumi.root", "signal_nonprompt": f"{X_PbPb2326}_MC_X3872_nonPrompt_lumi.root",
                       "spectator": f"{X_PbPb2326}_MC_PSI2S_lumi.root", "spectator_nonprompt": f"{X_PbPb2326}_MC_PSI2S_nonPrompt_lumi.root"}
X_REGIONS = {"pt10y24": ("((Bpt > 10) && (Bpt < 50)) && (abs(By) < 2.4)", [10.0, 15.0, 50.0]),
             "pt15y16": ("((Bpt > 15) && (Bpt < 50)) && (abs(By) < 1.6)", [15.0, 50.0]),
             "pt10y16": ("((Bpt > 10) && (Bpt < 50)) && (abs(By) < 1.6)", [10.0, 15.0, 50.0]),
             "pt10y12": ("((Bpt > 10) && (Bpt < 50)) && (abs(By) < 1.2)", [10.0, 15.0, 50.0])}
X_Q_CUT = "(BQvalue < 0.15)"
# The private MC: N_eff 13-15% of the candidates (PbPb23 official: 3%), so the X(3872) caps are loosened a bit.
X_XGB_2025 = {"xgb_max_depth": 4, "xgb_min_child_weight": (5.0, 200.0)}
X_INPUTS_2025 = ["Btrk1dR", "Btrk2Pt", "Btrk1Pt", "Bmu1pt", "Bujeta"]
X_POOL_2025 = ["BtrkLeadPtFrac", "BtrkSubPtFrac", "BtktkPtFrac", "BtrkMaxdRScaled", "BtrkMindRScaled",
               "BQvalue", "BujCosHel", "BtktkdRScaled", "BtktkCosHel"]
B_PRE_CUT = "((Bpt > 7.5) && (Bpt < 50)) && (abs(By) < 2.4) && (Bchi2Prob > 0.05)"
B_PT_BINS = [7.5, 12.5, 17.5, 22.5, 50.0]
# PbPb B mesons: the DATA of each year with the PbPb23 MC, scored by an external XGBoost (optimalCUT_X_punzi.C reads its
# files by path, tag xgb_external).
B_PBPB_YEARS = ("PbPb23", "PbPb24", "PbPb25", "PbPb26")
CASES = {
    "ntmix": {
        "PbPb18": {
            "files": {"data": f"{X_PbPb18}_DATA.root", "signal": f"{X_PbPb18}_MC_X3872.root",
                      "signal_nonprompt": f"{X_PbPb18}_MC_X3872_nonPrompt.root", "spectator": f"{X_PbPb18}_MC_PSI2S.root",
                      "spectator_nonprompt": f"{X_PbPb18}_MC_PSI2S_nonPrompt.root"},
            "pre_cut": "((Bpt > 15) && (Bpt < 50)) && (abs(By) < 1.6) && (BQvalue < 0.15) && (Bchi2Prob > 0.10)",
            "pt_bins": [15.0, 50.0],
        },
        **{f"{year}_{region}{q}": {"files": {"data": data, **mc}, "pt_bins": pt_bins,
                                   "pre_cut": cut if q else f"{cut} && {X_Q_CUT}",
                                   "features": X_INPUTS_2025, "pool": X_POOL_2025, **X_XGB_2025}
           for year, data, mc in (("PbPb23", f"{FLAT}/X3872/PbPb23/flat_ntmix_PbPb23_DATA.root", X_PbPb23_MC_FILES),
                                  ("PbPb24", f"{FLAT}/X3872/PbPb24/flat_ntmix_PbPb24_DATA.root", X_PbPb24_MC_FILES),
                                  ("PbPb25", f"{FLAT}/X3872/PbPb25/flat_ntmix_PbPb25_DATA.root", X_PbPb25_MC_FILES),
                                  ("PbPb26", f"{FLAT}/X3872/PbPb26/flat_ntmix_PbPb26_DATA.root", X_PbPb25_MC_FILES),
                                  ("ppRef", f"{FLAT}/X3872/ppRef24/flat_ntmix_ppRef_DATA.root", X_ppRef_MC_FILES),
                                  ("PbPb2326", f"{X_PbPb2326}_DATA.root", X_PbPb2326_MC_FILES),
                                  *((f"{y}_mcall", f"{FLAT}/X3872/{y}/flat_ntmix_{y}_DATA.root", X_PbPbAll_MC_FILES)
                                    for y in ("PbPb23", "PbPb24", "PbPb25", "PbPb26")))
           for region, (cut, pt_bins) in X_REGIONS.items() for q in ("", "_noQ")},
    },
    **{tree: {year: {"files": {"data": f"{FLAT}/Bmesons/{year}/flat_{tree}_{year}_DATA.root",
                               "signal": f"{FLAT}/Bmesons/PbPb23/flat_{tree}_PbPb23_MC.root"},
                     "pre_cut": B_PRE_CUT, "pt_bins": B_PT_BINS}
              for year in B_PBPB_YEARS}
       for tree in ("ntKp", "ntphi", "ntKstar")},
}
CASES["ntKp"]["ppRef"] = {"files": {"data": f"{FLAT}/Bmesons/ppRef/flat_ntKp_ppRef_DATA.root",
                                     "signal": f"{FLAT}/Bmesons/ppRef/flat_ntKp_ppRef_MC.root"},
                           "pre_cut": B_PRE_CUT, "pt_bins": B_PT_BINS}

# psi(2S)-driven cases, <PbPb23 case>_psi2s: the PbPb23 cases (same pre-cut, DATA and merged MC) with the
# classifier trained on the prompt psi(2S) MC against the DATA sidebands of the psi(2S); the prompt and
# nonprompt X(3872) MC and the nonprompt psi(2S) MC are spectators (inputs: the INPUTS of the case). The mass
# regions mirror those of the X(3872) (MASS["ntmix"]) around the psi(2S): Punzi window +-5 MeV with sidebands
# 15-35 MeV on both sides, training sidebands 20-80 MeV (the low one from 3.606 GeV, inside data_range), and
# the sculpting line over 3.60-3.80 GeV outside +-20 MeV of the psi(2S), R_gap from 11 MeV.
X_PSI2S_DRIVEN = {
    "inputs": {"data": ("ntmix", "DATA", "DATA"), "signal": ("ntmix_PSI2S", "MC_PSI2S", "prompt psi(2S) MC"),
               "signal_nonprompt": ("ntmix_PSI2S", "MC_PSI2S_NONPROMPT", "nonprompt psi(2S) MC"),
               "spectator": ("ntmix_X3872", "MC_X3872", "prompt X(3872) MC"),
               "spectator_nonprompt": ("ntmix_X3872", "MC_X3872_NONPROMPT", "nonprompt X(3872) MC")},
    "peak": PSI2S_MASS,
    "training_sidebands": ((PSI2S_MASS - 0.080, PSI2S_MASS - 0.020), (PSI2S_MASS + 0.020, PSI2S_MASS + 0.080)),
    "sculpting_range": (3.60, 3.80), "sculpting_excluded": (PSI2S_MASS - 0.020, PSI2S_MASS + 0.020),
}
CASES["ntmix"].update({
    f"{name}_psi2s": {**entry, **X_PSI2S_DRIVEN,
                      "files": {"data": entry["files"]["data"], "signal": entry["files"]["spectator"],
                                "signal_nonprompt": entry["files"]["spectator_nonprompt"],
                                "spectator": entry["files"]["signal"], "spectator_nonprompt": entry["files"]["signal_nonprompt"]}}
    for name, entry in list(CASES["ntmix"].items()) if name.startswith("PbPb23_pt")})

# ppRef down to pT 7.5 GeV (the ppRef MC filter is generated pT > 5 GeV), |y| < 2.4, with a looser Q-value cut
# (BQvalue < 0.20: 94.9% of the X(3872) and 96.6% of the psi(2S) MC within +-20 MeV, against 90.2% and 86.8% at
# 0.15; 1.4x the DATA) as BQvalue is an input, one classifier over 7.5-50 GeV (the 2026-11-08 study per pT bin
# overtrained at 7.5-10 GeV); pt_bins are the analysis bins of the Punzi cuts. No helicity angle (BujCosHel 1.5%, BtktkCosHel 2.4% of the importance, 0 in
# the NN). Sets, a ladder that adds one part of the decay at a time (the pool, fullPOOL/all, is the top rung),
# with two controls:
#   qcore      Q value, leading-track pT fraction, larger track Delta R x Bpt / m_X (single-input AUC 0.58,
#              against 0.51 for the smaller one)
#   qtrack     qcore + the other track: its pT fraction and Delta R x Bpt / m_X
#   qpipi      qtrack + the pipi pT fraction
#   all        qpipi + the pipi Delta R to the J/psi x Bpt / m_X (the pool)
#   core       qcore without the Q value, which then acts only through the pre-cut Q < 0.20
#   <set>_raw  qcore, qtrack and qpipi without the pT scaling (X_RAW): the track and pipi pT instead of their
#              fractions of Bpt, Delta R instead of Delta R x Bpt / m_X
X_RAW = {"BtrkLeadPtFrac": "BtrkLeadPt", "BtrkSubPtFrac": "BtrkSubPt", "BtktkPtFrac": "Btktkpt",
         "BtrkMaxdRScaled": "BtrkMaxdR", "BtrkMindRScaled": "BtrkMindR"}
X_LADDER = {"qcore": ["BQvalue", "BtrkLeadPtFrac", "BtrkMaxdRScaled"]}
X_LADDER["qtrack"] = X_LADDER["qcore"] + ["BtrkSubPtFrac", "BtrkMindRScaled"]
X_LADDER["qpipi"] = X_LADDER["qtrack"] + ["BtktkPtFrac"]
CASES["ntmix"]["ppRef_pt7p5y24"] = {**CASES["ntmix"]["ppRef_pt10y24"],
                                    "pre_cut": "((Bpt > 7.5) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.20)",
                                    "pt_bins": [7.5, 10.0, 15.0, 25.0, 50.0],
                                    "pool": X_LADDER["qpipi"] + ["BtktkdRScaled"],
                                    "sets": {**X_LADDER, "core": ["BtrkLeadPtFrac", "BtrkMaxdRScaled"],
                                             **{f"{name}_raw": [X_RAW.get(f, f) for f in features]
                                                for name, features in X_LADDER.items()}}}
# PbPb23, PbPb24 and PbPb25 with the Q-value cut of ppRef_pt7p5y24 (Q < 0.20), |y| < 2.4, from pT 10 GeV (the PbPb23
# MC holds only 1.4k candidates at 7.5-10 GeV), the DATA and MC of <year>_pt10y24; PbPb18 the same from pT 15 GeV
# (its MC starts at 14.6 GeV; its flat files hold only Bchi2Prob > 0.10). Sets of the 2026-11-14 round (user), by
# part of the decay; leading and subleading in pT, every Delta R to the J/psi (ml_samples.DERIVED):
#   mumu        the muons: leading and subleading pT, smaller and larger Delta R
#   pipi        the pions: leading and subleading pT, Delta R of the leading one
#   rho         the pipi system: pT and Delta R
#   rho_Jpsi    rho + the J/psi pT
#   rho_mumu    rho + the muons of mumu
#   pipi_mumu   pipi + the muons of mumu
#   tracks      the pipi pT, larger and smaller track Delta R, leading track and leading muon pT
#   2018_v1     track 1 and track 2 pT, track 1 Delta R (the 2018 analysis inputs without BtrkPtimb and Bchi2Prob)
#   2018_v2     2018_v1 + Q value
#   2018_v3     2018_v2 + the J/psi pT
#   leading     the leading muon and the leading track: pT and Delta R
#   selected    leading + the pipi pT over the J/psi pT
#   fractions   the pipi and J/psi pT fractions of Bpt, leading over subleading Delta R of the tracks and of the
#               muons, leading track pT over leading muon pT
# all (the pool): every pT and Delta R of the sets, without the Delta R of the leading track and muon (one of the
# larger and smaller ones), the track 1 and 2 inputs of the 2018 sets and the ratios.
# <year>_..._sel2018: the 2018 analysis classifier, its inputs (X_SET_2018, with Bchi2Prob and BtrkPtimb next to
# both track pT, user's choice) and its |y| < 1.6 and Bchi2Prob > 0.10, as the pool (fullPOOL/all) and the
# production inputs (no other candidate).
X_SETS_2026_11 = {
    "mumu": ["BQvalue", "BmuLeadPt", "BmuSubPt", "BmuMindR", "BmuMaxdR"],
    "pipi": ["BQvalue", "BtrkLeadPt", "BtrkSubPt", "BtrkLeaddR"],
    "rho": ["BQvalue", "Btktkpt", "BtktkdR"],
    "rho_Jpsi": ["BQvalue", "Btktkpt", "BtktkdR", "Bujpt"],
    "rho_mumu": ["BQvalue", "Btktkpt", "BtktkdR", "BmuLeadPt", "BmuSubPt", "BmuMindR", "BmuMaxdR"],
    "pipi_mumu": ["BQvalue", "BtrkLeadPt", "BtrkSubPt", "BtrkLeaddR", "BmuLeadPt", "BmuSubPt", "BmuMindR", "BmuMaxdR"],
    "tracks": ["BQvalue", "Btktkpt", "BtrkMaxdR", "BtrkMindR", "BtrkLeadPt", "BmuLeadPt"],
    "2018_v1": ["Btrk1Pt", "Btrk2Pt", "Btrk1dR"],
    "2018_v2": ["BQvalue", "Btrk1Pt", "Btrk2Pt", "Btrk1dR"],
    "2018_v3": ["BQvalue", "Btrk1Pt", "Btrk2Pt", "Btrk1dR", "Bujpt"],
    "leading": ["BQvalue", "BmuLeadPt", "BmuLeaddR", "BtrkLeadPt", "BtrkLeaddR"],
    "selected": ["BQvalue", "BmuLeadPt", "BmuLeaddR", "BtktkUjPtRatio", "BtrkLeadPt", "BtrkLeaddR"],
    "fractions": ["BQvalue", "BtktkPtFrac", "BujPtFrac", "BtrkLeadSubdRRatio", "BmuLeadSubdRRatio", "BtrkMuLeadPtRatio"],
}
X_POOL_2026_11 = ["BQvalue", "Btktkpt", "BtktkdR", "Bujpt", "BtrkLeadPt", "BtrkSubPt", "BtrkMaxdR", "BtrkMindR",
                  "BmuLeadPt", "BmuSubPt", "BmuMaxdR", "BmuMindR"]
X_SET_2018 = ["Btrk1Pt", "Btrk2Pt", "Btrk1dR", "BtrkPtimb", "Bchi2Prob"]
# PbPb2325: the PbPb23, PbPb24 and PbPb25 DATA merged (pT 10-50, |y| < 2.4, Q < 0.20, inside data_range; branch
# DATAyear) with the PbPb MC merged by luminosity as for PbPb2326 (pThatreweight x L_year / sum L, recorded muon
# luminosities 1.72, 1.67 and 2.31 /nb; branch MCsample: 0 PbPb23 official, 1 PbPb23 private, 2 PbPb24, 3 PbPb25).
# The merged files (X3872/PbPb2325/, 2026-11-14 scratch script) are kept: the scored samples carry DATAyear and
# MCsample, for the checks year by year.
X_PbPb2325 = f"{FLAT}/X3872/PbPb2325/flat_ntmix_PbPb2325"
X_PbPb2325_FILES = {"data": f"{X_PbPb2325}_DATA.root", "signal": f"{X_PbPb2325}_MC_X3872_lumi.root",
                    "signal_nonprompt": f"{X_PbPb2325}_MC_X3872_nonPrompt_lumi.root", "spectator": f"{X_PbPb2325}_MC_PSI2S_lumi.root",
                    "spectator_nonprompt": f"{X_PbPb2325}_MC_PSI2S_nonPrompt_lumi.root"}
for year, files, low, pt_bins, chi2 in (("PbPb23", CASES["ntmix"]["PbPb23_pt10y24"]["files"], 10, [10.0, 15.0, 25.0, 50.0], ""),
                                        ("PbPb24", CASES["ntmix"]["PbPb24_pt10y24"]["files"], 10, [10.0, 15.0, 25.0, 50.0], ""),
                                        ("PbPb25", CASES["ntmix"]["PbPb25_pt10y24"]["files"], 10, [10.0, 15.0, 25.0, 50.0], ""),
                                        ("PbPb2325", X_PbPb2325_FILES, 10, [10.0, 15.0, 25.0, 50.0], ""),
                                        ("PbPb18", CASES["ntmix"]["PbPb18"]["files"], 15, [15.0, 25.0, 50.0], " && (Bchi2Prob > 0.10)")):
    CASES["ntmix"][f"{year}_pt{low}y24_q20"] = {"files": files, **X_XGB_2025, "pt_bins": pt_bins,
                                                "pre_cut": f"((Bpt > {low}) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.20){chi2}",
                                                "features": X_INPUTS_2025, "pool": X_POOL_2026_11, "sets": X_SETS_2026_11}
    CASES["ntmix"][f"{year}_pt{low}y16_q20_sel2018"] = {"files": files, **X_XGB_2025, "pt_bins": pt_bins,
                                                        "pre_cut": f"((Bpt > {low}) && (Bpt < 50)) && (abs(By) < 1.6) && (BQvalue < 0.20) && (Bchi2Prob > 0.10)",
                                                        "features": X_SET_2018, "pool": X_SET_2018, "sets": {}}
# PbPb23_pt10y24_q20 driven by the psi(2S) (X_PSI2S_DRIVEN: the prompt psi(2S) MC is the signal, the X(3872) MC a
# spectator, the mass regions around the psi(2S)), over 10-50 GeV and over 10-15 GeV alone: no X(3872) selection
# showed the psi(2S) at 10-15 GeV (2026-11-11), so these test whether the sets can reveal it there.
X_Q20 = CASES["ntmix"]["PbPb23_pt10y24_q20"]
CASES["ntmix"].update({
    f"PbPb23_{region}_q20_psi2s": {**X_Q20, **X_PSI2S_DRIVEN, "pt_bins": bins,
                                   "pre_cut": f"((Bpt > 10) && (Bpt < {high})) && (abs(By) < 2.4) && (BQvalue < 0.20)",
                                   "files": {"data": X_Q20["files"]["data"], "signal": X_Q20["files"]["spectator"],
                                             "signal_nonprompt": X_Q20["files"]["spectator_nonprompt"],
                                             "spectator": X_Q20["files"]["signal"], "spectator_nonprompt": X_Q20["files"]["signal_nonprompt"]}}
    for region, high, bins in (("pt10y24", 50, [10.0, 15.0, 25.0, 50.0]), ("pt10to15y24", 15, [10.0, 15.0]))})

# The dimuon mass cut of the 2018 preselection, |m_mumu - m_J/psi| < 0.05, on the invariant mass of the two muons
# (Bmumumass of the 2018 Bfinder; Bujmass, that of the J/psi vertex fit, is wider: up to 0.12 off m_J/psi after this
# cut). The Run 3 Bfinder does not store it: flatER writes Bmumumass since 2026-11-16, and for the flat files made
# before it is rebuilt here from the muons (E = sqrt(pT^2 cosh^2 eta + m_mu^2)), in the ROOT syntax of the pre-cuts.
# At pT 10-50, |y| < 2.4, Q < 0.20 it keeps 75% of the PbPb23 DATA and 87% of its X(3872) MC (pThat-weighted); the
# 2018 flat files hold only candidates that pass it.
MUON_ENERGY = "sqrt(Bmu{i}pt*Bmu{i}pt*cosh(Bmu{i}eta)*cosh(Bmu{i}eta) + %.9f)" % MUON_MASS ** 2
MUMU_MASS = (f"sqrt(2*{MUON_MASS ** 2:.9f} + 2*({MUON_ENERGY.format(i=1)}*{MUON_ENERGY.format(i=2)}"
             " - Bmu1pt*Bmu2pt*(cos(Bmu1phi - Bmu2phi) + sinh(Bmu1eta)*sinh(Bmu2eta))))")
MUMU_CUT = f"(abs({MUMU_MASS} - {JPSI_MASS}) < 0.05)"
# Round of 2026-11-16 (user): the phase spaces below, named <low>pt[<high>]_y<10 x |y|>_<Bchi2Prob in %>chi2P_Mmumu005
# (the number left of pt is the lower Bpt bound, the one right of it the upper one, 50 GeV when absent), each with
# Q < 0.20 (as the 2018 flat files) and MUMU_CUT, for PbPb23, PbPb24, PbPb25 and PbPb2325 (the DATA and MC of
# <year>_pt10y24_q20); the last one, the 2018 phase space, also for PbPb18 (its flat files hold Bchi2Prob > 0.10
# and MUMU_CUT already). Inputs: the sets of 2026-11, their pool and the production inputs, each with Bchi2Prob (user).
X_PHASE_SPACES = {  # name: Bpt from, to, |By| below, Bchi2Prob above, pt_bins
    "10pt_y24_5chi2P_Mmumu005": (10, 50, 2.4, 0.05, [10.0, 15.0, 20.0, 50.0]),
    "15pt_y24_5chi2P_Mmumu005": (15, 50, 2.4, 0.05, [15.0, 20.0, 50.0]),
    "20pt_y24_5chi2P_Mmumu005": (20, 50, 2.4, 0.05, [20.0, 50.0]),
    "10pt20_y24_5chi2P_Mmumu005": (10, 20, 2.4, 0.05, [10.0, 15.0, 20.0]),
    "10pt15_y24_5chi2P_Mmumu005": (10, 15, 2.4, 0.05, [10.0, 15.0]),
    "15pt20_y24_5chi2P_Mmumu005": (15, 20, 2.4, 0.05, [15.0, 20.0]),
    "15pt_y16_10chi2P_Mmumu005": (15, 50, 1.6, 0.10, [15.0, 20.0, 50.0]),
}
X_PHASE_SPACE_2018 = "15pt_y16_10chi2P_Mmumu005"
X_YEAR_FILES = {"PbPb23": CASES["ntmix"]["PbPb23_pt10y24"]["files"], "PbPb24": CASES["ntmix"]["PbPb24_pt10y24"]["files"],
                "PbPb25": CASES["ntmix"]["PbPb25_pt10y24"]["files"], "PbPb2325": X_PbPb2325_FILES}
for space, (low, high, y, chi2, pt_bins) in X_PHASE_SPACES.items():
    years = {**X_YEAR_FILES, **({"PbPb18": CASES["ntmix"]["PbPb18"]["files"]} if space == X_PHASE_SPACE_2018 else {})}
    for year, files in years.items():
        CASES["ntmix"][f"{year}_{space}"] = {
            "files": files, **X_XGB_2025, "pt_bins": pt_bins,
            "pre_cut": f"((Bpt > {low}) && (Bpt < {high})) && (abs(By) < {y}) && (BQvalue < 0.20) && (Bchi2Prob > {chi2}) && {MUMU_CUT}",
            "features": X_INPUTS_2025 + ["Bchi2Prob"], "pool": X_POOL_2026_11 + ["Bchi2Prob"],
            "sets": {name: features + ["Bchi2Prob"] for name, features in X_SETS_2026_11.items()}}

# =============================================================================
# Shared by every case
# =============================================================================

MC_WEIGHT_BRANCH = "pThatreweight"

# k-fold training (ml_fom.fold_splits): candidate fold = EvtNo % K_FOLDS (every candidate of an event in one
# fold). Model k is tested on fold k, stops early on fold k+1 and trains on the others (the 60/20/20 split);
# every candidate gets the score of the model that never saw it, in the studies and in the scored samples
# (*_apply.py). A hyperparameter scan trains model 0 only.
K_FOLDS = 5

# NN mass decorrelation (NN_train.py): loss = weighted BCE + lambda x dCor^2(score, Bmass) of the DATA, every
# candidate of sculpting_range (the region where R_gap is measured: the peak region too, where the signal is
# negligible next to the background, as a penalty on the sidebands alone would leave the score free to rise
# between them; not the other peak, the psi(2S) of the X(3872) cases, a real signal) in the training folds, a
# batch of DISCO_BATCH per step. The scans draw lambda from DISCO_LAMBDAS (no 0: without the penalty the NN
# learned the mass, AUC 0.98-0.995 with no psi(2S) left); a trial is kept only when it does not sculpt the mass
# (the SCULPT_* test at its working point, on its validation fold). XGBoost has no such penalty: it is the
# reference of what the decorrelation costs.
DISCO_LAMBDAS = (3.0, 10.0, 30.0, 100.0, 300.0)
DISCO_BATCH = 1024
# A model sculpts the mass when R_gap (ml_fom.sculpting at the working point) is more than SCULPT_SIGMA sigma
# from 1, or more than SCULPT_MAX_DEVIATION from 1 whatever its error: the background next to the peak then
# differs from the line through the sidebands (R in the Punzi sidebands holds some real signal and is only
# reported). The second limit catches a model that keeps background only around the peak: the line through
# its empty sidebands is ~0 with a large error, and R_gap = 500 +- 162 was only 3.1 sigma from 1. NN and XGB
# trials that sculpt are rejected (XGB since 2026-11-11: without a mass penalty it reached R_gap 1.3-1.95 in the
# overtrained ppRef and PbPb23 refits); the feature study reports the sculpting of every candidate.
SCULPT_SIGMA = 3.0
SCULPT_MAX_DEVIATION = 0.2

# NN only: features that get log1p before the standardization, by flat-tree name;
# a name the model does not use is ignored. The B mesons take their _log inputs instead.
LOG_FEATURES = ["Btrk1Pt", "Btrk2Pt", "Bmu1pt", "Bmu2pt", "BtrkLeadPt", "BtrkSubPt", "BmuLeadPt", "BmuSubPt", "Bujpt", "Bpt",
                "Btktkpt", "BtrkLeadSubdRRatio", "BmuLeadSubdRRatio"]

# Maximum candidates used for training (signal MC, DATA in the training sidebands), drawn at random when a
# sample holds more. MAX_SIGNAL is above the signal MC after every pre-cut (X(3872) PbPb2326 pt10y24 389k;
# B+ PbPb23 279k, ppRef 298k): all of it is used, with its pThatreweight. MAX_BACKGROUND: ~40% of the
# PbPb2326 sidebands (pt10y24 4.9M; one PbPb year 1.1-1.3M).
MAX_SIGNAL = 1000000
MAX_BACKGROUND = 2000000

# Model selection (methods/ML_common/ml_fom.py, methods/ML_tmva/TMVA_common.h). FOM: the validation
# figure of merit a scan maximizes by default (fresh_ML_scan.sh):
#   auc     weighted ROC AUC
#   sigeff  signal efficiency at background efficiency BKG_EFF_TARGET
#   pauc    ROC area for background efficiency 0 to PAUC_MAX_BKG_EFF, divided by it (0 to 1)
#   punzi   best Punzi FOM e_S / S_min(B), with a = PUNZI_A, b = PUNZI_B and B the background in the
#           Punzi window estimated from its sidebands (MASS), as optimalCUT_X_punzi.C does
FOM = "auc"
BKG_EFF_TARGET = 0.02
PAUC_MAX_BKG_EFF = 0.05
PUNZI_A = 5.0
PUNZI_B = 2.0
# The Punzi maximum is searched only among cuts that keep at least this many sideband candidates: with
# fewer, B rests on a handful of candidates and an empty tail wins by chance.
PUNZI_MIN_BACKGROUND = 10.0
# The Punzi FOM is scanned on thresholds k * THRESHOLD_STEP (the same grid in the model selection and in
# optimalCUT_X_punzi.C), so the maximum does not land on a fluctuation of the curve. The B-meson scores
# crowd against 1 (~60% of the signal above 0.999), so they take finer steps; the X(3872) keeps the 0.02 of
# its finished studies.
THRESHOLD_STEP = {"ntmix": 0.02, "ntKp": 0.001, "ntphi": 0.001, "ntKstar": 0.001}
# Overtraining pass/fail (train vs validation in the scans; in a refit every fold model against its validation and
# test folds together, ml_fom.refit_overtraining, so that the sample fluctuation of a single fold counts half: the
# ppRef sideband fold 4 failed the background KS of the model validated on it in every input set): both KS
# p-values >= KS_PVALUE_MIN (divided by the number of
# fold models tested together, K_FOLDS for a refit: the refit then fails by chance as often as one model) and
# AUC gap <= the larger of MAX_AUC_GAP and AUC_GAP_SIGMA times its statistical uncertainty (Hanley-McNeil with effective
# entries). A failing trial is never chosen. The X(3872) PbPb23 signal MC has ~3.4k effective entries of
# 118k (the pThat-5 and pThat-10 campaigns carry ~70% of the weight): a model fitted on the test split
# alone showed a train - validation gap of 0.016 +- 0.012, so a fixed 0.01 rejected every trial.
# AUC_GAP_SIGMA is per tree. X(3872) at pT > 10: ~300 validation signal candidates with weight > 50 carry
# half of its weight (N_eff ~650-950), and the split, the same for every trial, already moves the AUC of a
# single untrained input by up to 0.025 between training and validation; at 2 sigma 95% of the XGB
# trials failed (gap ~3.5 sigma for depth 2 and min_child_weight 500 alike), at 3 sigma 20% pass.
KS_PVALUE_MIN = 0.01
MAX_AUC_GAP = 0.01
AUC_GAP_SIGMA = {"ntmix": 3.0, "ntKp": 2.0, "ntphi": 2.0, "ntKstar": 2.0}

# =============================================================================
# CWoLa (methods/ML_cwola/CWoLa.py)
# =============================================================================

# Classification Without Labels: a classifier trained on DATA alone, the candidates of a signal region (SR,
# |Bmass - target| < CWOLA_SR_HALF_WIDTH) against those of the sidebands (CWOLA_SIDEBANDS off the target, on both
# sides). With a resonance in the SR and none in the sidebands, the best SR-vs-sideband classifier is a monotonic
# function of the signal/background likelihood ratio: a selection learned without MC. It holds only while the
# background inputs do not depend on the mass. Sidebands on both sides cancel a linear dependence (2026-11-20, around
# 3.779 GeV, ppRef and PbPb18 pT 10-50: single-input AUC of the low against the high sideband up to 0.59-0.66 for the
# track Delta R, 0.83 for m_pipi in PbPb18; of the SR against both sidebands 0.48-0.50), not a multivariate rebuild
# of the mass, hence the targets:
#   X3872   the X(3872)
#   psi2S   the positive control: a large peak
#   null    the negative control at 3.779 GeV, between the two with no resonance (sidebands 3.719-3.759 and
#           3.799-3.839 GeV): a peak there is mass sculpting
# Every DATA candidate is scored by the model of its fold (EvtNo % K_FOLDS) that never saw it: a model applied to its
# own training candidates would turn their fluctuations in the SR into a peak.
CWOLA_DATA = {"ppRef": f"{FLAT}/X3872/ppRef24/flat_ntmix_ppRef_DATA.root",
              **{year: f"{FLAT}/X3872/{year}/flat_ntmix_{year}_DATA.root" for year in ("PbPb23", "PbPb24", "PbPb25", "PbPb26")},
              "PbPb18": f"{X_PbPb18}_DATA.root"}
# Bpt from, to, and the Q-value cut of the 2026-11 rounds (user; the PbPb18 flat files carry it with the rest of the
# 2018 preselection): no other cut beyond those of the flat files (ppRef and PbPb23: no vertex-probability or rapidity cut).
# 7.5-50 (user, 2026-11-21): ppRef, the range of the ppRef_pt7p5y24 feature study.
CWOLA_PT_RANGES = ((7.5, 50), (10, 50), (15, 50))
CWOLA_PRE_CUT = "(BQvalue < 0.20)"
# The MC, used only to evaluate the selection (the signal efficiency of the Punzi FOM, ROC, working point and pT
# dependence, as for the XGB and NN trainings; never in the training), by kind: ppRef and PbPb18 their MC, PbPb23 its
# private MC (the official + private merge is deleted), PbPb24 and PbPb25 theirs, PbPb26 the PbPb25 one (no 2026 MC).
X_PbPb23_PRIVATE = f"{FLAT}/X3872/PbPb23/flat_ntmix_PbPb23_MC"
CWOLA_MC = {"ppRef": X_ppRef_MC_FILES,
            "PbPb23": {key: f"{X_PbPb23_PRIVATE}_{name}_private.root" for key, name in
                       (("signal", "X3872"), ("signal_nonprompt", "X3872_nonPrompt"), ("spectator", "PSI2S"),
                        ("spectator_nonprompt", "PSI2S_nonPrompt"))},
            "PbPb24": X_PbPb24_MC_FILES, "PbPb25": X_PbPb25_MC_FILES, "PbPb26": X_PbPb25_MC_FILES,
            "PbPb18": {key: f for key, f in CASES["ntmix"]["PbPb18"]["files"].items() if key != "data"}}
CWOLA_MC = {year: {INPUTS["ntmix"][key][1]: f for key, f in files.items()} for year, files in CWOLA_MC.items()}
# name: mass, sculpting range (the line fit of the sculpting check, ml_fom.sculpting, outside +-CWOLA_SIDEBANDS[0]), the
# inputs (the evaluation signal and spectators): X3872 those of the X(3872) cases, psi2S those of the psi(2S)-driven ones
# (X_PSI2S_DRIVEN), null those of the X(3872) (it has no signal: its Punzi working point is that of the X(3872) MC).
CWOLA_TARGETS = {"X3872": (X3872_MASS, (3.75, 4.00), INPUTS["ntmix"]),
                 "psi2S": (PSI2S_MASS, (3.60, 3.80), X_PSI2S_DRIVEN["inputs"]),
                 "null": (3.779, (3.719, 3.839), INPUTS["ntmix"])}
# The Punzi window (user): the X(3872) MC holds ~60% of its peak within 5 MeV, ~2% beyond 20 MeV.
CWOLA_SR_HALF_WIDTH = 0.005
CWOLA_SIDEBANDS = (0.020, 0.060)
# Inputs (user), each set name -> (inputs, decorrelated): every set mass-decorrelated and as it is (<set>_raw). Without MC the vertex probability (its MC modelling is not
# trusted) can be used; still no displacement input (prompt selection that does not kill the nonprompt).
#   trkq        Bchi2Prob, track 1 Delta R, track 1 and track 2 pT, Q value, each mass-decorrelated
#   trkq_raw    the same as they are: the reference of what the decorrelation removes
# The first test (2026-11-20, PbPb18 15-50, raw inputs, SR +-10 MeV) failed the null target with the pion pT
# fractions and Delta R (an efficiency hump ~100 MeV wide on any SR: they rebuild the mass), passed it with the vertex
# probabilities and the 2018 inputs, which learned nothing.
#   trkqdxy     (user) both track Delta R and pT, Q value, Bchi2Prob, track 1 transverse impact parameter
#   kinvtx      (user) both track pT and Delta R, both muon pT, Bchi2Prob and the pipi vertex probability, the transverse
#               SV-PV distance (BsvpvDistance_2D: the PbPb18 flat files hold no 3D one), both track transverse impact
#               parameters
#   qpipichi2   (user, 2026-11-21) the inputs of the ppRef_pt7p5y24 qpipi_raw set (Q value, leading and subleading
#               track pT, pipi pT, larger and smaller track Delta R) and Bchi2Prob
#   <set>_raw   the same as they are
# trkqdxy and kinvtx hold displacement inputs (impact parameters, SV-PV distance), against the prompt-selection rule
# of the MC trainings (user's choice for this test): pt_dependence.pdf shows what they do to the nonprompt MC.
CWOLA_TRKQ = ["Bchi2Prob", "Btrk1dR", "Btrk1Pt", "Btrk2Pt", "BQvalue"]
CWOLA_TRKQDXY = ["Btrk1dR", "Btrk2dR", "Btrk1Pt", "Btrk2Pt", "BQvalue", "Bchi2Prob", "Btrk1Dxy1"]
CWOLA_KINVTX = ["Btrk1Pt", "Btrk2Pt", "Bmu1pt", "Bmu2pt", "Btrk1dR", "Btrk2dR", "Bchi2Prob", "BtktkvProb",
                "BsvpvDistance_2D", "Btrk1Dxy1", "Btrk2Dxy1"]
CWOLA_QPIPICHI2 = CASES["ntmix"]["ppRef_pt7p5y24"]["sets"]["qpipi_raw"] + ["Bchi2Prob"]
CWOLA_SETS = {name: (features, dc) for base, features in (("trkq", CWOLA_TRKQ), ("trkqdxy", CWOLA_TRKQDXY), ("kinvtx", CWOLA_KINVTX),
                                                          ("qpipichi2", CWOLA_QPIPICHI2))
              for name, dc in ((base, True), (f"{base}_raw", False))}
# Mass decorrelation of an input (CWoLa.decorrelate): its quantiles at CWOLA_DC_LEVELS in CWOLA_DC_BIN mass bins over
# 3.60-4.00 GeV, leaving out every bin within CWOLA_SIDEBANDS[0] of a target (SR and gap of the X(3872), the psi(2S)
# and the null: no signal enters the map), fitted per level with a polynomial of degree CWOLA_DC_DEGREE in the mass;
# the input is replaced by its level at the mass of the candidate, the background quantile, uniform for the
# background at every mass, in the SR interpolated from the sidebands. It decorrelates every input on its own, not
# their joint distribution: the null target tests the rest.
CWOLA_DC_BIN = 0.005
CWOLA_DC_DEGREE = 3
CWOLA_DC_LEVELS = [0.001, 0.002, 0.005] + [k / 100 for k in range(1, 100)] + [0.995, 0.998, 0.999]
# The signal is a small fraction of the SR (a weak, noisy label): shallow trees, large leaves.
CWOLA_XGB = {"objective": "binary:logistic", "eval_metric": "auc", "tree_method": "hist", "max_depth": 3,
             "eta": 0.05, "min_child_weight": 200.0, "subsample": 0.8, "lambda": 10.0}
CWOLA_ROUNDS = 2000
CWOLA_EARLY_STOPPING = 100
# The NN (ML_pytorch/NN_train.train_network), trained next to the XGBoost one: early stopping on the SR-vs-sideband AUC
# of fold k + 1, with its mass penalty lambda x dCor^2(score, Bmass) on the DATA of the training folds in the sculpting
# range of the target (the peak region included, as for the other NN trainings). Batches of 2048: the SR holds up to
# ~1M DATA candidates (PbPb23 10-50 GeV).
CWOLA_METHODS = ("xgb", "nn")
CWOLA_NN = {"activation": "silu", "batch_size": 2048, "dropout": 0.03, "hidden_layers": 3, "hidden_units": 64,
            "learning_rate": 1e-3, "lr_factor": 0.5, "lr_patience": 4, "weight_decay": 1e-5, "disco_lambda": 10.0}
CWOLA_NN_EPOCHS = 100
CWOLA_NN_EARLY_STOPPING = 10
# Working points: the fraction of the sideband candidates kept.
CWOLA_SB_EFFICIENCIES = (1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01)
# At most this many SR and sideband candidates train (a random subset; every candidate is scored): the B0 PbPb DATA.
CWOLA_MAX_USED = 4000000

# Per tree (CWoLa.py --tree), what the settings above are for the X(3872):
#   data, mc            the DATA flat file and the evaluation MC files (by kind) of each data set
#   pt_ranges, pre_cut  Bpt from, to, and the cut beyond it
#   mass_range          the DATA read, scored and plotted
#   dc_range            the mass the decorrelation is fitted over (its bins outside +-sidebands[0] of every target;
#                       outside dc_range the curves of its edges)
#   targets             name: mass, sculpting range, inputs, sides of the sidebands (-1 below, +1 above the target)
#   sr_half_width, sidebands (from, to off the target), sets
#   bin, dc_bin         the bins of the data-excess line fit and of the decorrelation
#   data_fraction       per data set, the fraction of the events read (by EvtNo, independent of the fold); 1 if absent
CWOLA = {"ntmix": {"data": CWOLA_DATA, "mc": CWOLA_MC, "pt_ranges": CWOLA_PT_RANGES, "pre_cut": CWOLA_PRE_CUT,
                   "mass_range": (3.60, 4.00), "dc_range": (3.60, 4.00),
                   "targets": {name: (*target, (-1, 1)) for name, target in CWOLA_TARGETS.items()},
                   "sr_half_width": CWOLA_SR_HALF_WIDTH, "sidebands": CWOLA_SIDEBANDS, "sets": CWOLA_SETS,
                   "bin": 0.0025, "dc_bin": CWOLA_DC_BIN, "data_fraction": {}}}
# B mesons (2026-11-20, user): B+, Bs and B0 at 7.5-50 GeV with the pre-cut of the B studies (|y| < 2.4, Bchi2Prob >
# 0.05), ppRef and PbPb23-26 one by one. SR: the Punzi window (+-40 MeV B+ and B0, +-25 MeV Bs); sidebands 65-235 MeV
# off it, the training ones of the B studies (B+ above the peak only: partially reconstructed B decays below it, so its
# decorrelation is fitted above the peak); null target at 5.80 GeV, no resonance, sidebands up to 6.035 GeV (the flat
# files hold 4.9-6.1). Inputs: the pool of the tree (POOL) with the flat branches instead of their log10 (user,
# 2026-11-20), decorrelated and as it is. Evaluation MC: ppRef B+ its own,
# all others the PbPb23 MC (no PbPb24-26 B MC; the ppRef Bs and B0 MC is not produced yet: there the PbPb23 MC stands in
# for the working point and the efficiencies only). After the pre-cut, PbPb23 holds 62M B0 candidates in the mass
# range (B+ 11M, Bs 5M, ppRef B+ 5.5M): 1 B0 PbPb event in 5 is read.
CWOLA_B_NULL = 5.80
CWOLA_B_YEARS = ("ppRef", "PbPb23", "PbPb24", "PbPb25", "PbPb26")
for tree, name, peak, half, sides in (("ntKp", "Bp", BU_MASS, 0.040, (1,)), ("ntphi", "Bs", BS_MASS, 0.025, (-1, 1)),
                                      ("ntKstar", "B0", BD_MASS, 0.040, (-1, 1))):
    CWOLA[tree] = {
        "data": {y: f"{FLAT}/Bmesons/{y}/flat_{tree}_{y}_DATA.root" for y in CWOLA_B_YEARS},
        "mc": {y: {"MC": f"{FLAT}/Bmesons/{m}/flat_{tree}_{m}_MC.root"}
               for y in CWOLA_B_YEARS for m in ["ppRef" if (y, tree) == ("ppRef", "ntKp") else "PbPb23"]},
        "pt_ranges": ((7.5, 50),), "pre_cut": "(abs(By) < 2.4) && (Bchi2Prob > 0.05)",
        "mass_range": (peak - 0.235, CWOLA_B_NULL + 0.235),
        "dc_range": (peak - (0.065 if sides == (1,) else 0.235), CWOLA_B_NULL + 0.235),
        "targets": {name: (peak, (peak - 0.235, peak + 0.235), INPUTS[tree], sides),
                    "null": (CWOLA_B_NULL, (CWOLA_B_NULL - 0.235, CWOLA_B_NULL + 0.235), INPUTS[tree], sides)},
        "sr_half_width": half, "sidebands": (0.065, 0.235),
        "sets": {"pool": ([f.removesuffix("_log") for f in POOL[tree]], True),
                 "pool_raw": ([f.removesuffix("_log") for f in POOL[tree]], False)},
        "bin": 0.010, "dc_bin": 0.010,
        "data_fraction": {y: 0.2 for y in CWOLA_B_YEARS if tree == "ntKstar" and y != "ppRef"}}
