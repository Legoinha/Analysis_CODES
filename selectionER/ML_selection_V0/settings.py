"""Settings of the ML selection: the only file to edit by hand.

Every tool reads it: the skims (scripts/make_skims.py), the NN and XGB trainings and the figures of
merit (methods/ML_common), the feature study (scripts/feature_study.py), the scans
(scripts/fresh_ML_scan.sh, scripts/train_best_ML.sh) and correlations/correlation_dataMC.py.
optimalCUT_X_punzi.C reads its C++ copy, methods/ML_common/ml_settings.h, which make_skims.py,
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

# The classifiers of each tree (feature_study.py runs a study for each). QML_METHODS: the networks of methods/ML_qml
# (FIXED_QML below).
QML_METHODS = ("svm", "qsvm", "vqc")
ML_METHODS = {"ntmix": ("xgb", "nn", "nn_focal", "nn_auc", "nn_pauc", "nn_punzi") + QML_METHODS, "ntKp": ("xgb", "nn"), "ntphi": ("xgb", "nn"),
              "ntKstar": ("xgb", "nn")}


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
#   half_widths             the signal window of every mark (its excess in the mass plots of ml_plots.punzi_mass)
#   mass_windows            side-by-side windows of the Punzi-cut mass plots (ml_plots.punzi_mass) for a target
#                           inside one of them (the others, as the null target: the whole data_range)
# The ntmix peaks (2026-12-04, user): one definition of the signal and sideband regions in every code, "the more
# similar the better". Signal region |Bmass - peak| < X_HALF_WIDTHS (from the MC of PbPb1826 pT > 10 GeV, S/sqrt(B)
# with a flat background: the X(3872) holds 86% of its peak within 10 MeV, -2% from its best width, 7.5 MeV; the
# psi(2S) 87% within 7.5 MeV, -3% from its best, 5-6 MeV; the null target, no resonance, the X(3872) width), the
# training sidebands X_SIDEBANDS off the peak on both sides (until 2026-12-06 35-75 MeV: 0.24% of the X(3872) MC, 0.09%
# of the psi(2S)), the Punzi sidebands until 2026-12-06 7.5 MeV outside the signal region, 20 MeV wide (user,
# 2026-12-04: right next to the signal region, where the background is the one under the peak; from the start of the
# training ones, 35 MeV, the curvature of the spectrum biased B: Z of 3-6 with no cut, the null target included).
# CWoLa (CWOLA) and the feature-study cases of the 2026-12-04 evening round (X_REGIONS_UNIVERSAL) use them; MASS["ntmix"]
# keeps the regions of the earlier rounds. X_NEAR_SIDEBANDS: the training sidebands X_SIDEBANDS off each peak, on both
# sides. For one round on 2026-12-06 (user, trashed) the X(3872) and psi(2S) trained against 3.95-4.00 GeV alone: with
# Q < 0.15, m_pipi > Bmass - m_J/psi - 0.15, so that band (m_pipi 0.70-0.90 GeV) is separable from the psi(2S) SR (0.44-0.59)
# by the pion kinematics alone (CWoLa SR-vs-sideband AUC up to 0.99, a working point keeping all the psi(2S)) and partly from
# the X(3872) (0.63-0.78); the training background must lie near the peak, where it shares the m_pipi of the signal.
# Since 2026-12-07 (user) the Punzi sidebands are the training sidebands, 50-100 MeV off the peak on both sides: the cut
# was chosen with background the classifier never trained against (Punzi sidebands 17.5-37.5 MeV, training 35-75 MeV), and
# the CWoLa psi(2S) peak showed only well beyond the Punzi working point. The psi(2S) 50-86 MeV (the flat files start at
# 3.60 GeV, Flat_TREEs.C; equal widths on both sides for window_background), the null target 35-75 MeV (50-100 MeV would
# reach both peaks). With Q < 0.15 the m_pipi range moves with the mass: 50-100 MeV off the peak it overlaps that of the SR
# over 100-50 of its 150 MeV (35-75 MeV: 115-75). Later on 2026-12-07 (user, the CWoLa psi(2S) peak clearer with the
# sidebands closer to it) every peak 25-50 MeV off on both sides (the round with 50-100 / 50-86 / 35-75 MeV stopped).
X_NULL_MASS = 3.779
X_HALF_WIDTHS = {X3872_MASS: 0.010, PSI2S_MASS: 0.0075, X_NULL_MASS: 0.010}
X_SIDEBANDS = {X3872_MASS: (0.025, 0.050), PSI2S_MASS: (0.025, 0.050), X_NULL_MASS: (0.025, 0.050)}
X_NEAR_SIDEBANDS = {m: ((m - far, m - near), (m + near, m + far)) for m, (near, far) in X_SIDEBANDS.items()}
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
        "marks": {"X(3872)": X3872_MASS, "$\\psi$(2S)": PSI2S_MASS}, "half_widths": X_HALF_WIDTHS,
        "mass_windows": ((3.60, 3.75), (3.80, 3.95)),
    },
    "ntKp": {
        "peak": BU_MASS,
        "punzi_half_width": 0.040, "punzi_sideband_start": 0.10, "punzi_sideband_width": 0.10, "punzi_sides": (1,),
        "training_sidebands": ((BU_MASS + 0.065, BU_MASS + 0.235),),
        "data_range": (BU_MASS - 0.35, BU_MASS + 0.35),
        "sculpting_range": (BU_MASS - 0.35, BU_MASS + 0.35), "sculpting_excluded": (BU_MASS - 0.065, BU_MASS + 0.065),
        "sculpting_gap": 0.050, "sculpting_bin": 0.010,
        "marks": {"B$^+$": BU_MASS}, "mass_windows": (),
    },
    "ntphi": {
        "peak": BS_MASS,
        "punzi_half_width": 0.025, "punzi_sideband_start": 0.10, "punzi_sideband_width": 0.10, "punzi_sides": (-1, 1),
        "training_sidebands": ((BS_MASS - 0.235, BS_MASS - 0.065), (BS_MASS + 0.065, BS_MASS + 0.235)),
        "data_range": (BS_MASS - 0.35, BS_MASS + 0.35),
        "sculpting_range": (BS_MASS - 0.35, BS_MASS + 0.35), "sculpting_excluded": (BS_MASS - 0.065, BS_MASS + 0.065),
        "sculpting_gap": 0.035, "sculpting_bin": 0.010,
        "marks": {"B$_s^0$": BS_MASS}, "mass_windows": (),
    },
    "ntKstar": {
        "peak": BD_MASS,
        "punzi_half_width": 0.040, "punzi_sideband_start": 0.10, "punzi_sideband_width": 0.10, "punzi_sides": (-1, 1),
        "training_sidebands": ((BD_MASS - 0.235, BD_MASS - 0.065), (BD_MASS + 0.065, BD_MASS + 0.235)),
        "data_range": (BD_MASS - 0.35, BD_MASS + 0.35),
        "sculpting_range": (BD_MASS - 0.35, BD_MASS + 0.35), "sculpting_excluded": (BD_MASS - 0.065, BD_MASS + 0.065),
        "sculpting_gap": 0.050, "sculpting_bin": 0.010,
        "marks": {"B$^0$": BD_MASS}, "mass_windows": (),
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
#   PbPb26            PbPb26 DATA with its private MC (the PbPb25 one until 2026-12-11)
#   <year>_mcall      PbPb23, PbPb24, PbPb25, PbPb26 DATA, each with every PbPb MC merged (PbPb23 official + private,
#                     PbPb24 and PbPb25 private)
#   PbPb2326          PbPb23, PbPb24, PbPb25 and PbPb26 DATA merged (after the loosest region pre-cut, inside the
#                     data_range, branch DATAyear), with the PbPb MC merged by luminosity: the pThatreweight
#                     of each year times L_year / sum L, with the recorded (muon) luminosities 1.72 (2023),
#                     1.67 (2024), 2.31 (2025) and 2.55 (2026) /nb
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
X_PbPb26_MC = f"{FLAT}/X3872/PbPb26/flat_ntmix_PbPb26_MC"
X_PbPb26_MC_FILES = {"signal": f"{X_PbPb26_MC}_X3872_private.root", "signal_nonprompt": f"{X_PbPb26_MC}_X3872_nonPrompt_private.root",
                     "spectator": f"{X_PbPb26_MC}_PSI2S_private.root", "spectator_nonprompt": f"{X_PbPb26_MC}_PSI2S_nonPrompt_private.root"}
# The MC of each Run 3 PbPb year
X_MC_FILES = {"PbPb23": X_PbPb23_MC_FILES, "PbPb24": X_PbPb24_MC_FILES, "PbPb25": X_PbPb25_MC_FILES, "PbPb26": X_PbPb26_MC_FILES}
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
                                  ("PbPb26", f"{FLAT}/X3872/PbPb26/flat_ntmix_PbPb26_DATA.root", X_PbPb26_MC_FILES),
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
# <year>_..._sel2018: the 2018 analysis classifier, its inputs (X_SET_2018) and its |y| < 1.6 and Bchi2Prob > 0.10, as
# the pool (fullPOOL/all) and the production inputs (no other candidate).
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
# The inputs of the 2018 analysis (user, 2026-12-05): Bchi2cl, trkptimba, dRtrk1, dRtrk2, Btrk2Pt; until then Btrk1Pt
# stood in place of Btrk2dR.
X_SET_2018 = ["Bchi2Prob", "BtrkPtimb", "Btrk1dR", "Btrk2dR", "Btrk2Pt"]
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
# Round of 2026-12-01 evening (user): PbPb25 alone (its enlarged private X(3872) MC), pT 15-50, |y| < 2.4,
# Bchi2Prob > 0.05 and a tight Q < 0.10 pre-cut; BQvalue left out of the sets (only many keeps it, as the user
# listed it). many is the pool (fullPOOL/all) and the production inputs, so it trains once. core0_2 is the user's
# second "core0_1" (core0 + Bchi2Prob).
X_CORE0 = ["Btrk1Pt", "Btrk2Pt", "Btrk1dR"]
X_SELECTED0 = ["BmuLeadPt", "BmuMindR", "Btktkpt", "BtrkMaxdR"]
X_MANY = ["Btrk1Pt", "Btrk2Pt", "Btrk1dR", "Bchi2Prob", "Bmu1pt", "Bmu2dR", "Bujpt", "BQvalue"]
X_SETS_2026_12 = {"core0": X_CORE0, "core0_1": X_CORE0 + ["Btrk2dR"], "core0_2": X_CORE0 + ["Bchi2Prob"],
                  "selected0": X_SELECTED0, "selected0_1": X_SELECTED0 + ["Bchi2Prob", "BtrkLeadPt"],
                  # 2026-12-02 (user): the pT fractions and the Delta R x Bpt / m_X, for an efficiency flatter in pT.
                  "ratio0": ["BtrkLeadPtFrac", "BtrkSubPtFrac", "BtrkMaxdRScaled", "BujPtFrac"],
                  "ratio0_1": ["BtktkPtFrac", "BtrkSubPtFrac", "BtrkMaxdRScaled", "BtrkMindRScaled", "BujPtFrac", "Bchi2Prob", "BQvalue"]}
# Every year its DATA with its MC (PbPb23 the official + private merged; PbPb26 the PbPb25 MC until 2026-12-11).
for year in ("PbPb25", "PbPb26", "PbPb23", "PbPb24"):
    CASES["ntmix"][f"{year}_15pt_y24_5chi2P_Q01"] = {
        "files": {**X_MC_FILES[year], "data": f"{FLAT}/X3872/{year}/flat_ntmix_{year}_DATA.root"},
        **X_XGB_2025, "pt_bins": [15.0, 20.0, 50.0],
        "pre_cut": "((Bpt > 15) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.10) && (Bchi2Prob > 0.05)",
        "features": X_MANY, "pool": X_MANY, "sets": X_SETS_2026_12}
# 2026-12-02 (user): PbPb18 DATA with the 2018 MC, the same sets, in the 2018 phase space pT 15-50, |y| < 1.6, Q < 0.30.
# The legacy flat files already carry Bchi2Prob > 0.10 (kept explicit) and Q < 0.20, so Q < 0.30 cuts nothing there.
CASES["ntmix"]["PbPb18_15pt_y16_Q03"] = {"files": CASES["ntmix"]["PbPb18"]["files"], **X_XGB_2025, "pt_bins": [15.0, 20.0, 50.0],
                                         "pre_cut": "((Bpt > 15) && (Bpt < 50)) && (abs(By) < 1.6) && (BQvalue < 0.30) && (Bchi2Prob > 0.10)",
                                         "features": X_MANY, "pool": X_MANY, "sets": X_SETS_2026_12}
# 2026-12-02 (user): the Q01 selection from pT 10, trained apart in CentBin < 20 and >= 20 (the psi(2S) peak is
# invisible in the most central events and clear above); every year with its MC.
X_CENT_REGIONS = {"10pt_y24_5chi2P_Q01_cent0to20": (2.4, "(CentBin < 20)"), "10pt_y24_5chi2P_Q01_cent20up": (2.4, "(CentBin >= 20)")}
for region, (y, cent) in X_CENT_REGIONS.items():
    for year in ("PbPb23", "PbPb24", "PbPb25", "PbPb26"):
        CASES["ntmix"][f"{year}_{region}"] = {
            "files": {**X_MC_FILES[year], "data": f"{FLAT}/X3872/{year}/flat_ntmix_{year}_DATA.root"},
            **X_XGB_2025, "pt_bins": [10.0, 15.0, 20.0, 50.0],
            "pre_cut": f"((Bpt > 10) && (Bpt < 50)) && (abs(By) < {y}) && (BQvalue < 0.10) && (Bchi2Prob > 0.05) && {cent}",
            "features": X_MANY, "pool": X_MANY, "sets": X_SETS_2026_12}
# Round of 2026-12-04 evening (user): every year alone, PbPb18 included, for the feature study and CWoLa alike, after
# the merged PbPb2326 and PbPb1826 rounds (trashed): pT 15-50, |y| < 2.4 (user, 2026-12-05; |y| < 1.6 in the first
# run of the round), Q < 0.15 (user, 2026-12-05: BQvalue left the inputs, a mass proxy once they are not
# decorrelated; Q < 0.20 before), Bchi2Prob > 0.01 and no other cut.
# PbPb18: its legacy flat files carry the 2018 preselection (Bchi2Prob > 0.10 among it, kept explicit, so 1% cuts nothing
# there). The DATA of each year with its MC: PbPb23 the official + private merged, PbPb24 and PbPb25 their private MC,
# PbPb26 its private MC (the PbPb25 one until 2026-12-11), PbPb18 the 2018 MC; ppRef (user, 2026-12-05) its DATA with its private MC, the same
# cuts. Sets of 2026-12-02 (user): set0 the track inputs of 2018_v1,
# set_2018 the inputs of the 2018 analysis (X_SET_2018) with Btrk2Pt in place of its second Delta R, "plus" with Bchi2Prob
# (and BQvalue until 2026-12-05); BtktkdR is the user's "BtktkMaxdR" (the pipi Delta R to the J/psi). No muon dxy in
# the flat files: set1 lacks the user's Bmumaxdxy and Bmumindxy. Never more than one Delta R in a set (user, 2026-12-06:
# with two the NN rebuilds the mass, R_gap 4-150 at the working point for set_2018, set_all and the pool, 0.9-1.1 with
# one): set1 keeps BtktkdR (its BtrkMaxdR dropped), set_all and the pool (fullPOOL/all) are gone, no production reference;
# set2 (user, 2026-12-06): Btktkpt, BmuMaxdR, BtrkMaxdR, Bchi2Prob, BmuSubPt (one track and one muon Delta R);
# set3 (user, 2026-12-06): Btrk1dR, Btrk2dR, Bchi2Prob, BtrkMaxDxy, BtrkPtimb (two track Delta R, the user's exception).
# Every case of the round:
#   - the mass regions of every ntmix code (X_REGIONS): Punzi window +-10 MeV, Punzi and training sidebands 25-50 MeV off
#     the X(3872) on both sides (50-100 MeV for the first launch of 2026-12-07) (X_NEAR_SIDEBANDS; until 2026-12-06 Punzi 17.5-37.5 MeV, training 35-75 MeV), the sculpting
#     line outside +-50 MeV with R_gap from 20 MeV (as CWoLa)
#   - the inputs as they are (2026-12-05 baseline, user: as in the 2018 analysis; mass-decorrelated by X_DECORRELATION
#     for a day before): whether a classifier learns the mass the sculpting check and, in CWoLa, the null target tell
#   - a hyperparameter scan per candidate (since 2026-12-07, user; fixed_training, FIXED_XGB / FIXED_NN, before), the
#     NN once per loss (NN_LOSSES, the methods nn_<loss>), chosen by the validation Punzi FOM
X_SET0 = ["Btrk1Pt", "Btrk2Pt", "Btrk1dR"]
X_SET1 = ["Btktkpt", "BtktkdR", "BtrkMaxDxy"]
X_SETS_2026_12_02 = {"set0": X_SET0, "set0plus": X_SET0 + ["Bchi2Prob"], "set_2018": ["Bchi2Prob", "BtrkPtimb", "Btrk1dR", "Btrk2Pt"],
                     "set1": X_SET1, "set1plus": X_SET1 + ["Bchi2Prob"],
                     "set2": ["Btktkpt", "BmuMaxdR", "BtrkMaxdR", "Bchi2Prob", "BmuSubPt"],
                     "set3": ["Btrk1dR", "Btrk2dR", "Bchi2Prob", "BtrkMaxDxy", "BtrkPtimb"]}
# The sets since 2026-12-07 (user; X_SETS_2026_12_02 before): set_2018 as it was; set0 the leading and subleading track pT
# with the larger track Delta R, set1 the pipi pT and Delta R with the J/psi pT, each with its "plus" and set1extra.
X_SETS_2026_12_07 = {"set_2018": X_SETS_2026_12_02["set_2018"],
                     "set0": ["BtrkLeadPt", "BtrkSubPt", "BtrkMaxdR"],
                     "set0plus": ["BtrkLeadPt", "BtrkSubPt", "BtrkMaxdR", "Bchi2Prob", "BtrkMaxDxy", "BmuLeadPt"],
                     "set1": ["Btktkpt", "BtktkdR", "Bujpt"],
                     "set1plus": ["Btktkpt", "BtktkdR", "Bujpt", "BmuPtimb", "BtrkPtimb"],
                     "set1extra": ["Btktkpt", "BtktkdR", "Bujpt", "Bchi2Prob", "BtrkMaxDxy", "BtrkPtimb", "BmuPtimb"]}
X_REGIONS = {m: {"punzi_half_width": X_HALF_WIDTHS[m], "punzi_sideband_start": near, "punzi_sideband_width": far - near,
                 "training_sidebands": X_NEAR_SIDEBANDS[m], "sculpting_excluded": (m - near, m + near), "sculpting_gap": 2 * X_HALF_WIDTHS[m]}
             for m, (near, far) in X_SIDEBANDS.items()}
X_REGIONS_UNIVERSAL = X_REGIONS[X3872_MASS]
# The psi(2S) search of the per-year cases (<case>_psi2s, user 2026-12-06): the prompt psi(2S) MC as the signal (the
# X(3872) MC a spectator, X_PSI2S_DRIVEN), the regions of the CWoLa psi2S target (SR +-7.5 MeV, Punzi and training
# sidebands 25-50 MeV, sculpting line over 3.60-3.80 GeV outside +-25 MeV, R_gap from 15 MeV).
X_PSI2S_REGIONS_UNIVERSAL = {**X_REGIONS[PSI2S_MASS], "sculpting_range": (3.60, 3.80)}
# Mass decorrelation of an input (ml_samples.decorrelation_map; the cases and CWoLa sets that ask for it): its quantiles at DC_LEVELS in
# bin mass bins over range, leaving out every bin within gap (35 MeV) of a mass of excluded (the SR and gap of the
# X(3872), of the psi(2S) and of the null target: no signal enters the map), fitted per level with a polynomial of
# degree DC_DEGREE in the mass and kept on a 1 MeV grid over grid (outside range the curves of its edges); the input is
# replaced by its level at the mass of the candidate, the background quantile, uniform for the background at every
# mass, in the SR interpolated from the sidebands. Fitted on the DATA of the training (the skim of the case; CWoLa: the
# DATA it reads) and stored with the models (DECORRELATION_FILE), which the scoring applies.
DC_LEVELS = [0.001, 0.002, 0.005] + [k / 100 for k in range(1, 100)] + [0.995, 0.998, 0.999]
DC_DEGREE = 3
X_DECORRELATION = {"range": (3.60, 4.00), "bin": 0.005, "degree": DC_DEGREE, "levels": DC_LEVELS,
                   "excluded": (X3872_MASS, PSI2S_MASS, X_NULL_MASS), "gap": 0.035, "grid": (3.60, 4.00)}
for year, data, mc, chi2 in (("PbPb18", f"{X_PbPb18}_DATA.root", {k: f for k, f in CASES["ntmix"]["PbPb18"]["files"].items() if k != "data"}, 0.10),
                             ("PbPb23", f"{FLAT}/X3872/PbPb23/flat_ntmix_PbPb23_DATA.root", X_PbPb23_MC_FILES, 0.01),
                             ("PbPb24", f"{FLAT}/X3872/PbPb24/flat_ntmix_PbPb24_DATA.root", X_PbPb24_MC_FILES, 0.01),
                             ("PbPb25", f"{FLAT}/X3872/PbPb25/flat_ntmix_PbPb25_DATA.root", X_PbPb25_MC_FILES, 0.01),
                             ("PbPb26", f"{FLAT}/X3872/PbPb26/flat_ntmix_PbPb26_DATA.root", X_PbPb26_MC_FILES, 0.01),
                             ("ppRef", f"{FLAT}/X3872/ppRef24/flat_ntmix_ppRef_DATA.root", X_ppRef_MC_FILES, 0.01)):
    name = f"{year}_15pt_y24_{round(100 * chi2)}chi2P_Q015"
    CASES["ntmix"][name] = {
        "files": {"data": data, **mc}, **X_REGIONS_UNIVERSAL, "pt_bins": [15.0, 20.0, 50.0],
        "pre_cut": f"((Bpt > 15) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.15) && (Bchi2Prob > {chi2})",
        "features": [], "pool": [], "sets": X_SETS_2026_12_07}
    CASES["ntmix"][f"{name}_psi2s"] = {
        **CASES["ntmix"][name], **X_PSI2S_DRIVEN, **X_PSI2S_REGIONS_UNIVERSAL,
        "files": {"data": data, "signal": mc["spectator"], "signal_nonprompt": mc["spectator_nonprompt"],
                  "spectator": mc["signal"], "spectator_nonprompt": mc["signal_nonprompt"]}}
X_PER_YEAR = [name for name in CASES["ntmix"] if name.endswith(("_15pt_y24_1chi2P_Q015", "_15pt_y24_10chi2P_Q015"))]
X_PER_YEAR_PSI2S = [f"{name}_psi2s" for name in X_PER_YEAR]
# Run 2 + Run 3 merged (user, 2026-12-07): PbPb18 and PbPb23-26 in one training, with the cases, sets and regions of the
# per-year round (PbPb18_15pt_y24_10chi2P_Q015: Bchi2Prob > 0.10 for every year, as the 2018 flat files). The 2018 flat
# files carry the 2018 preselection; the Run 3 rows get the parts of it the Run 3 flat files reproduce,
# X_RUN2_CUTS_ON_RUN3: the dimuon window MUMU_CUT (keeps ~88% of the DATA, ~91% of the MC at 15-50 GeV), soft muon ID
# (99.5%) and acceptance (100%) of both muons, and on the DATA only (as 2018) CentBin <= 90 (100%). Not reproducible:
# the trigger matching of both muons (Bmu isTriggered is always 0 in Run 3 PbPb) and the track hits >= 11 (Run 3
# stores layers). The MC merged by luminosity: pThatreweight x L_year / sum L with the recorded (muon) luminosities
# X_LUMI (/nb; each year its MC since 2026-12-11, before it the PbPb25 MC stood for 2025 and 2026), branches DATAyear and
# MCsample (0 PbPb18, 1 PbPb23, 2 PbPb24, 3 PbPb25, 4 PbPb26). The merged files hold the candidate trees only, after the pre-cut (DATA inside data_range):
# merged_flat/ntmix/merge_ntmix.py PbPb1826.
X_LUMI = {"PbPb18": 1.7, "PbPb23": 1.72, "PbPb24": 1.67, "PbPb25": 2.31, "PbPb26": 2.55}
X_RUN2_CUTS_ON_RUN3 = f"{MUMU_CUT} && (Bmu1SoftMuID > 0) && (Bmu2SoftMuID > 0) && (Bmu1isAcc > 0) && (Bmu2isAcc > 0)"
X_RUN2_DATA_CUT_ON_RUN3 = "(CentBin <= 90)"
X_MERGED_1826 = "PbPb1826_15pt_y24_10chi2P_Q015"
X_PbPb1826 = f"/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection/merged_flat/ntmix/{X_MERGED_1826}/flat_ntmix_PbPb1826"
X_PbPb1826_FILES = {"data": f"{X_PbPb1826}_DATA.root", "signal": f"{X_PbPb1826}_MC_X3872.root",
                    "signal_nonprompt": f"{X_PbPb1826}_MC_X3872_nonPrompt.root", "spectator": f"{X_PbPb1826}_MC_PSI2S.root",
                    "spectator_nonprompt": f"{X_PbPb1826}_MC_PSI2S_nonPrompt.root"}
CASES["ntmix"][X_MERGED_1826] = {**CASES["ntmix"]["PbPb18_15pt_y24_10chi2P_Q015"], "files": X_PbPb1826_FILES}
# The psi(2S)-trained PbPb1826 selection takes one inclusive working point (user, 2026-12-11): at 15-20 GeV the Punzi FOM
# is flat (WP 0.39 for the psi(2S), 0.63 for the X(3872)), and that bin's background swamped the fits of 15-50 GeV.
CASES["ntmix"][f"{X_MERGED_1826}_psi2s"] = {
    **CASES["ntmix"]["PbPb18_15pt_y24_10chi2P_Q015_psi2s"], "pt_bins": [15.0, 50.0],
    "files": {"data": X_PbPb1826_FILES["data"], "signal": X_PbPb1826_FILES["spectator"], "signal_nonprompt": X_PbPb1826_FILES["spectator_nonprompt"],
              "spectator": X_PbPb1826_FILES["signal"], "spectator_nonprompt": X_PbPb1826_FILES["signal_nonprompt"]}}
# Run 3 merged (user, 2026-12-08): PbPb23-26 in one training, no Run 2 compatibility cut, pT 10-50, |y| < 2.4, Q < 0.15;
# centrality inclusive, 0-20% and 20-80% (CentBin in %, DATA and MC alike). The feature study with Bchi2Prob > 0.05 (the
# MC not trusted below; X_MERGED_2326 and its _cent* and _psi2s twins), CWoLa with the vertex cut of the flat files only
# (no MC in it; X_MERGED_2326_CWOLA and its _cent* twins). The MC by luminosity at generator level, as PbPb1826.
X_PbPb2326 = "/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection/merged_flat/ntmix/PbPb2326_10pt_y24_Q015/flat_ntmix_PbPb2326"
X_PbPb2326_FILES = {"data": f"{X_PbPb2326}_DATA.root", "signal": f"{X_PbPb2326}_MC_X3872.root",
                    "signal_nonprompt": f"{X_PbPb2326}_MC_X3872_nonPrompt.root", "spectator": f"{X_PbPb2326}_MC_PSI2S.root",
                    "spectator_nonprompt": f"{X_PbPb2326}_MC_PSI2S_nonPrompt.root"}
X_MERGED_2326 = "PbPb2326_10pt_y24_5chi2P_Q015"
X_MERGED_2326_CWOLA = "PbPb2326_10pt_y24_Q015"
X_CENT_2326 = {"": "", "_cent0to20": " && (CentBin < 20)", "_cent20to80": " && (CentBin >= 20) && (CentBin < 80)"}
for suffix, cent in X_CENT_2326.items():
    for name, chi2 in ((X_MERGED_2326, " && (Bchi2Prob > 0.05)"), (X_MERGED_2326_CWOLA, "")):
        CASES["ntmix"][f"{name}{suffix}"] = {
            "files": X_PbPb2326_FILES, **X_REGIONS_UNIVERSAL, "pt_bins": [10.0, 15.0, 20.0, 50.0],
            "pre_cut": f"((Bpt > 10) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.15){chi2}{cent}",
            "features": [], "pool": [], "sets": X_SETS_2026_12_07}
    CASES["ntmix"][f"{X_MERGED_2326}{suffix}_psi2s"] = {
        **CASES["ntmix"][f"{X_MERGED_2326}{suffix}"], **X_PSI2S_DRIVEN, **X_PSI2S_REGIONS_UNIVERSAL,
        "files": {"data": X_PbPb2326_FILES["data"], "signal": X_PbPb2326_FILES["spectator"], "signal_nonprompt": X_PbPb2326_FILES["spectator_nonprompt"],
                  "spectator": X_PbPb2326_FILES["signal"], "spectator_nonprompt": X_PbPb2326_FILES["signal_nonprompt"]}}
# ppRef with the cuts of X_MERGED_2326 (user, 2026-12-13: the hybrid classifier also on ppRef, where the signal stands
# out in the DATA): its DATA with its private MC, through the single-year merge "ppRef" (the columns DATAyear, MCsample).
X_ppRef_MERGED = "/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection/merged_flat/ntmix/ppRef_10pt_y24_Q015/flat_ntmix_ppRef"
X_ppRef_MERGED_FILES = {"data": f"{X_ppRef_MERGED}_DATA.root", "signal": f"{X_ppRef_MERGED}_MC_X3872.root",
                        "signal_nonprompt": f"{X_ppRef_MERGED}_MC_X3872_nonPrompt.root", "spectator": f"{X_ppRef_MERGED}_MC_PSI2S.root",
                        "spectator_nonprompt": f"{X_ppRef_MERGED}_MC_PSI2S_nonPrompt.root"}
X_ppRef_HYBRID = "ppRef_10pt_y24_5chi2P_Q015"
CASES["ntmix"][X_ppRef_HYBRID] = {**CASES["ntmix"][X_MERGED_2326], "files": X_ppRef_MERGED_FILES}
CASES["ntmix"][f"{X_ppRef_HYBRID}_psi2s"] = {
    **CASES["ntmix"][f"{X_MERGED_2326}_psi2s"],
    "files": {"data": X_ppRef_MERGED_FILES["data"], "signal": X_ppRef_MERGED_FILES["spectator"], "signal_nonprompt": X_ppRef_MERGED_FILES["spectator_nonprompt"],
              "spectator": X_ppRef_MERGED_FILES["signal"], "spectator_nonprompt": X_ppRef_MERGED_FILES["signal_nonprompt"]}}
# The merged samples (merged_flat/ntmix/merge_ntmix.py <name>): per year its flat files (the per-year cases), the cut of
# every row (the loosest pre-cut of the cases that read them; DATA also inside their data_range) and the extra cuts of
# all rows and of the DATA rows of the year; the MC luminosity of each MC sample (its generated candidates in gen_fiducial
# sum to L / sum L of the MC samples), the output files.
X_PER_YEAR_FILES = {year: CASES["ntmix"][f"{year}_15pt_y24_{10 if year == 'PbPb18' else 1}chi2P_Q015"]["files"]
                    for year in ("PbPb18", "PbPb23", "PbPb24", "PbPb25", "PbPb26")}
X_MERGES = {
    "PbPb1826": {"cut": CASES["ntmix"][X_MERGED_1826]["pre_cut"], "files": X_PbPb1826_FILES,
                 "years": {y: X_PER_YEAR_FILES[y] for y in ("PbPb18", "PbPb23", "PbPb24", "PbPb25", "PbPb26")},
                 "extra": {y: ("", "") if y == "PbPb18" else (X_RUN2_CUTS_ON_RUN3, X_RUN2_DATA_CUT_ON_RUN3)
                           for y in ("PbPb18", "PbPb23", "PbPb24", "PbPb25", "PbPb26")},
                 "mc_lumi": {y: X_LUMI[y] for y in ("PbPb18", "PbPb23", "PbPb24", "PbPb25", "PbPb26")},
                 "gen_fiducial": "(Gpt > 15) && (Gpt < 50) && (abs(Gy) < 2.4)"},
    "PbPb2326": {"cut": CASES["ntmix"][X_MERGED_2326_CWOLA]["pre_cut"], "files": X_PbPb2326_FILES,
                 "years": {y: X_PER_YEAR_FILES[y] for y in ("PbPb23", "PbPb24", "PbPb25", "PbPb26")},
                 "extra": {y: ("", "") for y in ("PbPb23", "PbPb24", "PbPb25", "PbPb26")},
                 "mc_lumi": {y: X_LUMI[y] for y in ("PbPb23", "PbPb24", "PbPb25", "PbPb26")},
                 "gen_fiducial": "(Gpt > 10) && (Gpt < 50) && (abs(Gy) < 2.4)"},
    "ppRef": {"cut": CASES["ntmix"][X_MERGED_2326_CWOLA]["pre_cut"], "files": X_ppRef_MERGED_FILES,
              "years": {"ppRef24": CASES["ntmix"]["ppRef_15pt_y24_1chi2P_Q015"]["files"]}, "extra": {"ppRef24": ("", "")},
              "mc_lumi": {"ppRef24": 1.0}, "gen_fiducial": "(Gpt > 10) && (Gpt < 50) && (abs(Gy) < 2.4)"}}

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
# batch of DISCO_BATCH per step. The scans draw lambda from DISCO_LAMBDAS (until 2026-12-07 3-300, no 0: without the
# penalty the NN learned the mass, AUC 0.98-0.995 with no psi(2S) left; since then 0, no penalty, as the fixed training of
# 2026-12-05 on raw inputs with one Delta R per set). Until 2026-12-02 a trial was kept only when it did not
# sculpt the mass (the SCULPT_* test at its working point, on its validation fold); since then (user) the sculpting
# is only recorded, and lambda is chosen by the FOM alone. XGBoost has no such penalty: it is the reference of what
# the decorrelation costs.
DISCO_LAMBDAS = (0.0,)
DISCO_BATCH = 1024
# A model sculpts the mass when R_gap (ml_fom.sculpting at the working point) is more than SCULPT_SIGMA sigma
# from 1, or more than SCULPT_MAX_DEVIATION from 1 whatever its error: the background next to the peak then
# differs from the line through the sidebands (R in the Punzi sidebands holds some real signal and is only
# reported). The second limit catches a model that keeps background only around the peak: the line through
# its empty sidebands is ~0 with a large error, and R_gap = 500 +- 162 was only 3.1 sigma from 1. A crosscheck
# since 2026-12-02 (user): no trial and no candidate is rejected for it (NN and XGB trials that sculpted were
# rejected until then, XGB since 2026-11-11, when without a mass penalty it reached R_gap 1.3-1.95 in the
# overtrained ppRef and PbPb23 refits). The scans record R_gap of every trial; the feature study shows the
# sculpting of every candidate (sculpting.pdf, score_vs_mass.pdf) and flags it in status.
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

# Model selection (methods/ML_common/ml_fom.py). FOM: the validation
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
# crowd against 1 (~60% of the signal above 0.999), so they take finer steps; the X(3872) 0.01 since 2026-12-07 (user;
# 0.02 before), the first level of the optimalCUT_X_punzi.C grid.
THRESHOLD_STEP = {"ntmix": 0.01, "ntKp": 0.001, "ntphi": 0.001, "ntKstar": 0.001}
# Overtraining pass/fail (train vs validation in the scans; in a refit every fold model against its validation and
# test folds together, ml_fom.refit_overtraining, so that the sample fluctuation of a single fold counts half: the
# ppRef sideband fold 4 failed the background KS of the model validated on it in every input set): AUC gap <= the
# larger of MAX_AUC_GAP and AUC_GAP_SIGMA times its statistical uncertainty (Hanley-McNeil with effective entries).
# A failing trial is never chosen. The weighted KS p-values of the signal and background scores are a crosscheck
# only: computed, reported (training log, metrics.json; the KS distances in score_distributions.pdf) and flagged
# (ks_passed) when below KS_PVALUE_MIN divided by the number of fold models tested together (K_FOLDS for a refit:
# the refit is then flagged by chance as often as one model). 2026-12-02 (user): the gate is loosened, "we may be rejecting good trainings
# that are still reasonable in terms of metrics": the KS test no longer gates, and MAX_AUC_GAP is 0.03 instead of
# 0.01 (limit = max(0.03, AUC_GAP_SIGMA sigma)). In the last round the XGB scan trials had a train - validation AUC
# gap of median 0.021 and 90% quantile 0.074, with a 3-sigma limit of ~0.02; at 0.03, 26% of them still fail (real
# overfitting); every NN gap was below 0.05. The X(3872) PbPb23 signal MC has ~3.4k effective entries of
# 118k (the pThat-5 and pThat-10 campaigns carry ~70% of the weight): a model fitted on the test split
# alone showed a train - validation gap of 0.016 +- 0.012, so a fixed 0.01 rejected every trial.
# AUC_GAP_SIGMA is per tree. X(3872) at pT > 10: ~300 validation signal candidates with weight > 50 carry
# half of its weight (N_eff ~650-950), and the split, the same for every trial, already moves the AUC of a
# single untrained input by up to 0.025 between training and validation; at 2 sigma 95% of the XGB
# trials failed (gap ~3.5 sigma for depth 2 and min_child_weight 500 alike), at 3 sigma 20% pass.
KS_PVALUE_MIN = 0.01
MAX_AUC_GAP = 0.03
AUC_GAP_SIGMA = {"ntmix": 3.0, "ntKp": 2.0, "ntphi": 2.0, "ntKstar": 2.0}

# The fixed training (2026-12-04, user: one XGB and NN setup for both approaches): the XGBoost and NN of every CWoLa
# training and of the feature-study cases with fixed_training, without a hyperparameter scan, so that the MC-supervised
# and the CWoLa selections of a year differ only by their label (signal MC or SR DATA, against the sideband DATA): the
# same folds (K_FOLDS), the same inputs, the same models (XGB_train.train_model, NN_train.train_network), the same
# training metric. Three steps, each with its own quantity:
#   training loss     the weighted binary cross-entropy (XGBoost binary:logistic, the NN BCE)
#   training metric   what chooses the model on the validation fold (XGBoost: the round of the early stopping; NN: the
#                     epoch kept, and the learning-rate steps): the same weighted BCE, on the validation fold (2026-12-05
#                     baseline, user; for a day before, the label-1 efficiency at 2% of the sideband DATA of the fold,
#                     arXiv:1902.02634, with the NN the mean of its 5 best epochs: ~60 events per fold, noise)
#   figure of merit   what chooses the cut on the score, after the classification (ml_fom.study_metrics, the Punzi FOM;
#                     CWoLa: see CWOLA_SB_EFFICIENCIES)
# Conservative for the weak and noisy CWoLa label (the signal a small fraction of the SR) and for the heavy pThat weights
# of the signal MC (1% of the X(3872) MC carries half of its weight): shallow trees with large leaves. The NN: no mass
# penalty (disco_lambda 0: in CWoLa, where the label is the mass region, the penalty punished the resonance itself: best
# epochs 1-14, SR-vs-sideband AUC ~0.50; dCor^2 of the score and the mass is still recorded per epoch), batches of 8192
# (~20-40 psi(2S) candidates each in CWoLa instead of ~3-5), FIXED_NN_EPOCHS epochs, the learning rate halved after
# lr_patience epochs without a lower validation loss, and the model that of its epoch of lowest validation loss.
# XGBoost stops early on the validation log loss (the last eval_metric; the AUC is recorded).
FIXED_XGB = {"objective": "binary:logistic", "eval_metric": ["auc", "logloss"], "tree_method": "hist", "max_depth": 3,
             "eta": 0.05, "min_child_weight": 200.0, "subsample": 0.8, "lambda": 10.0, "nthread": 4}
FIXED_XGB_ROUNDS = 2000
FIXED_XGB_EARLY_STOPPING = 100
FIXED_NN = {"activation": "silu", "batch_size": 8192, "dropout": 0.03, "hidden_layers": 3, "hidden_units": 64,
            "learning_rate": 1e-3, "lr_factor": 0.5, "lr_patience": 10, "weight_decay": 1e-5, "disco_lambda": 0.0,
            "loss": "bce", "pretrain_epochs": 0, "monitor": "loss"}
FIXED_NN_EPOCHS = 150
# The NN training losses (NN_train.batch_loss; params "loss", 2026-12-07, user): constant class weights only shift the
# optimal logit, so what the loss changes is where the network spends its capacity; the Punzi cut lives in the tail of
# the background (~0.1-1% of it kept). Each loss on the signal MC (pThat weights) against the sideband DATA, per batch:
#   bce     weighted binary cross-entropy (the baseline)
#   focal   BCE x (1 - p_true)^focal_gamma (arXiv:1708.02002): the well-classified candidates count less
#   auc     pairwise logistic loss -log sigmoid(z_s - z_b) over every signal-background pair: the ROC area
#   pauc    the same against the pauc_fraction highest-scored background only: the ROC area at low background efficiency
#   punzi   -e_S / S_min(B), the Punzi FOM (PUNZI_A, PUNZI_B) with the score as a soft cut: e_S its weighted mean on the
#           signal, B the window background (ml_fom.window_background) x its mean on the background (arXiv:2110.00810)
# Every loss but bce starts with pretrain_epochs of BCE; the epoch kept is that of the lowest validation loss after them
# (monitor "loss"), and the scores are then calibrated (Platt: sigmoid(a z + b) fitted with the BCE of the validation
# fold, folded into the last layer), ranking unchanged, so that the Punzi grid (THRESHOLD_STEP) resolves them.
NN_LOSSES = ("bce", "focal", "auc", "pauc", "punzi")
# The methods of ML_qml (QML_METHODS, 2026-12-07, user; methods/ML_qml/README.md), each a network of the NN trainer
# (params "architecture", NN_train.build_model) with its folds, inputs, training loop and calibration, Qiskit from the venv
# of ML_qml/run_qml_batch.sh:
#   svm    the L2 support vector machine with the Gaussian kernel (random Fourier features): the classical control of qsvm
#   qsvm   the same SVM with the quantum fidelity kernel of a Qiskit feature map (QSVC), exact in its primal form
#   vqc    the variational quantum classifier: feature map, trainable ansatz, logit s <Z...Z> + b
# The SVMs train with the squared hinge loss (the L2-SVM; its minimizer, unlike the hinge's, ranks as the likelihood
# ratio, which the Punzi tail and CWoLa need) and the weight decay as their L2 penalty, then are calibrated as the NN
# losses; the vqc with the BCE. The feature study scans them (ML_qml/qml_architectures.suggest_params, NN_optuna.py
# --architecture); CWoLa trains them with FIXED_QML for FIXED_NN_EPOCHS epochs, keeping the epoch of lowest validation loss.
# The values: model 0 of PbPb25 psi(2S), set0 (2026-12-07; validation AUC / Punzi FOM: xgb 0.797 / 0.00194, nn 0.814 /
# 0.00196, svm 0.805 / 0.00190, qsvm 0.798 / 0.00193, vqc 0.780 / 0.00181): the quantum kernel needs a small bandwidth
# (0.25: 0.795 / 0.00189, 0.5: 0.757 / 0.00161, 1: 0.687 / 0.00133), the vqc 3 layers of data re-uploading.
FIXED_QML_COMMON = {"batch_size": 8192, "lr_factor": 0.5, "lr_patience": 10, "disco_lambda": 0.0, "pretrain_epochs": 0, "monitor": "loss"}
FIXED_QML = {
    "svm": {**FIXED_QML_COMMON, "architecture": "svm", "loss": "squared_hinge", "learning_rate": 1e-2, "weight_decay": 1e-4,
            "rff_features": 2048, "gamma": 1.0},
    "qsvm": {**FIXED_QML_COMMON, "architecture": "qsvm", "loss": "squared_hinge", "learning_rate": 3e-2, "weight_decay": 1e-4,
             "feature_map": "zz", "fm_reps": 2, "entanglement": "linear", "bandwidth": 0.1},
    "vqc": {**FIXED_QML_COMMON, "architecture": "vqc", "loss": "bce", "learning_rate": 3e-2, "weight_decay": 0.0, "feature_map": "zz",
            "fm_reps": 1, "entanglement": "linear", "bandwidth": 0.25, "layers": 3, "ansatz": "real_amplitudes", "ansatz_reps": 1,
            "observable": "parity"},
}
# The decorrelation map of a training (ml_samples.decorrelation_map), next to its fold models; the scoring (*_apply.py)
# applies it.
DECORRELATION_FILE = "decorrelation.npz"

# =============================================================================
# CWoLa (methods/ML_cwola/CWoLa.py)
# =============================================================================

# Classification Without Labels (arXiv:1902.02634): a classifier trained on DATA alone, the candidates of a signal region
# (SR, |Bmass - target| < sr_half_width, X_HALF_WIDTHS) against those of the training sidebands of the target
# (CWOLA_TARGETS). With a resonance in the SR and none in the sidebands, the best SR-vs-sideband classifier is a monotonic
# function of the signal/background likelihood ratio: a selection learned without MC. It holds only while the
# background inputs do not depend on the mass: every input is mass-decorrelated (the decorrelation of the tree), and the
# targets test the rest:
#   X3872   the X(3872)
#   psi2S   the positive control: a large peak
#   null    the negative control at 3.779 GeV (X_NULL_MASS), between the two with no resonance (sidebands
#           3.704-3.744 and 3.814-3.854 GeV): a peak there is mass sculpting
# Every DATA candidate is scored by the model of its fold (EvtNo % K_FOLDS) that never saw it: a model applied to its
# own training candidates would turn their fluctuations in the SR into a peak.
# Data sets (2026-12-04 evening, user): the per-year cases (X_PER_YEAR), read from their skims (the pre-cut of the case
# applied, DATA inside data_range, every input there; make_skims.py first) with their MC, used only to evaluate the
# selection (the signal efficiency of the Punzi FOM, ROC, pT dependence; never in the training); pT 15-50 GeV. Run 3
# ntmix DATA starts at Bpt 5 GeV: a 7.5-15 GeV range is for a later round.
X_SKIMS = "/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection_V0/skims/ntmix"
# Since 2026-12-07 also the merged Run 2 + Run 3 case (X_MERGED_1826, user: enough X(3872) under the background to train on).
# Since 2026-12-08 the Run 3 merged CWoLa cases (X_MERGED_2326_CWOLA, inclusive and per centrality), pT 10-50.
CWOLA_YEARS = X_PER_YEAR + [X_MERGED_1826] + [f"{X_MERGED_2326_CWOLA}{suffix}" for suffix in X_CENT_2326]
CWOLA_DATA = {name: f"{X_SKIMS}/{name}/skim_ntmix_{name}_DATA.root" for name in CWOLA_YEARS}
CWOLA_MC = {name: {kind: f"{X_SKIMS}/{name}/skim_ntmix_{name}_{kind}.root" for _, kind, _ in INPUTS["ntmix"].values() if kind != "DATA"}
            for name in CWOLA_YEARS}
CWOLA_PRE_CUT = {name: CASES["ntmix"][name]["pre_cut"] for name in CWOLA_YEARS}
CWOLA_PT_RANGES = ((15, 50), (10, 50))   # each data set its own (cwola.sub --pt-low)
# name: mass, sculpting range (the line fit of the sculpting check, ml_fom.sculpting, outside the training sidebands, and the
# background fit of the working points, CWoLa.background_fit), the inputs (the evaluation signal and spectators): X3872
# those of the X(3872) cases, psi2S those of the psi(2S)-driven ones (X_PSI2S_DRIVEN), null those of the X(3872) (it has no
# signal: its Punzi FOM is that of the X(3872) MC), the training sidebands (from, to in Bmass): X_NEAR_SIDEBANDS of each
# (3.95-4.00 GeV alone for the X(3872) and psi(2S) for a round on 2026-12-06, see X_NEAR_SIDEBANDS). Since 2026-12-06
# (user) only the psi(2S) is trained on the per-year cases (too little X(3872) signal in its SR to learn from); the X(3872)
# is searched with the psi(2S)-trained cut (CWOLA_CROSS_TARGETS; similar kinematics). On the merged case (2026-12-07, user)
# the X(3872) is trained too (no null target: the selection is judged by the peaks it brings out).
CWOLA_TARGETS = {"X3872": (X3872_MASS, (3.75, 4.00), INPUTS["ntmix"], X_NEAR_SIDEBANDS[X3872_MASS]),
                 "psi2S": (PSI2S_MASS, (3.60, 3.80), X_PSI2S_DRIVEN["inputs"], X_NEAR_SIDEBANDS[PSI2S_MASS]),
                 "null": (X_NULL_MASS, (X_NULL_MASS - X_SIDEBANDS[X_NULL_MASS][1], X_NULL_MASS + X_SIDEBANDS[X_NULL_MASS][1]), INPUTS["ntmix"],
                          X_NEAR_SIDEBANDS[X_NULL_MASS])}
# The SR: that of every ntmix code (X_HALF_WIDTHS); the Punzi sidebands the training ones (since 2026-12-07; until
# 2026-12-04 +-5 MeV, training sidebands 25-65 then 35-75 MeV, Punzi sidebands 15-35 MeV, then for a day from the start
# of the training ones, then 7.5 MeV outside the SR, 20 MeV wide).
# Inputs: the sets of the per-year cases (X_SETS_2026_12_07) as they are, as in their MC trainings (2026-12-05 baseline,
# user; mass-decorrelated from 2026-11-20: the raw pion pT fractions and Delta R of the 2026-11-20 test failed the null
# target, an efficiency hump ~100 MeV wide on any SR, and every _raw set of 2026-12-04 sculpted). Without MC in the training the vertex
# probability (its MC modelling is not trusted) can be used; no displacement input (prompt selection) but the track
# impact parameter of the user's set1.
CWOLA_SETS = {name: (features, False) for name, features in X_SETS_2026_12_07.items()}
CWOLA_METHODS = ("xgb", "nn") + QML_METHODS
# The cut (2026-12-07, user: no MC in the cut; the Punzi maximum of the signal MC of 2026-12-04 kept the CWoLa tail, where
# the enrichment lives, out of reach): the cross-fitted Z scan of the DATA (CWoLa.cross_fit) on the cuts keeping the
# CWOLA_SCAN_POINTS fractions of the training-sideband DATA log-spaced from 1 to CWOLA_SCAN_MIN_EFFICIENCY (the CWoLa
# scores crowd around 0.5: 100% to 1% of the sidebands is 0.499-0.539, too fine for THRESHOLD_STEP). For each fold (the
# K_FOLDS of the training), the fraction where (N - B) / sqrt(B) of the other folds (B: the Punzi-sideband DATA passing
# the cut times the SR / Punzi-sideband ratio of the DATA before the cut, >= CWOLA_MIN_BACKGROUND; since 2026-12-08, the
# scaling by the widths assumed a flat background, and the curved one of the X(3872) put its working points at 80-99% of
# the sidebands, counting Z 3-12 against 1-3 of the fit) is maximal, applied to that fold; N and B summed over the folds:
# no candidate is counted with a cut chosen on it. Its counting Z is calibrated by CWOLA_TOYS background-only toys
# (CWoLa.null_toys: the SR of each fold replaced by Poisson(N) candidates, N its count before the cut, with scores drawn
# from its sideband DATA, the same procedure run on each).
# The signal MC is a reference only (its Punzi curve and efficiency). The significance of the cut (CWoLa.excess): N, the
# DATA in the SR passing it, against B, the background of a fit of the passing DATA with the SR masked
# (CWoLa.background_fit: a binned Poisson likelihood of exp(polynomial of degree CWOLA_FIT_DEGREE) in the mass over the
# sculpting range of the target, in bins of bin from the SR edges outward) with its error sigma_B from the covariance of
# the fit; Z of N over B +- sigma_B (the profile likelihood of a count with an uncertain background; G. Cowan, "Discovery
# sensitivity for a counting experiment with background uncertainty", 2012). Also at the fixed fractions of the sideband
# DATA of arXiv:1902.02634, CWOLA_SB_EFFICIENCIES (chosen before the data is seen).
CWOLA_SB_EFFICIENCIES = (0.10, 0.02, 0.005)
CWOLA_FIT_DEGREE = 2
# A diagnostic since 2026-12-04: the maximum of (N - B) / sqrt(B) over the scan of all folds (punzi.pdf, metrics
# "scan_maximum"), its local Z, and its Z from the toys. The maximum of a noisy curve that reads the SR picks up its
# fluctuations (PbPb1826 psi(2S)-trained cut on the X(3872): Z 6.33 at the maximum, a low sideband fluctuation, against
# 4.21 from the fit); the toys and the null target measure how much.
CWOLA_SCAN_POINTS = 1000
CWOLA_SCAN_MIN_EFFICIENCY = 1e-3
CWOLA_MIN_BACKGROUND = 20.0
CWOLA_TOYS = 1000
# The hyperparameters (2026-12-07, user: CWoLa MC-agnostic, "only after training we can use it as spectator"): an Optuna
# scan of CWOLA_OPTUNA_TRIALS trials (at most CWOLA_OPTUNA_HOURS, the jobs are "testmatch") of the search space of the
# feature study per case, method, set and target (CWoLa.tune), on the DATA alone: objective the enrichment of the SR over
# the training sidebands in the validation fold, (N_SR - r N_SB) / sqrt(r N_SB) with r their ratio before the cut (0 for a
# score blind to the difference, whatever the background shape), averaged over the cuts keeping 20 log-spaced fractions of
# the sidebands from CWOLA_OPTUNA_EFFICIENCIES[0] to [1] (the tail, where the CWoLa signal lives; not the AUC, set by the
# bulk); a trial whose inner sidebands (the half next to the SR) are enriched the same way over the outer ones by more
# than CWOLA_MASS_GATE learned the mass and is rejected (the null target retired for the merged case, user).
CWOLA_OPTUNA_TRIALS = 50
CWOLA_OPTUNA_HOURS = 48
CWOLA_OPTUNA_EFFICIENCIES = (0.5, 0.01)
CWOLA_MASS_GATE = 2.0
# The other peak of a target (user): the cut keeping the same fraction of the sideband DATA as the working point, for its
# SR (mass_<other>_cut.pdf), on the score or on 1 - score, the side where its prompt MC lies (its median above or below
# that of the sideband DATA); on the score side, the same cut as the target's (the psi(2S)-trained cut on the X(3872)).
CWOLA_CROSS_TARGETS = {"X3872": "psi2S", "psi2S": "X3872"}
# The mass plots: mass_punzi_cut.pdf at the working point (the median of its fold cuts); mass_punzi_cut_1percent_cut.pdf
# that one first, then in CWOLA_FINE_STEPS steps per decade of its fraction of the sideband DATA, from 2x looser to the
# last cut keeping a sideband candidate. On each page the cut (score >= or <= its value; off the working point also how much tighter or looser it is,
# in the fraction of the sideband DATA it keeps) and N, B, excess and Z of every window.
CWOLA_FINE_STEPS = 10
# At most this many SR and sideband candidates train (a random subset; every candidate is scored): the B0 PbPb DATA.
CWOLA_MAX_USED = 4000000

# Per tree (CWoLa.py --tree), what the settings above are for the X(3872):
#   data, mc            the DATA file and the evaluation MC files (by kind) of each data set
#   pt_ranges           Bpt from, to
#   pre_cut             per data set, the cut beyond the Bpt range
#   mass_range          the DATA read, scored and plotted
#   decorrelation       the mass decorrelation of the inputs (ml_samples.decorrelation_map)
#   targets             name: mass, sculpting range, inputs, training sidebands (from, to in Bmass)
#   sr_half_width       by mass (every target), the half width of its SR; its Punzi sidebands are its training sidebands
#                       (since 2026-12-07), the sculpting line outside them
#   sets                name: (inputs, decorrelated)
#   bin                 the bins of the background fit and of data_excess.pdf
#   data_fraction       per data set, the fraction of the events read (by EvtNo, independent of the fold); 1 if absent
CWOLA = {"ntmix": {"data": CWOLA_DATA, "mc": CWOLA_MC, "pt_ranges": CWOLA_PT_RANGES, "pre_cut": CWOLA_PRE_CUT,
                   "mass_range": (3.60, 4.00), "decorrelation": X_DECORRELATION,
                   "targets": CWOLA_TARGETS,
                   "sr_half_width": X_HALF_WIDTHS, "sets": CWOLA_SETS,
                   "bin": 0.0025, "data_fraction": {}}}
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
        "pt_ranges": ((7.5, 50),), "pre_cut": {y: "(abs(By) < 2.4) && (Bchi2Prob > 0.05)" for y in CWOLA_B_YEARS},
        "mass_range": (peak - 0.235, CWOLA_B_NULL + 0.235),
        "decorrelation": {"range": (peak - (0.065 if sides == (1,) else 0.235), CWOLA_B_NULL + 0.235), "bin": 0.010,
                          "degree": DC_DEGREE, "levels": DC_LEVELS, "excluded": (peak, CWOLA_B_NULL), "gap": 0.065,
                          "grid": (peak - 0.235, CWOLA_B_NULL + 0.235)},
        "targets": {name: (mass, (mass - 0.235, mass + 0.235), INPUTS[tree], tuple(tuple(sorted((mass + side * 0.065, mass + side * 0.235))) for side in sides))
                    for name, mass in ((name, peak), ("null", CWOLA_B_NULL))},
        "sr_half_width": {peak: half, CWOLA_B_NULL: half},
        "sets": {"pool": ([f.removesuffix("_log") for f in POOL[tree]], True),
                 "pool_raw": ([f.removesuffix("_log") for f in POOL[tree]], False)},
        "bin": 0.010,
        "data_fraction": {y: 0.2 for y in CWOLA_B_YEARS if tree == "ntKstar" and y != "ppRef"}}
