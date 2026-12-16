import argparse
import copy
import json
import platform
import sys
from datetime import datetime, timezone
import numpy as np
import uproot
import torch
from torch import nn
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from sklearn.metrics import auc as sklearn_auc, confusion_matrix, roc_auc_score, roc_curve
import sklearn

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ML_common"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "ML_qml"))
import ml_fom
import ml_samples
import ml_plots
from ml_samples import settings


# =============================================================================
# Configuration
# =============================================================================

# Cases, inputs, pre-cuts and training sidebands are in ML_selection/settings.py; training reads the
# skims made by ML_selection/scripts/make_skims.py. Outputs in nn_outputs/<tree>/<year>_<fom>/.
# Features passed through log1p before standardization (heavy-tailed inputs) are settings.LOG_FEATURES,
# by flat-tree name. The transform is stored inside the model.
# Sample size: settings.MAX_SIGNAL and MAX_BACKGROUND. A training is settings.K_FOLDS models (ml_fom.fold_splits),
# each with the loss params["loss"] (settings.NN_LOSSES, batch_loss) and the mass penalty lambda x dCor^2(score, Bmass)
# on the DATA of its training folds (settings.DISCO_*; lambda 0 since 2026-12-07). The network is the MLP, or with
# params["architecture"] the kernel SVMs and the variational quantum classifier of ML_qml (build_model).
RANDOM_STATE = 42
DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")

# NN training controls.
MAX_EPOCHS     = 150
EARLY_STOPPING = 15
VERBOSE_EVAL   = 5
NTHREAD        = 4

# NN model hyperparameters.
NN_PARAMS = {
    "activation": "silu",
    "batch_size": 256,
    "dropout": 0.029017660353167773,
    "hidden_layers": 4,
    "hidden_units": 64,
    "learning_rate": 0.0014753881417661754,
    "lr_factor": 0.5,
    "lr_patience": 4,
    "weight_decay": 3.638079234932926e-06,
    "disco_lambda": 10.0,
    "loss": "bce",
    "pretrain_epochs": 0,
    "monitor": "auc",
}
# Output files.
OUTPUT_MODEL = 'nn_X3872_vs_sideband_fold{}.pt'   # one per fold model
HISTORY_RANGE = (0.75, 1.0)   # AUC axis of training_history.pdf (CWoLa: its SR-vs-sideband AUC range)
OUTPUT_REPORT = 'training_report.root'
OUTPUT_SCORES = 'scores.root'

CURRENT_CASE = None
CURRENT_FOM = None
CURRENT_FEATURES = None
OUTPUT_DIR = None


# =============================================================================
# Model Definition
# =============================================================================

ACTIVATIONS = {"relu": nn.ReLU, "silu": nn.SiLU, "elu": nn.ELU, "tanh": nn.Tanh, "leaky_relu": nn.LeakyReLU}


class X3872Classifier(nn.Module):
    """Fully connected binary classifier.

    Input preprocessing (log1p on selected features, then standardization) is
    stored as buffers, so the saved model takes raw branch values as input.
    forward() returns logits; predict_proba() returns scores in [0, 1].
    """

    def __init__(self, n_features, hidden_layers, hidden_units, dropout, activation):
        super().__init__()
        self.register_buffer("log_mask", torch.zeros(n_features, dtype=torch.bool))
        self.register_buffer("feature_mean", torch.zeros(n_features))
        self.register_buffer("feature_std", torch.ones(n_features))

        layers = []
        width_in = n_features
        for _ in range(hidden_layers):
            layers += [
                nn.Linear(width_in, hidden_units),
                nn.BatchNorm1d(hidden_units),
                ACTIVATIONS[activation](),
                nn.Dropout(dropout),
            ]
            width_in = hidden_units
        layers.append(nn.Linear(width_in, 1))
        self.network = nn.Sequential(*layers)

    def set_preprocessing(self, log_mask, mean, std):
        self.log_mask.copy_(torch.as_tensor(log_mask, dtype=torch.bool))
        self.feature_mean.copy_(torch.as_tensor(mean, dtype=torch.float32))
        self.feature_std.copy_(torch.as_tensor(std, dtype=torch.float32))

    def preprocess(self, x):
        x = torch.where(self.log_mask, torch.log1p(torch.clamp(x, min=0.0)), x)
        return (x - self.feature_mean) / self.feature_std

    def forward(self, x):
        return self.network(self.preprocess(x)).squeeze(-1)

    def predict_proba(self, x):
        return torch.sigmoid(self.forward(x))


def build_model(n_features, params):
    """The MLP, or with params["architecture"] (settings.QML_METHODS: svm, qsvm, vqc) the network of ML_qml behind the same
    preprocessing (ML_qml/README.md). The models before 2026-12-07 have no architecture: MLPs."""
    if params.get("architecture", "mlp") == "mlp":
        return X3872Classifier(
            n_features=n_features,
            hidden_layers=int(params["hidden_layers"]),
            hidden_units=int(params["hidden_units"]),
            dropout=float(params["dropout"]),
            activation=params["activation"],
        )
    import qml_architectures   # here: Qiskit, from the venv of ML_qml/run_qml_batch.sh, only for these networks
    model = X3872Classifier(n_features=n_features, hidden_layers=0, hidden_units=1, dropout=0.0, activation="silu")
    model.network = qml_architectures.network(n_features, params)
    return model


def fit_preprocessing(model, x_train, feature_names):
    log_mask = np.array([name in settings.LOG_FEATURES for name in feature_names], dtype=bool)
    x = np.asarray(x_train, dtype=np.float64).copy()
    x[:, log_mask] = np.log1p(np.clip(x[:, log_mask], 0.0, None))
    mean = x.mean(axis=0)
    std = x.std(axis=0)
    std[std == 0.0] = 1.0
    model.set_preprocessing(log_mask, mean, std)


def save_model(model, path, params, feature_names, best_epoch):
    torch.save(
        {
            "format_version": 1,
            "state_dict": model.state_dict(),
            "nn_params": dict(params),
            "feature_names": list(feature_names),
            "log_features": list(settings.LOG_FEATURES),
            "best_epoch": int(best_epoch),
            "sample": CURRENT_CASE["name"],
        },
        path,
    )


def load_model(path):
    checkpoint = torch.load(path, map_location=DEVICE, weights_only=True)
    model = build_model(len(checkpoint["feature_names"]), checkpoint["nn_params"])
    model.load_state_dict(checkpoint["state_dict"])
    model.to(DEVICE).eval()
    return model, checkpoint


@torch.no_grad()
def predict_scores(model, x, device=None, batch_size=65536):
    device = device or next(model.parameters()).device
    model.eval()
    x_tensor = torch.as_tensor(np.asarray(x, dtype=np.float32))
    scores = []
    for start in range(0, len(x_tensor), batch_size):
        batch = x_tensor[start:start + batch_size].to(device)
        scores.append(model.predict_proba(batch).cpu())
    return torch.cat(scores).numpy().astype(np.float32)


def batch_loss(logits, y, w, loss, params, window_bkg):
    """The loss `loss` (settings.NN_LOSSES, and squared_hinge, the loss of the SVMs of ML_qml) of a batch of logits, labels y
    (1 signal, 0 background) and weights w. window_bkg: the background in the Punzi window before any cut
    (ml_fom.window_background), the B of the punzi loss."""
    if loss == "squared_hinge":
        return torch.sum(w * torch.clamp(1.0 - (2.0 * y - 1.0) * logits, min=0.0) ** 2) / torch.sum(w)
    bce = nn.functional.binary_cross_entropy_with_logits(logits, y, reduction="none")
    if loss == "bce":
        return torch.sum(bce * w) / torch.sum(w)
    if loss == "focal":
        return torch.sum((1.0 - torch.exp(-bce)) ** float(params["focal_gamma"]) * bce * w) / torch.sum(w)
    signal, background = y == 1, y == 0
    if loss == "punzi":
        score = torch.sigmoid(logits)
        efficiency = torch.sum(score[signal] * w[signal]) / torch.sum(w[signal])
        b = window_bkg * torch.sum(score[background] * w[background]) / torch.sum(w[background])
        a, n_sigma, sqrt_b = settings.PUNZI_A, settings.PUNZI_B, torch.sqrt(b)
        return -efficiency / (n_sigma**2 / 2.0 + a * sqrt_b + n_sigma / 2.0 * torch.sqrt(n_sigma**2 + 4.0 * a * sqrt_b + 4.0 * b))
    # auc and pauc: -log sigmoid(z_s - z_b) of every signal-background pair (pauc: the pauc_fraction highest-scored background).
    z_b, w_b = logits[background], w[background]
    if loss == "pauc":
        z_b, top = torch.topk(z_b, int(np.ceil(float(params["pauc_fraction"]) * len(z_b))))
        w_b = w_b[top]
    pairs = nn.functional.softplus(z_b[None, :] - logits[signal][:, None])
    return torch.sum(w[signal][:, None] * pairs * w_b[None, :]) / (torch.sum(w[signal]) * torch.sum(w_b))


@torch.no_grad()
def evaluate_loss(model, x_tensor, y_tensor, w_tensor, batches, loss, params, window_bkg, device):
    """The loss of the candidates in the given batches (index tensors, fixed from epoch to epoch): the mean of the batch
    losses weighted by the batch weights (the weighted mean over the candidates for bce and focal)."""
    model.eval()
    loss_sum = 0.0
    weight_sum = 0.0
    for index in batches:
        wb = w_tensor[index].to(device)
        loss_sum += float(batch_loss(model(x_tensor[index].to(device)), y_tensor[index].to(device), wb, loss, params, window_bkg)) * float(torch.sum(wb))
        weight_sum += float(torch.sum(wb))
    return loss_sum / weight_sum


def distance_correlation(x, y, w):
    """Weighted squared distance correlation of x and y (DisCo, arXiv:2001.05310): 0 when they are independent,
    differentiable."""
    w = w / w.mean()
    centered = []
    for v in (x, y):
        d = torch.abs(v[:, None] - v[None, :])
        row = (d * w).mean(dim=1)
        centered.append(d - row[None, :] - row[:, None] + (row * w).mean())
    a, b = centered
    return ((a * b * w).mean(dim=1) * w).mean() / torch.sqrt(((a * a * w).mean(dim=1) * w).mean() * ((b * b * w).mean(dim=1) * w).mean())


def train_network(
    x_train, y_train, w_train, x_val, y_val, w_val, penalty,
    params, max_epochs, early_stopping, feature_names, window_bkg,
    verbose_eval=0, seed=RANDOM_STATE, epoch_callback=None,
):
    """Train one network with the loss params["loss"] (batch_loss; BCE for its first params["pretrain_epochs"] epochs) and
    early stopping on params["monitor"]: the weighted validation AUC ("auc", the default NN_PARAMS) or the validation value
    of the training loss ("loss", in the batches of the training size, fixed); the learning rate follows the same quantity
    (its schedule starts again when the pretraining ends), and the epoch kept is the best one after the pretraining. The
    batches split the shuffled candidates into equal parts of at most params["batch_size"] (every pair loss needs both
    classes in a batch). With any loss but bce, the scores are then calibrated: sigmoid(a z + b) fitted to the weighted BCE
    of the validation candidates, folded into the last layer (the ranking unchanged), so that a cut grid of fixed steps
    resolves them. window_bkg: the B of the punzi loss (batch_loss). History: on 2026-12-04 the trainings followed the
    validation BCE; on 2026-12-05 the fixed training followed the label-1 efficiency at 2% of the sideband DATA ("tail",
    removed) and averaged its 5 best epochs (removed with it).

    penalty: (x, bmass, weight) of the DATA of the training folds in sculpting_range. Every step adds params["disco_lambda"] x
    dCor^2(score, Bmass) of DISCO_BATCH of them, scored with the BatchNorm running statistics and without
    dropout, as the model scores; history["disco"] is dCor^2 on a fixed 4 x DISCO_BATCH of them per epoch.
    Returns (model, history, best_epoch). The returned model carries the weights from the best epoch.
    epoch_callback(epoch, validation_scores) may raise to stop training (used for Optuna pruning).
    """
    np.random.seed(seed)
    torch.manual_seed(seed)
    device = DEVICE
    model = build_model(len(feature_names), params)
    fit_preprocessing(model, x_train, feature_names)
    model.to(device)

    optimizer = torch.optim.AdamW(
        model.parameters(),
        lr=float(params["learning_rate"]),
        weight_decay=float(params["weight_decay"]),
    )
    x_train_t = torch.as_tensor(np.asarray(x_train, dtype=np.float32))
    y_train_t = torch.as_tensor(np.asarray(y_train, dtype=np.float32))
    w_train_t = torch.as_tensor(np.asarray(w_train, dtype=np.float32))
    x_val_t = torch.as_tensor(np.asarray(x_val, dtype=np.float32))
    y_val_t = torch.as_tensor(np.asarray(y_val, dtype=np.float32))
    w_val_t = torch.as_tensor(np.asarray(w_val, dtype=np.float32))

    penalty_x, penalty_mass, penalty_w = (torch.as_tensor(np.asarray(a, dtype=np.float32)) for a in penalty)
    disco_lambda = float(params["disco_lambda"])
    pretrain = int(params["pretrain_epochs"])
    generator = torch.Generator().manual_seed(seed)
    n_train_batches, n_val_batches = (int(np.ceil(len(a) / int(params["batch_size"]))) for a in (x_train_t, x_val_t))
    fixed_batches = {name: torch.tensor_split(torch.randperm(len(a), generator=generator), n)
                     for name, a, n in (("train", x_train_t, n_train_batches), ("validation", x_val_t, n_val_batches))}
    disco_pick = torch.randint(0, len(penalty_x), (4 * settings.DISCO_BATCH,), generator=generator)
    history = {
        "epoch": [],
        "train_loss": [],
        "validation_loss": [],
        "train_auc": [],
        "validation_auc": [],
        "learning_rate": [],
        "disco": [],
    }
    best = (-np.inf, 0, None)   # (monitored value, epoch, weights) of the best epoch
    epochs_without_improvement = 0

    for epoch in range(1, max_epochs + 1):
        loss_name = "bce" if epoch <= pretrain else params["loss"]
        if epoch in (1, pretrain + 1):
            scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer, mode="max", factor=float(params["lr_factor"]),
                                                                   patience=int(params["lr_patience"]))
        model.train()
        for index in torch.tensor_split(torch.randperm(len(x_train_t), generator=generator), n_train_batches):
            xb = x_train_t[index].to(device)
            yb = y_train_t[index].to(device)
            wb = w_train_t[index].to(device)
            optimizer.zero_grad(set_to_none=True)
            loss = batch_loss(model(xb), yb, wb, loss_name, params, window_bkg)
            if disco_lambda > 0.0:
                pick = torch.randint(0, len(penalty_x), (settings.DISCO_BATCH,), generator=generator)
                model.eval()
                penalty_score = model.predict_proba(penalty_x[pick].to(device))
                model.train()
                loss = loss + disco_lambda * distance_correlation(penalty_score, penalty_mass[pick].to(device), penalty_w[pick].to(device))
            loss.backward()
            optimizer.step()

        score_train = predict_scores(model, x_train, device)
        score_val = predict_scores(model, x_val, device)
        train_auc = roc_auc_score(y_train, score_train, sample_weight=w_train)
        val_auc = roc_auc_score(y_val, score_val, sample_weight=w_val)
        history["epoch"].append(epoch)
        history["train_loss"].append(evaluate_loss(model, x_train_t, y_train_t, w_train_t, fixed_batches["train"], loss_name, params, window_bkg, device))
        history["validation_loss"].append(evaluate_loss(model, x_val_t, y_val_t, w_val_t, fixed_batches["validation"], loss_name, params, window_bkg, device))
        history["train_auc"].append(float(train_auc))
        history["validation_auc"].append(float(val_auc))
        history["learning_rate"].append(float(optimizer.param_groups[0]["lr"]))
        with torch.no_grad():
            history["disco"].append(float(distance_correlation(model.predict_proba(penalty_x[disco_pick].to(device)),
                                                               penalty_mass[disco_pick].to(device), penalty_w[disco_pick].to(device))))
        value = {"auc": val_auc, "loss": -history["validation_loss"][-1]}[params["monitor"]]
        scheduler.step(value)

        if epoch > pretrain:
            if value > best[0]:
                best = (value, epoch, copy.deepcopy(model.state_dict()))
                epochs_without_improvement = 0
            else:
                epochs_without_improvement += 1

        if verbose_eval and (epoch == 1 or epoch % verbose_eval == 0):
            print(
                f"[{epoch}]\ttrain-loss:{history['train_loss'][-1]:.5f}"
                f"\tvalidation-loss:{history['validation_loss'][-1]:.5f}"
                f"\ttrain-auc:{train_auc:.5f}\tvalidation-auc:{val_auc:.5f}"
                f"\tlr:{history['learning_rate'][-1]:.2e}\tdCor2(score, Bmass):{history['disco'][-1]:.5f}"
            )
        if epoch_callback is not None:
            epoch_callback(epoch, score_val)
        if epochs_without_improvement >= early_stopping:
            if verbose_eval:
                print(f"Early stopping at epoch {epoch}; best epoch {best[1]} (validation {params['monitor']} {abs(best[0]):.5f})")
            break

    model.load_state_dict(best[2])
    model.eval()
    if params["loss"] != "bce":
        with torch.no_grad():
            z_val = torch.cat([model(x_val_t[index].to(device)) for index in fixed_batches["validation"]])
            order = torch.cat(fixed_batches["validation"])
            y_cal, w_cal = y_val_t[order].to(device), w_val_t[order].to(device)
        calibration = torch.tensor([1.0, 0.0], device=device, requires_grad=True)
        lbfgs = torch.optim.LBFGS([calibration], max_iter=200, line_search_fn="strong_wolfe")

        def calibration_loss():
            lbfgs.zero_grad()
            value = batch_loss(calibration[0] * z_val + calibration[1], y_cal, w_cal, "bce", params, window_bkg)
            value.backward()
            return value

        lbfgs.step(calibration_loss)
        scale, shift = calibration.detach().tolist()
        with torch.no_grad():
            model.network[-1].weight.mul_(scale)
            model.network[-1].bias.mul_(scale).add_(shift)
        if verbose_eval:
            print(f"Score calibration: logit x {scale:.4g} + {shift:.4g}")
    return model, history, best[1]


# =============================================================================
# Training Workflow
# =============================================================================

def configure_case(case_name, fom, features=None, output_dir=None, pt_range=None):
    """The case, FOM, inputs (default: its production features) and output folder of this run (default:
    nn_outputs/<tree>/<year>_<fom>)."""
    global CURRENT_CASE, CURRENT_FOM, CURRENT_FEATURES, OUTPUT_DIR
    CURRENT_CASE = ml_samples.case(case_name, pt_range=pt_range)
    CURRENT_FOM = fom
    CURRENT_FEATURES = list(features or CURRENT_CASE["features"])
    OUTPUT_DIR = Path(output_dir or f"nn_outputs/{CURRENT_CASE['tree']}/{CURRENT_CASE['year']}_{fom}")


def load_params(path):
    """Hyperparameters, maximum epochs, early stopping and training seed from a scan summary
    (the seed of its job, so the refit reproduces the chosen trial) or a JSON dict."""
    content = json.loads(Path(path).read_text())
    if "best_params" not in content:
        return content, MAX_EPOCHS, EARLY_STOPPING, RANDOM_STATE
    config = content["config"]
    return content["best_params"], config["max_epochs"], config["early_stopping"], content["seed"]


def parse_args():
    parser = argparse.ArgumentParser(description="Train the PyTorch NN classifier of one case.")
    parser.add_argument("--case", choices=ml_samples.CASES, required=True, help="<tree>/<year>, e.g. ntKp/PbPb23.")
    parser.add_argument("--fom", choices=ml_fom.FOMS, required=True)
    parser.add_argument("--features", help="Comma-separated inputs (default: the production features of the tree).")
    parser.add_argument("--params-json", help="Scan summary or JSON dict with the hyperparameters.")
    parser.add_argument("--output-dir", help="Output folder (default: nn_outputs/<tree>/<year>_<fom>).")
    parser.add_argument("--max-signal", type=int, default=settings.MAX_SIGNAL)
    parser.add_argument("--max-background", type=int, default=settings.MAX_BACKGROUND)
    parser.add_argument("--pt-range", nargs=2, type=float, metavar=("LOW", "HIGH"),
                        help="The model of one pT bin: only the candidates with LOW <= Bpt < HIGH.")
    return parser.parse_args()


def main(case_name, fom, features=None, params_json=None, output_dir=None,
         max_signal=settings.MAX_SIGNAL, max_background=settings.MAX_BACKGROUND, pt_range=None):
    configure_case(case_name, fom, features, output_dir, pt_range)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(NTHREAD)
    # The hyperparameters (with the loss and the monitored quantity): a scan summary or JSON dict; else the fixed training
    # of the case (settings.FIXED_NN: no early stopping, the epoch of lowest validation loss); else the defaults.
    if params_json:
        params, max_epochs, early_stopping, training_seed = load_params(params_json)
    elif CURRENT_CASE["fixed_training"]:
        params, max_epochs, early_stopping, training_seed = settings.FIXED_NN, settings.FIXED_NN_EPOCHS, settings.FIXED_NN_EPOCHS, RANDOM_STATE
    else:
        params, max_epochs, early_stopping, training_seed = NN_PARAMS, MAX_EPOCHS, EARLY_STOPPING, RANDOM_STATE

    print("Training case:", CURRENT_CASE["name"])
    print("Model selection FOM:", CURRENT_FOM)
    print("Features:", ", ".join(CURRENT_FEATURES))
    print("Hyperparameters:", params)
    print("Device:", DEVICE)
    data = ml_samples.load_training_data(CURRENT_CASE, CURRENT_FEATURES, max_signal, max_background,
                                         RANDOM_STATE, with_extras=True)
    window_bkg = data["window_background"]
    print("Pre-cut of the skims:", data["pre_cut"])
    print("Signal / background candidates used:", data["stats"]["signal_used"]["entries"], "/", data["stats"]["background_used"])
    print("Background in the Punzi signal window before the classifier cut:", window_bkg)
    if data["decorrelation"]:
        np.savez(OUTPUT_DIR / settings.DECORRELATION_FILE, **data["decorrelation"])
        print("Inputs mass-decorrelated; map saved to", OUTPUT_DIR / settings.DECORRELATION_FILE)
    candidates, dat = data["candidates"], data["data"]
    k_folds = settings.K_FOLDS

    # Model k: test fold k, early stopping on fold k + 1, trained on the others with the mass penalty on their DATA.
    # It scores, for the scores file, fold k (test), fold k + 1 (validation), fold k + 2 (train, one of its training
    # folds), and the DATA and spectators of fold k: every candidate once per role.
    roles = {"train": [], "validation": [], "test": []}
    sculpt, spectators = [], {key: [] for key in data["spectators"]}
    histories, best_epochs, importances = [], [], []
    for k in range(k_folds):
        print(f"=== model {k} of {k_folds}: test fold {k}, validation fold {(k + 1) % k_folds}")
        tr, va, _ = ml_fom.fold_splits(candidates, k)
        low, high = CURRENT_CASE["sculpting_range"]
        training_folds = (dat["fold"] != k) & (dat["fold"] != (k + 1) % k_folds) & (dat["bmass"] > low) & (dat["bmass"] < high)
        model, history, best_epoch = train_network(
            tr["x"], tr["y"], tr["w"], va["x"], va["y"], va["w"],
            (dat["x"][training_folds], dat["bmass"][training_folds], dat["weight"][training_folds]),
            params=params,
            max_epochs=max_epochs,
            early_stopping=early_stopping,
            feature_names=CURRENT_FEATURES,
            window_bkg=window_bkg,
            verbose_eval=VERBOSE_EVAL,
            seed=training_seed + k,
        )
        print_train_validation_metric_diff(history, best_epoch)
        for role, fold in (("test", k), ("validation", (k + 1) % k_folds), ("train", (k + 2) % k_folds)):
            part = {name: values[candidates["fold"] == fold] for name, values in candidates.items()}
            roles[role].append({**part, "score": predict_scores(model, part["x"]), "model": np.full(len(part["y"]), k)})
        mine = dat["fold"] == k
        sculpt.append({"bmass": dat["bmass"][mine], "bpt": dat["bpt"][mine], "score": predict_scores(model, dat["x"][mine])})
        for key, part in data["spectators"].items():
            mine = part["fold"] == k
            spectators[key].append({"w": part["w"][mine], "bpt": part["bpt"][mine], "score": predict_scores(model, part["x"][mine])})
        save_model(model, OUTPUT_DIR / OUTPUT_MODEL.format(k), params, CURRENT_FEATURES, best_epoch)
        importances.append(permutation_importance(model, va["x"], va["y"], va["w"]))
        histories.append(history)
        best_epochs.append(best_epoch)
    print("Saved models to", OUTPUT_DIR / OUTPUT_MODEL.format("<k>"))
    save_model_card(model, params, CURRENT_FEATURES, best_epochs)
    splits = {role: {name: np.concatenate([part[name] for part in parts]) for name in parts[0] if name != "x"}
              for role, parts in roles.items()}
    sculpt = {name: np.concatenate([part[name] for part in sculpt]) for name in sculpt[0]}
    spectators = {key: {name: np.concatenate([part[name] for part in parts]) for name in parts[0]} for key, parts in spectators.items()}
    importance = np.mean(importances, axis=0)

    validation = ml_fom.evaluate(splits["train"], splits["validation"], window_bkg, CURRENT_CASE)
    test = ml_fom.evaluate(splits["train"], splits["test"], window_bkg, CURRENT_CASE, threshold=validation["punzi_threshold"])
    ml_fom.print_evaluation("Validation", validation)
    ml_fom.print_evaluation("Test", test)
    # The verdict of the refit: every model against its validation and test folds together.
    ml_fom.print_evaluation("Validation + test", ml_fom.refit_overtraining(splits, window_bkg, CURRENT_CASE, validation["punzi_threshold"]))
    print(f"Selected FOM {CURRENT_FOM} on validation: {validation[CURRENT_FOM]:.6f}")

    tr, te = splits["train"], splits["test"]
    save_training_history(histories, best_epochs, params["loss"])
    save_roc_plot(te["y"], te["score"], te["w"])
    save_feature_importance(importance, CURRENT_FEATURES)
    save_score_distributions(tr["score"], tr["y"], tr["w"], te["score"], te["y"], te["w"], spectators, validation["punzi_threshold"])
    save_confusion_matrix_plot(te["y"], te["score"], validation["punzi_threshold"], te["w"])
    save_training_report(
        model=model,
        histories=histories,
        best_epochs=best_epochs,
        importance=importance,
        score_train=tr["score"],
        y_train=tr["y"],
        w_train=tr["w"],
        score_test=te["score"],
        y_test=te["y"],
        w_test=te["w"],
        spectators=spectators,
        validation=validation,
        test=test,
        window_bkg=window_bkg,
        pre_cut=data["pre_cut"],
        params=params,
        max_signal=max_signal,
        max_background=max_background,
        max_epochs=max_epochs,
        early_stopping=early_stopping,
        sample_stats=data["stats"],
    )
    ml_fom.write_scores(OUTPUT_DIR / OUTPUT_SCORES, splits, sculpt, spectators, {
                            "method": params.get("architecture", "nn"), "sample": CURRENT_CASE["name"], "pt_range": CURRENT_CASE["pt_range"], "fom": CURRENT_FOM,
                            "features": CURRENT_FEATURES, "window_background": window_bkg,
                            "pre_cut": data["pre_cut"], "params": params, "random_state": RANDOM_STATE,
                            "training_seed": training_seed, "best_epochs": [int(e) for e in best_epochs],
                            "monitor": params["monitor"], "k_folds": k_folds, "decorrelation": CURRENT_CASE["decorrelation"],
                            "importance": dict(zip(CURRENT_FEATURES, (importance / importance.sum()).tolist())),
                            "importance_method": "permutation (validation AUC drop), mean of the fold models",
                        })
    print("Saved scores to", OUTPUT_DIR / OUTPUT_SCORES)


def print_train_validation_metric_diff(history, best_epoch):
    index = best_epoch - 1
    train_auc = history["train_auc"][index]
    validation_auc = history["validation_auc"][index]
    print(
        f"Train-validation AUC difference at best epoch {best_epoch}: "
        f"{train_auc - validation_auc:.6f} (train={train_auc:.6f}, validation={validation_auc:.6f})"
    )


def permutation_importance(model, x_test, y_test, w_test, n_repeats=3):
    """Weighted AUC drop when each feature column is shuffled (on the validation split)."""
    rng = np.random.default_rng(RANDOM_STATE)
    base_auc = roc_auc_score(y_test, predict_scores(model, x_test), sample_weight=w_test)
    drops = np.zeros(x_test.shape[1], dtype=np.float64)
    for column in range(x_test.shape[1]):
        column_drops = []
        for _ in range(n_repeats):
            x_perm = np.array(x_test, copy=True)
            x_perm[:, column] = rng.permutation(x_perm[:, column])
            perm_auc = roc_auc_score(y_test, predict_scores(model, x_perm), sample_weight=w_test)
            column_drops.append(base_auc - perm_auc)
        drops[column] = np.mean(column_drops)
    return np.clip(drops, 0.0, None)


# =============================================================================
# Plot Helpers
# =============================================================================

def save_model_card(model, params, feature_names, best_epochs):
    """model_card.json and model_card.txt in OUTPUT_DIR (user, 2026-12-08: always a file of what the final model is, to
    follow it from case to case; scripts/model_cards.py tabulates them): the method, the inputs, the hyperparameters, the
    network layer by layer with its trainable parameters (for the networks of ML_qml their circuit,
    qml_architectures.describe, with its Qiskit drawing in the .txt) and the epoch every fold model keeps."""
    architecture = params.get("architecture", "mlp")
    card = {"method": "nn" if architecture == "mlp" else architecture, "sample": CURRENT_CASE["name"], "features": list(feature_names),
            "log_features": [f for f in feature_names if f in settings.LOG_FEATURES], "params": params,
            "trainable_parameters": int(sum(p.numel() for p in model.parameters() if p.requires_grad)),
            "network": str(model.network), "best_epochs": [int(e) for e in best_epochs]}
    drawing = ""
    if architecture != "mlp":
        import qml_architectures   # here: Qiskit, only for these networks
        card["circuit"], drawing = qml_architectures.describe(len(feature_names), params)
    (OUTPUT_DIR / "model_card.json").write_text(json.dumps(card, indent=1, default=str))
    lines = [f"{card['method']} of {card['sample']}", f"inputs: {', '.join(card['features'])} (log1p: {', '.join(card['log_features']) or 'none'})",
             "hyperparameters: " + ", ".join(f"{k} {v}" for k, v in sorted(params.items())),
             f"trainable parameters: {card['trainable_parameters']}; epoch kept per fold model: {card['best_epochs']}", "", card["network"]]
    if drawing:
        lines += ["", "circuit: " + ", ".join(f"{k} {v}" for k, v in card["circuit"].items()), "", drawing]
    (OUTPUT_DIR / "model_card.txt").write_text("\n".join(lines) + "\n")


def save_training_history(histories, best_epochs, loss):
    """Per epoch of every fold model, training solid, validation dashed, best epoch dotted: the AUC (top, always on
    HISTORY_RANGE, so that the histories of all candidates compare at a glance) and the training loss (bottom: the BCE of
    the pretraining epochs, then the loss of the training; dCor^2 per epoch stays in training_report.root)."""
    fig, (ax, ax_loss) = plt.subplots(2, 1, figsize=(7, 8), sharex=True)
    for k, (history, best_epoch) in enumerate(zip(histories, best_epochs)):
        epochs, color = np.asarray(history["epoch"]), f"C{k}"
        gap = history["train_auc"][best_epoch - 1] - history["validation_auc"][best_epoch - 1]
        ax.plot(epochs, history["train_auc"], lw=1.5, color=color, label=f"model {k}: best epoch {best_epoch}, AUC gap {gap:.4f}")
        ax.plot(epochs, history["validation_auc"], lw=1.5, ls="--", color=color)
        ax_loss.plot(epochs, history["train_loss"], lw=1.5, color=color)
        ax_loss.plot(epochs, history["validation_loss"], lw=1.5, ls="--", color=color)
        for axis in (ax, ax_loss):
            axis.axvline(best_epoch, color=color, ls=":", lw=1)
    ax.set_ylabel("AUC (training solid, validation dashed)")
    ax.set_ylim(*HISTORY_RANGE)
    ax.legend(fontsize=8, loc="lower right")
    ax_loss.set_xlabel("Epoch")
    ax_loss.set_ylabel(f"{loss} loss (training solid, validation dashed)")
    for axis in (ax, ax_loss):
        axis.grid(alpha=0.3)
    fig.tight_layout()
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "training_history.pdf")
    plt.close(fig)


def save_roc_plot(y_test, score_test, w_test):
    fpr, tpr, _ = roc_curve(y_test, score_test, sample_weight=w_test)
    roc_auc = sklearn_auc(fpr, tpr)

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot(fpr, tpr, lw=2, label=f"ROC (AUC = {roc_auc:.4f})")
    ax.plot([0, 1], [0, 1], "--", color="gray")
    ax.set_xlabel("Background efficiency")
    ax.set_ylabel("Signal efficiency")
    ax.set_title("ROC Curve")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "roc_curve.pdf")
    plt.close(fig)


def save_feature_importance(importance, feature_names):
    total = np.sum(importance)
    percent = 100.0 * importance / total if total > 0 else np.zeros_like(importance)
    order = np.argsort(percent)[::-1]
    ordered_features = np.array(feature_names)[order]
    ordered_percent = percent[order]
    cumulative_percent = np.cumsum(ordered_percent)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.barh(ordered_features, cumulative_percent, color="tab:green", alpha=0.35, label="Cumulative")
    ax.scatter(ordered_percent, ordered_features, color="black", zorder=3, label="Individual")
    for feature, individual, cumulative in zip(ordered_features, ordered_percent, cumulative_percent):
        ax.text(cumulative + 1.0, feature, f"{cumulative:.1f}%", va="center", fontsize=8)
        ax.text(individual + 1.0, feature, f"{individual:.1f}%", va="center", fontsize=8, color="black")
    ax.invert_yaxis()
    ax.set_xlabel("Permutation importance (validation AUC drop) [%]")
    ax.set_title("Cumulative Feature Importance (permutation)")
    ax.set_xlim(0.0, 108.0)
    ax.grid(axis="x", alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "feature_importance.pdf")
    plt.close(fig)


SPECTATOR_STYLES = (("gold", "--"), ("tab:purple", ":"), ("tab:green", "-."))


def save_score_distributions(score_train, y_train, w_train, score_test, y_test, w_test, spectators, threshold):
    """Normalized signal and background scores, train and test, with the prompt spectator MC samples of the
    case (not the nonprompt ones), the working point (threshold, dashed) and the test-train difference."""
    bins = np.linspace(0.0, 1.0, 21)
    bin_centers = 0.5 * (bins[1:] + bins[:-1])
    fig, (ax, ax_diff) = plt.subplots(
        2,
        1,
        figsize=(7, 7),
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05},
    )
    hists, ks = {}, {}
    for name, label in (("signal", 1), ("background", 0)):
        in_train, in_test = y_train == label, y_test == label
        for split, scores, weights, mask in (("train", score_train, w_train, in_train), ("test", score_test, w_test, in_test)):
            hists[name, split] = np.histogram(scores[mask], bins=bins, weights=weights[mask] / np.sum(weights[mask]))[0]
        ks[name] = ml_fom.ks_statistic(score_train[in_train], score_test[in_test], w_train[in_train], w_test[in_test])

    for name, color in (("signal", "tab:orange"), ("background", "tab:blue")):
        ax.stairs(hists[name, "train"], bins, lw=2, color=color, label=f"{name.capitalize()} train")
        ax.stairs(hists[name, "test"], bins, fill=True, alpha=0.25, color=color, label=f"{name.capitalize()} test")
        train = hists[name, "train"]
        difference = np.where(train > 0, 100.0 * (hists[name, "test"] - train) / np.where(train > 0, train, 1.0), np.nan)
        ax_diff.plot(bin_centers, difference, marker="o", ms=3, lw=1.5, color=color, label=name.capitalize())
    prompt = {key: part for key, part in spectators.items() if not key.endswith("_nonprompt")}
    for (key, part), (color, style) in zip(prompt.items(), SPECTATOR_STYLES):
        ax.hist(part["score"], bins=bins, weights=part["w"] / np.sum(part["w"]), histtype="step", lw=2, linestyle=style,
                color=color, label=CURRENT_CASE["inputs"][key]["label"])
    for axis in (ax, ax_diff):
        axis.axvline(threshold, color="black", ls="--", lw=1, label=f"working point: score >= {threshold:.4f}" if axis is ax else None)
    ax_diff.axhline(0.0, color="gray", lw=1)

    ax.set_ylabel("Normalized entries")
    ax.set_title("Score Distributions")
    ax.grid(alpha=0.3)
    distribution_legend = ax.legend(fontsize=9, loc="upper left")
    ax.add_artist(distribution_legend)
    ks_handles = [
        Line2D([], [], linestyle="none", label=f"Signal: {ks['signal']:.4f}"),
        Line2D([], [], linestyle="none", label=f"Background: {ks['background']:.4f}"),
    ]
    ax.legend(
        handles=ks_handles,
        fontsize=9,
        title="Weighted KS",
        title_fontsize=9,
        loc="upper left",
        bbox_to_anchor=(0.48, 1.0),
        handlelength=0,
        handletextpad=0,
    )
    ax_diff.set_xlabel("NN score")
    ax_diff.set_ylabel("(test-train)/train [%]")
    ax_diff.grid(alpha=0.3)
    ax_diff.legend(fontsize=8, loc="best")
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "score_distributions.pdf")
    plt.close(fig)


def save_confusion_matrix_plot(y_test, score_test, threshold, w_test):
    y_pred = (score_test >= threshold).astype(int)
    cm = confusion_matrix(y_test, y_pred, sample_weight=w_test, labels=[0, 1])

    fig, ax = plt.subplots(figsize=(5, 4))
    im = ax.imshow(cm, cmap="Blues")
    ax.set_xticks([0, 1])
    ax.set_yticks([0, 1])
    ax.set_xticklabels(["Pred. bkg", "Pred. sig"])
    ax.set_yticklabels(["True bkg", "True sig"])
    ax.set_title(f"Confusion Matrix (thr = {threshold:.3f})")
    for i in range(2):
        for j in range(2):
            ax.text(j, i, f"{cm[i, j]:.3f}", ha="center", va="center", color="black")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    ml_plots.label_sample(fig, CURRENT_CASE["label"])
    fig.savefig(OUTPUT_DIR / "confusion_matrix.pdf")
    plt.close(fig)


# =============================================================================
# Persistent Training Report
# =============================================================================

def save_training_report(
    model,
    histories,
    best_epochs,
    importance,
    score_train,
    y_train,
    w_train,
    score_test,
    y_test,
    w_test,
    spectators,
    validation,
    test,
    window_bkg,
    pre_cut,
    params,
    max_signal,
    max_background,
    max_epochs,
    early_stopping,
    sample_stats,
):
    threshold = validation["punzi_threshold"]
    signal_train = y_train == 1
    signal_test = y_test == 1
    background_train = y_train == 0
    background_test = y_test == 0
    fpr, tpr, roc_thresholds = roc_curve(y_test, score_test, sample_weight=w_test)
    cm = confusion_matrix(y_test, (score_test >= threshold).astype(np.int8), sample_weight=w_test, labels=[0, 1])

    importance_sum = np.sum(importance)
    importance_fraction = importance / importance_sum if importance_sum > 0.0 else np.zeros_like(importance)

    bins = np.linspace(0.0, 1.0, 26)
    score_histograms = {"bin_low": bins[:-1], "bin_high": bins[1:]}
    for name, scores, weights in (
        ("signal_train", score_train[signal_train], w_train[signal_train]),
        ("background_train", score_train[background_train], w_train[background_train]),
        ("signal_test", score_test[signal_test], w_test[signal_test]),
        ("background_test", score_test[background_test], w_test[background_test]),
    ) + tuple((f"spectator_{key}", part["score"], part["w"]) for key, part in spectators.items()):
        weights = np.asarray(weights, dtype=np.float64)
        score_histograms[name] = np.histogram(scores, bins=bins, weights=weights / np.sum(weights))[0]

    n_parameters = int(sum(p.numel() for p in model.parameters()))
    metadata = {
        "format_version": 2,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "host": platform.node(),
        "python_version": sys.version,
        "package_versions": {
            "numpy": np.__version__,
            "uproot": uproot.__version__,
            "torch": torch.__version__,
            "scikit_learn": sklearn.__version__,
        },
        "device": str(DEVICE),
        "sample": CURRENT_CASE["name"],
        "pt_range": CURRENT_CASE["pt_range"],
        "fom": CURRENT_FOM,
        "fom_settings": ml_fom.fom_settings(CURRENT_CASE),
        "window_background": window_bkg,
        "skims": {key: part["skim"] for key, part in CURRENT_CASE["inputs"].items()},
        "trees": {key: part["tree"] for key, part in CURRENT_CASE["inputs"].items()},
        "features": list(CURRENT_FEATURES),
        "log_features": list(settings.LOG_FEATURES),
        "signal_cut": pre_cut,
        "background_sideband_cut": CURRENT_CASE["training_sideband_cut"],
        "mc_weight_branch": settings.MC_WEIGHT_BRANCH,
        "class_weighting": "pThat-weighted signal and unit-weight data, normalized to equal class sums",
        "random_state": RANDOM_STATE,
        "max_signal": max_signal,
        "max_background": max_background,
        "max_epochs": max_epochs,
        "early_stopping": early_stopping,
        "nn_params": params,
        "n_parameters": n_parameters,
        "architecture": str(model),
        "model_file": OUTPUT_MODEL,
        "k_folds": settings.K_FOLDS,
        "best_epochs": [int(e) for e in best_epochs],
        "report_file": OUTPUT_REPORT,
        "sample_statistics": sample_stats,
    }
    # validation_*: model selection (train vs validation); test_*: final check (train vs test)
    # at the validation working point.
    metrics = {f"validation_{name}": float(value) for name, value in validation.items() if name != "per_model"}
    metrics.update({f"test_{name}": float(value) for name, value in test.items() if name != "per_model"})
    metrics.update({
        "train_entries": float(len(y_train)),
        "test_entries": float(len(y_test)),
        "train_weight_sum": float(np.sum(w_train)),
        "test_weight_sum": float(np.sum(w_test)),
        "n_parameters": float(n_parameters),
    })

    report_path = OUTPUT_DIR / OUTPUT_REPORT
    with uproot.recreate(report_path) as report:
        report["metadata_json"] = json.dumps(metadata, indent=2, sort_keys=True)
        report["metrics"] = {name: np.asarray([value], dtype=np.float64) for name, value in metrics.items()}
        report["training_history"] = {
            "model": np.concatenate([np.full(len(h["epoch"]), k, dtype=np.int32) for k, h in enumerate(histories)]),
            **{name: np.concatenate([np.asarray(h[name], dtype=np.int32 if name == "epoch" else np.float64) for h in histories])
               for name in ("epoch", "train_auc", "validation_auc", "train_loss", "validation_loss",
                            "learning_rate", "disco")},
        }
        report["roc_curve"] = {
            "false_positive_rate": np.asarray(fpr, dtype=np.float64),
            "true_positive_rate": np.asarray(tpr, dtype=np.float64),
            "threshold": np.asarray(roc_thresholds, dtype=np.float64),
        }
        report["confusion_matrix"] = {
            "true_class": np.repeat(np.asarray([0, 1], dtype=np.int8), 2),
            "predicted_class": np.tile(np.asarray([0, 1], dtype=np.int8), 2),
            "weighted_count": np.asarray(cm, dtype=np.float64).reshape(-1),
        }
        report["feature_importance"] = {
            "feature_index": np.arange(len(CURRENT_FEATURES), dtype=np.int32),
            "auc_drop": np.asarray(importance, dtype=np.float64),
            "importance_fraction": np.asarray(importance_fraction, dtype=np.float64),
        }
        report["feature_names_json"] = json.dumps(CURRENT_FEATURES)
        report["score_distributions"] = {
            name: np.asarray(values, dtype=np.float64)
            for name, values in score_histograms.items()
        }
    print("Saved training report to", report_path)


# =============================================================================
# Script Entry Point
# =============================================================================

if __name__ == "__main__":
    args = parse_args()
    main(args.case, args.fom, args.features.split(",") if args.features else None, args.params_json,
         args.output_dir, args.max_signal, args.max_background, args.pt_range)
