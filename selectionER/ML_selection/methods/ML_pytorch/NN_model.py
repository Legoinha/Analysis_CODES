"""The neural network (nn): a PyTorch multilayer perceptron for tabular data, and the training loop it shares with the quantum
kernel classifier (ML_qml/QSVM_model.py).

    raw inputs -> log1p (settings.LOG_FEATURES), standardization -> [embedding] -> hidden layers -> logit

Both steps of the preprocessing are fitted on the training folds and stored with the model. The scan chooses the rest:
  embedding  none, or piecewise_linear: every input on its own becomes embedding_size learned piecewise-linear functions of
             it, with a knot at each of its embedding_bins quantiles (Gorishniy et al., arXiv:2203.05556). The network can then
             turn sharply where an input separates the classes, as trees do, and stays linear between the knots.
  hidden     hidden_layers of hidden_units nodes each: linear, normalization (none, batch, layer), activation, dropout. With
             residual, a layer adds to its input instead of replacing it: deep networks train as easily as shallow ones.
Loss: the weighted BCE; AdamW, the learning rate halved after lr_patience epochs without a lower validation BCE, early stopping
on the validation BCE, the weights of its best epoch kept. The interface is that of ML_xgboost/XGB_model.py."""
import copy

import numpy as np
import torch
from sklearn.metrics import roc_auc_score
from torch import nn

import ml_fom
from ml_samples import settings

OUTPUT_MODEL = "nn_fold{}.pt"
IMPORTANCE = "increase of the validation BCE when the input is shuffled"
MONITOR_N = 200000
ACTIVATIONS = {"relu": nn.ReLU, "silu": nn.SiLU, "gelu": nn.GELU, "tanh": nn.Tanh}
NORMALIZATIONS = {"none": nn.Identity, "batch": nn.BatchNorm1d, "layer": nn.LayerNorm}


def suggest_params(trial, n_features):
    params = {"embedding": trial.suggest_categorical("embedding", ["none", "piecewise_linear"]),
              "hidden_layers": trial.suggest_int("hidden_layers", 1, 6),
              "hidden_units": trial.suggest_categorical("hidden_units", [16, 32, 64, 128, 256]),
              "residual": trial.suggest_categorical("residual", [True, False]),
              "normalization": trial.suggest_categorical("normalization", list(NORMALIZATIONS)),
              "activation": trial.suggest_categorical("activation", list(ACTIVATIONS)),
              "dropout": trial.suggest_float("dropout", 0.0, 0.5),
              "learning_rate": trial.suggest_float("learning_rate", 1e-4, 3e-2, log=True),
              "weight_decay": trial.suggest_float("weight_decay", 1e-7, 1e-1, log=True),
              "batch_size": trial.suggest_categorical("batch_size", [2048, 4096, 8192, 16384]),
              "lr_patience": trial.suggest_int("lr_patience", 2, 8)}
    if params["embedding"] == "piecewise_linear":
        params.update(embedding_bins=trial.suggest_int("embedding_bins", 4, 64, log=True),
                      embedding_size=trial.suggest_categorical("embedding_size", [4, 8, 16]))
    return params


class PiecewiseLinear(nn.Module):
    """Every input to size piecewise-linear functions of it: a linear term, and one slope per bin between its quantiles
    (fit_bins). The slopes start at 0, the functions as straight lines. Beyond the first and last quantile they go on straight."""

    def __init__(self, n_features, bins, size):
        super().__init__()
        self.register_buffer("edges", torch.zeros(n_features, bins + 1))
        self.slopes = nn.Parameter(torch.zeros(n_features, bins, size))
        self.linear = nn.Parameter(torch.randn(n_features, size) / np.sqrt(size))
        self.bias = nn.Parameter(torch.zeros(n_features, size))

    def fit_bins(self, x):
        self.edges.copy_(torch.as_tensor(np.quantile(x, np.linspace(0, 1, self.edges.shape[1]), axis=0).T))

    def functions(self, x):
        """(candidates, inputs, size)"""
        # The fraction of each bin below the value: 1 for the bins it has passed, 0 for those it has not reached.
        filled = (x[:, :, None] - self.edges[:, :-1]) / (self.edges[:, 1:] - self.edges[:, :-1])
        filled = torch.cat([filled[..., :1].clamp(max=1.0), filled[..., 1:-1].clamp(0.0, 1.0), filled[..., -1:].clamp(min=0.0)], dim=-1)
        return torch.einsum("bfq,fqs->bfs", filled, self.slopes) + x[:, :, None] * self.linear + self.bias

    def forward(self, x):
        return self.functions(x).flatten(1)

    def extra_repr(self):
        return f"inputs={self.slopes.shape[0]}, bins={self.slopes.shape[1]}, size={self.slopes.shape[2]}"


class HiddenLayer(nn.Module):
    def __init__(self, n_in, params):
        super().__init__()
        units = params["hidden_units"]
        self.residual = params["residual"] and n_in == units   # where the width stays the same
        self.linear = nn.Linear(n_in, units)
        self.rest = nn.Sequential(NORMALIZATIONS[params["normalization"]](units), ACTIVATIONS[params["activation"]](), nn.Dropout(params["dropout"]))

    def forward(self, x):
        out = self.rest(self.linear(x))
        return x + out if self.residual else out

    def extra_repr(self):
        return f"residual={self.residual}"


def network(n_features, params):
    layers, width = [], n_features
    if params["embedding"] == "piecewise_linear":
        layers.append(PiecewiseLinear(n_features, params["embedding_bins"], params["embedding_size"]))
        width = n_features * params["embedding_size"]
    for _ in range(params["hidden_layers"]):
        layers.append(HiddenLayer(width, params))
        width = params["hidden_units"]
    return nn.Sequential(*layers, nn.Linear(width, 1))


class Classifier(nn.Module):
    """A network behind the preprocessing of its inputs: takes raw branch values, returns the logit."""

    def __init__(self, net, n_features):
        super().__init__()
        self.register_buffer("log_mask", torch.zeros(n_features, dtype=torch.bool))
        self.register_buffer("feature_mean", torch.zeros(n_features))
        self.register_buffer("feature_std", torch.ones(n_features))
        self.network = net

    def preprocess(self, x):
        return (torch.where(self.log_mask, torch.log1p(x), x) - self.feature_mean) / self.feature_std

    def forward(self, x):
        return self.network(self.preprocess(x)).squeeze(-1)


@torch.no_grad()
def predict(model, x):
    model.eval()
    return torch.cat([torch.sigmoid(model(part)) for part in torch.split(torch.as_tensor(np.asarray(x, np.float32)), 65536)]).numpy()


def fit(train, validation, features, params, seed, report=None, method="nn", build=network):
    """report(epoch, validation BCE) may raise to stop a trial (pruning)."""
    torch.manual_seed(seed)
    model = Classifier(build(len(features), params), len(features))
    model.log_mask.copy_(torch.tensor([f in settings.LOG_FEATURES for f in features]))
    x = np.where(model.log_mask.numpy(), np.log1p(np.where(model.log_mask.numpy(), train["x"], 0.0)), train["x"]).astype(np.float64)
    model.feature_mean.copy_(torch.as_tensor(x.mean(axis=0)))
    model.feature_std.copy_(torch.as_tensor(x.std(axis=0)))
    if isinstance(model.network[0], PiecewiseLinear):
        model.network[0].fit_bins((x - x.mean(axis=0)) / x.std(axis=0))
    x, y, w = (torch.as_tensor(np.asarray(train[key], np.float32)) for key in ("x", "y", "w"))
    monitor = np.random.default_rng(seed).permutation(len(y))[:MONITOR_N]
    optimizer = torch.optim.AdamW(model.parameters(), lr=params["learning_rate"], weight_decay=params["weight_decay"])
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer, mode="min", factor=0.5, patience=params["lr_patience"])
    history = {name: [] for name in ("step", "train_bce", "validation_bce", "train_auc", "validation_auc", "learning_rate")}
    best = np.inf
    for epoch in range(1, settings.MAX_STEPS[method] + 1):
        model.train()
        for rows in torch.tensor_split(torch.randperm(len(y)), int(np.ceil(len(y) / params["batch_size"]))):
            # The weights have mean 1 over the training: the mean over the batch (not divided by the batch sum of the weights)
            # is an unbiased estimate of the weighted BCE, whatever large pThat weights the batch holds.
            loss = torch.mean(w[rows] * nn.functional.binary_cross_entropy_with_logits(model(x[rows]), y[rows], reduction="none"))
            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            optimizer.step()
        history["step"].append(epoch)
        history["learning_rate"].append(optimizer.param_groups[0]["lr"])
        for name, part, part_rows in (("train", train, monitor), ("validation", validation, slice(None))):
            score, part_y, part_w = predict(model, part["x"][part_rows]), part["y"][part_rows], part["w"][part_rows]
            history[f"{name}_bce"].append(ml_fom.bce(part_y, score, part_w)[0])
            history[f"{name}_auc"].append(float(roc_auc_score(part_y, score, sample_weight=part_w)))
        value = history["validation_bce"][-1]
        scheduler.step(value)
        if value < best:
            best, history["kept"], state = value, epoch, copy.deepcopy(model.state_dict())
        if report:
            report(epoch, value)
        if epoch - history["kept"] >= settings.EARLY_STOPPING[method]:
            break
    model.load_state_dict(state)
    return model, history


def importance(model, part):
    rng = np.random.default_rng(1)
    rows = rng.permutation(len(part["y"]))[:MONITOR_N]
    x, y, w = (part[key][rows] for key in ("x", "y", "w"))
    base = ml_fom.bce(y, predict(model, x), w)[0]
    increase = []
    for column in range(x.shape[1]):
        shuffled = x.copy()
        shuffled[:, column] = rng.permutation(shuffled[:, column])
        increase.append(ml_fom.bce(y, predict(model, shuffled), w)[0] - base)
    return np.clip(increase, 0.0, None)


def save(model, path, features, params):
    torch.save({"state_dict": model.state_dict(), "params": params, "features": list(features)}, path)


def load(path, build=network):
    saved = torch.load(path, weights_only=True)
    model = Classifier(build(len(saved["features"]), saved["params"]), len(saved["features"]))
    model.load_state_dict(saved["state_dict"])
    return model, saved["features"]


def card(model, params, n_features):
    """The structure of one fold model for the model card, and the text of its card."""
    hidden = [layer.linear.out_features for layer in model.network if isinstance(layer, HiddenLayer)]
    embedded = [model.network[0].slopes.shape[0] * model.network[0].slopes.shape[2]] if params["embedding"] == "piecewise_linear" else []
    return {"trainable_parameters": sum(p.numel() for p in model.parameters() if p.requires_grad), "widths": [n_features, *embedded, *hidden, 1]}, str(model.network)
