"""Expert NN: a PyTorch MLP on the inputs quantile-transformed to a standard normal (fitted on the training rows).
Weighted BCE, AdamW, ReduceLROnPlateau on the validation BCE, early stopping (the best epoch is kept). Every epoch logs
the train (common.MONITOR_N rows) and validation BCE and AUC, the learning rate, the mean gradient norm, the weight norm and the time."""
import copy
import os
import time

import numpy as np
import optuna
import torch
from sklearn.preprocessing import QuantileTransformer

from experts import common, metrics

MAX_EPOCHS = 300
PATIENCE = 20
ACTIVATIONS = {"relu": torch.nn.ReLU, "silu": torch.nn.SiLU, "elu": torch.nn.ELU, "tanh": torch.nn.Tanh}
torch.set_num_threads(int(os.environ["OMP_NUM_THREADS"]))


def space(trial):
    return {"layers": trial.suggest_int("layers", 1, 6), "units": trial.suggest_categorical("units", [16, 32, 64, 128, 256, 512]),
            "activation": trial.suggest_categorical("activation", list(ACTIVATIONS)), "dropout": trial.suggest_float("dropout", 0.0, 0.4),
            "batch_norm": trial.suggest_categorical("batch_norm", [True, False]), "lr": trial.suggest_float("lr", 1e-4, 1e-2, log=True),
            "weight_decay": trial.suggest_float("weight_decay", 1e-7, 1e-2, log=True),
            "batch": trial.suggest_categorical("batch", [512, 1024, 2048, 4096, 8192, 16384]), "lr_patience": trial.suggest_int("lr_patience", 2, 10)}


def network(p, inputs):
    layers, width = [], inputs
    for _ in range(p["layers"]):
        layers += [torch.nn.Linear(width, p["units"])] + ([torch.nn.BatchNorm1d(p["units"])] if p["batch_norm"] else [])
        layers += [ACTIVATIONS[p["activation"]](), torch.nn.Dropout(p["dropout"])]
        width = p["units"]
    return torch.nn.Sequential(*layers, torch.nn.Linear(width, 1))


def probability(net, x, batch=65536):
    net.eval()
    with torch.no_grad():
        return torch.cat([torch.sigmoid(net(x[i:i + batch]).squeeze(1)) for i in range(0, len(x), batch)]).numpy()


def fit(params, train, valid, seed, trial=None):
    torch.manual_seed(seed)
    scaler = QuantileTransformer(output_distribution="normal", n_quantiles=1000, subsample=1000000, random_state=seed).fit(train["x"])
    xt, xv = (torch.tensor(scaler.transform(s["x"]), dtype=torch.float32) for s in (train, valid))
    yt, wt = torch.tensor(train["y"], dtype=torch.float32), torch.tensor(train["w"], dtype=torch.float32)
    monitor = np.random.default_rng(seed).choice(len(xt), min(common.MONITOR_N, len(xt)), replace=False)
    net = network(params, xt.shape[1])
    optimizer = torch.optim.AdamW(net.parameters(), lr=params["lr"], weight_decay=params["weight_decay"])
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer, factor=0.5, patience=params["lr_patience"])
    loss = torch.nn.BCEWithLogitsLoss(reduction="none")
    curve, best = [], {"valid_bce": np.inf}
    for epoch in range(1, MAX_EPOCHS + 1):
        start = time.time()
        net.train()
        norms = []
        for batch in torch.randperm(len(xt)).split(params["batch"]):
            value = (loss(net(xt[batch]).squeeze(1), yt[batch]) * wt[batch]).sum() / wt[batch].sum()
            optimizer.zero_grad()
            value.backward()
            norms.append(float(torch.nn.utils.clip_grad_norm_(net.parameters(), float("inf"))))
            optimizer.step()
        pt, pv = probability(net, xt[monitor]), probability(net, xv)
        row = {"epoch": epoch, "train_bce": metrics.bce(train["y"][monitor], pt, train["w"][monitor]), "valid_bce": metrics.bce(valid["y"], pv, valid["w"]),
               "train_auc": metrics.auc(train["y"][monitor], pt, train["w"][monitor]), "valid_auc": metrics.auc(valid["y"], pv, valid["w"]),
               "lr": optimizer.param_groups[0]["lr"], "grad_norm": float(np.mean(norms)),
               "weight_norm": float(torch.sqrt(sum((p.detach() ** 2).sum() for p in net.parameters()))), "seconds": time.time() - start}
        curve.append(row)
        scheduler.step(row["valid_bce"])
        if row["valid_bce"] < best["valid_bce"]:
            best = {**row, "state": copy.deepcopy(net.state_dict())}
        if trial is not None:
            trial.report(row["valid_bce"], epoch)
            if trial.should_prune():
                raise optuna.TrialPruned()
        if epoch - best["epoch"] >= PATIENCE:
            break
    net.load_state_dict(best["state"])
    return {"scaler": scaler, "net": net}, {"curve": curve, "size": best["epoch"], "parameters": sum(p.numel() for p in net.parameters())}


def predict(model, x):
    return probability(model["net"], torch.tensor(model["scaler"].transform(x), dtype=torch.float32))
