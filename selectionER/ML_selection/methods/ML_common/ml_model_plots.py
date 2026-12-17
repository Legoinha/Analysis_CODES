"""model.pdf: the optimal classifier drawn, after every training of every method and strategy (ml_train.train_folds).

Page 1, all methods: the model card, with each hyperparameter placed in its scanned range.
nn     the network (every layer, at most MAX_NODES nodes of it, the strongest weights as lines), the functions its embedding
       learned of every input, the weight matrix of every layer, the distribution of the weights of every layer, the weight of
       every input in the first layer and the nodes that never vary
xgb    three of its trees, and the statistics of all: leaves and depth per tree, size of the leaves per tree, splits and gain
       per input, and the thresholds of the splits of every input over its distribution
qsvm   the circuit, the kernel between candidates (matrix, its values per class pair, its spectrum) and the readout: the matrix W
       and its eigenvalues (fidelity kernel) or the linear weights (projected kernel), with the trained widths of the inputs
Last pages, all methods: the response. The mean logit when one input is varied and the others keep the values of real candidates
(partial dependence) for every fold model, over the distributions of the input in the two classes; and the mean logit in the
plane of the two most important inputs.
Weights and responses toward the signal are orange, toward the background blue. Where one model is drawn it is model 0, the best
trial of the scan."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

from ml_plots import BACKGROUND, FOLDS, GRAY, SIGNAL, label_sample
from ml_samples import settings

NEUTRAL = np.log(settings.SIGNAL_WEIGHT)   # the logit of a candidate equally likely in the two classes
DIVERGING = LinearSegmentedColormap.from_list("background_signal", [BACKGROUND, "white", SIGNAL])
MAX_NODES = 24       # nodes drawn per layer
RESPONSE_N = 2000    # candidates averaged over in the responses
KERNEL_N = 400       # candidates per class in the kernel matrix


def finish(pdf, fig, title, c):
    fig.suptitle(title, fontsize=10, y=1.0 - 0.35 / fig.get_figheight(), wrap=True)
    fig.tight_layout(rect=(0, 0, 1, 1.0 - 0.35 / fig.get_figheight()))
    label_sample(fig, c["label"])
    pdf.savefig(fig)
    plt.close(fig)


def logit(module, model, x):
    p = np.clip(module.predict(model, x).astype(np.float64), 1e-7, 1.0 - 1e-7)
    return np.log(p / (1.0 - p))


def card_page(pdf, card, summary, c):
    """The card as text, and the hyperparameters: the values tried (gray), the best one (star) on the range tried."""
    best = next(t for t in summary["trials"] if t["number"] == summary["best_trial"])["params"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(14, 1.5 + 0.45 * max(len(best), 9)), gridspec_kw={"width_ratios": [1.25, 1]})
    lines = [f"{card['method']} of {card['sample']}", f"inputs: {', '.join(card['features'])}", f"log1p: {', '.join(card['log_features']) or 'none'}",
             f"signal class weight: {card['signal_weight']:g} x background", f"scan: best of {card['scan']['n_trials']} trials, validation BCE {card['scan']['best_value']:.5f}",
             f"at the edge of its range: {', '.join(card['scan']['at_edge']) or 'none'}", "", "per fold model:",
             f"  step kept       {card['kept_steps']}", f"  validation BCE  {[round(v, 5) for v in card['validation_bce']]}"]
    lines += [f"  {key:<15} {[s[key] for s in card['structure']] if key in ('trees', 'leaves', 'splits') else card['structure'][0][key]}" for key in card["structure"][0]]
    left.text(0.0, 1.0, "\n".join(lines), va="top", family="monospace", fontsize=8, wrap=True)
    left.axis("off")
    for row, (name, value) in enumerate(best.items()):
        tried = [t["params"][name] for t in summary["trials"] if name in t["params"]]
        if isinstance(value, (str, bool)):
            levels = sorted({str(v) for v in tried})
            place = {v: i / max(len(levels) - 1, 1) for i, v in enumerate(levels)}
            positions, at, text = [place[str(v)] for v in tried], place[str(value)], str(value)
        else:
            x = np.array(tried, np.float64)
            scaled = np.log(x) if x.min() > 0 and x.max() > 10 * x.min() else x
            positions = (scaled - scaled.min()) / (np.ptp(scaled) or 1.0)
            at, text = positions[tried.index(value)], f"{value:.4g}   [{x.min():.3g}, {x.max():.3g}]"
        right.plot(positions, np.full(len(positions), row), "|", color="0.75", ms=10)
        right.plot(at, row, "*", ms=13, color="gold", mec="black")
        right.text(1.05, row, text, va="center", fontsize=9)
    right.set_yticks(range(len(best)), best)
    right.set_xticks([])
    right.set_xlim(-0.03, 1.6)
    right.invert_yaxis()
    right.spines[["top", "right", "bottom"]].set_visible(False)
    finish(pdf, fig, "model card and the hyperparameters in their scanned range", c)


def nn_pages(pdf, module, models, card, part, c):
    import torch
    net, p, features = models[0].network, card["params"], card["features"]
    linear = [[m.linear if isinstance(m, module.HiddenLayer) else m for m in model.network if not isinstance(m, module.PiecewiseLinear)] for model in models]
    matrices = [m.weight.detach().numpy() for m in linear[0]]
    layers, embedded = list(matrices), p["embedding"] == "piecewise_linear"
    if embedded:
        # From each input to its functions: the change of the function up to its last bin, which holds the outliers.
        change = (net[0].slopes[:, :-1].sum(dim=1) + net[0].linear * (net[0].edges[:, -2:-1] - net[0].edges[:, :1])).detach().numpy()
        blocks = np.zeros((change.size, len(features)))
        for i, values in enumerate(change):
            blocks[i * len(values):(i + 1) * len(values), i] = values
        layers.insert(0, blocks)
    widths = card["structure"][0]["widths"]
    # The network: the nodes of a wide layer with the largest outgoing weights.
    shown = []
    for layer, width in enumerate(widths):
        strength = np.abs(layers[layer]).sum(axis=0) if layer < len(layers) else np.ones(1)
        shown.append(np.sort(np.argsort(-strength)[:MAX_NODES]))
    fig, ax = plt.subplots(figsize=(14, 8))
    heights = [np.linspace(0.5, -0.5, len(nodes) + 2)[1:-1] for nodes in shown]
    for layer, weights in enumerate(layers):
        block = weights[np.ix_(shown[layer + 1], shown[layer])] / np.abs(weights).max()
        strongest = np.argsort(-np.abs(block), axis=None)[:400]
        to, start = np.unravel_index(strongest, block.shape)
        segments = [[(layer, heights[layer][i]), (layer + 1, heights[layer + 1][j])] for j, i in zip(to, start)]
        values = block[to, start]
        ax.add_collection(LineCollection(segments, colors=[SIGNAL if v > 0 else BACKGROUND for v in values], linewidths=0.2 + 2.0 * np.abs(values),
                                         alpha=np.clip(0.1 + 0.8 * np.abs(values), 0.0, 1.0), zorder=1))
    for layer, width in enumerate(widths):
        ax.scatter(np.full(len(shown[layer]), layer), heights[layer], s=90, color="white", edgecolors="black", zorder=2)
        name = "inputs" if layer == 0 else "logit" if layer == len(widths) - 1 else "embedding" if embedded and layer == 1 else f"hidden {layer - embedded}"
        ax.text(layer, 0.56, f"{name}\n{width}" + (f" ({len(shown[layer])} drawn)" if len(shown[layer]) < width else ""), ha="center", fontsize=10)
    for i, y in zip(shown[0], heights[0]):
        ax.text(-0.06, y, features[i], ha="right", va="center", fontsize=10)
    ax.set_xlim(-0.6, len(widths) - 0.7)
    ax.set_ylim(-0.55, 0.66)
    ax.axis("off")
    finish(pdf, fig, f"network of model 0: {p['hidden_layers']} hidden layers{' with residual connections' if p['residual'] else ''}, {p['activation']}, "
                     f"normalization {p['normalization']}, dropout {p['dropout']:.2f}, {card['structure'][0]['trainable_parameters']} parameters; "
                     "lines: the strongest weights (orange > 0, blue < 0)", c)

    if embedded:
        columns = min(len(features), 4)
        fig, axes = plt.subplots(int(np.ceil(len(features) / columns)), columns, figsize=(4.2 * columns, 3.6 * np.ceil(len(features) / columns)), squeeze=False)
        raw = np.quantile(part["x"], np.linspace(0.002, 0.998, 400), axis=0)
        with torch.no_grad():
            x = models[0].preprocess(torch.as_tensor(raw.astype(np.float32)))
            curves = (net[0].functions(x) - net[0].functions(x).mean(dim=0)).numpy()
        for i, (ax, name) in enumerate(zip(axes.flat, features)):
            ax.plot(raw[:, i], curves[:, i], lw=1, color=GRAY)
            ax.plot(np.interp(net[0].edges[i].numpy(), x[:, i].numpy(), raw[:, i]), np.zeros(p["embedding_bins"] + 1), "|", color="black", ms=8)
            ax.set_xlabel(name)
            ax.grid(alpha=0.3)
        for ax in axes.flat[len(features):]:
            ax.axis("off")
        finish(pdf, fig, f"embedding of model 0: the {p['embedding_size']} functions of every input given to the first hidden layer (mean subtracted; ticks: the knots)", c)

    columns = min(len(matrices), 4)
    rows = int(np.ceil(len(matrices) / columns))
    fig, axes = plt.subplots(rows, columns, figsize=(4 * columns + 1, 4 * rows), squeeze=False)
    for layer, (ax, weights) in enumerate(zip(axes.flat, matrices)):
        limit = np.quantile(np.abs(weights), 0.995)
        fig.colorbar(ax.imshow(weights, aspect="auto", cmap=DIVERGING, vmin=-limit, vmax=limit, interpolation="nearest"), ax=ax)
        ax.set_title(f"layer {layer + 1}: {weights.shape[1]} -> {weights.shape[0]}", fontsize=10)
        ax.set_xlabel("from node")
        ax.set_ylabel("to node")
        if layer == 0:
            per_input = weights.shape[1] // len(features)
            ax.set_xticks((np.arange(len(features)) + 0.5) * per_input - 0.5, features, rotation=60, ha="right", fontsize=8)
            ax.set_xlabel("")
    for ax in axes.flat[len(matrices):]:
        ax.axis("off")
    finish(pdf, fig, "weight matrices of model 0", c)

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    rows = np.random.default_rng(1).permutation(len(part["y"]))[:20000]
    for k, model in enumerate(models):
        quantiles = np.array([np.quantile(m.weight.detach().numpy(), [0.05, 0.5, 0.95]) for m in linear[k]])
        x = np.arange(1, len(linear[k]) + 1) + 0.1 * (k - 2)
        axes[0].errorbar(x, quantiles[:, 1], [quantiles[:, 1] - quantiles[:, 0], quantiles[:, 2] - quantiles[:, 1]], fmt="o", ms=4, color=FOLDS[k], label=f"model {k}")
        norm = np.linalg.norm(linear[k][0].weight.detach().numpy().reshape(-1, len(features), matrices[0].shape[1] // len(features)), axis=(0, 2))
        axes[1].plot(features, norm / norm.sum(), "o", color=FOLDS[k])
        # The output of every activation function on real candidates: a node that never varies is dead.
        spread = []
        with torch.no_grad():
            out = model.preprocess(torch.as_tensor(part["x"][rows]))
            for m in model.network:
                if isinstance(m, module.HiddenLayer):
                    spread.append(float((m.rest(m.linear(out)).std(dim=0) < 1e-3).float().mean()))
                out = m(out)
        axes[2].plot(range(1, len(spread) + 1), spread, "o-", color=FOLDS[k])
    axes[0].set_xlabel("layer")
    axes[0].set_ylabel("weights: median, 5% to 95%")
    axes[0].legend(fontsize=8)
    axes[1].set_ylabel("share of the weight norm of the first layer")
    axes[1].tick_params(axis="x", rotation=60)
    axes[2].set_xlabel("hidden layer")
    axes[2].set_ylabel("fraction of dead nodes (output spread < 0.001)")
    axes[2].set_ylim(-0.03, 1.03)
    for ax in (axes[0], axes[2]):
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    for ax in axes:
        ax.grid(alpha=0.3)
    finish(pdf, fig, "weights and nodes of every fold model", c)


def draw_tree(ax, tree, depth_shown=4):
    """One tree (its rows of trees_to_dataframe) down to depth_shown: the split of every node, the output of every leaf."""
    nodes = tree.set_index("ID")
    limit = nodes[nodes["Feature"] == "Leaf"]["Gain"].abs().max()

    def place(node, depth, left, right):
        row, x = nodes.loc[node], 0.5 * (left + right)
        if row["Feature"] == "Leaf":
            ax.text(x, -depth, f"{row['Gain']:+.3f}", ha="center", va="center", fontsize=6, rotation=90 if depth > 2 else 0,
                    bbox={"boxstyle": "round,pad=0.2", "facecolor": DIVERGING(0.5 + 0.5 * row["Gain"] / limit), "edgecolor": "0.6"})
            return
        if depth < depth_shown:
            for child, lo, hi, text in ((row["Yes"], left, x, "<"), (row["No"], x, right, ">=")):
                ax.plot([x, 0.5 * (lo + hi)], [-depth, -depth - 1], color="0.6", lw=0.8, zorder=0)
                place(child, depth + 1, lo, hi)
        ax.text(x, -depth, f"{row['Feature']}\n< {row['Split']:.4g}" if depth < depth_shown else "...", ha="center", va="center", fontsize=6,
                bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": "black"})

    place(tree["ID"].iloc[0], 0, 0.0, 1.0)
    ax.set_xlim(0.0, 1.0)
    ax.axis("off")


def xgb_pages(pdf, module, models, card, part, c):
    frames = [model.trees_to_dataframe() for model in models]
    trees, features = frames[0], card["features"]
    # The first tree, and the largest one of each half.
    size = trees.groupby("Tree").size()
    chosen = dict.fromkeys((0, int(size.iloc[:len(size) // 2 + 1].iloc[1:].idxmax()), int(size.iloc[len(size) // 2:].idxmax())))
    fig, axes = plt.subplots(len(chosen), 1, figsize=(16, 4.5 * len(chosen)), squeeze=False)
    for ax, index in zip(axes[:, 0], chosen):
        draw_tree(ax, trees[trees["Tree"] == index])
        ax.set_title(f"tree {index + 1} of {trees['Tree'].max() + 1}", fontsize=10)
    finish(pdf, fig, "trees of model 0, their first levels (left: below the split; leaves: their logit, orange toward the signal)", c)

    fig, axes = plt.subplots(2, 3, figsize=(16, 9))
    splits, gains = [], []
    for k, frame in enumerate(frames):
        leaf = frame["Feature"] == "Leaf"
        depth = {}
        for row in frame[["ID", "Yes", "No", "Feature"]].itertuples(index=False):   # every parent comes before its children
            level = depth.setdefault(row.ID, 0)
            if row.Feature != "Leaf":
                depth[row.Yes] = depth[row.No] = level + 1
        frame["depth"] = frame["ID"].map(depth)
        leaves = frame[leaf].groupby("Tree")
        axes[0, 0].plot(leaves.size().rolling(20, min_periods=1).mean(), lw=1, color=FOLDS[k], label=f"model {k}")
        axes[0, 1].plot(leaves["depth"].max().rolling(20, min_periods=1).mean(), lw=1, color=FOLDS[k])
        axes[0, 2].plot(leaves["Gain"].apply(lambda values: values.abs().max()).rolling(20, min_periods=1).mean(), lw=1, color=FOLDS[k])
        axes[1, 2].hist(frame[leaf]["Cover"], bins=np.geomspace(max(frame[leaf]["Cover"].min(), 1e-2), frame[leaf]["Cover"].max(), 41), histtype="step", color=FOLDS[k])
        inputs = frame[~leaf].groupby("Feature")["Gain"]
        splits.append([inputs.size().get(f, 0) / (~leaf).sum() for f in features])
        gains.append([inputs.sum().get(f, 0.0) / frame[~leaf]["Gain"].sum() for f in features])
    for ax, label in zip(axes[0], ("leaves per tree", "depth of the tree", "largest |output| of a leaf")):
        ax.set_xlabel("tree (mean of 20)")
        ax.set_ylabel(label)
    axes[0, 0].legend(fontsize=8)
    for ax, values, label in ((axes[1, 0], np.array(splits), "share of the splits"), (axes[1, 1], np.array(gains), "share of the total gain")):
        ax.barh(features, values.mean(axis=0), xerr=values.std(axis=0), color=GRAY)
        ax.invert_yaxis()
        ax.set_xlabel(f"{label} (spread: fold models)")
    axes[1, 2].set_xscale("log")
    axes[1, 2].set_xlabel("sum of the hessian in a leaf (min_child_weight its limit)")
    axes[1, 2].set_ylabel("leaves")
    for ax in axes.flat:
        ax.grid(alpha=0.3)
    finish(pdf, fig, "structure of every fold model", c)

    fig, axes = plt.subplots(2, int(np.ceil(len(features) / 2)), figsize=(4 * int(np.ceil(len(features) / 2)), 7), squeeze=False)
    for ax, (i, name) in zip(axes.flat, enumerate(features)):
        x = part["x"][:, i]
        edges = np.linspace(*np.quantile(x, [0.001, 0.999]), 61)
        mine = trees[trees["Feature"] == name]
        ax.hist(mine["Split"], bins=edges, weights=mine["Gain"] / mine["Gain"].sum(), color="0.8", label="splits, by gain")
        for label, color in ((1, SIGNAL), (0, BACKGROUND)):
            rows = part["y"] == label
            ax.hist(x[rows], bins=edges, weights=part["w"][rows] / part["w"][rows].sum(), histtype="step", color=color)
        ax.set_xlabel(name)
        ax.legend(fontsize=8)
    for ax in axes.flat[len(features):]:
        ax.axis("off")
    finish(pdf, fig, "where model 0 splits each input (gray), over its distributions (orange: class 1, blue: class 0)", c)


def qsvm_pages(pdf, module, models, card, part, c):
    import torch
    p, model = card["params"], models[0]
    circuit = module.qsvm_circuit(len(card["features"]), p)[0]
    text = str(circuit.draw(output="text", fold=150))
    fig, ax = plt.subplots(figsize=(16, max(4, 0.16 * text.count("\n") + 1.5)))
    ax.text(0.0, 1.0, "qubits: " + ", ".join(f"q_{i} {name}" for i, name in enumerate(card["features"])) + "\n\n" + text, va="top", family="DejaVu Sans Mono", fontsize=7)
    ax.axis("off")
    finish(pdf, fig, f"circuit: {p['feature_map']} feature map, {p['fm_reps']} repetitions, {p['entanglement']} entanglement, bandwidth {p['bandwidth']:.3g}, "
                     f"{card['structure'][0]['qubits']} qubits, depth {card['structure'][0]['depth']}", c)

    # The kernel of model 0: the scalar products of the features its readout sees.
    rng = np.random.default_rng(1)
    rows = np.concatenate([rng.permutation(np.flatnonzero(part["y"] == label))[:KERNEL_N] for label in (1, 0)])
    y = part["y"][rows]
    with torch.no_grad():
        states = model.network[:2](model.preprocess(torch.as_tensor(part["x"][rows])))
        if p["kernel"] == "fidelity":
            kernel = (torch.abs(states.conj() @ states.T) ** 2).numpy()
        else:
            features = model.network[2:4](states)
            kernel = (features @ features.T).numpy()
    spectrum = np.linalg.eigvalsh(kernel.astype(np.float64))[::-1]
    t, off = np.where(y == 1, 1.0, -1.0), ~np.eye(len(y), dtype=bool)
    alignment = t @ kernel @ t / (len(t) * np.linalg.norm(kernel))
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.2))
    fig.colorbar(axes[0].imshow(kernel, cmap="Greys", vmin=0.0, vmax=1.0), ax=axes[0])
    axes[0].set_xlabel(f"candidates (first {np.sum(y == 1)}: class 1)")
    for name, mask, color in (("signal - signal", np.outer(t > 0, t > 0), SIGNAL), ("background - background", np.outer(t < 0, t < 0), BACKGROUND),
                              ("signal - background", np.outer(t > 0, t < 0), GRAY)):
        axes[1].hist(kernel[mask & off], bins=np.linspace(0, 1, 51), density=True, histtype="step", lw=1.5, color=color, label=f"{name}: mean {kernel[mask & off].mean():.3f}")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("kernel value of a pair")
    axes[1].legend(fontsize=8)
    axes[2].plot(np.arange(1, 101), np.clip(spectrum[:100] / spectrum.sum(), 1e-12, None), "o-", ms=3, color="black")
    axes[2].set_yscale("log")
    axes[2].set_xlabel("eigenvalue of the kernel matrix")
    axes[2].set_ylabel("share of the trace")
    axes[2].set_title(f"effective dimension {spectrum.sum() ** 2 / np.sum(spectrum ** 2):.1f}, alignment with the labels {alignment:.3f}", fontsize=10)
    finish(pdf, fig, f"{p['kernel']} kernel of model 0 (all near 1: no resolution; all near 0: every candidate on its own)", c)

    fig, axes = plt.subplots(1, 3, figsize=(17, 5.2))
    readout = [m.network[-1] for m in models]
    if p["kernel"] == "fidelity":
        matrices = [(r + r.T + 1j * (r - r.T)) / 2 for r in (m.weight.detach().numpy() for m in readout)]
        limit = np.quantile(np.abs(matrices[0]), 0.995)
        for ax, values, name in ((axes[0], matrices[0].real, "real"), (axes[1], matrices[0].imag, "imaginary")):
            fig.colorbar(ax.imshow(values, cmap=DIVERGING, vmin=-limit, vmax=limit), ax=ax)
            ax.set_title(f"W of model 0, {name} part (logit = <psi|W|psi> + b)", fontsize=10)
        for k, w in enumerate(matrices):
            axes[2].plot(np.linalg.eigvalsh(w)[::-1], "o-", ms=3, color=FOLDS[k], label=f"model {k}")
        axes[2].set_xlabel("eigenvalue of W (its eigenstates: the signal-like states > 0, the background-like < 0)")
    else:
        for k, m in enumerate(readout):
            axes[0].hist(m.weight.detach().numpy()[0], bins=60, histtype="step", color=FOLDS[k])
            axes[1].plot(np.sort(np.abs(m.weight.detach().numpy()[0]))[::-1], color=FOLDS[k], label=f"model {k}")
        axes[0].set_xlabel("linear weights on the random Fourier features")
        axes[1].set_xlabel("weight, by size")
        axes[2].axis("off")
        axes[1].legend(fontsize=8)
    if p["kernel_training"] == "scales":
        widths = "; ".join(f"{name} x{np.mean([np.exp(m.network[0].log_scale.detach().numpy()[i]) for m in models]):.2f}" for i, name in enumerate(card["features"]))
        fig.text(0.5, 0.005, f"trained width of the angle of each input: {widths}", ha="center", fontsize=9)
    if p["kernel"] == "fidelity":
        axes[2].legend(fontsize=8)
    finish(pdf, fig, "readout", c)


def response_pages(pdf, module, models, card, part, labels, c):
    features = card["features"]
    rng = np.random.default_rng(1)
    base = part["x"][rng.permutation(len(part["y"]))[:RESPONSE_N]]
    columns = min(len(features), 4)
    rows = int(np.ceil(len(features) / columns))
    fig, axes = plt.subplots(rows, columns, figsize=(4.2 * columns, 4 * rows), squeeze=False)
    for i, (ax, name) in enumerate(zip(axes.flat, features)):
        values = np.linspace(*np.quantile(part["x"][:, i], [0.005, 0.995]), 25)
        x = np.repeat(base[None], len(values), axis=0)
        x[:, :, i] = values[:, None]
        twin = ax.twinx()
        edges = np.linspace(values[0], values[-1], 41)
        for label, color in ((1, SIGNAL), (0, BACKGROUND)):
            mine = part["y"] == label
            twin.hist(part["x"][mine, i], bins=edges, weights=part["w"][mine] / part["w"][mine].sum(), color=color, alpha=0.25, label=labels[1 - label])
        twin.set_yticks([])
        for k, model in enumerate(models):
            ax.plot(values, logit(module, model, x.reshape(-1, len(features))).reshape(len(values), -1).mean(axis=1), color=FOLDS[k], lw=1.5, label=f"model {k}")
        ax.axhline(NEUTRAL, color="black", ls=":", lw=1, label="no preference" if i == 0 else None)
        ax.set_zorder(twin.get_zorder() + 1)
        ax.patch.set_visible(False)
        ax.set_xlabel(name)
        ax.set_ylabel("mean logit")
        ax.grid(alpha=0.3)
        if i == 0:
            ax.legend(fontsize=7, loc="upper left")
            twin.legend(fontsize=7, loc="upper right")
    for ax in axes.flat[len(features):]:
        ax.axis("off")
    finish(pdf, fig, "response: the mean logit when one input varies, over the distributions of the input (dotted: the logit of no preference, log of the signal class weight)", c)

    first, second = np.argsort([-card["importance"][f] for f in features])[:2]
    grids = [np.linspace(*np.quantile(part["x"][:, i], [0.01, 0.99]), 30) for i in (first, second)]
    sample = base[:200]
    x = np.repeat(sample[None], 900, axis=0)
    x[:, :, first], x[:, :, second] = (axis.reshape(-1, 1) for axis in np.meshgrid(*grids))
    surface = np.mean([logit(module, model, x.reshape(-1, len(features))).reshape(30, 30, -1).mean(axis=2) for model in models], axis=0)
    fig, ax = plt.subplots(figsize=(9, 7))
    limit = np.abs(surface - NEUTRAL).max()
    fig.colorbar(ax.contourf(*grids, surface, levels=NEUTRAL + np.linspace(-limit, limit, 31), cmap=DIVERGING), ax=ax, label=f"mean logit (white: {NEUTRAL:.2f}, no preference)")
    for label, color in ((1, SIGNAL), (0, BACKGROUND)):
        mine = part["y"] == label
        counts, x_edges, y_edges = np.histogram2d(part["x"][mine, first], part["x"][mine, second], bins=25, range=[(g[0], g[-1]) for g in grids], weights=part["w"][mine])
        ordered = np.sort(counts, axis=None)[::-1]
        levels = [ordered[np.searchsorted(np.cumsum(ordered), fraction * ordered.sum())] for fraction in (0.9, 0.5)]
        ax.contour(0.5 * (x_edges[1:] + x_edges[:-1]), 0.5 * (y_edges[1:] + y_edges[:-1]), counts.T, levels=levels, colors=["#8f3a0c" if label else "#0b3a75"], linestyles=["--", "-"])
    ax.set_xlabel(features[first])
    ax.set_ylabel(features[second])
    finish(pdf, fig, f"response in the two most important inputs; contours: 50% (solid) and 90% of {labels[0]} (brown) and {labels[1]} (dark blue)", c)


PAGES = {"xgb": xgb_pages, "nn": nn_pages, "qsvm": qsvm_pages}


def draw(method, module, models, card, summary, part, path, labels, c):
    """model.pdf; part: the candidates of the training (x, y, w), labels: the names of class 1 and class 0."""
    with PdfPages(path) as pdf:
        card_page(pdf, card, summary, c)
        PAGES[method](pdf, module, models, card, part, c)
        response_pages(pdf, module, models, card, part, labels, c)
