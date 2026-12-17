"""The quantum kernel classifier (qsvm): a linear model in the feature space of the quantum kernel of a Qiskit feature map,
trained in its primal form on every candidate of the training folds with the loop of the NN (ML_pytorch/NN_model.py), so with
the same inputs, weights and loss as the other methods, the weighted BCE. With this loss it is, strictly, a quantum-kernel
logistic regression: a support vector machine is the same model with the hinge loss. The interface is that of
ML_xgboost/XGB_model.py.

One qubit per input; its angle is bandwidth pi Phi(z), z the standardized input and Phi the standard normal CDF (bounded and
monotonic, about the quantile of the input). The bandwidth sets the width of the kernel (Shaydulin and Wild, PRA 106, 042407):
large, the states of any two candidates are near orthogonal and the model memorizes. The state psi(x) is that of
pauli_feature_map with the Pauli strings of feature_map (FEATURE_MAPS: z, Z rotations only, a product of one-qubit kernels; zz,
with the ZZ terms of the pairs of entanglement, Havlicek et al., Nature 567, 209; zzz, with the three-body terms; y and yy, the
same with Y; xyz, the three non-commuting one-qubit rotations; heisenberg, Z with every two-body coupling), fm_reps repetitions,
entanglement linear, circular or full.
  kernel           fidelity   |<psi(x)|psi(x')>|^2, exact in its primal form: every function of its RKHS is
                              f(x) = <psi(x)|W|psi(x)> with W Hermitian (4^n real parameters), of norm |W|_F, the weight decay
                              its L2 penalty;
                   projected  exp(-gamma / n sum_q |rho_q(x) - rho_q(x')|_F^2) of the one-qubit reduced states rho_q (Huang et
                              al., Nat. Commun. 12, 2631), informative where the fidelity of any two states is near 0: a
                              Gaussian kernel of the 3n Bloch vector components, with rff_features random Fourier features.
  kernel_training  (Hubregtsen et al., PRA 106, 042431; here by the loss itself, jointly with the readout) none; scales, a
                   trainable width of each input (its angle times exp(s)); rotations, a trainable Y and Z rotation of every
                   qubit between the repetitions of the feature map.
The circuits are Qiskit's, transpiled to u and cx, and simulated exactly on statevectors, a batch of candidates at a time, in
torch (StatevectorCircuit), the gradients of the trainable angles by autograd; with trainable angles the gates go by
CHECKPOINT_GATES under torch checkpointing (their states recomputed in the backward pass: the memory of a batch does not grow
with the number of gates). qml_check.py checks the simulation against Qiskit's.
"""
import functools

import numpy as np
import sympy
import torch
from torch import nn
from torch.utils.checkpoint import checkpoint
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import ParameterExpression
from qiskit.circuit.library import efficient_su2, pauli_feature_map

import NN_model
from NN_model import IMPORTANCE, importance, predict, save

OUTPUT_MODEL = "qsvm_fold{}.pt"
FEATURE_MAPS = {"z": ["Z"], "zz": ["Z", "ZZ"], "zzz": ["Z", "ZZ", "ZZZ"], "y": ["Y"], "yy": ["Y", "YY"],
                "xyz": ["X", "Y", "Z"], "heisenberg": ["Z", "XX", "YY", "ZZ"]}   # the paulis of pauli_feature_map
ENTANGLEMENTS = ["linear", "circular", "full"]
KERNELS = ["fidelity", "projected"]
KERNEL_TRAININGS = ["none", "scales", "rotations"]
CHECKPOINT_GATES = 32   # gates per checkpointed segment of a circuit with trainable angles
# The functions of the gate angles (sympy expressions of the parameters) on torch tensors.
TORCH_FUNCTIONS = [{"sin": torch.sin, "cos": torch.cos, "exp": torch.exp, "sqrt": torch.sqrt}, "math"]


class RandomFourierFeatures(nn.Module):
    """sqrt(2 / D) cos(z omega + phase), omega ~ N(0, 2 gamma) and phase ~ U(0, 2 pi) drawn once (stored with the model):
    the scalar product of the features of two candidates is exp(-gamma |z - z'|^2) on average."""

    def __init__(self, n_features, n_random, gamma):
        super().__init__()
        self.register_buffer("omega", torch.randn(n_features, n_random) * np.sqrt(2.0 * gamma))
        self.register_buffer("phase", torch.rand(n_random) * 2.0 * np.pi)

    def forward(self, z):
        return np.sqrt(2.0 / self.omega.shape[1]) * torch.cos(z @ self.omega + self.phase)


class Angles(nn.Module):
    """The angles of the inputs, bandwidth pi Phi(z); with n_scales, times exp(s) with s one trainable width per input
    (0 at the start: the kernel training "scales")."""

    def __init__(self, bandwidth, n_scales=0):
        super().__init__()
        self.bandwidth = bandwidth
        if n_scales:
            self.log_scale = nn.Parameter(torch.zeros(n_scales))

    def forward(self, z):
        angles = self.bandwidth * np.pi * 0.5 * (1.0 + torch.erf(z / np.sqrt(2.0)))
        return angles * torch.exp(self.log_scale).to(z.dtype) if hasattr(self, "log_scale") else angles

    def extra_repr(self):
        return f"bandwidth={self.bandwidth}, trainable scales={hasattr(self, 'log_scale')}"


def u_matrix(theta, phi, lam):
    """The u gate, U(theta, phi, lambda) = [[cos, -e^(i lambda) sin], [e^(i phi) sin, e^(i (phi + lambda)) cos]] of
    theta / 2: (2, 2), or (B, 2, 2) when an angle has one value per candidate."""
    theta, phi, lam = torch.broadcast_tensors(theta, phi, lam)
    cos, sin = torch.cos(theta / 2), torch.sin(theta / 2)
    e_phi, e_lam = torch.polar(torch.ones_like(phi), phi), torch.polar(torch.ones_like(lam), lam)
    zero = torch.zeros_like(cos)
    return torch.stack([torch.stack([torch.complex(cos, zero), -e_lam * sin], -1),
                        torch.stack([e_phi * sin, e_phi * e_lam * cos], -1)], -2)


class StatevectorCircuit(nn.Module):
    """The statevectors of a Qiskit circuit applied to |0...0> for a batch of inputs: its parameters `inputs` one column of
    the batch each, the others trainable (weights, uniform in [-pi, pi] at the start). The circuit is transpiled to u and
    cx gates (its global phase dropped: no observable sees it): each u gate is a 2 x 2 matrix, one per candidate when
    its angles depend on the inputs, on the axis of its qubit, each cx a permutation of the amplitudes. Qubit q is bit q
    of the amplitude index, as in Qiskit. Complex64 for float32 inputs, complex128 for float64 (qml_check.py)."""

    def __init__(self, circuit, inputs):
        super().__init__()
        compiled = transpile(circuit, basis_gates=["u", "cx"], optimization_level=0)
        input_names = [p.name for p in inputs]
        weights = [p for p in compiled.parameters if p.name not in input_names]
        self.n_qubits = compiled.num_qubits
        self.weight_names = [p.name for p in weights]
        self.weights = nn.Parameter(torch.empty(len(weights)).uniform_(-np.pi, np.pi))
        symbols = [[sympy.Symbol(name) for name in input_names], [sympy.Symbol(name) for name in self.weight_names]]
        index = np.arange(2 ** self.n_qubits)
        self.gates = []
        for instruction in compiled.data:
            qubits = [compiled.find_bit(q).index for q in instruction.qubits]
            if instruction.operation.name == "cx":
                control, target = qubits
                self.register_buffer(f"cx{len(self.gates)}", torch.as_tensor(np.where(index >> control & 1, index ^ (1 << target), index)),
                                     persistent=False)
                self.gates.append(("cx", f"cx{len(self.gates)}"))
            else:
                angles = [sympy.lambdify(symbols, p.sympify(), TORCH_FUNCTIONS) if isinstance(p, ParameterExpression) else float(p)
                          for p in instruction.operation.params]
                self.gates.append(("u", qubits[0], angles))

    def apply_gates(self, state, columns, weights, start, stop):
        """The gates start to stop applied to the states (columns: the inputs, one row per input parameter)."""
        for gate in self.gates[start:stop]:
            if gate[0] == "cx":
                state = state[:, getattr(self, gate[1])]
                continue
            _, qubit, angles = gate
            matrix = u_matrix(*(torch.as_tensor(a(columns, weights) if callable(a) else a, dtype=columns.dtype, device=state.device) for a in angles))
            split = state.reshape(len(state), -1, 2, 2 ** qubit)
            state = torch.einsum("bij,bhjl->bhil" if matrix.dim() == 3 else "ij,bhjl->bhil", matrix, split).reshape(len(state), -1)
        return state

    def forward(self, x):
        real = x.dtype
        state = torch.zeros(len(x), 2 ** self.n_qubits, dtype=torch.complex128 if real == torch.float64 else torch.complex64, device=x.device)
        state[:, 0] = 1.0
        columns, weights = x.T, self.weights.to(real)
        # Trainable angles (the weights, or inputs from trainable scales): segments of CHECKPOINT_GATES gates, each
        # recomputed in the backward pass instead of keeping the state after every gate of the batch.
        if torch.is_grad_enabled() and (x.requires_grad or len(self.weight_names) > 0):
            for start in range(0, len(self.gates), CHECKPOINT_GATES):
                state = checkpoint(self.apply_gates, state, columns, weights, start, start + CHECKPOINT_GATES, use_reentrant=False)
            return state
        return self.apply_gates(state, columns, weights, 0, len(self.gates))

    def extra_repr(self):
        return f"qubits={self.n_qubits}, gates={len(self.gates)}, weights={len(self.weight_names)}"


class HermitianReadout(nn.Module):
    """f = <psi|W|psi> + bias, W = (R + R^T + i (R - R^T)) / 2: every Hermitian W, linear in R (weight, 2^n x 2^n real) with
    |W|_F = |R|_F; zero at the start."""

    def __init__(self, dimension):
        super().__init__()
        self.weight = nn.Parameter(torch.zeros(dimension, dimension))
        self.bias = nn.Parameter(torch.zeros(1))

    def forward(self, state):
        r = self.weight.to(state.real.dtype)
        hermitian = torch.complex(r + r.T, r - r.T) / 2
        return torch.real(torch.sum(state.conj() * (state @ hermitian.T), dim=-1, keepdim=True)) + self.bias.to(state.real.dtype)


class BlochVectors(nn.Module):
    """The Bloch vectors r_q = (<X_q>, <Y_q>, <Z_q>) of the one-qubit reduced states rho_q = (1 + r_q . sigma) / 2 of every
    qubit q, 3n columns (the projected kernel): with c = sum a0* a1 over the pairs of amplitudes that differ only in bit q
    (a0 with it 0, a1 with it 1), <X_q> = 2 Re c, <Y_q> = 2 Im c, <Z_q> = sum |a0|^2 - |a1|^2; |rho_q - rho_q'|_F^2 =
    |r_q - r_q'|^2 / 2."""

    def __init__(self, n_qubits):
        super().__init__()
        self.n_qubits = n_qubits
        index = np.arange(2 ** n_qubits)
        for q in range(n_qubits):
            low = index[(index >> q & 1) == 0]
            self.register_buffer(f"low{q}", torch.as_tensor(low), persistent=False)
            self.register_buffer(f"high{q}", torch.as_tensor(low | 1 << q), persistent=False)

    def forward(self, state):
        columns = []
        for q in range(self.n_qubits):
            a0, a1 = state[:, getattr(self, f"low{q}")], state[:, getattr(self, f"high{q}")]
            c = torch.sum(a0.conj() * a1, dim=1)
            columns += [2 * c.real, 2 * c.imag, torch.sum(torch.abs(a0) ** 2 - torch.abs(a1) ** 2, dim=1)]
        return torch.stack(columns, dim=1)


def feature_map(n_features, params):
    """The Qiskit feature map of params: pauli_feature_map with the paulis of params["feature_map"] (FEATURE_MAPS)."""
    return pauli_feature_map(n_features, reps=params["fm_reps"], entanglement=params["entanglement"],
                             paulis=FEATURE_MAPS[params["feature_map"]])


def qsvm_circuit(n_features, params):
    """The circuit of the qsvm and its input parameters: the feature map, or with the kernel training "rotations" its
    fm_reps repetitions with a trainable Y and Z rotation of every qubit between two of them (κ<repetition>[i])."""
    if params["kernel_training"] != "rotations":
        encoding = feature_map(n_features, params)
        return encoding, list(encoding.parameters)
    one = feature_map(n_features, {**params, "fm_reps": 1})
    circuit = QuantumCircuit(n_features)
    for repetition in range(params["fm_reps"]):
        if repetition:
            circuit.compose(efficient_su2(n_features, reps=0, parameter_prefix=f"κ{repetition}"), inplace=True)
        circuit.compose(one, inplace=True)
    return circuit, list(one.parameters)


def suggest_params(trial, n_features):
    params = {"feature_map": trial.suggest_categorical("feature_map", list(FEATURE_MAPS)),
              "fm_reps": trial.suggest_int("fm_reps", 1, 4),
              "entanglement": trial.suggest_categorical("entanglement", ENTANGLEMENTS),
              "bandwidth": trial.suggest_float("bandwidth", 0.01, 2.0, log=True),
              "kernel": trial.suggest_categorical("kernel", KERNELS),
              "kernel_training": trial.suggest_categorical("kernel_training", KERNEL_TRAININGS),
              "learning_rate": trial.suggest_float("learning_rate", 1e-3, 1e-1, log=True),
              "weight_decay": trial.suggest_float("weight_decay", 1e-6, 1.0, log=True),
              "batch_size": trial.suggest_categorical("batch_size", [2048, 4096, 8192, 16384]),
              "lr_patience": trial.suggest_int("lr_patience", 2, 8)}
    if params["kernel"] == "projected":
        params.update(rff_features=trial.suggest_categorical("rff_features", [1024, 2048, 4096]), gamma=trial.suggest_float("gamma", 0.05, 20.0, log=True))
    return params


def network(n_features, params):
    """The angles, the statevector and the readout: the standardized inputs to the logit."""
    circuit, inputs = qsvm_circuit(n_features, params)
    states = [Angles(params["bandwidth"], n_features if params["kernel_training"] == "scales" else 0), StatevectorCircuit(circuit, inputs)]
    if params["kernel"] == "fidelity":
        return nn.Sequential(*states, HermitianReadout(2 ** n_features))
    linear = nn.Linear(params["rff_features"], 1)
    nn.init.zeros_(linear.weight)
    nn.init.zeros_(linear.bias)
    return nn.Sequential(*states, BlochVectors(n_features),
                         RandomFourierFeatures(3 * n_features, params["rff_features"], params["gamma"] / (2.0 * n_features)), linear)


fit = functools.partial(NN_model.fit, method="qsvm", build=network)
load = functools.partial(NN_model.load, build=network)


def card(model, params, n_features):
    """The structure of one fold model for the model card, and the text of its card: its network and the Qiskit circuit."""
    circuit, inputs = qsvm_circuit(n_features, params)
    compiled = transpile(circuit, basis_gates=["u", "cx"], optimization_level=0)
    structure = {"trainable_parameters": sum(p.numel() for p in model.parameters() if p.requires_grad), "qubits": circuit.num_qubits,
                 "paulis": FEATURE_MAPS[params["feature_map"]], "gates": {name: int(n) for name, n in compiled.count_ops().items()},
                 "depth": int(compiled.depth()), "input_angles": len(inputs), "trainable_angles": circuit.num_parameters - len(inputs)}
    return structure, f"{model.network}\n\n{circuit.draw(output='text')}"
