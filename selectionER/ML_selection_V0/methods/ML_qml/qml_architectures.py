"""The architectures of ML_qml: a kernel SVM with a classical (svm) or a quantum (qsvm) kernel, and a variational quantum
classifier (vqc), each the network of the NN trainer (ML_pytorch/NN_train.py, params["architecture"]), which gives them the
folds, the inputs, the training loop (the loss, AdamW, the epoch of lowest validation loss), the score calibration, the
scores file and the plots of the NN. A network takes the standardized inputs z of the classifier (log1p of
settings.LOG_FEATURES, then mean 0 and width 1 on the training folds) and returns the logit; its last module has the weight
and bias that the calibration of the scores rescales.

  svm   the L2 support vector machine (squared hinge loss, NN_train.batch_loss) with the Gaussian kernel
        exp(-gamma |z - z'|^2 / (2 n)) of the n inputs (gamma 1: the median heuristic of standardized inputs), in its
        primal form: rff_features random Fourier features (Rahimi and Recht, NIPS 2007) and a linear layer; its L2 penalty
        is the weight decay. The classical control of qsvm: the same loss, penalty and training, another kernel.
  qsvm  the same SVM with a quantum kernel of the state psi(x) of the Qiskit feature map pauli_feature_map (FEATURE_MAPS:
        z, Z rotations only, a product of one-qubit kernels; zz, with the ZZ terms of the pairs of entanglement, Havlicek
        et al., Nature 567, 209; zzz, with the three-body ZZZ terms; y and yy, the same with Y; xyz, the three
        non-commuting one-qubit rotations; heisenberg, Z with every two-body coupling XX, YY, ZZ), fm_reps repetitions,
        entanglement linear, circular or full. Its kernel (kernel):
          fidelity   |<psi(x)|psi(x')>|^2 = Tr[rho(x) rho(x')] (qiskit_machine_learning FidelityQuantumKernel and QSVC),
                     exact in its primal form: every function of the kernel's RKHS is f(x) = <psi(x)|W|psi(x)> with W
                     Hermitian (4^n real parameters), of norm |W|_F, the weight decay its L2 penalty;
          projected  the projected quantum kernel exp(-gamma / n sum_q |rho_q(x) - rho_q(x')|_F^2) of the one-qubit
                     reduced states rho_q (Huang et al., Nat. Commun. 12, 2631): it compares the qubits one at a time, so
                     it stays informative where the fidelity of any two states is near 0 (many qubits, large bandwidth);
                     a Gaussian kernel of the 3n Bloch vector components, in its primal form as the svm (rff_features).
        The kernel may be trained (kernel_training; quantum kernel training, Hubregtsen et al., PRA 106, 042431, here by
        the SVM loss itself, jointly with the readout): none; scales, a trainable width of each input (its angle times
        exp(s)); rotations, a trainable Y and Z rotation of every qubit between the repetitions of the feature map (one
        after the last would be absorbed by W, and leaves the projected kernel unchanged). The setups before 2026-12-07
        evening (z and zz, linear or full, up to 3 repetitions, fidelity, no training) are the defaults of their stored
        parameters.
  vqc   the variational quantum classifier (Qiskit VQC, EstimatorQNN): the feature map, then the ansatz (real_amplitudes or
        efficient_su2, ansatz_reps) with trainable angles, layers times (data re-uploading for layers > 1, Perez-Salinas
        et al., Quantum 4, 226), and the logit s <O> + b, s and b trained, O the observable (parity: Z on every qubit, the
        binary readout of Qiskit's VQC and the default of EstimatorQNN; z0: Z on qubit 0); the weighted BCE.
One qubit per input; its angle x = bandwidth pi Phi(z), Phi the standard normal CDF (bounded and monotonic, about the
quantile of the input). The bandwidth sets the width of the quantum kernel (Shaydulin and Wild, PRA 106, 042407): large,
the states of any two candidates are near orthogonal and the model memorizes. The circuits are Qiskit's, transpiled to u
and cx, and simulated exactly on statevectors, a batch of candidates at a time, in torch (StatevectorCircuit): the
gradients of the trainable angles by autograd, every candidate of the training at once, as the NN; with trainable angles
the gates go by CHECKPOINT_GATES under torch checkpointing (their states recomputed in the backward pass: the memory of a
batch no longer grows with the number of gates, a 7-qubit vqc took 17 GB without). qml_check.py checks the simulation
against Qiskit's (Statevector, FidelityStatevectorKernel, EstimatorQNN, the Pauli expectations of the Bloch vectors).
"""
import numpy as np
import sympy
import torch
from torch import nn
from torch.utils.checkpoint import checkpoint
from qiskit import QuantumCircuit, transpile
from qiskit.circuit import ParameterExpression
from qiskit.circuit.library import efficient_su2, pauli_feature_map, real_amplitudes
from qiskit.quantum_info import SparsePauliOp


FEATURE_MAPS = {"z": ["Z"], "zz": ["Z", "ZZ"], "zzz": ["Z", "ZZ", "ZZZ"], "y": ["Y"], "yy": ["Y", "YY"],
                "xyz": ["X", "Y", "Z"], "heisenberg": ["Z", "XX", "YY", "ZZ"]}   # the paulis of pauli_feature_map
ENTANGLEMENTS = ["linear", "circular", "full"]
KERNELS = ["fidelity", "projected"]
KERNEL_TRAININGS = ["none", "scales", "rotations"]
CHECKPOINT_GATES = 32   # gates per checkpointed segment of a circuit with trainable angles
ANSATZE = {"real_amplitudes": real_amplitudes, "efficient_su2": efficient_su2}
OBSERVABLES = {"parity": lambda n: "Z" * n, "z0": lambda n: "I" * (n - 1) + "Z"}   # Qiskit labels: qubit 0 last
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


class Expectation(nn.Module):
    """<psi|O|psi> of a diagonal observable O (a Qiskit label of Z and I), as a column."""

    def __init__(self, label):
        super().__init__()
        self.label = label
        self.register_buffer("diagonal", torch.tensor(np.real(np.diag(SparsePauliOp(label).to_matrix())), dtype=torch.float32))

    def forward(self, state):
        return torch.abs(state) ** 2 @ self.diagonal.to(state.real.dtype)[:, None]

    def extra_repr(self):
        return f"observable={self.label}"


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
    return pauli_feature_map(n_features, reps=int(params["fm_reps"]), entanglement=params["entanglement"],
                             paulis=FEATURE_MAPS[params["feature_map"]])


def qsvm_circuit(n_features, params):
    """The circuit of the qsvm and its input parameters: the feature map, or with the kernel training "rotations" its
    fm_reps repetitions with a trainable Y and Z rotation of every qubit between two of them (κ<repetition>[i])."""
    if params.get("kernel_training", "none") != "rotations":
        encoding = feature_map(n_features, params)
        return encoding, list(encoding.parameters)
    one = feature_map(n_features, {**params, "fm_reps": 1})
    circuit = QuantumCircuit(n_features)
    for repetition in range(int(params["fm_reps"])):
        if repetition:
            circuit.compose(efficient_su2(n_features, reps=0, parameter_prefix=f"κ{repetition}"), inplace=True)
        circuit.compose(one, inplace=True)
    return circuit, list(one.parameters)


def vqc_circuit(n_features, params):
    """The circuit of the vqc and its input parameters: params["layers"] times the feature map and the ansatz, each layer
    with its own angles (θ<layer>[i])."""
    encoding = feature_map(n_features, params)
    circuit = QuantumCircuit(n_features)
    for layer in range(int(params["layers"])):
        circuit.compose(encoding, inplace=True)
        circuit.compose(ANSATZE[params["ansatz"]](n_features, reps=int(params["ansatz_reps"]), parameter_prefix=f"θ{layer}"), inplace=True)
    return circuit, list(encoding.parameters)


def suggest_params(trial, architecture):
    """The parameters of an Optuna trial of architecture (NN_optuna.py --architecture): its own, the learning rate, the
    weight decay (the L2 penalty of the SVMs) and the batch size scanned; its loss (squared hinge for the SVMs, BCE for the
    vqc), no mass penalty, the epoch of lowest validation loss kept, the learning rate halved after 4 epochs without a lower
    one (the NN scan)."""
    params = {"architecture": architecture, "loss": "bce" if architecture == "vqc" else "squared_hinge",
              "batch_size": trial.suggest_categorical("batch_size", [2048, 4096, 8192, 16384]),
              "learning_rate": trial.suggest_float("learning_rate", 1e-3, 1e-1, log=True),
              "weight_decay": trial.suggest_float("weight_decay", 1e-6, 1e-1, log=True),
              "lr_factor": 0.5, "lr_patience": 4, "disco_lambda": 0.0, "pretrain_epochs": 0, "monitor": "loss"}
    if architecture == "svm":
        params.update(rff_features=trial.suggest_categorical("rff_features", [1024, 2048, 4096]),
                      gamma=trial.suggest_float("gamma", 0.05, 20.0, log=True))
        return params
    params.update(feature_map=trial.suggest_categorical("feature_map", list(FEATURE_MAPS)),
                  fm_reps=trial.suggest_int("fm_reps", 1, 4),
                  entanglement=trial.suggest_categorical("entanglement", ENTANGLEMENTS),
                  bandwidth=trial.suggest_float("bandwidth", 0.01, 1.0, log=True))
    if architecture == "qsvm":
        params.update(kernel=trial.suggest_categorical("kernel", KERNELS),
                      kernel_training=trial.suggest_categorical("kernel_training", KERNEL_TRAININGS))
        if params["kernel"] == "projected":
            params.update(rff_features=trial.suggest_categorical("rff_features", [1024, 2048, 4096]),
                          gamma=trial.suggest_float("gamma", 0.05, 20.0, log=True))
    if architecture == "vqc":
        params.update(layers=trial.suggest_int("layers", 1, 4),
                      ansatz=trial.suggest_categorical("ansatz", list(ANSATZE)),
                      ansatz_reps=trial.suggest_int("ansatz_reps", 1, 3),
                      observable=trial.suggest_categorical("observable", list(OBSERVABLES)))
    return params


def describe(n_features, params):
    """The model card of the network of params (NN_train.save_model_card): its settings, and for the circuits the qubits,
    the u and cx gates of the simulation, the depth, the input and trainable angles, and the Qiskit drawing (text)."""
    architecture = params["architecture"]
    if architecture == "svm":
        return {"kernel": "Gaussian (random Fourier features)", "rff_features": int(params["rff_features"]),
                "gamma": float(params["gamma"]), "readout": "linear"}, ""
    circuit, inputs = qsvm_circuit(n_features, params) if architecture == "qsvm" else vqc_circuit(n_features, params)
    compiled = transpile(circuit, basis_gates=["u", "cx"], optimization_level=0)
    info = {"qubits": circuit.num_qubits, "feature_map": params["feature_map"], "paulis": FEATURE_MAPS[params["feature_map"]],
            "fm_reps": int(params["fm_reps"]), "entanglement": params["entanglement"], "bandwidth": float(params["bandwidth"]),
            "gates": {name: int(n) for name, n in compiled.count_ops().items()}, "depth": int(compiled.depth()),
            "input_angles": len(inputs), "trainable_angles": circuit.num_parameters - len(inputs)}
    if architecture == "qsvm":
        kernel = params.get("kernel", "fidelity")
        info.update(kernel=kernel, kernel_training=params.get("kernel_training", "none"),
                    readout=f"Hermitian W ({4 ** n_features} weights)" if kernel == "fidelity" else
                    f"Bloch vectors ({3 * n_features}) -> {int(params['rff_features'])} random Fourier features (gamma {float(params['gamma']):g}) -> linear")
    else:
        info.update(layers=int(params["layers"]), ansatz=params["ansatz"], ansatz_reps=int(params["ansatz_reps"]),
                    observable=params["observable"], readout="s <O> + b")
    return info, str(circuit.draw(output="text"))


def network(n_features, params):
    """The network of params["architecture"] (settings.QML_METHODS) on n_features standardized inputs: the network of
    NN_train.X3872Classifier."""
    architecture = params["architecture"]
    if architecture == "svm":
        n_random = int(params["rff_features"])
        linear = nn.Linear(n_random, 1)
        nn.init.zeros_(linear.weight)
        nn.init.zeros_(linear.bias)
        return nn.Sequential(RandomFourierFeatures(n_features, n_random, float(params["gamma"]) / (2.0 * n_features)), linear)
    # The parameters stored before 2026-12-07 evening have no kernel and kernel_training: fidelity, untrained.
    angles = Angles(float(params["bandwidth"]), n_features if params.get("kernel_training", "none") == "scales" else 0)
    if architecture == "qsvm":
        circuit, inputs = qsvm_circuit(n_features, params)
        if params.get("kernel", "fidelity") == "fidelity":
            return nn.Sequential(angles, StatevectorCircuit(circuit, inputs), HermitianReadout(2 ** n_features))
        n_random = int(params["rff_features"])
        linear = nn.Linear(n_random, 1)
        nn.init.zeros_(linear.weight)
        nn.init.zeros_(linear.bias)
        return nn.Sequential(angles, StatevectorCircuit(circuit, inputs), BlochVectors(n_features),
                             RandomFourierFeatures(3 * n_features, n_random, float(params["gamma"]) / (2.0 * n_features)), linear)
    circuit, inputs = vqc_circuit(n_features, params)
    return nn.Sequential(angles, StatevectorCircuit(circuit, inputs), Expectation(OBSERVABLES[params["observable"]](n_features)), nn.Linear(1, 1))
