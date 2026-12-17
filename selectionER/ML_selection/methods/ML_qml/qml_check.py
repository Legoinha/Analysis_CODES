"""Checks the torch simulation of QSVM_model against Qiskit, in float64, on random angles in [0, pi]:
  statevector  StatevectorCircuit of each feature map and entanglement against qiskit.quantum_info.Statevector
               (1 - fidelity), and of the circuit with trainable rotations (random weights)
  kernel       |<psi(x)|psi(y)>|^2 against qiskit_machine_learning FidelityStatevectorKernel
  readout      HermitianReadout <psi|W|psi> against Statevector.expectation_value of the Operator W
  bloch        BlochVectors (the projected kernel) against Statevector.expectation_value of X, Y and Z of every qubit
  features     the random Fourier features against the Gaussian kernel (their spread, ~1 / sqrt(rff_features))
and times 100k candidates. From methods/:
    ./ML_common/run_batch.sh ML_qml/qml_check.py
"""
import sys
from pathlib import Path
import time

import numpy as np
import torch
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector
from qiskit_machine_learning.kernels import FidelityStatevectorKernel

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / name) for name in ("ML_common", "ML_pytorch")]
import QSVM_model as qml

TOLERANCE = 1e-9
rng = np.random.default_rng(1)
results = []

for n in (3, 5):
    x = rng.uniform(0.0, np.pi, (20, n))
    y = rng.uniform(0.0, np.pi, (15, n))
    for name in qml.FEATURE_MAPS:
        for entanglement in qml.ENTANGLEMENTS:
            params = {"feature_map": name, "fm_reps": 2, "entanglement": entanglement}
            encoding = qml.feature_map(n, params)
            circuit = qml.StatevectorCircuit(encoding, list(encoding.parameters)).double()
            psi_x = circuit(torch.as_tensor(x)).detach().numpy()
            reference = np.array([Statevector(encoding.assign_parameters(row)).data for row in x])
            results.append((f"statevector {name} {entanglement} n={n}", np.max(1.0 - np.abs(np.sum(psi_x.conj() * reference, axis=1)) ** 2)))
        psi_y = circuit(torch.as_tensor(y)).detach().numpy()
        kernel = FidelityStatevectorKernel(feature_map=encoding).evaluate(x, y)
        results.append((f"kernel {name} n={n}", np.max(np.abs(np.abs(psi_x.conj() @ psi_y.T) ** 2 - kernel))))
        readout = qml.HermitianReadout(2 ** n).double()
        torch.nn.init.normal_(readout.weight)
        r = readout.weight.detach().numpy()
        w = Operator((r + r.T + 1j * (r - r.T)) / 2)
        f = readout(torch.as_tensor(psi_x)).detach().numpy()[:, 0] - readout.bias.item()
        results.append((f"qsvm readout {name} n={n}", np.max(np.abs(f - [Statevector(v).expectation_value(w).real for v in reference]))))
        bloch = qml.BlochVectors(n)(torch.as_tensor(psi_x)).detach().numpy()
        expected = np.array([[Statevector(v).expectation_value(SparsePauliOp("I" * (n - 1 - q) + p + "I" * q)).real
                              for q in range(n) for p in "XYZ"] for v in reference])
        results.append((f"bloch {name} n={n}", np.max(np.abs(bloch - expected))))

    params = {"feature_map": "heisenberg", "fm_reps": 3, "entanglement": "circular", "kernel_training": "rotations"}
    trained, inputs = qml.qsvm_circuit(n, params)
    simulation = qml.StatevectorCircuit(trained, inputs).double()
    by_name = {p.name: p for p in trained.parameters}
    values = dict(zip([by_name[name] for name in simulation.weight_names], simulation.weights.detach().numpy()))
    psi = simulation(torch.as_tensor(x)).detach().numpy()
    reference = np.array([Statevector(trained.assign_parameters({**values, **dict(zip(inputs, row))})).data for row in x])
    results.append((f"statevector qsvm rotations n={n}", np.max(1.0 - np.abs(np.sum(psi.conj() * reference, axis=1)) ** 2)))

z = torch.as_tensor(rng.normal(size=(200, 4)))
gamma, n_random = 0.3, 4096
features = qml.RandomFourierFeatures(4, n_random, gamma).double()(z)
exact = torch.exp(-gamma * torch.cdist(z, z) ** 2)
spread = float(torch.std(features @ features.T - exact))
print(f"random Fourier features ({n_random}) against the Gaussian kernel: spread {spread:.4f} (expected ~{1 / np.sqrt(n_random):.4f})")

for name, deviation in results:
    print(f"{name:32s} {deviation:.2e}  {'ok' if deviation < TOLERANCE else 'FAILED'}")
print("all checks passed" if all(d < TOLERANCE for _, d in results) else "SOME CHECKS FAILED")

torch.set_num_threads(4)
common = {"fm_reps": 2, "bandwidth": 1.0, "kernel_training": "none"}
for params in ({**common, "feature_map": "zz", "entanglement": "linear", "kernel": "fidelity"},
               {**common, "feature_map": "heisenberg", "entanglement": "full", "kernel": "projected", "rff_features": 2048, "gamma": 1.0}):
    for n in (3, 6, 7):
        model = qml.network(n, params)
        start = time.time()
        for batch in torch.split(torch.randn(100_000, n), 8192):
            model(batch).sum().backward()
        print(f"{params['feature_map']} {params['kernel']} n={n}: 100k candidates in {time.time() - start:.2f} s (forward and backward, float32, 4 threads)")
