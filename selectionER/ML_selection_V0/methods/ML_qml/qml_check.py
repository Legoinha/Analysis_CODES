"""Checks the torch simulation of qml_architectures against Qiskit, in float64, on random angles in [0, pi]:
  statevector  StatevectorCircuit of each feature map and entanglement against qiskit.quantum_info.Statevector
               (1 - fidelity), and of the qsvm circuit with trainable rotations (random weights)
  kernel       |<psi(x)|psi(y)>|^2 against qiskit_machine_learning FidelityStatevectorKernel
  qsvm         HermitianReadout <psi|W|psi> against Statevector.expectation_value of the Operator W
  bloch        BlochVectors (the projected kernel) against Statevector.expectation_value of X, Y and Z of every qubit
  vqc          the expectation of the vqc circuit (2 layers) and its gradients in the weights (autograd, through the
               checkpointed segments) against EstimatorQNN (StatevectorEstimator, parameter-shift gradients)
  svm          the random Fourier features against the Gaussian kernel (their spread, ~1 / sqrt(rff_features))
and times the simulation of 100k candidates and the peak memory of one training batch of the largest vqc. In the venv of
the README:
    ./run_qml_batch.sh qml_check.py
"""
import resource
import time

import numpy as np
import torch
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector
from qiskit_machine_learning.kernels import FidelityStatevectorKernel
from qiskit_machine_learning.neural_networks import EstimatorQNN

import qml_architectures as qml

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

    params = {"feature_map": "zz", "fm_reps": 1, "entanglement": "linear", "layers": 2, "ansatz": "real_amplitudes", "ansatz_reps": 1}
    vqc, inputs = qml.vqc_circuit(n, params)
    simulation = qml.StatevectorCircuit(vqc, inputs).double()
    expectation = qml.Expectation(qml.OBSERVABLES["parity"](n)).double()
    value = expectation(simulation(torch.as_tensor(x)))[:, 0]
    gradient = np.array([torch.autograd.grad(v, simulation.weights, retain_graph=True)[0].numpy() for v in value])
    weights = simulation.weights.detach().numpy()
    by_name = {p.name: p for p in vqc.parameters}
    qnn = EstimatorQNN(circuit=vqc, observables=SparsePauliOp(qml.OBSERVABLES["parity"](n)), input_params=inputs,
                       weight_params=[by_name[name] for name in simulation.weight_names])
    results.append((f"vqc expectation n={n}", np.max(np.abs(value.detach().numpy() - qnn.forward(x, weights)[:, 0]))))
    results.append((f"vqc weight gradients n={n}", np.max(np.abs(gradient - qnn.backward(x, weights)[1][:, 0, :]))))

z = torch.as_tensor(rng.normal(size=(200, 4)))
gamma, n_random = 0.3, 4096
features = qml.RandomFourierFeatures(4, n_random, gamma).double()(z)
exact = torch.exp(-gamma * torch.cdist(z, z) ** 2)
spread = float(torch.std(features @ features.T - exact))
print(f"svm: random Fourier features ({n_random}) against the Gaussian kernel: spread {spread:.4f} (expected ~{1 / np.sqrt(n_random):.4f})")

for name, deviation in results:
    print(f"{name:32s} {deviation:.2e}  {'ok' if deviation < TOLERANCE else 'FAILED'}")
print("all checks passed" if all(d < TOLERANCE for _, d in results) else "SOME CHECKS FAILED")

torch.set_num_threads(4)
for name, params in (("qsvm zz n=5 reps 2", {"architecture": "qsvm", "feature_map": "zz", "fm_reps": 2, "entanglement": "linear", "bandwidth": 1.0}),
                     ("vqc zz n=5, 2 layers", {"architecture": "vqc", "feature_map": "zz", "fm_reps": 1, "entanglement": "linear",
                                               "layers": 2, "ansatz": "real_amplitudes", "ansatz_reps": 1, "observable": "parity", "bandwidth": 1.0}),
                     ("qsvm projected heisenberg n=5 reps 2", {"architecture": "qsvm", "feature_map": "heisenberg", "fm_reps": 2, "entanglement": "full",
                                                               "bandwidth": 1.0, "kernel": "projected", "kernel_training": "none", "rff_features": 2048, "gamma": 1.0})):
    model = qml.network(5, params)
    batch = torch.randn(100_000, 5)
    start = time.time()
    with torch.no_grad():
        for part in torch.split(batch, 8192):
            model(part)
    print(f"{name}: 100k candidates in {time.time() - start:.2f} s (forward, float32, 4 threads)")

# The largest vqc of the scan on 7 inputs: one training batch (forward and backward), its time and the peak memory.
params = {"architecture": "vqc", "feature_map": "zzz", "fm_reps": 4, "entanglement": "full", "layers": 4, "ansatz": "efficient_su2",
          "ansatz_reps": 3, "observable": "parity", "bandwidth": 1.0}
model = qml.network(7, params)
start = time.time()
model(torch.randn(16384, 7)).sum().backward()
print(f"vqc zzz full n=7, 4 reps, 4 layers ({model[1].extra_repr()}): one batch of 16384 forward + backward in "
      f"{time.time() - start:.1f} s, peak memory of the process {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB")
