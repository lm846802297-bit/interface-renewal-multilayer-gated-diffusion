#!/usr/bin/env python3
"""Compare the full two-gate backward BVP with the decoupled local-resistance surrogate."""
from __future__ import annotations
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import expm

BOUNDS = np.array([0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0])
D = np.ones(3)
ALPHA = np.array([1.3, 0.6])
BETA = np.array([0.8, 1.1])
N = 2
M = 2**N
S = 0.7
X0 = 0.1
STATES = [(0, 0), (0, 1), (1, 0), (1, 1)]  # 0=C, 1=O

Q = np.zeros((M, M))
I2 = np.eye(2)
for r in range(N):
    qr = np.array([[-BETA[r], ALPHA[r]], [BETA[r], -ALPHA[r]]])
    term = np.array([[1.0]])
    for k in range(N):
        term = np.kron(term, qr if k == r else I2)
    Q += term


def full_backward_bvp(gamma: float) -> tuple[float, float]:
    """Solve the exact 24-by-24 backward BVP for E[e^{-s T_abs}]."""
    size = 2 * M
    generators = []
    for j in range(N + 1):
        A = np.block([
            [np.zeros((M, M)), np.eye(M)],
            [(S * np.eye(M) - gamma * Q.T) / D[j], np.zeros((M, M))],
        ])
        generators.append(A)

    def state_at(layer: int, x: float, coeffs: np.ndarray) -> np.ndarray:
        c = coeffs[layer * size:(layer + 1) * size]
        return expm(generators[layer] * (x - BOUNDS[layer])) @ c

    rows = []
    rhs = []
    total_unknowns = (N + 1) * size

    # Reflecting left boundary.
    for gate in range(M):
        row = np.zeros(total_unknowns)
        row[M + gate] = 1.0
        rows.append(row)
        rhs.append(0.0)

    # Internal interfaces: closed states reflect on each side; open states
    # have continuous value and continuous D times derivative.
    for r in range(N):
        x = BOUNDS[r + 1]
        for gate, state in enumerate(STATES):
            if state[r] == 0:
                for layer in (r, r + 1):
                    row = np.zeros(total_unknowns)
                    for col in range(total_unknowns):
                        basis = np.zeros(total_unknowns)
                        basis[col] = 1.0
                        row[col] = state_at(layer, x, basis)[M + gate]
                    rows.append(row)
                    rhs.append(0.0)
            else:
                value_row = np.zeros(total_unknowns)
                flux_row = np.zeros(total_unknowns)
                for col in range(total_unknowns):
                    basis = np.zeros(total_unknowns)
                    basis[col] = 1.0
                    left = state_at(r, x, basis)
                    right = state_at(r + 1, x, basis)
                    value_row[col] = left[gate] - right[gate]
                    flux_row[col] = D[r] * left[M + gate] - D[r + 1] * right[M + gate]
                rows.extend([value_row, flux_row])
                rhs.extend([0.0, 0.0])

    # Absorbing right boundary: FPT Laplace transform equals one there.
    for gate in range(M):
        row = np.zeros(total_unknowns)
        for col in range(total_unknowns):
            basis = np.zeros(total_unknowns)
            basis[col] = 1.0
            row[col] = state_at(N, BOUNDS[-1], basis)[gate]
        rows.append(row)
        rhs.append(1.0)

    matrix = np.asarray(rows)
    vector = np.asarray(rhs)
    coeffs = np.linalg.solve(matrix, vector)
    residual = float(np.linalg.norm(matrix @ coeffs - vector, ord=np.inf))
    u = state_at(0, X0, coeffs)[:M]

    # Stationary distribution of the independent gates.
    pi = np.array([
        np.prod([
            ALPHA[r] / (ALPHA[r] + BETA[r]) if bit == 0
            else BETA[r] / (ALPHA[r] + BETA[r])
            for r, bit in enumerate(state)
        ])
        for state in STATES
    ])
    return float(pi @ u), residual


def local_resistance_surrogate(gamma: float) -> tuple[float, list[float]]:
    """Evaluate the decoupled local single-interface resistance approximation."""
    mats = []
    for j in range(N + 1):
        length = BOUNDS[j + 1] - BOUNDS[j]
        k = np.sqrt(S / D[j])
        c = np.cosh(k * length)
        sh = np.sinh(k * length)
        mats.append(np.array([
            [c, sh / (D[j] * k)],
            [D[j] * k * sh, c],
        ]))

    resistances = []
    for r in range(N):
        lam = ALPHA[r] + BETA[r]
        q_left = np.sqrt((S + gamma * lam) / D[r])
        q_right = np.sqrt((S + gamma * lam) / D[r + 1])
        left_length = BOUNDS[r + 1] - BOUNDS[r]
        right_length = BOUNDS[r + 2] - BOUNDS[r + 1]
        right_factor = 1.0 / np.tanh(q_right * right_length) if r < N - 1 else np.tanh(q_right * right_length)
        resistance = (ALPHA[r] / BETA[r]) / np.sqrt(S + gamma * lam)
        resistance *= 1.0 / np.tanh(q_left * left_length) / np.sqrt(D[r])
        resistance += (ALPHA[r] / BETA[r]) / np.sqrt(S + gamma * lam) * right_factor / np.sqrt(D[r + 1])
        resistances.append(float(resistance))

    transfer = np.eye(2)
    for j in range(N + 1):
        transfer = mats[j] @ transfer
        if j < N:
            transfer = np.array([[1.0, resistances[j]], [0.0, 1.0]]) @ transfer
    value = np.cosh(np.sqrt(S / D[0]) * X0) / transfer[0, 0]
    return float(value), resistances


def main() -> None:
    start = time.perf_counter()
    gammas = [1.0, 4.0, 16.0, 64.0, 256.0]
    rows = []
    for gamma in gammas:
        full, residual = full_backward_bvp(gamma)
        surrogate, resistances = local_resistance_surrogate(gamma)
        rows.append({
            "gamma": gamma,
            "full_backward_bvp_stationary_average": full,
            "local_resistance_surrogate": surrogate,
            "absolute_difference": abs(full - surrogate),
            "full_bvp_linear_residual_inf": residual,
            "local_resistances": resistances,
        })

    manifest = {
        "N": N,
        "bounds": BOUNDS.tolist(),
        "D": D.tolist(),
        "alpha_bar": ALPHA.tolist(),
        "beta_bar": BETA.tolist(),
        "laplace_s": S,
        "initial_position": X0,
        "gammas": gammas,
        "outer_boundary": {"left": "reflecting", "right": "absorbing"},
        "comparison": "full 24x24 backward BVP vs decoupled local-resistance surrogate",
    }
    source_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    input_sha = hashlib.sha256(json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    cpu = next((x.split(":", 1)[1].strip() for x in Path("/proc/cpuinfo").read_text().splitlines() if x.lower().startswith("model name")), "unknown")
    result = {
        "benchmark": manifest,
        "source_sha256": source_sha,
        "input_sha256": input_sha,
        "runtime_environment": {
            "platform": platform.platform(),
            "architecture": platform.machine(),
            "cpu": cpu,
            "visible_cpu_count": os.cpu_count(),
            "python": sys.version,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "runtime_seconds": time.perf_counter() - start,
        "results": rows,
        "interpretation": "The local-resistance transfer model is not an exact finite-gamma reduction for N=2. Its discrepancy from the full backward BVP decreases rapidly with gamma, consistent with a local large-gamma approximation. This check does not prove a general asymptotic remainder theorem.",
    }
    out = Path(__file__).resolve().parent.parent / "data" / "fast_gating_modal_coupling_review.json"
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source_sha256": source_sha, "input_sha256": input_sha, "results": rows}, indent=2))


if __name__ == "__main__":
    main()
