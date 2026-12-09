#!/usr/bin/env python3
"""Finite-difference check of the finite-phase finite-offset L2 resolvent bound."""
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
from scipy.sparse import lil_matrix, eye
from scipy.sparse.linalg import splu, LinearOperator, svds


def erlang2_backward_generator(rate_c: float, rate_o: float) -> np.ndarray:
    # Row convention for functions; transitions C1 -> C2 -> O1 -> O2 -> C1.
    return np.array([
        [-rate_c, rate_c, 0.0, 0.0],
        [0.0, -rate_c, rate_c, 0.0],
        [0.0, 0.0, -rate_o, rate_o],
        [rate_o, 0.0, 0.0, -rate_o],
    ], dtype=float)


def stationary_distribution(q: np.ndarray) -> np.ndarray:
    a = q.T.copy()
    a[-1, :] = 1.0
    b = np.zeros(q.shape[0])
    b[-1] = 1.0
    pi = np.linalg.solve(a, b)
    return pi / pi.sum()


def discrete_resolvent_norm(n: int, epsilon: float, s: float, d_left: float, d_right: float,
                            rate_c: float, rate_o: float) -> dict:
    length_left = length_right = 0.5
    h = length_left / n
    m = int(round(epsilon / h))
    if abs(m * h - epsilon) > 1e-12 or not (1 <= m < n - 2):
        raise ValueError("epsilon must be a positive grid multiple smaller than the layer length")
    p_minus = d_left / (d_left + d_right)
    p_plus = d_right / (d_left + d_right)
    q = erlang2_backward_generator(rate_c, rate_o)
    pi = stationary_distribution(q)
    nphase = q.shape[0]
    nunknown = nphase * 2 * (n - 1)
    index = lambda phase, side, i: (phase * 2 + side) * (n - 1) + (i - 1)
    a = lil_matrix((nunknown, nunknown), dtype=float)

    def endpoint_value(phase: int, side: int, kind: str):
        if side == 0 and kind == "outer":
            return [(index(phase, 0, 1), 4.0 / 3.0), (index(phase, 0, 2), -1.0 / 3.0)]
        if side == 1 and kind == "outer":
            return [(index(phase, 1, n - 1), 4.0 / 3.0), (index(phase, 1, n - 2), -1.0 / 3.0)]
        closed = phase in (0, 1)
        if side == 0 and kind == "interface":
            if closed:
                return [(index(phase, 0, n - m), 1.0)]
            return [(index(phase, 0, n - m), p_minus), (index(phase, 1, m), p_plus)]
        if side == 1 and kind == "interface":
            if closed:
                return [(index(phase, 1, m), 1.0)]
            return [(index(phase, 0, n - m), p_minus), (index(phase, 1, m), p_plus)]
        raise ValueError("unknown endpoint")

    for phase in range(nphase):
        for side, diffusivity in ((0, d_left), (1, d_right)):
            for node in range(1, n):
                row = index(phase, side, node)
                a[row, row] += -2.0 * diffusivity / h**2 + q[phase, phase]
                if node == 1:
                    left_terms = endpoint_value(phase, side, "outer" if side == 0 else "interface")
                else:
                    left_terms = [(index(phase, side, node - 1), 1.0)]
                for col, coeff in left_terms:
                    a[row, col] += diffusivity * coeff / h**2
                if node == n - 1:
                    right_terms = endpoint_value(phase, side, "interface" if side == 0 else "outer")
                else:
                    right_terms = [(index(phase, side, node + 1), 1.0)]
                for col, coeff in right_terms:
                    a[row, col] += diffusivity * coeff / h**2
                for other in range(nphase):
                    if other != phase:
                        a[row, index(other, side, node)] += q[phase, other]

    a = a.tocsc()
    bmat = (s * eye(nunknown, format="csc") - a).tocsc()
    lu = splu(bmat)
    weights = np.empty(nunknown)
    for phase in range(nphase):
        for side in range(2):
            for node in range(1, n):
                weights[index(phase, side, node)] = h * pi[phase]
    sqrtw = np.sqrt(weights)

    def matvec(x):
        x = np.asarray(x).reshape(-1)
        return sqrtw * lu.solve(x / sqrtw)

    def rmatvec(x):
        x = np.asarray(x).reshape(-1)
        return lu.solve(sqrtw * x, trans="T") / sqrtw

    resolvent = LinearOperator((nunknown, nunknown), matvec=matvec, rmatvec=rmatvec, dtype=float)
    largest_singular_value = float(svds(resolvent, k=1, which="LM", return_singular_vectors=False,
                                        tol=1e-8, maxiter=500)[0])
    max_real_eigenvalue = float(np.max(np.real(np.linalg.eigvals(a.toarray())))) if nunknown <= 1000 else None
    return {
        "epsilon": epsilon,
        "grid_spacing": h,
        "nodes_per_layer": n + 1,
        "unknowns": nunknown,
        "largest_singular_value_of_discrete_resolvent": largest_singular_value,
        "max_real_eigenvalue_of_discrete_generator": max_real_eigenvalue,
        "stationary_phase_weights": pi.tolist(),
    }


def main() -> None:
    started = time.perf_counter()
    params = {
        "model": "one interface, two layers, Erlang-2 gate, finite-offset nonlocal boundary rows",
        "layer_lengths": [0.5, 0.5],
        "diffusivities": [1.0, 2.0],
        "erlang_phase_rates": {"closed": 1.3, "open": 0.8},
        "laplace_parameter_s": 1.0,
        "grid_nodes_per_layer_intervals": 100,
        "epsilon_values": [0.1, 0.05, 0.025, 0.01],
        "grid_refinement_intervals": [50, 100, 200, 400],
        "grid_refinement_epsilon": 0.05,
        "finite_difference": "second-order centered interior; second-order one-sided reflecting outer endpoints; exact grid-aligned nonlocal interface sampling",
        "norm": "discrete L2 weighted by layer mesh width and stationary Erlang phase probabilities",
    }
    results = [discrete_resolvent_norm(100, eps, 1.0, 1.0, 2.0, 1.3, 0.8)
               for eps in params["epsilon_values"]]
    grid_refinement = [discrete_resolvent_norm(n, 0.05, 1.0, 1.0, 2.0, 1.3, 0.8)
                       for n in params["grid_refinement_intervals"]]
    source_bytes = Path(__file__).read_bytes()
    source_sha = hashlib.sha256(source_bytes).hexdigest()
    input_sha = hashlib.sha256(json.dumps(params, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    cpu = next((line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                if line.lower().startswith("model name")), "unknown")
    result = {
        "benchmark": params,
        "source_sha256": source_sha,
        "input_manifest_sha256": input_sha,
        "runtime_environment": {
            "platform": platform.platform(),
            "architecture": platform.machine(),
            "cpu": cpu,
            "visible_cpu_count": os.cpu_count(),
            "python": sys.version,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "results": results,
        "grid_refinement": grid_refinement,
        "runtime_seconds": time.perf_counter() - started,
    }
    output = Path(__file__).with_name("finite_phase_hilbert_resolvent_validation.json")
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source_sha256": source_sha, "input_manifest_sha256": input_sha,
                      "results": results, "grid_refinement": grid_refinement,
                      "runtime_seconds": result["runtime_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
