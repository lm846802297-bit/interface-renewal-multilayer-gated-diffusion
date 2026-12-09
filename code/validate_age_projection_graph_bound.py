#!/usr/bin/env python3
"""Validate graph-domain commutator bounds for gate-state projections."""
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


def erlang2_generator(rate_c: float, rate_o: float) -> np.ndarray:
    # Column convention: C1 -> C2 -> O1 -> O2 -> C1.
    return np.array([
        [-rate_c, 0.0, 0.0, rate_o],
        [rate_c, -rate_c, 0.0, 0.0],
        [0.0, rate_c, -rate_o, 0.0],
        [0.0, 0.0, rate_o, -rate_o],
    ])


def weibull_weighted_hazard_bound(k: float, tau: float, eta: float) -> float:
    if k < 1.0:
        return float("inf")
    if k == 1.0:
        return 1.0 / tau
    return (k / tau**k) * (((k - 1.0) / (np.e * eta)) ** (k - 1.0))


def main() -> None:
    start = time.perf_counter()
    rate_c, rate_o = 1.3, 0.8
    q = erlang2_generator(rate_c, rate_o)
    p_closed = np.diag([1.0, 1.0, 0.0, 0.0])
    comm = q @ p_closed - p_closed @ q
    comm_norm = float(np.linalg.norm(comm, ord=2))

    rng = np.random.default_rng(20261208)
    ratios = []
    for _ in range(10000):
        x = rng.normal(size=4)
        graph_x = np.linalg.norm(x) + np.linalg.norm(q @ x)
        graph_px = np.linalg.norm(p_closed @ x) + np.linalg.norm(q @ p_closed @ x)
        ratios.append(float(graph_px / graph_x))

    q1 = erlang2_generator(1.3, 0.8)
    q2 = erlang2_generator(0.9, 1.1)
    p1 = np.diag([1.0, 1.0, 0.0, 0.0])
    q_joint = np.kron(q1, np.eye(4)) + np.kron(np.eye(4), q2)
    p_joint = np.kron(p1, np.eye(4))
    joint_comm = q_joint @ p_joint - p_joint @ q_joint
    expected_joint_comm = np.kron(q1 @ p1 - p1 @ q1, np.eye(4))

    eta = 0.7
    weibull = []
    for k, tau in [(1.0, 0.8), (1.4, 0.8), (2.0, 1.1), (3.0, 0.9)]:
        analytic = weibull_weighted_hazard_bound(k, tau, eta)
        a = np.linspace(0.0, 100.0, 1_000_001)
        if k == 1.0:
            h = np.full_like(a, 1.0 / tau)
        else:
            h = (k / tau**k) * np.power(a, k - 1.0)
        numeric = float(np.max(np.exp(-eta * a) * h))
        weibull.append({
            "shape": k,
            "scale": tau,
            "eta": eta,
            "analytic_weighted_hazard_supremum": analytic,
            "grid_supremum": numeric,
            "absolute_difference": abs(analytic - numeric),
        })

    singular = []
    k, tau = 0.7, 0.8
    for amin in [1e-2, 1e-4, 1e-6, 1e-8]:
        h = (k / tau**k) * amin ** (k - 1.0)
        singular.append({"minimum_age": amin, "weighted_hazard_at_minimum_age": h * np.exp(-eta * amin)})

    manifest = {
        "erlang2_rates_C_phase": rate_c,
        "erlang2_rates_O_phase": rate_o,
        "gate_projection": [1, 1, 0, 0],
        "weibull_eta": eta,
        "weibull_cases": [[1.0, 0.8], [1.4, 0.8], [2.0, 1.1], [3.0, 0.9]],
        "singular_weibull_case": {"shape": 0.7, "scale": 0.8, "minimum_ages": [1e-2, 1e-4, 1e-6, 1e-8]},
        "random_vectors": 10000,
        "random_seed": 20261208,
        "grid_points": 1000001,
    }
    source = Path(__file__).read_bytes()
    source_sha = hashlib.sha256(source).hexdigest()
    input_sha = hashlib.sha256(json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    cpu = next((line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines() if line.lower().startswith("model name")), "unknown")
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
        "erlang2_projection_commutator": {
            "Q": q.tolist(),
            "P_closed": p_closed.tolist(),
            "commutator_QP_minus_PQ": comm.tolist(),
            "spectral_norm": comm_norm,
            "expected_norm_max_rate": max(rate_c, rate_o),
            "random_graph_norm_ratio_max": max(ratios),
            "graph_norm_bound_1_plus_commutator_norm": 1.0 + comm_norm,
        },
        "two_gate_kronecker_commutator_identity": {
            "frobenius_difference": float(np.linalg.norm(joint_comm - expected_joint_comm, ord="fro")),
        },
        "weibull_weighted_hazard_bounds": weibull,
        "singular_weibull_k_below_one": singular,
        "runtime_seconds": time.perf_counter() - start,
    }
    out = Path(__file__).with_name("age_projection_graph_bound_validation.json")
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "source_sha256": source_sha,
        "input_sha256": input_sha,
        "erlang2_commutator_norm": comm_norm,
        "expected_norm": max(rate_c, rate_o),
        "two_gate_identity_error": result["two_gate_kronecker_commutator_identity"]["frobenius_difference"],
        "weibull_bounds": weibull,
        "singular_case": singular,
        "runtime_seconds": result["runtime_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
