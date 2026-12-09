#!/usr/bin/env python3
"""Validate matrix-valued finite-offset boundary expansions for age modes.

An alternating Erlang-2 phase-type gate provides a finite-dimensional Markov
realization of a non-exponential gate.  The gate-state projections do not
commute with its generator, so the test checks the full matrix-valued boundary
rows rather than only scalar spectral modes.
"""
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


def erlang2_alternating_generator(rate_c: float, rate_o: float) -> np.ndarray:
    # Column convention: C1 -> C2 -> O1 -> O2 -> C1.
    return np.array(
        [
            [-rate_c, 0.0, 0.0, rate_o],
            [rate_c, -rate_c, 0.0, 0.0],
            [0.0, rate_c, -rate_o, 0.0],
            [0.0, 0.0, rate_o, -rate_o],
        ],
        dtype=float,
    )


def propagate_to_offset(m: np.ndarray, diffusivity: float, eps: float,
                        value: np.ndarray, derivative: np.ndarray,
                        direction: float) -> np.ndarray:
    n = m.shape[0]
    generator = np.block([
        [np.zeros((n, n), dtype=complex), np.eye(n, dtype=complex)],
        [m / diffusivity, np.zeros((n, n), dtype=complex)],
    ])
    state = np.concatenate([value, derivative])
    return (expm(direction * eps * generator) @ state)[:n]


def main() -> None:
    started = time.perf_counter()
    rate_c = 1.3
    rate_o = 0.8
    q = erlang2_alternating_generator(rate_c, rate_o)
    identity = np.eye(4, dtype=complex)
    p_closed = np.diag([1.0, 1.0, 0.0, 0.0]).astype(complex)
    p_open = identity - p_closed

    d_left, d_right = 0.7, 1.2
    p_left = d_left / (d_left + d_right)
    p_right = d_right / (d_left + d_right)
    epsilons = [0.04, 0.02, 0.01, 0.005, 0.0025]
    laplace_points = [0.4 + 0.0j, 0.9 + 0.3j, 1.7 + 0.8j]

    # Fixed, non-symmetric complex traces and an open-state Fick current.
    v_left_closed = np.array([0.7 + 0.1j, -0.2 + 0.3j, 0, 0], dtype=complex)
    v_right_closed = np.array([0.4 - 0.2j, 0.9 + 0.1j, 0, 0], dtype=complex)
    v_open = np.array([0, 0, 0.6 + 0.2j, -0.3 + 0.4j], dtype=complex)
    current = np.array([0, 0, 0.37 + 0.11j, -0.22 + 0.19j], dtype=complex)
    v_minus = v_left_closed + v_open
    v_plus = v_right_closed + v_open
    w_minus = p_open @ current / d_left
    w_plus = p_open @ current / d_right

    rows = []
    for s in laplace_points:
        m = s * identity - q
        predicted_closed_left = -0.5 * (p_closed @ (m @ v_minus)) / d_left
        predicted_closed_right = -0.5 * (p_closed @ (m @ v_plus)) / d_right
        predicted_open = -0.5 * p_open @ (
            p_left * (m @ v_minus) / d_left + p_right * (m @ v_plus) / d_right
        )
        for eps in epsilons:
            left_offset = propagate_to_offset(m, d_left, eps, v_minus, w_minus, -1.0)
            right_offset = propagate_to_offset(m, d_right, eps, v_plus, w_plus, +1.0)

            residual_closed_left = p_closed @ (v_minus - left_offset)
            residual_closed_right = p_closed @ (v_plus - right_offset)
            residual_open_continuity = p_open @ (v_minus - v_plus)
            residual_open_flux = p_open @ (
                p_left * (v_minus - left_offset) + p_right * (v_plus - right_offset)
            )

            rows.append({
                "s_real": float(np.real(s)),
                "s_imag": float(np.imag(s)),
                "epsilon": eps,
                "closed_left_residual_norm": float(np.linalg.norm(residual_closed_left)),
                "closed_right_residual_norm": float(np.linalg.norm(residual_closed_right)),
                "open_continuity_residual_norm": float(np.linalg.norm(residual_open_continuity)),
                "open_flux_residual_norm": float(np.linalg.norm(residual_open_flux)),
                "closed_left_scaled_coefficient_error": float(np.linalg.norm(residual_closed_left / eps**2 - predicted_closed_left)),
                "closed_right_scaled_coefficient_error": float(np.linalg.norm(residual_closed_right / eps**2 - predicted_closed_right)),
                "open_scaled_coefficient_error": float(np.linalg.norm(residual_open_flux / eps**2 - predicted_open)),
            })

    manifest = {
        "gate_approximation": "alternating Erlang-2 phase-type gate C1->C2->O1->O2->C1",
        "column_generator_Q": q.tolist(),
        "gate_state_order": ["C1", "C2", "O1", "O2"],
        "closed_projection": np.diag([1.0, 1.0, 0.0, 0.0]).tolist(),
        "phase_rates": {"C_stage_rate": rate_c, "O_stage_rate": rate_o},
        "diffusivities": [d_left, d_right],
        "restart_probabilities": [p_left, p_right],
        "laplace_points": [[float(s.real), float(s.imag)] for s in laplace_points],
        "epsilons": epsilons,
        "interface_trace_vectors": {
            "v_minus": [[float(z.real), float(z.imag)] for z in v_minus],
            "v_plus": [[float(z.real), float(z.imag)] for z in v_plus],
            "open_fick_current": [[float(z.real), float(z.imag)] for z in current],
        },
    }
    source_path = Path(__file__).resolve()
    source_sha = hashlib.sha256(source_path.read_bytes()).hexdigest()
    input_sha = hashlib.sha256(json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    cpuinfo = Path("/proc/cpuinfo")
    cpu = next((line.split(":", 1)[1].strip() for line in cpuinfo.read_text().splitlines()
                if line.lower().startswith("model name")), "unknown") if cpuinfo.exists() else "unknown"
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
        "results": rows,
        "runtime_seconds": time.perf_counter() - started,
    }
    output = source_path.parent / "semimarkov_boundary_expansion_validation.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    summaries = []
    for eps in epsilons:
        selected = [r for r in rows if r["epsilon"] == eps]
        summaries.append({
            "epsilon": eps,
            "max_closed_residual": max(max(r["closed_left_residual_norm"], r["closed_right_residual_norm"]) for r in selected),
            "max_open_flux_residual": max(r["open_flux_residual_norm"] for r in selected),
            "max_open_coefficient_error": max(r["open_scaled_coefficient_error"] for r in selected),
        })
    print(json.dumps({
        "source_sha256": source_sha,
        "input_sha256": input_sha,
        "summaries": summaries,
        "runtime_seconds": result["runtime_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
