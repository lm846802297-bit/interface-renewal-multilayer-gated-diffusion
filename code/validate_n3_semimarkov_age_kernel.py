#!/usr/bin/env python3
"""Validate the tensor-product age kernel for three independent semi-Markov gates."""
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

from validate_single_gate_age_kernel import age_kernel_marginal


def monte_carlo_joint(
    final_time: float,
    initial_states: tuple[int, ...],
    initial_ages: tuple[float, ...],
    scales: tuple[tuple[float, float], ...],
    shapes: tuple[tuple[float, float], ...],
    trajectories: int,
    seed: int,
) -> dict:
    rng = np.random.default_rng(seed)
    final_states = []
    for r in range(len(initial_states)):
        scale = np.asarray(scales[r], dtype=float)
        shape = np.asarray(shapes[r], dtype=float)
        states = np.full(trajectories, initial_states[r], dtype=np.int8)
        ages = np.full(trajectories, initial_ages[r], dtype=float)
        time_now = np.zeros(trajectories, dtype=float)
        active = np.ones(trajectories, dtype=bool)
        while np.any(active):
            idx = np.flatnonzero(active)
            g = states[idx]
            u = rng.random(len(idx))
            total_age = scale[g] * np.power(
                np.power(ages[idx] / scale[g], shape[g]) - np.log(u),
                1.0 / shape[g],
            )
            residual = total_age - ages[idx]
            remaining = final_time - time_now[idx]
            switches = residual <= remaining
            time_now[idx] = np.minimum(final_time, time_now[idx] + residual)
            ages[idx] += residual
            switched_idx = idx[switches]
            states[switched_idx] = 1 - states[switched_idx]
            ages[switched_idx] = 0.0
            active[idx[~switches]] = False
        final_states.append(states)

    indices = np.zeros(trajectories, dtype=np.int64)
    for state in final_states:
        indices = 2 * indices + state
    counts = np.bincount(indices, minlength=2 ** len(initial_states))
    probabilities = counts / trajectories
    standard_errors = np.sqrt(probabilities * (1.0 - probabilities) / trajectories)
    return {
        "trajectories": trajectories,
        "seed": seed,
        "state_order": [format(i, f"0{len(initial_states)}b") for i in range(2 ** len(initial_states))],
        "joint_probabilities": probabilities.tolist(),
        "standard_errors": standard_errors.tolist(),
    }


def exponential_n_gate_test(
    final_time: float,
    rates: tuple[tuple[float, float], ...],
    initial_states: tuple[int, ...],
    dt: float,
) -> dict:
    shapes = (1.0, 1.0)
    marginals = []
    generators = []
    for r in range(len(rates)):
        scales = (1.0 / rates[r][0], 1.0 / rates[r][1])
        marginal = age_kernel_marginal(final_time, initial_states[r], 0.0, scales, shapes, dt, 50)
        marginals.append(marginal["state_masses"])
        q = np.array([[-rates[r][0], rates[r][1]], [rates[r][0], -rates[r][1]]], dtype=float)
        generators.append(q)

    renewal_joint = np.array([1.0])
    q_joint = np.array([[0.0]])
    for q, p in zip(generators, marginals):
        renewal_joint = np.kron(renewal_joint, p)
        q_joint = np.kron(q_joint, np.eye(2)) + np.kron(np.eye(q_joint.shape[0]), q)

    initial_index = 0
    for state in initial_states:
        initial_index = 2 * initial_index + state
    exact_joint = expm(q_joint * final_time)[:, initial_index]
    errors = np.abs(renewal_joint - exact_joint)
    return {
        "rates_C_to_O_O_to_C": [list(x) for x in rates],
        "initial_states": list(initial_states),
        "state_order": [format(i, f"0{len(initial_states)}b") for i in range(2 ** len(initial_states))],
        "renewal_joint_probabilities": renewal_joint.tolist(),
        "ctmc_expm_joint_probabilities": exact_joint.tolist(),
        "absolute_errors": errors.tolist(),
        "max_absolute_error": float(np.max(errors)),
        "dt": dt,
        "Q_joint": q_joint.tolist(),
    }


def main() -> None:
    started = time.perf_counter()
    final_time = 2.5
    initial_states = (0, 1, 0)
    initial_ages = (0.25, 0.4, 0.15)
    scales = ((0.8, 1.1), (0.9, 0.7), (0.6, 0.95))
    shapes = ((1.6, 2.1), (1.4, 1.8), (1.8, 1.5))
    dt_coarse = 0.0005
    dt_fine = 0.000125

    marginal_coarse = [
        age_kernel_marginal(final_time, initial_states[r], initial_ages[r], scales[r], shapes[r], dt_coarse, 40)
        for r in range(3)
    ]
    marginal_fine = [
        age_kernel_marginal(final_time, initial_states[r], initial_ages[r], scales[r], shapes[r], dt_fine, 40)
        for r in range(3)
    ]
    joint_coarse = np.array([1.0])
    joint_fine = np.array([1.0])
    for r in range(3):
        joint_coarse = np.kron(joint_coarse, marginal_coarse[r]["state_masses"])
        joint_fine = np.kron(joint_fine, marginal_fine[r]["state_masses"])

    mc = monte_carlo_joint(final_time, initial_states, initial_ages, scales, shapes, 500000, 20261208)
    mc_errors = np.abs(joint_fine - np.asarray(mc["joint_probabilities"]))
    z_scores = mc_errors / np.asarray(mc["standard_errors"])

    exp_test = exponential_n_gate_test(
        2.0,
        ((1.3, 0.7), (0.8, 1.1), (0.9, 0.6)),
        (0, 1, 0),
        0.00025,
    )

    manifest = {
        "model": "three independent alternating semi-Markov Weibull gates",
        "final_time": final_time,
        "initial_states": list(initial_states),
        "initial_ages": list(initial_ages),
        "weibull_scales": [list(x) for x in scales],
        "weibull_shapes": [list(x) for x in shapes],
        "grid_steps": [dt_coarse, dt_fine],
        "monte_carlo_trajectories": 500000,
        "monte_carlo_seed": 20261208,
        "exponential_rates": [[1.3, 0.7], [0.8, 1.1], [0.9, 0.6]],
        "exponential_test_time": 2.0,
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
        "nonmarkov_joint_kernel": {
            "state_order": [format(i, "03b") for i in range(8)],
            "marginal_coarse": marginal_coarse,
            "marginal_fine": marginal_fine,
            "joint_probabilities_coarse": joint_coarse.tolist(),
            "joint_probabilities_fine": joint_fine.tolist(),
            "joint_total_mass_fine": float(np.sum(joint_fine)),
            "monte_carlo": mc,
            "fine_vs_mc_absolute_errors": mc_errors.tolist(),
            "fine_vs_mc_z_scores": z_scores.tolist(),
        },
        "exponential_n_gate_markov_limit": exp_test,
        "runtime_seconds": time.perf_counter() - started,
    }
    output = Path(__file__).resolve().parent.parent / "data" / "n3_semimarkov_age_kernel_validation.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "source_sha256": source_sha,
        "input_sha256": input_sha,
        "joint_fine": joint_fine.tolist(),
        "monte_carlo": mc,
        "z_scores": z_scores.tolist(),
        "exponential_max_error": exp_test["max_absolute_error"],
        "runtime_seconds": result["runtime_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
