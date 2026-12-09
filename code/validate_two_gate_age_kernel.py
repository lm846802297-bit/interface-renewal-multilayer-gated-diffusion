#!/usr/bin/env python3
"""Validate the product age kernel for two independent semi-Markov gates."""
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

from validate_single_gate_age_kernel import age_kernel_marginal, first_hit_laplace


def monte_carlo_two_gate_joint(
    final_time: float,
    initial_states: tuple[int, int],
    initial_ages: tuple[float, float],
    scales: tuple[tuple[float, float], tuple[float, float]],
    shapes: tuple[tuple[float, float], tuple[float, float]],
    trajectories: int,
    seed: int,
) -> dict:
    rng = np.random.default_rng(seed)
    final_states = []
    for r in range(2):
        state0 = initial_states[r]
        age0 = initial_ages[r]
        scale = np.asarray(scales[r], dtype=float)
        shape = np.asarray(shapes[r], dtype=float)
        states = np.full(trajectories, state0, dtype=np.int8)
        ages = np.full(trajectories, age0, dtype=float)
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

    joint_index = 2 * final_states[0] + final_states[1]
    counts = np.bincount(joint_index, minlength=4)
    probabilities = counts / trajectories
    standard_errors = np.sqrt(probabilities * (1.0 - probabilities) / trajectories)
    return {
        "trajectories": trajectories,
        "seed": seed,
        "state_order": ["CC", "CO", "OC", "OO"],
        "joint_probabilities": probabilities.tolist(),
        "standard_errors": standard_errors.tolist(),
    }


def matrix_function_from_eigenvalues(matrix: np.ndarray, scalar_function) -> np.ndarray:
    values, vectors = np.linalg.eig(matrix)
    return vectors @ np.diag([scalar_function(v) for v in values]) @ np.linalg.inv(vectors)


def exponential_two_gate_test(
    final_time: float,
    rates1: tuple[float, float],
    rates2: tuple[float, float],
    initial_states: tuple[int, int],
    dt: float,
) -> dict:
    scales1 = (1.0 / rates1[0], 1.0 / rates1[1])
    scales2 = (1.0 / rates2[0], 1.0 / rates2[1])
    shapes = (1.0, 1.0)
    p1 = age_kernel_marginal(final_time, initial_states[0], 0.0, scales1, shapes, dt, 50)["state_masses"]
    p2 = age_kernel_marginal(final_time, initial_states[1], 0.0, scales2, shapes, dt, 50)["state_masses"]
    renewal_joint = np.kron(p1, p2)

    q1 = np.array([[-rates1[0], rates1[1]], [rates1[0], -rates1[1]]], dtype=float)
    q2 = np.array([[-rates2[0], rates2[1]], [rates2[0], -rates2[1]]], dtype=float)
    q_joint = np.kron(q1, np.eye(2)) + np.kron(np.eye(2), q2)
    initial_index = 2 * initial_states[0] + initial_states[1]
    exact_joint = expm(q_joint * final_time)[:, initial_index]
    errors = np.abs(renewal_joint - exact_joint)
    return {
        "rates_gate1_C_to_O_O_to_C": list(rates1),
        "rates_gate2_C_to_O_O_to_C": list(rates2),
        "initial_states": list(initial_states),
        "state_order": ["CC", "CO", "OC", "OO"],
        "renewal_joint_probabilities": renewal_joint.tolist(),
        "ctmc_expm_joint_probabilities": exact_joint.tolist(),
        "absolute_errors": errors.tolist(),
        "max_absolute_error": float(np.max(errors)),
        "dt": dt,
        "Q_joint": q_joint.tolist(),
    }


def shared_first_hit_kernel_test() -> dict:
    rates1 = (1.3, 0.7)
    rates2 = (0.8, 1.1)
    q1 = np.array([[-rates1[0], rates1[1]], [rates1[0], -rates1[1]]], dtype=float)
    q2 = np.array([[-rates2[0], rates2[1]], [rates2[0], -rates2[1]]], dtype=float)
    q_joint = np.kron(q1, np.eye(2)) + np.kron(np.eye(2), q2)
    s = 0.9
    length = 0.4
    diffusivity = 0.7
    distance = 0.15

    def fhat(z: float) -> float:
        return float(first_hit_laplace(distance, length, diffusivity, z).real)

    k1 = matrix_function_from_eigenvalues(q1, lambda lam: fhat(s - float(np.real(lam))))
    k2 = matrix_function_from_eigenvalues(q2, lambda lam: fhat(s - float(np.real(lam))))
    kjoint = matrix_function_from_eigenvalues(q_joint, lambda lam: fhat(s - float(np.real(lam))))
    product_of_separate_laplace_kernels = np.kron(k1, k2)
    difference = kjoint - product_of_separate_laplace_kernels
    return {
        "laplace_s": s,
        "brownian_layer_length": length,
        "diffusivity": diffusivity,
        "start_distance_from_interface": distance,
        "joint_kernel": kjoint.tolist(),
        "kronecker_product_of_separate_laplace_kernels": product_of_separate_laplace_kernels.tolist(),
        "frobenius_difference": float(np.linalg.norm(difference, ord="fro")),
        "interpretation": "The two gates evolve independently at each common time t, but the Brownian first-hit time is shared. Therefore the joint first-hit kernel is one common-time integral of P1_t tensor P2_t, not the Kronecker product of two separately Laplace-transformed kernels.",
    }


def main() -> None:
    started = time.perf_counter()
    final_time = 3.0
    initial_states = (0, 1)
    initial_ages = (0.25, 0.4)
    scales = ((0.8, 1.1), (0.9, 0.7))
    shapes = ((1.6, 2.1), (1.4, 1.8))
    dt_coarse = 0.0005
    dt_fine = 0.000125

    marginals_coarse = [
        age_kernel_marginal(final_time, initial_states[r], initial_ages[r], scales[r], shapes[r], dt_coarse, 40)
        for r in range(2)
    ]
    marginals_fine = [
        age_kernel_marginal(final_time, initial_states[r], initial_ages[r], scales[r], shapes[r], dt_fine, 40)
        for r in range(2)
    ]
    joint_coarse = np.kron(marginals_coarse[0]["state_masses"], marginals_coarse[1]["state_masses"])
    joint_fine = np.kron(marginals_fine[0]["state_masses"], marginals_fine[1]["state_masses"])
    mc = monte_carlo_two_gate_joint(final_time, initial_states, initial_ages, scales, shapes, 300000, 20261208)
    mc_errors = np.abs(joint_fine - np.asarray(mc["joint_probabilities"]))
    z_scores = mc_errors / np.asarray(mc["standard_errors"])

    exp_coarse = exponential_two_gate_test(2.5, (1.3, 0.7), (0.8, 1.1), (0, 1), 0.0005)
    exp_fine = exponential_two_gate_test(2.5, (1.3, 0.7), (0.8, 1.1), (0, 1), 0.000125)
    shared_kernel = shared_first_hit_kernel_test()

    manifest = {
        "model": "two independent alternating semi-Markov gates; shared Brownian first-arrival time",
        "final_time": final_time,
        "initial_states": list(initial_states),
        "initial_ages": list(initial_ages),
        "weibull_scales": [list(x) for x in scales],
        "weibull_shapes": [list(x) for x in shapes],
        "grid_steps": [dt_coarse, dt_fine],
        "monte_carlo_trajectories": 300000,
        "monte_carlo_seed": 20261208,
        "exponential_rates_gate1": [1.3, 0.7],
        "exponential_rates_gate2": [0.8, 1.1],
        "exponential_test_time": 2.5,
        "shared_first_hit_kernel": {
            "s": 0.9,
            "L": 0.4,
            "D": 0.7,
            "d": 0.15,
        },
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
            "state_order": ["CC", "CO", "OC", "OO"],
            "gate1_marginal_coarse": marginals_coarse[0],
            "gate2_marginal_coarse": marginals_coarse[1],
            "gate1_marginal_fine": marginals_fine[0],
            "gate2_marginal_fine": marginals_fine[1],
            "joint_probabilities_coarse": joint_coarse.tolist(),
            "joint_probabilities_fine": joint_fine.tolist(),
            "joint_total_mass_fine": float(np.sum(joint_fine)),
            "monte_carlo": mc,
            "fine_vs_mc_absolute_errors": mc_errors.tolist(),
            "fine_vs_mc_z_scores": z_scores.tolist(),
        },
        "exponential_joint_markov_limit": {
            "coarse": exp_coarse,
            "fine": exp_fine,
        },
        "shared_brownian_first_hit_kernel": shared_kernel,
        "runtime_seconds": time.perf_counter() - started,
    }
    output = Path(__file__).resolve().parent.parent / "data" / "two_gate_age_kernel_validation.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "source_sha256": source_sha,
        "input_sha256": input_sha,
        "joint_fine": joint_fine.tolist(),
        "monte_carlo": mc,
        "z_scores": z_scores.tolist(),
        "exponential_fine_error": exp_fine["max_absolute_error"],
        "shared_kernel_difference": shared_kernel["frobenius_difference"],
        "runtime_seconds": result["runtime_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
