#!/usr/bin/env python3
"""Validate the alternating semi-Markov gate age-transition kernel."""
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
from scipy.signal import fftconvolve
from scipy.special import gamma as gamma_function


def weibull_survival(age: np.ndarray | float, scale: float, shape: float):
    age = np.asarray(age)
    return np.exp(-np.power(np.maximum(age, 0.0) / scale, shape))


def weibull_density(age: np.ndarray | float, scale: float, shape: float):
    age = np.asarray(age)
    surv = weibull_survival(age, scale, shape)
    if shape > 1.0:
        prefactor = np.where(age > 0.0, (shape / scale) * np.power(np.maximum(age, 0.0) / scale, shape - 1.0), 0.0)
    else:
        prefactor = (shape / scale) * np.power(np.maximum(age, 1.0e-300) / scale, shape - 1.0)
    return prefactor * surv


def trapezoid_convolution(f: np.ndarray, g: np.ndarray, dt: float) -> np.ndarray:
    """Discrete convolution approximating integral_0^t f(u)g(t-u)du."""
    n = min(len(f), len(g))
    raw = fftconvolve(f, g)[:n] * dt
    raw -= 0.5 * dt * (f[0] * g[:n] + g[0] * f[:n])
    return np.maximum(raw, 0.0)


def age_kernel_marginal(
    final_time: float,
    initial_state: int,
    initial_age: float,
    scales: tuple[float, float],
    shapes: tuple[float, float],
    dt: float,
    max_switches: int = 40,
) -> dict:
    """Compute final state masses from the exact renewal path expansion.

    For n>=1, r_n(tau) is the density of the nth gate switch at tau.
    Conditional on that switch, the final state survives for age a=T-tau.
    """
    steps = int(round(final_time / dt))
    if not np.isclose(steps * dt, final_time):
        raise ValueError("final_time must be an integer multiple of dt")
    times = np.arange(steps + 1) * dt
    ages = times.copy()
    g0 = int(initial_state)

    surv0 = float(weibull_survival(initial_age, scales[g0], shapes[g0]))
    first_switch_density = weibull_density(initial_age + times, scales[g0], shapes[g0]) / surv0
    r_n = np.asarray(first_switch_density, dtype=float)

    masses = np.zeros(2, dtype=float)
    no_switch = float(weibull_survival(initial_age + final_time, scales[g0], shapes[g0]) / surv0)
    masses[g0] += no_switch

    switch_event_masses = []
    for n in range(1, max_switches + 1):
        state_after_n = (g0 + n) % 2
        survival_final = weibull_survival(ages, scales[state_after_n], shapes[state_after_n])
        final_age_density = r_n[::-1] * survival_final
        contribution = float(np.trapezoid(final_age_density, ages))
        masses[state_after_n] += contribution
        switch_event_masses.append(contribution)

        sojourn_density = weibull_density(times, scales[state_after_n], shapes[state_after_n])
        r_n = trapeziod_convolution(r_n, sojourn_density, dt)

    return {
        "state_masses": masses.tolist(),
        "total_mass": float(np.sum(masses)),
        "mass_defect": float(1.0 - np.sum(masses)),
        "no_switch_mass": no_switch,
        "switch_event_masses": switch_event_masses,
        "grid_steps": steps,
        "dt": dt,
        "max_switches": max_switches,
    }


def monte_carlo_state_marginal(
    final_time: float,
    initial_state: int,
    initial_age: float,
    scales: tuple[float, float],
    shapes: tuple[float, float],
    trajectories: int,
    seed: int,
) -> dict:
    """Independent path simulation of the alternating Weibull renewal gate."""
    rng = np.random.default_rng(seed)
    scales_array = np.asarray(scales, dtype=float)
    shapes_array = np.asarray(shapes, dtype=float)
    states = np.full(trajectories, initial_state, dtype=np.int8)
    ages = np.full(trajectories, initial_age, dtype=float)
    time_now = np.zeros(trajectories, dtype=float)
    active = np.ones(trajectories, dtype=bool)

    while np.any(active):
        idx = np.flatnonzero(active)
        g = states[idx]
        u = rng.random(len(idx))
        sampled_total_age = scales_array[g] * np.power(
            np.power(ages[idx] / scales_array[g], shapes_array[g]) - np.log(u),
            1.0 / shapes_array[g],
        )
        residual = sampled_total_age - ages[idx]
        remaining = final_time - time_now[idx]
        switches = residual <= remaining
        time_now[idx] = np.minimum(final_time, time_now[idx] + residual)
        ages[idx] += residual
        switched_idx = idx[switches]
        states[switched_idx] = 1 - states[switched_idx]
        ages[switched_idx] = 0.0
        active[idx[~switches]] = False

    counts = np.bincount(states, minlength=2)
    probs = counts / trajectories
    se = np.sqrt(probs * (1.0 - probs) / trajectories)
    return {
        "trajectories": trajectories,
        "seed": seed,
        "state_probabilities": probs.tolist(),
        "standard_errors": se.tolist(),
    }


def exponential_limit_test(final_time: float, initial_state: int, rates: tuple[float, float], dt: float) -> dict:
    scales = (1.0 / rates[0], 1.0 / rates[1])
    shapes = (1.0, 1.0)
    renewal = age_kernel_marginal(final_time, initial_state, 0.0, scales, shapes, dt, max_switches=50)
    q = np.array([[-rates[0], rates[1]], [rates[0], -rates[1]]], dtype=float)
    exact = expm(q * final_time)[:, initial_state]
    error = np.asarray(renewal["state_masses"]) - exact
    return {
        "rates_C_to_O": rates[0],
        "rates_O_to_C": rates[1],
        "initial_state": initial_state,
        "renewal_state_probabilities": renewal["state_masses"],
        "ctmc_expm_probabilities": exact.tolist(),
        "absolute_errors": np.abs(error).tolist(),
        "max_absolute_error": float(np.max(np.abs(error))),
        "renewal_mass_defect": renewal["mass_defect"],
        "dt": dt,
    }


def stationary_age_check(scales: tuple[float, float], shapes: tuple[float, float]) -> dict:
    means = [scales[g] * float(gamma_function(1.0 + 1.0 / shapes[g])) for g in range(2)]
    total = sum(means)
    state_probs = [means[g] / total for g in range(2)]
    age_density_mass = [means[g] / total for g in range(2)]
    boundary_inflow = [1.0 / total, 1.0 / total]
    return {
        "sojourn_means": means,
        "cycle_mean": total,
        "stationary_state_probabilities": state_probs,
        "stationary_age_density_masses": age_density_mass,
        "age_zero_inflow_each_state": boundary_inflow,
        "normalization": float(sum(age_density_mass)),
    }


def first_hit_laplace(y: float, length: float, diffusivity: float, z: complex) -> complex:
    """Reflecting outer endpoint, absorbing interface at x=0; y in (0,L)."""
    from cmath import sqrt, cosh
    k = sqrt(z / diffusivity)
    return cosh(k * (length - y)) / cosh(k * length)


def main() -> None:
    started = time.perf_counter()
    final_time = 3.0
    initial_state = 0
    initial_age = 0.25
    scales = (0.8, 1.1)
    shapes = (1.6, 2.1)

    nonmarkov_coarse = age_kernel_marginal(final_time, initial_state, initial_age, scales, shapes, 0.0005, 40)
    nonmarkov_fine = age_kernel_marginal(final_time, initial_state, initial_age, scales, shapes, 0.00025, 40)
    mc = monte_carlo_state_marginal(final_time, initial_state, initial_age, scales, shapes, 250000, 20261208)

    exp_test_coarse = exponential_limit_test(2.5, 0, (1.3, 0.7), 0.0005)
    exp_test_fine = exponential_limit_test(2.5, 0, (1.3, 0.7), 0.00025)

    stationary = stationary_age_check(scales, shapes)
    first_hit = {
        "left_layer": {
            "length": 0.4,
            "diffusivity": 0.7,
            "start_distance_from_interface": 0.15,
            "laplace_s": 0.9,
            "transform": first_hit_laplace(0.15, 0.4, 0.7, 0.9).real,
        },
        "right_layer": {
            "length": 0.6,
            "diffusivity": 1.2,
            "start_distance_from_interface": 0.2,
            "laplace_s": 0.9,
            "transform": first_hit_laplace(0.2, 0.6, 1.2, 0.9).real,
        },
    }

    manifest = {
        "model": "single internal interface, alternating semi-Markov Weibull gate",
        "initial_state": initial_state,
        "initial_age": initial_age,
        "weibull_scales": list(scales),
        "weibull_shapes": list(shapes),
        "final_time": final_time,
        "nonmarkov_grid_steps": [0.0005, 0.00025],
        "exponential_rates_C_to_O_O_to_C": [1.3, 0.7],
        "exponential_limit_time": 2.5,
        "monte_carlo_trajectories": 250000,
        "monte_carlo_seed": 20261208,
        "first_hit_parameters": first_hit,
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
        "nonmarkov_weibull_path_expansion": {
            "coarse": nonmarkov_coarse,
            "fine": nonmarkov_fine,
            "monte_carlo": mc,
            "fine_vs_mc_absolute_errors": np.abs(np.asarray(nonmarkov_fine["state_masses"]) - np.asarray(mc["state_probabilities"])).tolist(),
        },
        "exponential_markov_limit": {
            "coarse": exp_test_coarse,
            "fine": exp_test_fine,
        },
        "stationary_age_distribution": stationary,
        "diffusion_first_hit_laplace_checks": first_hit,
        "runtime_seconds": time.perf_counter() - started,
    }
    output = Path(__file__).resolve().parent.parent / "data" / "single_gate_age_kernel_validation.json"
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "source_sha256": source_sha,
        "input_sha256": input_sha,
        "nonmarkov_fine": nonmarkov_fine,
        "monte_carlo": mc,
        "exponential_fine": exp_test_fine,
        "stationary": stationary,
        "runtime_seconds": result["runtime_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
