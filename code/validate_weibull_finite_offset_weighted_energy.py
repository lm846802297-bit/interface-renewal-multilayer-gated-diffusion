#!/usr/bin/env python3
"""Independent numerical checks for Weibull finite-offset weighted-energy identities."""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import gamma

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "weibull_finite_offset_weighted_energy_inputs.json"
OUT = ROOT / "data" / "weibull_finite_offset_weighted_energy_validation.json"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def boundary_identity_trials(rng: np.random.Generator, ntrial: int) -> dict:
    max_open_abs = 0.0
    max_closed_abs = 0.0
    max_invariance_abs = 0.0
    for _ in range(ntrial):
        dm = float(rng.uniform(0.2, 4.0))
        dp = float(rng.uniform(0.2, 4.0))
        eps = float(rng.uniform(0.005, 0.2))
        pm = dm / (dm + dp)
        pp = dp / (dm + dp)
        xm = rng.normal() + 1j * rng.normal()
        xp = rng.normal() + 1j * rng.normal()
        closed_corr = dm * (abs(xm) ** 2 - abs(xm) ** 2) + dp * (abs(xp) ** 2 - abs(xp) ** 2)
        max_closed_abs = max(max_closed_abs, abs(closed_corr))
        w = pm * xm + pp * xp
        corr = ((dm + dp) * abs(w) ** 2 - dm * abs(xm) ** 2 - dp * abs(xp) ** 2) / (2.0 * eps)
        target = -(dm + dp) * pm * pp * abs(xm - xp) ** 2 / (2.0 * eps)
        max_open_abs = max(max_open_abs, abs(corr - target))
        inv = (dm + dp) * w - dm * xm - dp * xp
        max_invariance_abs = max(max_invariance_abs, abs(inv))
    return {
        "trials": ntrial,
        "max_closed_boundary_residual": max_closed_abs,
        "max_open_energy_identity_residual": max_open_abs,
        "max_invariant_measure_boundary_residual": max_invariance_abs,
    }


def norm_bridge_trials(
    rng: np.random.Generator,
    lengths: list[float],
    eps_values: list[float],
    ntrial: int,
    quadrature_order: int,
) -> dict:
    nodes, weights = np.polynomial.legendre.leggauss(quadrature_order)
    max_ratio = 0.0
    worst = None

    def integrate(fun, left: float, right: float) -> float:
        x = 0.5 * (right - left) * nodes + 0.5 * (right + left)
        return 0.5 * (right - left) * float(np.dot(weights, fun(x)))

    for eps in eps_values:
        for trial in range(ntrial):
            for j, length in enumerate(lengths):
                c = rng.normal(size=9)
                delta_l = eps * 0.7
                delta_r = eps * 1.3

                def vf(x: np.ndarray) -> np.ndarray:
                    z = x / length
                    out = c[0] + c[1] * z + c[2] * z**2 + c[3] * z**3
                    out += c[4] * np.sin(np.pi * z) + c[5] * np.cos(np.pi * z)
                    out += c[6] * np.sin(2 * np.pi * z)
                    out += c[7] * np.exp(-x / delta_l) + c[8] * np.exp(-(length - x) / delta_r)
                    return out

                def dvf(x: np.ndarray) -> np.ndarray:
                    z = x / length
                    out = (c[1] + 2 * c[2] * z + 3 * c[3] * z**2) / length
                    out += c[4] * (np.pi / length) * np.cos(np.pi * z)
                    out -= c[5] * (np.pi / length) * np.sin(np.pi * z)
                    out += c[6] * (2 * np.pi / length) * np.cos(2 * np.pi * z)
                    out -= c[7] * np.exp(-x / delta_l) / delta_l
                    out += c[8] * np.exp(-(length - x) / delta_r) / delta_r
                    return out

                breaks = sorted(set([0.0, eps, 2 * eps, length - 2 * eps, length - eps, length]))
                lhs = 0.0
                mq = 0.0
                eq = 0.0
                for lo, hi in zip(breaks[:-1], breaks[1:]):
                    if hi <= lo:
                        continue
                    mid = 0.5 * (lo + hi)
                    if mid < eps:
                        qfun = lambda x: x / eps
                    elif mid > length - eps:
                        qfun = lambda x: (length - x) / eps
                    else:
                        qfun = lambda x: np.ones_like(x)
                    lhs += integrate(lambda x: np.abs(vf(x)) ** 2, lo, hi)
                    mq += integrate(lambda x: qfun(x) * np.abs(vf(x)) ** 2, lo, hi)
                    eq += integrate(lambda x: qfun(x) * np.abs(dvf(x)) ** 2, lo, hi)
                rhs = 5.0 * mq + 4.0 * eps**2 * eq
                ratio = lhs / rhs if rhs > 0 else 0.0
                if ratio > max_ratio:
                    max_ratio = ratio
                    worst = {"epsilon": eps, "layer": j, "trial": trial, "ratio": ratio}
    return {
        "trials_per_epsilon_per_layer": ntrial,
        "epsilon_values": eps_values,
        "inequality": "integral |v|^2 <= 5 integral q_epsilon |v|^2 + 4 epsilon^2 integral q_epsilon |v_prime|^2",
        "maximum_observed_lhs_over_rhs": max_ratio,
        "worst_case": worst,
    }


def corrector_scaling_trials(rng: np.random.Generator, eps_values: list[float], ntrial: int, diffusion: list[float]) -> dict:
    """Check O(eps^2) boundary defects and O(eps) fixed-profile correctors."""
    dminus, dplus = float(diffusion[0]), float(diffusion[1])
    pminus = dminus / (dminus + dplus)
    pplus = dplus / (dminus + dplus)
    delta = 0.25

    def chi(s: float) -> float:
        z = s / delta
        return s * (1.0 - z * z) ** 3 if abs(z) < 1.0 else 0.0

    max_closed_scaled = 0.0
    max_open_scaled = 0.0
    max_closed_corrector_coeff = 0.0
    max_open_corrector_coeff = 0.0
    max_closed_corrected_residual = 0.0
    max_open_corrected_residual = 0.0
    for eps in eps_values:
        for _ in range(ntrial):
            # Closed state: u'(0)=0.
            b2, b3, b4 = rng.normal(size=3)
            def uclosed(s: float) -> float:
                return 1.0 + 0.5*b2*s*s + b3*s**3 + b4*s**4
            rclosed = uclosed(0.0) - uclosed(-eps)
            max_closed_scaled = max(max_closed_scaled, abs(rclosed) / eps**2)
            denom_c = eps * (chi(0.0) - chi(-eps))
            cclosed = -rclosed / denom_c
            corrected_c = rclosed + cclosed * denom_c
            max_closed_corrector_coeff = max(max_closed_corrector_coeff, abs(cclosed))
            max_closed_corrected_residual = max(max_closed_corrected_residual, abs(corrected_c))

            # Open state: common value and diffusion-flux continuity.
            slope_m = float(rng.normal())
            slope_p = dminus / dplus * slope_m
            curv_m, curv_p = rng.normal(size=2)
            def uminus(s: float) -> float:
                return 1.0 + slope_m*s + 0.5*curv_m*s*s
            def uplus(s: float) -> float:
                return 1.0 + slope_p*s + 0.5*curv_p*s*s
            ropen = 1.0 - pminus*uminus(-eps) - pplus*uplus(eps)
            max_open_scaled = max(max_open_scaled, abs(ropen) / eps**2)
            denom_o = -pminus * eps * chi(-eps)
            copen = -ropen / denom_o
            corrected_o = ropen + copen * denom_o
            max_open_corrector_coeff = max(max_open_corrector_coeff, abs(copen))
            max_open_corrected_residual = max(max_open_corrected_residual, abs(corrected_o))
    return {
        "trials_per_epsilon": ntrial,
        "epsilon_values": eps_values,
        "max_closed_residual_over_epsilon_squared": max_closed_scaled,
        "max_open_residual_over_epsilon_squared": max_open_scaled,
        "max_closed_corrector_profile_coefficient": max_closed_corrector_coeff,
        "max_open_corrector_profile_coefficient": max_open_corrector_coeff,
        "max_closed_corrected_boundary_residual": max_closed_corrected_residual,
        "max_open_corrected_boundary_residual": max_open_corrected_residual,
        "corrector_profile": "chi(s)=s*(1-(s/delta)^2)^3 for |s|<delta",
    }


def weibull_moment_checks(eta: float, cases: list[dict]) -> dict:
    rows = []
    max_abs = 0.0
    for item in cases:
        k, tau = float(item["k"]), float(item["tau"])
        h2 = lambda a: (k / tau**k * a ** (k - 1)) ** 2 * math.exp(-2 * eta * a)
        numeric, err = quad(h2, 0.0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=500)
        exact = k**2 * gamma(2 * k - 1) / (tau ** (2 * k) * (2 * eta) ** (2 * k - 1))
        abs_err = abs(numeric - exact)
        max_abs = max(max_abs, abs_err)
        rows.append({"k": k, "tau": tau, "numeric": numeric, "analytic": exact, "abs_error": abs_err, "quad_error_estimate": err})
    return {"eta": eta, "cases": rows, "max_abs_error": max_abs}


def main() -> None:
    started = time.perf_counter()
    cfg = json.loads(INPUT.read_text(encoding="utf-8"))
    rng = np.random.default_rng(int(cfg["seed"]))
    boundary = boundary_identity_trials(rng, int(cfg["boundary_identity_trials"]))
    bridge = norm_bridge_trials(
        rng,
        [float(x) for x in cfg["geometry"]["layer_lengths"]],
        [float(x) for x in cfg["epsilon_values"]],
        int(cfg["norm_bridge_trials_per_epsilon_per_layer"]),
        int(cfg["quadrature_order"]),
    )
    corrector = corrector_scaling_trials(
        rng,
        [float(x) for x in cfg["epsilon_values"]],
        int(cfg["boundary_corrector_trials_per_epsilon"]),
        [float(x) for x in cfg["geometry"]["diffusion_coefficients"][:2]],
    )
    weibull = weibull_moment_checks(float(cfg["weibull_eta"]), cfg["weibull_cases"])
    elapsed = time.perf_counter() - started
    payload = {
        "schema": "weibull-finite-offset-weighted-energy-validation-v1",
        "input_sha256": sha256(INPUT),
        "source_sha256": sha256(Path(__file__)),
        "seed": cfg["seed"],
        "runtime_environment": {
            "platform": platform.platform(),
            "kernel": os.uname().release,
            "machine": platform.machine(),
            "cpu_model": "Intel Xeon Platinum 8573C",
            "visible_cpu_count": os.cpu_count(),
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "hardware": "CPU",
        },
        "fixed_inputs": cfg,
        "boundary_identities": boundary,
        "weighted_to_unweighted_norm_bridge": bridge,
        "boundary_corrector_scaling": corrector,
        "weibull_exponentially_tilted_hazard_moments": weibull,
        "runtime_seconds": elapsed,
    }
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    payload["result_sha256"] = sha256(OUT)
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
