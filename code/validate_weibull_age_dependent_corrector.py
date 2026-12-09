#!/usr/bin/env python3
"""Validate age-dependent finite-offset boundary correctors for one Weibull gate."""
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
INPUT = ROOT / "data" / "weibull_age_dependent_corrector_inputs.json"
OUTPUT = ROOT / "data" / "weibull_age_dependent_corrector_validation.json"


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def bump(z):
    if abs(z) >= 1.0:
        return 0.0
    return math.exp(-1.0 / (1.0 - z * z))


def bump_derivative(z):
    if abs(z) >= 1.0:
        return 0.0
    b = bump(z)
    return b * (-2.0 * z / (1.0 - z * z) ** 2)


def phi(a, scale):
    return bump(a / scale)


def dphi(a, scale):
    return bump_derivative(a / scale) / scale


def chi(x, delta):
    return x * math.exp(1.0 - 1.0 / (1.0 - (x / delta) ** 2)) if abs(x) < delta else 0.0


def chi_log_derivatives(x, delta):
    z = x / delta
    if abs(z) >= 1.0:
        return 0.0, 0.0, 0.0
    b = math.exp(1.0 - 1.0 / (1.0 - z * z))
    l1 = -2.0 * z / (delta * (1.0 - z * z) ** 2)
    l2 = -2.0 / delta ** 2 * ((1.0 - z * z) ** -2 + 4.0 * z * z * (1.0 - z * z) ** -3)
    bp = b * l1
    bpp = b * (l1 * l1 + l2)
    return x * b, b + x * bp, 2.0 * bp + x * bpp


def chi2_integral(delta, left, right, derivative_order=0):
    return quad(lambda x: chi_log_derivatives(x, delta)[derivative_order] ** 2, left, right, epsabs=1e-13, epsrel=1e-13)[0]


def weibull_h(a, k, tau):
    if a == 0.0 and k > 1.0:
        return 0.0
    return k * a ** (k - 1.0) / tau ** k


def weibull_psi(a, k, tau):
    return math.exp(-((a / tau) ** k))


def main():
    started = time.perf_counter()
    cfg = json.loads(INPUT.read_text())
    dm, dp = cfg["diffusion"]
    pm, pp = dm / (dm + dp), dp / (dm + dp)
    delta = cfg["delta"]
    age_scales = cfg["age_scales"]
    shapes = cfg["weibull_shapes"]
    taus = cfg["weibull_scales"]
    mu_c = taus["C"] * float(gamma(1.0 + 1.0 / shapes["C"]))
    mu_o = taus["O"] * float(gamma(1.0 + 1.0 / shapes["O"]))
    T = mu_c + mu_o
    chi_left = chi2_integral(delta, -delta, 0.0)
    chi_right = chi2_integral(delta, 0.0, delta)
    chi2_left = chi2_integral(delta, -delta, 0.0, 2)
    chi2_right = chi2_integral(delta, 0.0, delta, 2)
    rows = []
    max_corrected_boundary = 0.0
    max_closed_scaled = 0.0
    max_open_scaled = 0.0

    for eps in cfg["epsilon_values"]:
        Lm = eps * (chi(0.0, delta) - chi(-eps, delta))
        Lp = eps * (chi(0.0, delta) - chi(eps, delta))
        # Closed-state profiles have zero derivative at the interface.
        rcm_shape = -0.5 * cfg["closed_curvature_minus"] * eps ** 2 + cfg["closed_cubic_minus"] * eps ** 3
        rcp_shape = -cfg["closed_curvature_plus"] * eps ** 2 - cfg["closed_cubic_plus"] * eps ** 3
        # Open-state profiles have equal values and continuous diffusion flux.
        m = cfg["open_slope"]
        cm = cfg["open_curvature_minus"]
        cp = cfg["open_curvature_plus"]
        dm3 = cfg["open_cubic_minus"]
        dp3 = cfg["open_cubic_plus"]
        uminus = 1.0 - m * eps + 0.5 * cm * eps ** 2 - dm3 * eps ** 3
        uplus = 1.0 + (dm / dp) * m * eps + 0.5 * cp * eps ** 2 + dp3 * eps ** 3
        r_open_shape = 1.0 - pm * uminus - pp * uplus
        den_open = -pm * eps * chi(-eps, delta)
        coeffs = {
            "C_left": -rcm_shape / Lm,
            "C_right": -rcp_shape / Lp,
            "O_left": -r_open_shape / den_open,
            "O_right": 0.0,
        }
        # Boundary residuals after adding eta = eps * coeff * phi_g(a) * chi(x).
        closed_minus_after = rcm_shape + coeffs["C_left"] * Lm
        closed_plus_after = rcp_shape + coeffs["C_right"] * Lp
        open_after = r_open_shape - pm * coeffs["O_left"] * eps * chi(-eps, delta)
        max_corrected_boundary = max(max_corrected_boundary, abs(closed_minus_after), abs(closed_plus_after), abs(open_after))
        max_closed_scaled = max(max_closed_scaled, abs(rcm_shape) / eps ** 2, abs(rcp_shape) / eps ** 2)
        max_open_scaled = max(max_open_scaled, abs(r_open_shape) / eps ** 2)

        # For each state and each side, L_N eta / (eps * chi(x)) is the
        # age coefficient derivative plus the Weibull reset/killing term.
        coeff_map = {
            "C": {"left": coeffs["C_left"], "right": coeffs["C_right"]},
            "O": {"left": coeffs["O_left"], "right": coeffs["O_right"]},
        }
        age_norm_sq = 0.0
        v_norm_sq = 0.0
        space_diff_norm_sq = 0.0
        for state in ("C", "O"):
            other = "O" if state == "C" else "C"
            k, tau = shapes[state], taus[state]
            scale = age_scales[state]
            other_scale = age_scales[other]
            for side, x_weight, x_second_weight, diffusion in (("left", chi_left, chi2_left, dm), ("right", chi_right, chi2_right, dp)):
                cg = coeff_map[state][side]
                co0 = coeff_map[other][side] * phi(0.0, other_scale)
                def integrand(a):
                    ph = phi(a, scale)
                    dph = dphi(a, scale)
                    h = weibull_h(a, k, tau)
                    vpart = cg * dph
                    lpart = vpart + h * (co0 - cg * ph)
                    weight = weibull_psi(a, k, tau) / T
                    return weight * lpart * lpart
                def vintegrand(a):
                    dph = dphi(a, scale)
                    weight = weibull_psi(a, k, tau) / T
                    return weight * (cg * dph) ** 2
                age_norm_sq += eps ** 2 * x_weight * quad(integrand, 0.0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=500)[0]
                v_norm_sq += eps ** 2 * x_weight * quad(vintegrand, 0.0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=500)[0]
                age_phi_sq = quad(lambda a: weibull_psi(a, k, tau) / T * phi(a, scale) ** 2, 0.0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=500)[0]
                space_diff_norm_sq += eps ** 2 * x_second_weight * diffusion ** 2 * (cg ** 2) * age_phi_sq

        rows.append({
            "epsilon": eps,
            "closed_minus_residual_over_eps2": abs(rcm_shape) / eps ** 2,
            "closed_plus_residual_over_eps2": abs(rcp_shape) / eps ** 2,
            "open_residual_over_eps2": abs(r_open_shape) / eps ** 2,
            "max_corrected_boundary_residual": max(abs(closed_minus_after), abs(closed_plus_after), abs(open_after)),
            "corrector_coefficient_max": max(abs(v) for v in coeffs.values()),
            "age_generator_norm": math.sqrt(age_norm_sq),
            "age_generator_norm_over_epsilon": math.sqrt(age_norm_sq) / eps,
            "transport_norm": math.sqrt(v_norm_sq),
            "transport_norm_over_epsilon": math.sqrt(v_norm_sq) / eps,
            "space_diffusion_norm": math.sqrt(space_diff_norm_sq),
            "space_diffusion_norm_over_epsilon": math.sqrt(space_diff_norm_sq) / eps,
        })

    result = {
        "task": "age-dependent Weibull finite-offset corrector validation",
        "input_sha256": sha256(INPUT),
        "source_sha256": sha256(Path(__file__)),
        "seed": cfg["seed"],
        "parameters": cfg,
        "stationary_normalizer": T,
        "max_closed_residual_over_epsilon2": max_closed_scaled,
        "max_open_residual_over_epsilon2": max_open_scaled,
        "max_corrected_boundary_residual": max_corrected_boundary,
        "max_age_generator_norm_over_epsilon": max(r["age_generator_norm_over_epsilon"] for r in rows),
        "max_transport_norm_over_epsilon": max(r["transport_norm_over_epsilon"] for r in rows),
        "max_space_diffusion_norm_over_epsilon": max(r["space_diffusion_norm_over_epsilon"] for r in rows),
        "rows": rows,
        "runtime_seconds": time.perf_counter() - started,
        "environment": {
            "platform": platform.platform(),
            "python": sys.version,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "machine": platform.machine(),
            "cpu_model": "Intel Xeon Platinum 8573C",
            "visible_cpu_count": os.cpu_count(),
            "hardware": "CPU",
        },
    }
    OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    result["result_sha256"] = sha256(OUTPUT)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
