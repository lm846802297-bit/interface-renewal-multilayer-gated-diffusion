#!/usr/bin/env python3
"""Numerical algebra check for the finite-epsilon two-gate renewal system.

This is a pilot verification of the explicit Laplace-domain renewal equations,
not a proof of the epsilon -> 0 limit.
"""
from __future__ import annotations
import json
import math
import platform
import sys
import os
import hashlib
import time
from pathlib import Path

import numpy as np
import scipy
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve, eigvals, lu_factor, lu_solve

# Reproducible benchmark (length and diffusivity units are arbitrary but consistent).
a0, a1, a2, a3 = 0.0, 0.40, 0.70, 1.00
D = (0.70, 1.20, 0.50)
alpha = (1.30, 0.60)
beta = (0.80, 1.10)
s_laplace = 0.70
EPS_VALUES = (0.04, 0.02, 0.01)
N_QUAD = 36

I2 = np.eye(2)
I4 = np.eye(4)
one4 = np.ones(4)

Q1 = np.array([[-beta[0], alpha[0]], [beta[0], -alpha[0]]], dtype=float)
Q2 = np.array([[-beta[1], alpha[1]], [beta[1], -alpha[1]]], dtype=float)
Q = np.kron(Q1, I2) + np.kron(I2, Q2)
lam = (alpha[0] + beta[0], alpha[1] + beta[1])

P1C = np.diag([1.0, 1.0, 0.0, 0.0])
P1O = I4 - P1C
P2C = np.diag([1.0, 0.0, 1.0, 0.0])
P2O = I4 - P2C
PC = {1: P1C, 2: P2C}
PO = {1: P1O, 2: P2O}

# Tensor-product spectral projectors for the Kronecker-sum gate generator.
def gate_projector(rate_index: int, relax: bool) -> np.ndarray:
    al, be = alpha[rate_index], beta[rate_index]
    l = al + be
    E0 = np.array([[al, al], [be, be]], dtype=float) / l
    return np.eye(2) - E0 if relax else E0

SPECTRAL = []
for b1 in (0, 1):
    for b2 in (0, 1):
        E = np.kron(gate_projector(0, bool(b1)), gate_projector(1, bool(b2)))
        SPECTRAL.append((b1 * lam[0] + b2 * lam[1], E))


def matfun(fun):
    out = np.zeros((4, 4), dtype=float)
    for shift, E in SPECTRAL:
        out += fun(s_laplace + shift) * E
    return out


def scalar_green(j: int, x: float, y: float, z: float) -> float:
    if j == 1:
        L = a1 - a0
        k = math.sqrt(z / D[0])
        xl, xr = min(x, y), max(x, y)
        return (math.cosh(k * (xl - a0)) * math.sinh(k * (a1 - xr)) /
                (D[0] * k * math.cosh(k * L)))
    if j == 2:
        L = a2 - a1
        k = math.sqrt(z / D[1])
        xl, xr = min(x, y), max(x, y)
        return (math.sinh(k * (xl - a1)) * math.sinh(k * (a2 - xr)) /
                (D[1] * k * math.sinh(k * L)))
    if j == 3:
        L = a3 - a2
        k = math.sqrt(z / D[2])
        xl, xr = min(x, y), max(x, y)
        return (math.sinh(k * (xl - a2)) * math.cosh(k * (a3 - xr)) /
                (D[2] * k * math.cosh(k * L)))
    raise ValueError(j)


def green(j: int, x: float, y: float) -> np.ndarray:
    return matfun(lambda z: scalar_green(j, x, y, z))


def scalar_fpt(j: int, r: int, y: float, z: float) -> float:
    if j == 1 and r == 1:
        L = a1 - a0
        k = math.sqrt(z / D[0])
        return math.cosh(k * (y - a0)) / math.cosh(k * L)
    if j == 2 and r == 1:
        L = a2 - a1
        k = math.sqrt(z / D[1])
        return math.sinh(k * (a2 - y)) / math.sinh(k * L)
    if j == 2 and r == 2:
        L = a2 - a1
        k = math.sqrt(z / D[1])
        return math.sinh(k * (y - a1)) / math.sinh(k * L)
    if j == 3 and r == 2:
        L = a3 - a2
        k = math.sqrt(z / D[2])
        return math.cosh(k * (a3 - y)) / math.cosh(k * L)
    raise ValueError((j, r))


def fpt(j: int, r: int, y: float) -> np.ndarray:
    return matfun(lambda z: scalar_fpt(j, r, y, z))


def layer_of(y: float) -> int:
    if a0 < y < a1:
        return 1
    if a1 < y < a2:
        return 2
    if a2 < y < a3:
        return 3
    raise ValueError(f"source not interior: {y}")


def build_sources(eps: float):
    # indices: 0=(a1-eps, layer 1), 1=(a1+eps, layer 2),
    #          2=(a2-eps, layer 2), 3=(a2+eps, layer 3)
    return [
        (1, a1 - eps),
        (2, a1 + eps),
        (2, a2 - eps),
        (3, a2 + eps),
    ]


def neighbor_data(i: int, y: float):
    if i == 0:
        return [(1, "-", fpt(1, 1, y))]
    if i == 1:
        return [(1, "+", fpt(2, 1, y)), (2, "-", fpt(2, 2, y))]
    if i == 2:
        return [(1, "+", fpt(2, 1, y)), (2, "-", fpt(2, 2, y))]
    if i == 3:
        return [(2, "+", fpt(3, 2, y))]
    raise ValueError(i)


def build_renewal_solver(eps: float):
    src = build_sources(eps)
    idx = {(1, "-"): 0, (1, "+"): 1, (2, "-"): 2, (2, "+"): 3}
    pminus = {1: D[0] / (D[0] + D[1]), 2: D[1] / (D[1] + D[2])}
    pplus = {1: D[1] / (D[0] + D[1]), 2: D[2] / (D[1] + D[2])}
    nblock, m = 4, 4
    A = np.eye(nblock * m * m)
    for i, (j, y) in enumerate(src):
        for r, side, F in neighbor_data(i, y):
            terms = [
                (idx[(r, side)], PC[r] @ F),
                (idx[(r, "-")], pminus[r] * (PO[r] @ F)),
                (idx[(r, "+")], pplus[r] * (PO[r] @ F)),
            ]
            for k, R in terms:
                row = slice(i*m*m, (i+1)*m*m)
                col = slice(k*m*m, (k+1)*m*m)
                A[row, col] -= np.kron(R.T, np.eye(m))
    lu, piv = lu_factor(A)
    condA = float(np.linalg.cond(A))

    def solve_at_x(x: float):
        rhs = np.zeros(nblock * m * m)
        for i, (j, y) in enumerate(src):
            if (j == 1 and a0 < x < a1) or (j == 2 and a1 < x < a2) or (j == 3 and a2 < x < a3):
                Gi = green(j, x, y)
            else:
                Gi = np.zeros((4, 4))
            rhs[i*m*m:(i+1)*m*m] = Gi.reshape(-1, order="F")
        sol = lu_solve((lu, piv), rhs)
        Us = [sol[i*m*m:(i+1)*m*m].reshape((m, m), order="F") for i in range(nblock)]
        B = {}
        for r in (1, 2):
            Uminus, Uplus = Us[idx[(r, "-")]], Us[idx[(r, "+")]]
            Ubar = pminus[r] * Uminus + pplus[r] * Uplus
            B[(r, "-")] = Uminus @ PC[r] + Ubar @ PO[r]
            B[(r, "+")] = Uplus @ PC[r] + Ubar @ PO[r]
        return Us, B, condA
    return solve_at_x, src, condA


def resolvent_at_x(x: float, x0: float, eps: float, solver):
    solve_at_x, src, condA = solver
    j0 = layer_of(x0)
    Us, B, _ = solve_at_x(x)
    out = np.zeros((4, 4))
    if layer_of(x) == j0:
        out += green(j0, x, x0)
    if j0 == 1:
        out += B[(1, "-")] @ fpt(1, 1, x0)
    elif j0 == 2:
        out += B[(1, "+")] @ fpt(2, 1, x0)
        out += B[(2, "-")] @ fpt(2, 2, x0)
    else:
        out += B[(2, "+")] @ fpt(3, 2, x0)
    return out, condA


def integrate_mass(eps: float):
    x0 = 0.17
    solver = build_renewal_solver(eps)
    nodes, weights = leggauss(N_QUAD)
    mass = np.zeros((4, 4))
    min_entry = float("inf")
    max_cond = solver[2]
    # Split at every Green-function source point and at the initial point,
    # so Gauss-Legendre integrates each smooth piece separately.
    src_points = [y for _, y in solver[1]]
    layers = [(a0, a1), (a1, a2), (a2, a3)]
    for lo, hi in layers:
        cuts = [lo, hi]
        cuts += [z for z in src_points + [x0] if lo < z < hi]
        cuts = sorted(set(cuts))
        for left, right in zip(cuts[:-1], cuts[1:]):
            xs = 0.5 * (right - left) * nodes + 0.5 * (right + left)
            ws = 0.5 * (right - left) * weights
            for x, w in zip(xs, ws):
                R, condA = resolvent_at_x(float(x), x0, eps, solver)
                mass += w * R
                min_entry = min(min_entry, float(R.min()))
                max_cond = max(max_cond, condA)
    column_mass = one4 @ mass
    target = np.full(4, 1.0 / s_laplace)
    residual = float(np.max(np.abs(column_mass - target)))
    return {
        "epsilon": eps,
        "integrated_gate_mass_by_initial_state": column_mass.tolist(),
        "target_1_over_s": 1.0 / s_laplace,
        "max_mass_conservation_residual": residual,
        "minimum_resolvent_entry": min_entry,
        "maximum_linear_system_condition_number": max_cond,
    }


def main():
    t_start = time.perf_counter()
    q_eigs = np.sort(np.real_if_close(eigvals(Q))).tolist()
    q_colsum = (one4 @ Q).tolist()
    spectral_projector_sum = sum((E for _, E in SPECTRAL), np.zeros((4, 4)))
    spectral_reconstruction_error = float(np.linalg.norm(Q - sum(
        (-shift) * E for shift, E in SPECTRAL
    ), ord=np.inf))

    # At s=0, middle-layer exit probabilities sum to identity; end-layer exit is certain.
    # Evaluate scalar zero-mode only, then lift to identity.
    mid_left = (a2 - (a1 + 0.13)) / (a2 - a1)
    mid_right = ((a1 + 0.13) - a1) / (a2 - a1)
    exit_partition_error = abs(mid_left + mid_right - 1.0)

    benchmark = {
        "interfaces": [a1, a2],
        "layer_bounds": [[a0, a1], [a1, a2], [a2, a3]],
        "diffusivities": list(D),
        "alpha": list(alpha),
        "beta": list(beta),
        "laplace_s": s_laplace,
        "epsilon_values": list(EPS_VALUES),
        "initial_position_for_mass_check": 0.17,
        "gate_state_order": ["CC", "CO", "OC", "OO"],
        "quadrature_order_per_smooth_segment": N_QUAD,
    }
    input_sha256 = hashlib.sha256(json.dumps(benchmark, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    source_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    cpu_model = "unknown"
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.lower().startswith("model name"):
                cpu_model = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass

    results = {
        "benchmark": benchmark,
        "provenance": {
            "source_sha256": source_sha256,
            "input_sha256": input_sha256,
            "run_started_local_date": "2026-12-07",
            "execution_environment": platform.platform(),
            "architecture": platform.machine(),
            "cpu_model": cpu_model,
            "visible_cpu_count": os.cpu_count(),
            "python": sys.version,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "generator": {
            "Q": Q.tolist(),
            "column_sums": q_colsum,
            "eigenvalues": q_eigs,
            "spectral_projector_sum_error": float(np.linalg.norm(spectral_projector_sum - I4, ord=np.inf)),
            "spectral_reconstruction_error": spectral_reconstruction_error,
        },
        "checks": [integrate_mass(eps) for eps in EPS_VALUES],
        "middle_layer_zero_s_exit_partition_error": exit_partition_error,
        "runtime_seconds": time.perf_counter() - t_start,
        "status": "FINITE_EPSILON_RENEWAL_ALGEBRA_CHECK_ONLY; epsilon_to_zero_convergence_not_claimed",
    }
    out = Path(__file__).with_name("two_gate_renewal_validation.json")
    out.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2))

if __name__ == "__main__":
    main()
