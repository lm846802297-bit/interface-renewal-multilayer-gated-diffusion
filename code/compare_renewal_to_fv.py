#!/usr/bin/env python3
"""Independent finite-volume comparison for the two-gate renewal resolvent.

The finite-volume model imposes gate-state-dependent interface conductances:
zero when a gate is closed and harmonic Fick conductance when it is open.
The renewal side uses the finite-epsilon restart system. This checks the
predicted epsilon -> 0 interface limit at selected Laplace-domain probes.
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
from scipy.sparse import lil_matrix, eye
from scipy.sparse.linalg import spsolve

import validate_two_gate_renewal as renewal

X0 = 0.1725
PROBES = [0.10, 0.30, 0.50, 0.60, 0.80, 0.90]
FV_STEPS = [0.01, 0.005, 0.0025, 0.00125]
EPS_VALUES = [0.01, 0.005, 0.0025, 0.00125]


def finite_volume_resolvent(h: float):
    bounds = [renewal.a0, renewal.a1, renewal.a2, renewal.a3]
    counts = [round((bounds[j + 1] - bounds[j]) / h) for j in range(3)]
    assert all(abs(counts[j] * h - (bounds[j + 1] - bounds[j])) < 1e-12 for j in range(3))
    n = sum(counts)
    centers = (np.arange(n) + 0.5) * h
    layer_id = np.empty(n, dtype=int)
    layer_id[:counts[0]] = 0
    layer_id[counts[0]:counts[0] + counts[1]] = 1
    layer_id[counts[0] + counts[1]:] = 2

    # Cell-major ordering: (cell index, gate state CC/CO/OC/OO).
    A = lil_matrix((4 * n, 4 * n), dtype=float)
    for i in range(n):
        for sig in range(4):
            row = 4 * i + sig
            for tau in range(4):
                A[row, 4 * i + tau] += renewal.Q[sig, tau]

    # Interior and interface faces. Reflecting exterior boundaries have no face flux.
    for i in range(n - 1):
        if layer_id[i] == layer_id[i + 1]:
            conductance = renewal.D[layer_id[i]] / h
            gate_r = None
        else:
            gate_r = 1 if layer_id[i] == 0 else 2
            d_left, d_right = renewal.D[gate_r - 1], renewal.D[gate_r]
            conductance = 1.0 / (h / (2 * d_left) + h / (2 * d_right))
        for sig in range(4):
            if gate_r == 1:
                is_open = sig >= 2
            elif gate_r == 2:
                is_open = sig % 2 == 1
            else:
                is_open = True
            if not is_open:
                continue
            left, right = 4 * i + sig, 4 * (i + 1) + sig
            A[left, left] -= conductance / h
            A[left, right] += conductance / h
            A[right, left] += conductance / h
            A[right, right] -= conductance / h

    A = A.tocsr()
    matrix = renewal.s_laplace * eye(4 * n, format="csr") - A

    # Linear interpolation of a point mass at X0 onto the two nearest cell centers.
    rhs = np.zeros((4 * n, 4))
    k = int(np.searchsorted(centers, X0))
    if k == 0:
        rhs[:4, :] = np.eye(4) / h
    elif k == n:
        rhs[4 * (n - 1):4 * n, :] = np.eye(4) / h
    else:
        xl, xr = centers[k - 1], centers[k]
        wr = (X0 - xl) / (xr - xl)
        wl = 1.0 - wr
        rhs[4 * (k - 1):4 * k, :] = wl * np.eye(4) / h
        rhs[4 * k:4 * (k + 1), :] = wr * np.eye(4) / h

    values = spsolve(matrix, rhs).reshape(n, 4, 4)
    integrated_mass = h * values.sum(axis=(0, 1))
    target_mass = np.full(4, 1.0 / renewal.s_laplace)
    diagnostics = {
        "max_mass_conservation_residual": float(np.max(np.abs(integrated_mass - target_mass))),
        "minimum_resolvent_entry": float(values.min()),
        "generator_column_sum_residual": float(np.max(np.abs(np.asarray(A.sum(axis=0)).ravel()))),
    }
    return centers, values, diagnostics


def interpolate_matrix(centers, values, x):
    return np.vstack([np.interp(x, centers, values[:, row, col])
                      for row in range(4) for col in range(4)]).reshape(4, 4)


def relative_error(a, b):
    return float(np.linalg.norm(a - b, ord="fro") / max(np.linalg.norm(b, ord="fro"), 1e-14))


def main():
    t0 = time.perf_counter()
    fv_solutions = {h: finite_volume_resolvent(h) for h in FV_STEPS}
    finest_centers, finest_values, _ = fv_solutions[FV_STEPS[-1]]
    finest_probes = [interpolate_matrix(finest_centers, finest_values, x) for x in PROBES]

    fv_refinement = []
    for h in FV_STEPS:
        centers, values, diagnostics = fv_solutions[h]
        vals = [interpolate_matrix(centers, values, x) for x in PROBES]
        fv_refinement.append({
            "h": h,
            "max_probe_relative_difference_from_finest": max(
                relative_error(v, ref) for v, ref in zip(vals, finest_probes)
            ),
            **diagnostics,
        })

    renewal_comparison = []
    for eps in EPS_VALUES:
        solver = renewal.build_renewal_solver(eps)
        errors = []
        for x, ref in zip(PROBES, finest_probes):
            value, _ = renewal.resolvent_at_x(x, X0, eps, solver)
            errors.append(relative_error(value, ref))
        renewal_comparison.append({
            "epsilon": eps,
            "relative_frobenius_errors_at_probes": errors,
            "max_relative_error": max(errors),
        })

    benchmark = {
        "x0": X0,
        "probe_points": PROBES,
        "finite_volume_steps": FV_STEPS,
        "epsilon_values": EPS_VALUES,
        "laplace_s": renewal.s_laplace,
        "layer_bounds": [[renewal.a0, renewal.a1], [renewal.a1, renewal.a2], [renewal.a2, renewal.a3]],
        "diffusivities": list(renewal.D),
        "gate_state_order": ["CC", "CO", "OC", "OO"],
        "finite_volume_interface_rule": "harmonic Fick conductance if open; zero conductance if closed",
        "initial_gate_states_checked": "all four basis states",
    }
    input_hash = hashlib.sha256(json.dumps(benchmark, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    source_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    dependency_hash = hashlib.sha256(Path(renewal.__file__).read_bytes()).hexdigest()
    cpu_model = "unknown"
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.lower().startswith("model name"):
                cpu_model = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass

    output = {
        "benchmark": benchmark,
        "provenance": {
            "source_sha256": source_hash,
            "renewal_dependency_sha256": dependency_hash,
            "input_sha256": input_hash,
            "run_date": "2026-12-07",
            "platform": platform.platform(),
            "architecture": platform.machine(),
            "cpu_model": cpu_model,
            "visible_cpu_count": os.cpu_count(),
            "python": sys.version,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "finite_volume_refinement": fv_refinement,
        "renewal_to_finite_volume": renewal_comparison,
        "runtime_seconds": time.perf_counter() - t0,
        "status": "INDEPENDENT_FV_CROSSCHECK_AT_FIXED_LAPLACE_S; RESOLVENT_LIMIT_SUPPORTED_NUMERICALLY_NOT_PROVED",
    }
    out = Path(__file__).resolve().parent.parent / "data" / "renewal_fv_comparison.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
