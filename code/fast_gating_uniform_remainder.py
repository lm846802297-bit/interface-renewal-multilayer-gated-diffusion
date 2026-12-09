#!/usr/bin/env python3
"""Uniform fast-gating remainder validation for multilayer gated diffusion."""
from __future__ import annotations
import hashlib, json, os, platform, sys, time
from pathlib import Path
import numpy as np
from scipy.sparse import lil_matrix, eye
from scipy.sparse.linalg import splu

A = np.array([0.0, 0.25, 0.50, 0.75, 1.0])
D = np.array([0.7, 1.2, 0.5, 1.0])
AL = np.array([1.3, 0.6, 0.9])
BE = np.array([0.8, 1.1, 0.4])
N = 3
M = 2**N
X0 = 0.1325
LAM = AL + BE
RHO = (AL / BE) / np.sqrt(LAM) * (1.0 / np.sqrt(D[:-1]) + 1.0 / np.sqrt(D[1:]))
STATES = [tuple((i >> (N - 1 - r)) & 1 for r in range(N)) for i in range(M)]
Q = np.zeros((M, M))
I2 = np.eye(2)
for r in range(N):
    qr = np.array([[-BE[r], AL[r]], [BE[r], -AL[r]]])
    z = np.array([[1.0]])
    for k in range(N):
        z = np.kron(z, qr if k == r else I2)
    Q += z
PI = np.array([
    np.prod([BE[r] / LAM[r] if b else AL[r] / LAM[r] for r, b in enumerate(st)])
    for st in STATES
])


def layer_transfer(s: complex):
    mats = []
    for j in range(N + 1):
        length = A[j + 1] - A[j]
        k = np.sqrt(complex(s) / D[j])
        c = np.cosh(k * length)
        sh = np.sinh(k * length)
        mats.append(np.array([[c, sh / (D[j] * k)], [D[j] * k * sh, c]], dtype=complex))
    return mats


def exact_resistances(s: complex, gamma: float):
    out = []
    for r in range(N):
        lam = LAM[r]
        ql = np.sqrt((complex(s) + gamma * lam) / D[r])
        qr = np.sqrt((complex(s) + gamma * lam) / D[r + 1])
        ll = A[r + 1] - A[r]
        lr = A[r + 2] - A[r + 1]
        right_factor = 1.0 / np.tanh(qr * lr) if r < N - 1 else np.tanh(qr * lr)
        value = (AL[r] / BE[r]) / np.sqrt(complex(s) + gamma * lam)
        value *= (1.0 / np.sqrt(D[r])) / np.tanh(ql * ll)
        value += (AL[r] / BE[r]) / np.sqrt(complex(s) + gamma * lam) * right_factor / np.sqrt(D[r + 1])
        out.append(value)
    return np.asarray(out, dtype=complex)


def transform_from_resistance(s: complex, resistance):
    mats = layer_transfer(s)
    T = np.eye(2, dtype=complex)
    for j in range(N + 1):
        T = mats[j] @ T
        if j < N:
            T = np.array([[1.0, resistance[j]], [0.0, 1.0]], dtype=complex) @ T
    return np.cosh(np.sqrt(complex(s) / D[0]) * X0) / T[0, 0]


def transform_open_and_coefficient(s: complex):
    mats = layer_transfer(s)
    T0 = np.eye(2, dtype=complex)
    for mat in mats:
        T0 = mat @ T0
    f0 = np.cosh(np.sqrt(complex(s) / D[0]) * X0) / T0[0, 0]
    E = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=complex)
    coeff = 0.0j
    for r in range(N):
        left = np.eye(2, dtype=complex)
        for j in range(r + 1):
            left = mats[j] @ left
        right = np.eye(2, dtype=complex)
        for j in range(r + 1, N + 1):
            right = mats[j] @ right
        dT = right @ E @ left
        coeff += -RHO[r] * f0 * dT[0, 0] / T0[0, 0]
    return f0, coeff


def build_full_forward_generator(h: float, gamma: float):
    n = int(round(1.0 / h))
    centers = (np.arange(n) + 0.5) * h
    layer = np.searchsorted(A[1:-1], centers, side="right")
    size = n * M
    L = lil_matrix((size, size), dtype=float)
    for c in range(n - 1):
        jl, jr = layer[c], layer[c + 1]
        conductance = D[jl] / h if jl == jr else 1.0 / (h / (2.0 * D[jl]) + h / (2.0 * D[jr]))
        rate = conductance / h
        for gi, st in enumerate(STATES):
            if jl != jr and st[jl] == 0:
                continue
            u, v = c * M + gi, (c + 1) * M + gi
            L[u, u] -= rate
            L[v, u] += rate
            L[v, v] -= rate
            L[u, v] += rate
    loss = 2.0 * D[-1] / h**2
    for gi in range(M):
        L[(n - 1) * M + gi, (n - 1) * M + gi] -= loss
    for c in range(n):
        for src in range(M):
            for dst in range(M):
                L[c * M + dst, c * M + src] += gamma * Q[dst, src]
    return L.tocsc(), n, centers, loss


def initial_mass(h: float, n: int, centers):
    P = np.zeros((n * M, M), dtype=float)
    k = int(np.searchsorted(centers, X0))
    if k == 0:
        P[:M, :] = np.eye(M)
    elif k == n:
        P[(n - 1) * M:n * M, :] = np.eye(M)
    else:
        wl = (centers[k] - X0) / h
        wr = 1.0 - wl
        P[(k - 1) * M:k * M, :] = wl * np.eye(M)
        P[k * M:(k + 1) * M, :] = wr * np.eye(M)
    return P


def fv_stationary_average(h: float, gamma: float, s: complex):
    L, n, centers, loss = build_full_forward_generator(h, gamma)
    P = initial_mass(h, n, centers)
    Aop = complex(s) * eye(n * M, format="csc") - L
    lu = splu(Aop)
    X = lu.solve(P.astype(complex))
    flux = np.zeros(n * M, dtype=float)
    flux[(n - 1) * M:n * M] = loss
    all_initial = flux @ X
    return complex(PI @ all_initial), all_initial


def main():
    t0 = time.perf_counter()
    real_grid = [0.2, 1.1, 2.0]
    imag_grid = [-1.0, 0.0, 1.0]
    s_grid = [complex(x, y) for x in real_grid for y in imag_grid]
    gammas = [64.0, 256.0, 1024.0, 4096.0, 16384.0]

    exact_rows = []
    for s in s_grid:
        f0, C = transform_open_and_coefficient(s)
        for gamma in gammas:
            Rg = exact_resistances(s, gamma)
            Fg = transform_from_resistance(s, Rg)
            rem = gamma * (Fg - f0 - C / np.sqrt(gamma))
            exact_rows.append({
                "s_real": s.real, "s_imag": s.imag, "gamma": gamma,
                "F_exact": [float(Fg.real), float(Fg.imag)],
                "F_open": [float(f0.real), float(f0.imag)],
                "C": [float(C.real), float(C.imag)],
                "gamma_scaled_remainder": [float(rem.real), float(rem.imag)],
                "remainder_abs": float(abs(rem)),
            })

    # Independent full switching-diffusion finite-volume checks.
    fv_cases = [
        (256.0, 0.00125), (256.0, 0.000625),
        (1024.0, 0.00125), (1024.0, 0.000625),
        (4096.0, 0.000625), (4096.0, 0.0003125),
        (16384.0, 0.000625), (16384.0, 0.0003125),
    ]
    fv_s = [complex(0.2, 0.0), complex(0.7, 0.5), complex(1.1, -0.7), complex(2.0, 0.0)]
    fv_rows = []
    for gamma, h in fv_cases:
        for s in fv_s:
            fv, per_state = fv_stationary_average(h, gamma, s)
            Rg = exact_resistances(s, gamma)
            exact = transform_from_resistance(s, Rg)
            f0, C = transform_open_and_coefficient(s)
            rem = gamma * (exact - f0 - C / np.sqrt(gamma))
            fv_rows.append({
                "gamma": gamma, "h": h, "s_real": s.real, "s_imag": s.imag,
                "fv_average": [float(fv.real), float(fv.imag)],
                "exact_scalar_average": [float(exact.real), float(exact.imag)],
                "fv_vs_exact_relative_error": float(abs(fv - exact) / abs(exact)),
                "max_initial_gate_spread": float(np.max(np.abs(per_state - fv))),
                "gamma_scaled_remainder_abs": float(abs(rem)),
            })

    # Second-order Richardson extrapolation across the paired FV meshes.
    fv_richardson_rows = []
    paired_cases = [
        (256.0, 0.00125, 0.000625),
        (1024.0, 0.00125, 0.000625),
        (4096.0, 0.000625, 0.0003125),
        (16384.0, 0.000625, 0.0003125),
    ]
    for gamma, h_coarse, h_fine in paired_cases:
        for s in fv_s:
            coarse = next(r for r in fv_rows if r["gamma"] == gamma and r["h"] == h_coarse and r["s_real"] == s.real and r["s_imag"] == s.imag)
            fine = next(r for r in fv_rows if r["gamma"] == gamma and r["h"] == h_fine and r["s_real"] == s.real and r["s_imag"] == s.imag)
            fc = complex(*coarse["fv_average"])
            ff = complex(*fine["fv_average"])
            exact = complex(*fine["exact_scalar_average"])
            extrap = (4.0 * ff - fc) / 3.0
            fv_richardson_rows.append({
                "gamma": gamma, "h_coarse": h_coarse, "h_fine": h_fine,
                "s_real": s.real, "s_imag": s.imag,
                "richardson_average": [float(extrap.real), float(extrap.imag)],
                "exact_scalar_average": [float(exact.real), float(exact.imag)],
                "richardson_relative_error": float(abs(extrap - exact) / abs(exact)),
                "fine_mesh_gate_spread": fine["max_initial_gate_spread"],
            })

    # Input manifest is explicit and independent of the output data.
    manifest = {
        "bounds": A.tolist(), "D": D.tolist(), "alpha_bar": AL.tolist(), "beta_bar": BE.tolist(),
        "x0": X0, "s_rectangle": {"real": real_grid, "imag": imag_grid},
        "gamma_values": gammas, "fv_cases": [{"gamma": g, "h": h} for g, h in fv_cases],
        "fv_s": [[s.real, s.imag] for s in fv_s],
        "finite_volume": "full space-gate forward generator; harmonic interface conductance; reflecting left; absorbing right",
    }
    input_sha = hashlib.sha256(json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    out = {
        "benchmark": manifest,
        "exact_reduction": {
            "resistance_formula": "alpha_bar_r/(beta_bar_r*sqrt(s+gamma*lambda_r)) * [coth(q_minus*L_minus)/sqrt(D_r) + chi_plus/sqrt(D_(r+1))]",
            "q_j": "sqrt((s+gamma*lambda_r)/D_j)",
            "chi_plus": "coth(q_plus*L_plus) for r<N; tanh(q_plus*L_plus) for r=N",
            "rho": RHO.tolist(),
            "uniform_remainder_theorem": "sup_{s in compact K subset Re(s)>0} |F_gamma(s)-F_open(s)-C(s)/sqrt(gamma)| <= C_K/gamma",
        },
        "exact_remainder_grid": exact_rows,
        "exact_remainder_max_by_gamma": [
            {"gamma": g, "max_abs_over_sampled_K": max(r["remainder_abs"] for r in exact_rows if r["gamma"] == g)}
            for g in gammas
        ],
        "finite_volume_validation": fv_rows,
        "finite_volume_richardson_validation": fv_richardson_rows,
        "finite_volume_richardson_max_relative_error_by_gamma": [
            {"gamma": g, "max_relative_error": max(r["richardson_relative_error"] for r in fv_richardson_rows if r["gamma"] == g)}
            for g, _, _ in paired_cases
        ],
        "finite_volume_max_relative_error_by_case": [
            {"gamma": g, "h": h, "max_relative_error": max(r["fv_vs_exact_relative_error"] for r in fv_rows if r["gamma"] == g and r["h"] == h)}
            for g, h in fv_cases
        ],
        "provenance": {
            "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "input_sha256": input_sha,
            "date": "2026-12-07",
            "platform": platform.platform(), "architecture": platform.machine(),
            "cpu": next((x.split(":", 1)[1].strip() for x in Path("/proc/cpuinfo").read_text().splitlines() if x.lower().startswith("model name")), "unknown"),
            "visible_cpu_count": os.cpu_count(), "python": sys.version,
            "numpy": np.__version__,
            "scipy": __import__("scipy").__version__,
            "runtime_seconds": None,
        },
    }
    out["provenance"]["runtime_seconds"] = time.perf_counter() - t0
    out_path = Path("/mnt/data/fast_gating_uniform_remainder_results.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({
        "runtime_seconds": out["provenance"]["runtime_seconds"],
        "exact_remainder_max_by_gamma": out["exact_remainder_max_by_gamma"],
        "finite_volume_max_relative_error_by_case": out["finite_volume_max_relative_error_by_case"],
        "source_sha256": out["provenance"]["source_sha256"],
        "input_sha256": input_sha,
    }, indent=2))


if __name__ == "__main__":
    main()
