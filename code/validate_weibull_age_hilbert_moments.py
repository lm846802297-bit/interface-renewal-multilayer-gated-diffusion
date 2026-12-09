#!/usr/bin/env python3
"""Validate stationary-age Weibull hazard moments against quadrature."""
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
from scipy.integrate import quad
from scipy.special import gamma


def analytic_hazard_moment(k: float, tau: float, p: int) -> float:
    return (k ** (p - 1) / tau ** (p - 1)) * float(gamma(p - (p - 1) / k))


def numerical_hazard_moment(k: float, tau: float, p: int) -> float:
    def integrand(a: float) -> float:
        if a == 0.0 and k < 1.0 and p == 1:
            return 0.0
        h = (k / tau**k) * (a ** (k - 1)) if a > 0 else (1.0 / tau if k == 1 else 0.0)
        survival = np.exp(-((a / tau) ** k))
        return float((h**p) * survival)
    return quad(integrand, 0.0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=500)[0]


def main() -> None:
    start = time.perf_counter()
    cases = [(1.0, 0.8), (1.4, 0.8), (2.0, 1.1), (3.0, 0.9), (1.0, 1.5)]
    rows = []
    for k, tau in cases:
        for p in (1, 2, 3):
            exact = analytic_hazard_moment(k, tau, p)
            numeric = numerical_hazard_moment(k, tau, p)
            rows.append({
                "shape": k,
                "scale": tau,
                "moment_order": p,
                "analytic_integral_hazard_power_times_survival": exact,
                "quadrature_integral": numeric,
                "absolute_error": abs(exact - numeric),
                "relative_error": abs(exact - numeric) / abs(exact),
            })
    manifest = {
        "weibull_cases": [[k, tau] for k, tau in cases],
        "moment_orders": [1, 2, 3],
        "quadrature": "scipy.integrate.quad on [0,infinity], epsabs=epsrel=1e-12",
        "formula": "integral h(a)^p Psi(a) da = k^(p-1) tau^(1-p) Gamma(p-(p-1)/k)",
    }
    source_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    input_sha = hashlib.sha256(json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    cpu = next((line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                if line.lower().startswith("model name")), "unknown")
    result = {
        "benchmark": manifest,
        "source_sha256": source_sha,
        "input_manifest_sha256": input_sha,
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
        "max_absolute_error": max(row["absolute_error"] for row in rows),
        "max_relative_error": max(row["relative_error"] for row in rows),
        "runtime_seconds": time.perf_counter() - start,
    }
    out = Path(__file__).with_name("weibull_age_hilbert_moment_validation.json")
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"source_sha256": source_sha, "input_manifest_sha256": input_sha,
                      "max_absolute_error": result["max_absolute_error"],
                      "max_relative_error": result["max_relative_error"],
                      "runtime_seconds": result["runtime_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
