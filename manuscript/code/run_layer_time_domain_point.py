#!/usr/bin/env python3
"""Evaluate one Talbot-inverted layer-occupation sample."""
import sys
import json
import time
import hashlib
from pathlib import Path
import numpy as np
import layer_time_domain as model

N = int(sys.argv[1])
age_bins = int(sys.argv[2])
t = float(sys.argv[3])
degree = int(sys.argv[4])
epsilon_fraction = float(sys.argv[5])

ctx = model.build_context(N, age_bins)
ctx["eps"] = epsilon_fraction * ctx["ell"]
started = time.perf_counter()
values = model.invert_renewal(ctx, t, degree)
result = {
    "N": N,
    "age_bins_per_gate_state": age_bins,
    "time": t,
    "talbot_degree": degree,
    "epsilon_over_layer_width": epsilon_fraction,
    "labels": ctx["labels"],
    "P": values.tolist(),
    "minimum": float(values.min()),
    "mass_error": float(np.max(np.abs(values.sum(axis=0) - 1.0))),
    "runtime_seconds": time.perf_counter() - started,
    "source_sha256": hashlib.sha256(Path(model.__file__).read_bytes()).hexdigest(),
}
output = Path(f"N{N}_a{age_bins}_eps{epsilon_fraction:g}_t{t:g}_d{degree}.json")
output.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps({"file": str(output), "minimum": result["minimum"], "mass_error": result["mass_error"], "runtime_seconds": result["runtime_seconds"]}))
