#!/usr/bin/env python3
"""Three-offset convergence check using the archived layer-time-domain Renewal solver."""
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

import layer_time_domain as model

HERE = Path(__file__).resolve().parent
MANUSCRIPT = HERE.parent
INPUT_PATH = MANUSCRIPT / "provenance" / "offset-convergence-inputs.json"
RESULT_PATH = MANUSCRIPT / "provenance" / "offset-convergence-results.json"
NATIVE_PATH = MANUSCRIPT / "reproducibility_minimal" / "results" / "offset_convergence_native.npz"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def git_blob_sha1(path: Path) -> str:
    data = path.read_bytes()
    return hashlib.sha1(b"blob " + str(len(data)).encode("ascii") + b"\0" + data).hexdigest()


def main() -> None:
    input_bytes = INPUT_PATH.read_bytes()
    inputs = json.loads(input_bytes)
    time_point = float(inputs["time"])
    degree = int(inputs["talbot_degree"])
    offsets = [float(x) for x in inputs["epsilon_over_layer_width"]]
    accepted = inputs["acceptance"]
    native_arrays = {}
    results = []

    for case in inputs["models"]:
        N = int(case["N"])
        na = int(case["age_bins_per_gate_state"])
        expected = model.MODELS[N]
        assert float(inputs["initial_particle_position_fraction_of_first_layer"]) == float(expected["x0frac"])
        for key in ("kC", "tauC", "kO", "tauO", "D", "cutoff_multiple"):
            model_key = "cutoff_multiple" if key == "age_cutoff_multiple" else key
            input_key = "age_cutoff_multiple" if key == "cutoff_multiple" else key
            if key == "cutoff_multiple":
                assert float(case[input_key]) == float(expected[model_key])
            elif key == "D":
                assert list(case[key]) == list(expected[key])
            else:
                assert float(case[key]) == float(expected[key])

        base = model.build_context(N, na)
        runs = []
        for eps_fraction in offsets:
            ctx = dict(base)
            ctx["eps"] = eps_fraction * ctx["ell"]
            started = time.perf_counter()
            values = model.invert_renewal(ctx, time_point, degree)
            runtime = time.perf_counter() - started
            mass_error = float(np.max(np.abs(values.sum(axis=0) - 1.0)))
            native_arrays[f"N{N}_eps{eps_fraction:g}_all_initials"] = values
            runs.append({
                "epsilon_over_layer_width": eps_fraction,
                "stationary_initial_layer_occupation": values[:, 0].tolist(),
                "mass_error_all_initial_conditions": mass_error,
                "minimum_occupation_all_initial_conditions": float(values.min()),
                "runtime_seconds": runtime,
            })
            print(
                f"N={N} age_bins={na} eps={eps_fraction:g} "
                f"runtime={runtime:.3f}s mass={mass_error:.3e}",
                flush=True,
            )

        P = [np.asarray(run["stationary_initial_layer_occupation"]) for run in runs]
        d01 = float(np.linalg.norm(P[0] - P[1]))
        d12 = float(np.linalg.norm(P[1] - P[2]))
        deepest01 = float(abs(P[0][-1] - P[1][-1]))
        deepest12 = float(abs(P[1][-1] - P[2][-1]))
        rich01 = 2.0 * P[1] - P[0]
        rich12 = 2.0 * P[2] - P[1]
        rich_pair_difference = float(np.linalg.norm(rich01 - rich12))
        rich_relative_difference = rich_pair_difference / float(np.linalg.norm(rich01))
        vector_ratio = d01 / d12
        deepest_ratio = deepest01 / deepest12
        max_mass_error = max(run["mass_error_all_initial_conditions"] for run in runs)

        assert accepted["full_vector_successive_difference_ratio"][0] <= vector_ratio <= accepted["full_vector_successive_difference_ratio"][1]
        assert accepted["deepest_layer_successive_difference_ratio"][0] <= deepest_ratio <= accepted["deepest_layer_successive_difference_ratio"][1]
        assert max_mass_error <= accepted["maximum_probability_mass_error"]
        assert rich_relative_difference <= accepted["successive_richardson_estimate_relative_difference"]

        results.append({
            "N": N,
            "age_bins_per_gate_state": na,
            "time": time_point,
            "talbot_degree": degree,
            "initial_particle_position_fraction_of_first_layer": float(inputs["initial_particle_position_fraction_of_first_layer"]),
            "initial_gate_age_law": inputs["initial_gate_age_law"],
            "primary_observable": "full layer-occupation vector",
            "secondary_observable": f"deepest-layer occupation P_{N + 1}(t)",
            "offset_runs": runs,
            "full_vector_successive_difference_norms": [d01, d12],
            "full_vector_first_order_ratio": vector_ratio,
            "deepest_layer_successive_absolute_differences": [deepest01, deepest12],
            "deepest_layer_first_order_ratio": deepest_ratio,
            "richardson_estimate_from_0.01_0.005": rich01.tolist(),
            "richardson_estimate_from_0.005_0.0025": rich12.tolist(),
            "richardson_estimate_pair_difference_norm": rich_pair_difference,
            "richardson_estimate_pair_relative_difference": rich_relative_difference,
            "acceptance": "PASS",
        })

    np.savez_compressed(NATIVE_PATH, **native_arrays)
    solver_path = HERE / "layer_time_domain.py"
    solver_blob_sha1 = git_blob_sha1(solver_path)
    assert solver_blob_sha1 == inputs["source"]["solver_git_blob_sha1"]
    output = {
        "task": inputs["task"],
        "input_manifest_sha256": hashlib.sha256(input_bytes).hexdigest(),
        "input_manifest_path": "manuscript/provenance/offset-convergence-inputs.json",
        "solver_path": "manuscript/code/layer_time_domain.py",
        "solver_git_blob_sha1": inputs["source"]["solver_git_blob_sha1"],
        "solver_sha256": sha256(solver_path),
        "solver_computed_git_blob_sha1": solver_blob_sha1,
        "runner_sha256": sha256(Path(__file__)),
        "native_npz_path": "manuscript/reproducibility_minimal/results/offset_convergence_native.npz",
        "native_npz_sha256": sha256(NATIVE_PATH),
        "parameters": {
            "time": time_point,
            "talbot_degree": degree,
            "epsilon_over_layer_width": offsets,
            "same_initial_gate_age_law_across_offsets": True,
            "same_initial_particle_position_across_offsets": True,
        },
        "environment": {
            "platform": platform.platform(),
            "python": sys.version,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "cpu_count": os.cpu_count(),
            "openblas_threads": os.environ.get("OPENBLAS_NUM_THREADS", "unspecified"),
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unspecified"),
        },
        "results": results,
    }
    RESULT_PATH.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "result_path": str(RESULT_PATH),
        "result_sha256": sha256(RESULT_PATH),
        "native_npz_path": str(NATIVE_PATH),
        "native_npz_sha256": sha256(NATIVE_PATH),
        "cases": [{
            "N": r["N"],
            "full_vector_ratio": r["full_vector_first_order_ratio"],
            "deepest_layer_ratio": r["deepest_layer_first_order_ratio"],
            "richardson_pair_relative_difference": r["richardson_estimate_pair_relative_difference"],
        } for r in results],
    }, indent=2))


if __name__ == "__main__":
    main()
