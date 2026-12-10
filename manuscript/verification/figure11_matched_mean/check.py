"""Verify mass, sign resolution, spatial sensitivity, and the exponential control."""
import json
from math import gamma
from pathlib import Path
import sys
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1] / "reproducibility_minimal"))
import layer_time_domain as fv

record = json.loads((here / "benchmark.json").read_text())
times = [0.25, 0.5, 1, 2]
par = fv.MODELS[3]
means = [par["tau"+s]*gamma(1+1/par["k"+s]) for s in "CO"]
q, _, _ = fv.age_gate(4, par)
legacy = [-np.linalg.solve(q[i:i+4, i:i+4].T, np.ones(4))[0] for i in [0, 4]]
assert np.allclose(legacy, [0.4750472, 0.5072918], atol=1e-7, rtol=0)
print("legacy discretized means:", *legacy)
print("continuous means:", *means)
fv.MODELS[3] = dict(par, kC=1, kO=1, tauC=means[0], tauO=means[1])
ctx = fv.build_context(3, 1)
ctx["rhos"] = np.zeros((8, 1))
ctx["rhos"][0] = 1
ctx["labels"] = ["CCC"]
deltas = []
for grid in record["results"]:
    cells = grid["cells_per_layer"]
    observations = grid["observations"]
    assert [r["t"] for r in observations] == times
    direct, _ = fv.fv_time_curves(ctx, cells, np.array(times))
    delta = []
    for obs, det, sign in zip(observations, direct[:, :, 0], [-1, -1, 1, 1]):
        w, e, d, se = (np.asarray(obs[k]) for k in ("wm", "em", "d", "se"))
        assert np.min(w) >= 0 and np.min(e) >= 0
        assert abs(w.sum()-1)<1e-8 and abs(e.sum()-1)<1e-8
        assert np.allclose(w-e, d, rtol=0, atol=1e-14)
        assert np.max(np.abs(d.sum())) < 1e-8
        assert sign*d[3] > 1.96*se[3]
        delta.append(d[3])
        print(f"FV{cells} t={obs['t']}: deterministic exponential P4={det[3]:.10f}")
    deltas.append(delta)
    assert np.max(np.abs(np.asarray([x["em"][3] for x in observations])-direct[:,3,0]))<0.0011
drift = 100*np.max(np.abs(np.subtract(*deltas)))
assert drift < 0.0011
print(f"Maximum paired P4 contrast drift: {drift:.7f} percentage points")
print("PASS")
