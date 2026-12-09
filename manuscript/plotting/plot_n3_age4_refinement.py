import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

DATA = Path("manuscript/figure-data/n3-age4-refinement.csv")
OUT = Path("manuscript/figures")
OUT.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(DATA.open()))
times = sorted({float(r["time"]) for r in rows})
labels = ["stationary_age_product", "CCC_age_bin_0", "CCO_age_bin_0", "COC_age_bin_0", "COO_age_bin_0", "OCC_age_bin_0", "OCO_age_bin_0", "OOC_age_bin_0", "OOO_age_bin_0"]
fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
for j in range(4):
    v3 = [float(r[f"P{j+1}"]) for r in rows if r["grid"] == "3" and r["initial_condition"] == labels[0]]
    v4 = [float(r[f"P{j+1}"]) for r in rows if r["grid"] == "4" and r["initial_condition"] == labels[0]]
    axes[0].plot(times, v3, marker="o", linestyle="--", label=f"Layer {j+1}, 3 bins")
    axes[0].plot(times, v4, marker="s", linestyle="-", label=f"Layer {j+1}, 4 bins")
axes[0].set_xscale("log")
axes[0].set_xlabel("Time")
axes[0].set_ylabel("Layer occupation probability")
axes[0].set_title("N=3 stationary-age initial condition")
axes[0].grid(True, which="both", alpha=0.25)
axes[0].legend(fontsize=7, ncol=2)
changes = [1.4485515744, 0.6264775291, 0.5036780295, 0.0870486239, 0.0000560679]
maxchanges = [1.5985852005, 3.3742818552, 2.9807581968, 0.2315942337, 0.0000999831]
axes[1].plot(times, changes, marker="o", label="Stationary age initial")
axes[1].plot(times, maxchanges, marker="s", label="Maximum over deterministic gate states")
axes[1].set_xscale("log")
axes[1].set_yscale("log")
axes[1].set_xlabel("Time")
axes[1].set_ylabel("Relative age-grid change (%)")
axes[1].set_title("Age discretization: 3 to 4 bins/state")
axes[1].grid(True, which="both", alpha=0.25)
axes[1].legend(fontsize=8)
fig.suptitle("N=3 transient layer occupation: age-grid refinement")
fig.savefig(OUT / "n3_age4_convergence.png", dpi=300, bbox_inches="tight")
fig.savefig(OUT / "n3_age4_convergence.pdf", bbox_inches="tight")
plt.close(fig)
