import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

DATA = Path("manuscript/figure-data/layer-occupation-laplace.json")
OUT = Path("manuscript/figures")
OUT.mkdir(parents=True, exist_ok=True)
data = json.loads(DATA.read_text())

fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.2), constrained_layout=True)
for ax, model in zip(axes, data["models"]):
    N = int(model["model"].split("=")[1])
    x = np.arange(N + 1)
    width = 0.36
    renewal = np.asarray(model["renewal"])
    direct = np.asarray(model["direct_FV"])
    ax.bar(x - width/2, renewal, width, label="Renewal")
    ax.bar(x + width/2, direct, width, label="Direct FV")
    ax.set_xticks(x, [f"Layer {j+1}" for j in range(N+1)])
    ax.set_ylim(0, max(renewal.max(), direct.max()) * 1.18)
    ax.set_title(f'N={N}, s={model["s"]:g}, {model["age_bins_per_gate_state"]} age bins/state')
    ax.set_ylabel(r"$s\,\widehat P_j(s)$")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False)
fig.suptitle("Laplace-weighted layer occupation: Renewal vs direct FV")
fig.savefig(OUT / "layer_occupation_shares.png", dpi=300, bbox_inches="tight")
fig.savefig(OUT / "layer_occupation_shares.pdf", bbox_inches="tight")
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.2), constrained_layout=True)
for ax, model in zip(axes, data["timescale_ratios"]):
    N = model["N"]
    x = np.arange(N + 1)
    width = 0.36
    ax.bar(x - width/2, model["Theta_closed"], width, label="Closed residence")
    ax.bar(x + width/2, model["Theta_open"], width, label="Open residence")
    ax.axhline(1.0, linestyle="--", linewidth=1)
    ax.set_xticks(x, [f"Layer {j+1}" for j in range(N+1)])
    ax.set_title(f"N={N}")
    ax.set_ylabel(r"$\Theta=\mu_g/t_D$")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False)
fig.suptitle("Gate residence time relative to layer diffusion time")
fig.savefig(OUT / "gate_diffusion_timescales.png", dpi=300, bbox_inches="tight")
fig.savefig(OUT / "gate_diffusion_timescales.pdf", bbox_inches="tight")
plt.close(fig)
