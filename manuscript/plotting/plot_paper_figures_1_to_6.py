import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from matplotlib.patches import Rectangle, FancyArrowPatch, Circle

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "figure-data"
OUT = ROOT / "figures"
OUT.mkdir(parents=True, exist_ok=True)

def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

# Figure 1: general N=3 interface-renewal architecture.
fig, ax = plt.subplots(figsize=(11, 3.7))
ax.set_xlim(0, 11); ax.set_ylim(0, 4); ax.axis("off")
layer_x = [0.45, 3.05, 5.65, 8.25]
layer_labels = [r"$I_1, D_1$", r"$I_2, D_2$", r"$I_3, D_3$", r"$I_4, D_4$"]
for x0, label in zip(layer_x, layer_labels):
    ax.add_patch(Rectangle((x0, 1.25), 1.9, 1.15, fill=False, linewidth=1.8))
    ax.text(x0+0.95, 1.82, label, ha="center", va="center", fontsize=14)
for r, xg in enumerate([2.70, 5.30, 7.90], start=1):
    ax.add_patch(Circle((xg, 1.82), 0.20, fill=False, linewidth=1.8))
    ax.text(xg, 1.82, f"G{r}", ha="center", va="center", fontsize=9)
    ax.add_patch(Circle((xg-0.34, 1.82), 0.055, color="black"))
    ax.add_patch(Circle((xg+0.34, 1.82), 0.055, color="black"))
    ax.text(xg-0.42, 2.72, rf"$z_{{{r},-}}$", ha="right", fontsize=11)
    ax.text(xg+0.42, 2.72, rf"$z_{{{r},+}}$", ha="left", fontsize=11)
    ax.annotate("", xy=(xg-0.34, 1.95), xytext=(xg-0.48, 2.45), arrowprops=dict(arrowstyle="->", lw=1.1))
    ax.annotate("", xy=(xg+0.34, 1.95), xytext=(xg+0.48, 2.45), arrowprops=dict(arrowstyle="->", lw=1.1))
ax.text(5.55, 0.65, r"$2N$ restart sources; one common renewal operator", ha="center", fontsize=12)
ax.text(5.55, 3.55, "Serial layered diffusion with independently switching interfaces", ha="center", fontsize=14)
save(fig, "figure01_renewal_architecture")

# Figure 2: spatial-age unknown counts.
counts = json.loads((DATA / "spatial-age-unknown-counts.json").read_text())
models = counts["models"]
labels = [f"N={x['N']}\n{x['age_dimension']} age states" for x in models]
x = np.arange(len(models)); width = 0.36
fig, ax = plt.subplots(figsize=(8.5, 4.5), constrained_layout=True)
ax.bar(x-width/2, [m["direct_FV"] for m in models], width, label="Direct FV")
ax.bar(x+width/2, [m["Renewal"] for m in models], width, label="Renewal")
ax.set_yscale("log"); ax.set_xticks(x, labels); ax.set_ylabel("Spatial-age unknown count")
ax.set_title("Spatial-age unknown reduction from interface Renewal")
ax.grid(axis="y", which="both", alpha=0.25); ax.legend()
for i,m in enumerate(models): ax.text(i, max(m["direct_FV"],m["Renewal"])*1.18, f"{m['reduction']:.2f}x", ha="center", fontsize=9)
save(fig, "figure02_spatial_age_unknown_counts")

# Figure 3: finite-offset discrepancy scans. Keep N2 and N3 in separate panels.
disc = json.loads((DATA / "finite-offset-discrepancy.json").read_text()); eps=np.asarray(disc["x"])
fig, axes = plt.subplots(1,2,figsize=(10,4.3),constrained_layout=True)
for ax,key,title in [(axes[0],"N2_weibull","N=2 Weibull"),(axes[1],"N3_weibull","N=3 Weibull")]:
    block=disc[key]
    for vals,bins in zip(block["values"],block["age_bins_per_gate_state"]):
        ax.loglog(eps,vals,marker="o",label=f"{bins} age bins/state")
    ax.set_xlabel(r"Restart offset $\epsilon/\ell$"); ax.set_ylabel("Relative discrepancy")
    ax.set_xticks([5e-3, 1e-2, 2e-2, 4e-2], [r"$5\times10^{-3}$", r"$10^{-2}$", r"$2\times10^{-2}$", r"$4\times10^{-2}$"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlim(4.5e-3, 4.5e-2)
    ax.set_title(title); ax.grid(True,which="both",alpha=0.25); ax.legend(fontsize=8)
fig.suptitle("Finite-offset Renewal–FV discrepancy")
save(fig,"figure03_finite_offset_discrepancy")

# Figure 4: runtime protocols shown separately.
runtime=json.loads((DATA/"runtime-benchmarks.json").read_text())
fig,axes=plt.subplots(1,3,figsize=(12,4.2),constrained_layout=True)
b=runtime["N2_corrected_three_run"]
axes[0].bar([0],[b["FV_median_seconds"]],0.62,label="Direct FV",color="C0")
axes[0].bar([1],[b["Renewal_median_seconds"]],0.62,label="Renewal",color="C1")
axes[0].set_xticks([0,1],["Direct FV","Renewal"],rotation=15); axes[0].set_title("N=2, 6 bins/state")
axes[0].set_ylabel("Median runtime (s)"); axes[0].grid(axis="y",alpha=.25); axes[0].legend(fontsize=8)
b=runtime["N3_corrected_renewal_FV_three_run"]
xg=np.arange(len(b))
axes[1].bar(xg-0.18,[row["FV_median_seconds"] for row in b],0.36,label="Direct FV",color="C0")
axes[1].bar(xg+0.18,[row["Renewal_median_seconds"] for row in b],0.36,label="Renewal",color="C1")
axes[1].set_xticks(xg,["64 states","216 states"]); axes[1].set_title("N=3, direct comparison")
axes[1].grid(axis="y",alpha=.25); axes[1].legend(fontsize=8)
b=runtime["N3_separate_block_thomas_three_run"]
xg=np.arange(len(b))
axes[2].bar(xg-0.18,[row["FV_median_seconds"] for row in b],0.36,label="Direct FV",color="C0")
axes[2].bar(xg+0.18,[row["Renewal_block_thomas_median_seconds"] for row in b],0.36,label="Renewal + Block Thomas",color="C1")
axes[2].set_xticks(xg,["64 states","216 states"]); axes[2].set_title("N=3, Block Thomas")
axes[2].grid(axis="y",alpha=.25); axes[2].legend(fontsize=8)
fig.suptitle("Runtime benchmarks (separate timing protocols)")
save(fig,"figure04_runtime_benchmarks")

# Figure 5: stationary distribution of the number of open gates.
gates=json.loads((DATA/"stationary-gate-physics.json").read_text())
fig,axes=plt.subplots(1,2,figsize=(9,4.2),constrained_layout=True)
for ax,key in zip(axes,["N2","N3"]):
    p=np.asarray(gates[key]["probability_number_open"])
    ax.bar(np.arange(len(p)),p)
    ax.set_xticks(np.arange(len(p)),[str(i) for i in range(len(p))])
    ax.set_xlabel("Number of open interfaces"); ax.set_ylabel("Stationary probability")
    ax.set_title(key); ax.set_ylim(0,max(p)*1.2); ax.grid(axis="y",alpha=.25)
fig.suptitle("Stationary distribution of the number of open gates")
save(fig,"figure05_stationary_gate_configurations")

# Figure 6: restart probabilities and stationary one-encounter baselines.
fig,axes=plt.subplots(1,2,figsize=(11,4.3),constrained_layout=True)
for ax,key in zip(axes,["N2","N3"]):
    rows=gates[key]["interface_restart_weights"]
    x=np.arange(len(rows)); width=0.19
    series=[("Restart left", "p_restart_left"),("Restart right","p_restart_right"),("Encounter L to R","stationary_one_encounter_left_to_right"),("Encounter R to L","stationary_one_encounter_right_to_left")]
    for i,(label,k) in enumerate(series): ax.bar(x+(i-1.5)*width,[r[k] for r in rows],width,label=label)
    ax.set_xticks(x,[f"Interface {r['interface']}" for r in rows]); ax.set_ylim(0,0.85)
    ax.set_ylabel("Probability"); ax.set_title(key); ax.grid(axis="y",alpha=.25); ax.legend(fontsize=7,ncol=2)
fig.suptitle("Diffusion-weighted restart and stationary single-encounter probabilities")
save(fig,"figure06_interface_restart_statistics")

print("Generated figures 1-6 in",OUT)
