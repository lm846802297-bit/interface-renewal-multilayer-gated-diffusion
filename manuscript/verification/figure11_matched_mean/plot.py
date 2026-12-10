"""Plot the archived observations; no interpolation or transport rerun."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
figures = here.parents[1] / "figures"
figures.mkdir(exist_ok=True)
record = json.loads((here / "benchmark.json").read_text())
rows = next(x["observations"] for x in record["results"] if x["cells_per_layer"] == 16)
t = [r["t"] for r in rows]
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.0), layout="constrained")
for col, color, marker, name in [
    ("wm", "#0072B2", "o", "Weibull"),
    ("em", "#D55E00", "s", "Exponential"),
]:
    ax.plot(t, [100*r[col][3] for r in rows], linestyle="none",
            markersize=6, marker=marker, markerfacecolor="none", color=color, label=name)
ax.set(ylabel="Deepest-layer occupation (%)", xlabel="Time", title="(a) Sampled occupations")
ax.legend(frameon=False, loc="upper left")
bx.axhline(0, color="0.45", lw=0.85)
bx.errorbar(t, [100*r["d"][3] for r in rows],
            yerr=[100*record["two_sided_normal_multiplier"]*r["se"][3] for r in rows],
            marker="D", color="black", linestyle="none", capsize=3, markersize=4)
bx.set(ylabel="Weibull − exponential (pp)", xlabel="Time", title="(b) Paired difference")
for axis in (ax, bx):
    axis.set_xticks(t, [f"{x:g}" for x in t])
    axis.spines[["top", "right"]].set_visible(False)
stem = figures / "figure11_matched_mean_continuous_clocks"
fig.savefig(stem.with_suffix(".pdf"), metadata={"CreationDate": None})
fig.savefig(stem.with_suffix(".png"), dpi=300)
