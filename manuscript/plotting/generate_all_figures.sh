#!/usr/bin/env bash
set -eu

# Run from any working directory; all paths below are repository-relative.
cd "$(dirname "$0")/../.."

# These are plotting-only runs. They consume archived JSON/CSV/native arrays
# and do not rerun the physical transport simulations.
python manuscript/plotting/plot_paper_figures_1_to_6.py
python manuscript/plotting/plot_layer_occupation.py
python manuscript/plotting/plot_layer_time_domain.py
python manuscript/plotting/plot_n3_age4_refinement.py

# Figure 11 uses the already archived matched-mean native FV arrays.
python manuscript/reproducibility_minimal/plot_memory_control.py
mkdir -p manuscript/figures
cp manuscript/reproducibility_minimal/figures/figure11_weibull_vs_exponential_memory.pdf manuscript/figures/
cp manuscript/reproducibility_minimal/figures/figure11_weibull_vs_exponential_memory.png manuscript/figures/

# Validate all eleven numbered PDF/PNG outputs, the diagnostic, and Figure 11 tables.
python - <<'PY'
from pathlib import Path

root = Path("manuscript/figures")
stems = [
    "figure01_renewal_architecture",
    "figure02_spatial_age_unknown_counts",
    "figure03_finite_offset_discrepancy",
    "figure04_runtime_benchmarks",
    "figure05_stationary_gate_configurations",
    "figure06_interface_restart_statistics",
    "layer_occupation_shares",
    "transient_layer_occupation",
    "n3_initial_gate_configuration",
    "n3_age4_convergence",
    "figure11_weibull_vs_exponential_memory",
]
for stem in stems:
    pdf = root / f"{stem}.pdf"
    png = root / f"{stem}.png"
    pdf_data = pdf.read_bytes()
    png_data = png.read_bytes()
    if not pdf_data.startswith(b"%PDF-"):
        raise SystemExit(f"Invalid PDF output: {pdf}")
    if not png_data.startswith(b"\x89PNG\r\n\x1a\n"):
        raise SystemExit(f"Invalid PNG output: {png}")

for name, signature in [
    ("gate_diffusion_timescales.pdf", b"%PDF-"),
    ("gate_diffusion_timescales.png", b"\x89PNG\r\n\x1a\n"),
]:
    data = (root / name).read_bytes()
    if not data.startswith(signature):
        raise SystemExit(f"Invalid diagnostic output: {name}")

results = Path("manuscript/reproducibility_minimal/results")
for name in ["memory_control_comparison.csv", "memory_control_comparison.json"]:
    if not (results / name).is_file() or (results / name).stat().st_size == 0:
        raise SystemExit(f"Missing Figure 11 derived result: {name}")

print("Validated 11 PDF files, 11 PNG files, 2 diagnostic files, and Figure 11 comparison tables.")
PY
