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

# Figure 11 uses the corrected continuous-clock benchmark.
python manuscript/verification/figure11_matched_mean/plot.py

# Validate the eleven numbered outputs and the diagnostic.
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
    "figure11_matched_mean_continuous_clocks",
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

print("Validated 11 PDF files, 11 PNG files, and 2 diagnostic files.")
PY
