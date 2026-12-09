# Minimal reproducibility: matched-mean gate-memory control

This directory reproduces Figure 11 and the matched-mean comparison in Section 6.5.3.

## Model

- N=3; four equal-width layers.
- Diffusivities: (0.7, 1.2, 0.5, 1.0).
- Weibull gates: kC=1.4, tauC=0.8; kO=1.8, tauO=1.05.
- Exponential control: rates are reciprocals of the corresponding Weibull mean dwell times.
- Initial state: all three gates closed, age zero; particle position x0=0.31 ell in layer 1.
- Four age bins per physical gate state; age cutoff 8.4.
- Direct FV: eight spatial cells per layer.

## Run

Install dependencies and run:

\`\`\`bash
python -m pip install -r requirements.txt
python run_memory_weibull_age4_fv8_full.py
python run_memory_exp_age4_fv8_full.py
python plot_memory_control.py
\`\`\`

The two solvers write native JSON arrays under results/. The plotter writes the PDF/PNG comparison and a derived CSV/JSON comparison table.

The source \`layer_time_domain.py\` is the same finite-volume evolution implementation used by the main time-domain benchmark. All output paths are relative to this directory.
