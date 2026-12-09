# Weibull stationary-age trace estimate provenance

**Run date:** 2026-12-08  
**Execution:** ChatGPT Linux container, CPU only  
**Command:** `python code/validate_weibull_stationary_trace_identities.py`

## Exact fingerprints

- Source SHA-256: `dd43a486a2caed4b6f9380e907c5234c84074fa32e9f3f16c300211273bc5855`
- Input SHA-256: `dc45006c83782ffdae3cf297914652fd0e09e83c0504d9a7e9570ced5d807862`
- Native result SHA-256: `0fa73575bca91f21ab16dc647a0beb9f1167e62d18f4d658e29e4fdd097d2df8`

## Runtime environment

- Platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: Intel Xeon Platinum 8573C
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- CPU count visible: 5
- Runtime: approximately 0.80 seconds
- Hardware: CPU only

## Fixed inputs

Four independent gates with C/O shape-scale pairs:

- Gate 1: `(1.0, 0.8)`, `(1.4, 0.9)`
- Gate 2: `(2.0, 1.1)`, `(3.0, 0.7)`
- Gate 3: `(1.2, 1.3)`, `(2.5, 0.95)`
- Gate 4: `(3.5, 1.0)`, `(1.0, 1.2)`

Random seed: `20261208`; survival identity points: `20000`; adaptive quadrature tolerances: `1e-12` absolute and relative.

## Results

- Maximum absolute hazard-second-moment error: `8.881784197001252e-16`
- Maximum relative hazard-second-moment error: `6.695363809227077e-16`
- Maximum relative survival-measure identity residual: `8.994709801092951e-16`
- Maximum sampled survival factor: `0.9992002235165164`

The complete native JSON result is `data/weibull_stationary_trace_validation.json`.
