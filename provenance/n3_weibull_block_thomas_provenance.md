# N=3 Weibull Block Thomas benchmark provenance

- Execution: local ChatGPT Linux CPU, no GitHub Actions.
- CPU: Intel Xeon Platinum 8573C; 5 visible CPUs.
- Platform: Linux 6.18.64 x86_64, glibc 2.41.
- Python 3.13.5; NumPy 2.3.5; SciPy 1.17.0.
- BLAS: one thread.
- Three independent full runs per method; medians reported.

## Exact fingerprints

- Executed source SHA-256: \`f6175a4ed8fb8058b5d6b4c761c8842fa5d5868783f22b2a94a10c5c401ac864\`
- Input SHA-256: \`a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212\`
- Native result SHA-256: \`6c1857828e1df349db092ba45984093ab0028834f92198c0359012065c6db471\`

## Main results

- Age bins 2: FV median 0.0765081 s; Renewal Block Thomas median 0.0423097 s; speedup 1.8083x.
- Age bins 3: FV median 0.860098 s; Renewal Block Thomas median 0.375311 s; speedup 2.2917x.
- Block/dense relative solution differences: \(1.67\times10^{-14}\), \(2.51\times10^{-14}\).
- Maximum block residual: \(1.85\times10^{-13}\).
- Off-band maximum: exactly zero.
- Physical FV/Renewal differences: 0.6709%, 0.6699%.
- Peak RSS: 219024 KiB.

## Exact implementation

The source constructs the corrected probe-dependent right-hand side for each observation probe, extracts the exact interface-paired block bands, performs block Schur-complement elimination, solves all probe RHSs, and reconstructs the physical resolvent using the fixed initial-point first-hit kernel. It also solves each same RHS with dense LU to provide a direct algebraic equivalence check.
