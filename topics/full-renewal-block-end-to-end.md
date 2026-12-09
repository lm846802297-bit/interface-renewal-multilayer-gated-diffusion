# End-to-end batched Renewal solver: Block Thomas versus dense LU

## Purpose

Integrate the interface-paired Block Thomas factorization into the complete Renewal resolvent calculation. The test assembles the source-point system from analytic layer Green and first-passage kernels, batches all layer-probe right-hand sides, solves them, and reconstructs the physical resolvent matrices.

## Fixed model

- Independent two-state Markov gates (Weibull \(k=1\)).
- \(N=2,\ldots,8\), \(N+1\) equal layers, reflecting exterior boundaries.
- \(s=0.7\), \(\epsilon/L=0.01\).
- \(D\) cycles through \((0.70,1.20,0.50,1.00)\).
- \(\alpha\) cycles through \((1.30,0.60,0.90)\); \(\beta\) through \((0.80,1.10,0.40)\).
- Initial point at 31% of the first layer; one resolvent probe at 69% of each layer.
- Five complete runs; median total wall time; BLAS limited to one thread.

## Results

| N | Renewal unknowns \(2N2^N\) | Block Thomas total (s) | Dense LU total (s) | Dense/block speedup | Max block residual |
|---:|---:|---:|---:|---:|---:|
| 2 | 16 | 0.001191 | 0.000887 | 0.745x | \(1.98\times10^{-14}\) |
| 3 | 48 | 0.001828 | 0.001855 | 1.014x | \(5.25\times10^{-14}\) |
| 4 | 128 | 0.004789 | 0.004568 | 0.954x | \(6.58\times10^{-14}\) |
| 5 | 320 | 0.013539 | 0.016985 | 1.254x | \(1.13\times10^{-13}\) |
| 6 | 768 | 0.057542 | 0.078738 | 1.368x | \(1.45\times10^{-13}\) |
| 7 | 1792 | 0.363636 | 0.509880 | 1.402x | \(2.22\times10^{-13}\) |
| 8 | 4096 | 2.695292 | not run | — | \(3.62\times10^{-13}\) |

The Block Thomas and dense solvers agree on the complete physical probe resolvents:
- Same-matrix batched comparison, \(N=2\ldots7\): maximum relative difference \(3.24\times10^{-13}\).
- Independent legacy dense Renewal implementation, \(N=2\ldots6\): maximum relative difference \(1.76\times10^{-12}\).
- Every sampled resolvent entry is positive.

## Interpretation

The full end-to-end result is more nuanced than the coefficient-matrix-only benchmark. For small \(N\), optimized dense LU is competitive. Block Thomas becomes faster from \(N=5\), with measured speedups of 1.25--1.40 for \(N=5,6,7\). At \(N=8\), the block method completes the full resolvent evaluation in 2.70 s; a dense reference was not run.

The block algorithm therefore provides a real but moderate end-to-end gain in this Python/SciPy implementation. The larger asymptotic gain in interface-direction factorization is not fully realized because analytic kernel assembly and per-probe reconstruction remain significant costs. The gate-state factor \(2^N\) is retained.

## Reproducibility

- Exact executed source SHA-256 and dependency SHA-256 are in the provenance record.
- Fixed input manifest and native JSON results are archived.
- The source archive contains the exact executed solver and its reference dependency.
- All computations were performed locally on CPU; no GitHub Actions runner was used.
