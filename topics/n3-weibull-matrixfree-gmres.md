# Matrix-free banded Renewal GMRES feasibility test

## Purpose

Test a matrix-free action of the N=3 interface-paired block-tridiagonal Renewal source matrix. The global \(H\) is never assembled. The operator applies the three stored bands directly to a block vector, and GMRES is preconditioned by independent LU factorizations of the diagonal interface blocks (block Jacobi).

## Scope

This is a Krylov feasibility test, not yet a full resolvent benchmark. For each of the four spatial probe positions, four representative age-state RHS columns were solved. The complete set of \(d\) RHS columns per probe has not yet been processed.

## Results

| Joint age dimension d | Block size | GMRES iterations (range) | Max relative residual | Max difference vs Block Thomas |
|---:|---:|---:|---:|---:|
| 64 | 128 | 38--64 | \(4.96\times10^{-12}\) | \(1.58\times10^{-11}\) |
| 216 | 432 | 31--77 | \(4.90\times10^{-12}\) | \(2.51\times10^{-11}\) |

All GMRES convergence flags were zero. The operator applies only diagonal/lower/upper block products; no global \(H\) matrix is allocated.

## Timing

Across 16 representative RHS solves:
- d=64 GMRES solve time: 0.278 s.
- d=216 GMRES solve time: 0.943 s.

The setup and operator assembly are included in total runtime (0.380 s and 2.069 s respectively). The block-Jacobi preconditioner stores the diagonal blocks: 0.375 MiB for d=64 and 4.273 MiB for d=216.

For this small N=3 benchmark, the current GMRES prototype is not yet faster than direct Block Thomas. Its value is the matrix-free operator path and the ability to avoid materializing Schur complements. A stronger preconditioner and all-RHS batching are required before claiming a performance improvement.

## Reproducibility

- GMRES driver SHA-256: \`ca969611b2898ff04444a20f38fbcc24d05960c355a95017b2df1416f9c07fcf\`
- Matrix-free operator module SHA-256: \`0a07080c1c1ae920474e5912261d4247d8c1bfbf51f17e85c5c163de4a681226\`
- Block Thomas baseline SHA-256: \`564085f905010a8b0e3ad664aaf417cef6f12453b1d3de21ac244b959efef6cf\`
- Native result SHA-256: \`5c7ca704bf84cf2036e15f1428e29371643a7985b741a7c9a4b48cc6a3d7f5cb\`
- Archive SHA-256: \`22f479e78956501dc6cc16beaca77aa86608c16ebe136ba3e68ed1a03c1613b8\`

The next acceptance stage is to solve every RHS column, reconstruct all physical resolvents, verify non-negativity, and compare full memory/time against the exact Block Thomas solver.
