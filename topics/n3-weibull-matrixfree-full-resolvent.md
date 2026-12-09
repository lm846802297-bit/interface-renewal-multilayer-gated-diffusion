# Full-resolvent matrix-free GMRES test with block Gauss-Seidel preconditioning

## Scope

This run advances the previous representative-column GMRES feasibility test to every nonzero age-state RHS column for all four spatial observation probes. The matrix-free operator applies only the diagonal, lower, and upper interface blocks. No global source matrix \(H\) is formed.

The preconditioner is forward block Gauss-Seidel:
\[
P=D+L,\qquad P^{-1}r
\]
is applied by a forward block substitution using LU factorizations of the diagonal blocks. This is stronger than block Jacobi while remaining cheaper than exact block-tridiagonal elimination.

## Full RHS coverage

| Age bins per physical gate state | Joint age dimension | RHS columns solved | GMRES iterations (min/median/max) | Maximum residual |
|---:|---:|---:|---:|---:|
| 2 | 64 | 256 / 256 | 15 / 21 / 26 | \(9.91\times10^{-11}\) |
| 3 | 216 | 864 / 864 | 11 / 22 / 31 | \(9.99\times10^{-11}\) |

All GMRES convergence flags are zero.

## Complete physical resolvent reconstruction

All four probe resolvent matrices were reconstructed from the GMRES source solutions and compared with both the accepted exact Block Thomas implementation and direct space-age FV.

| Age dimension | GMRES vs Block Thomas | GMRES vs direct FV | Minimum GMRES entry |
|---:|---:|---:|---:|
| 64 | \(4.16\times10^{-11}\) | 0.6709% | \(2.2868\times10^{-6}\) |
| 216 | \(4.91\times10^{-11}\) | 0.6699% | \(1.6441\times10^{-9}\) |

The complete reconstructed resolvents remain positive. The direct-FV difference is unchanged from the exact Block Thomas result at the displayed precision.

## Runtime and memory

| Age dimension | GMRES solve time (all RHS) | Whole validation run | Peak RSS |
|---:|---:|---:|---:|
| 64 | 1.603 s | 1.788 s | 120.8 MiB |
| 216 | 24.122 s | 26.322 s | 217.1 MiB |

The whole validation run also constructs the reference Block Thomas resolvent and direct FV comparison, so the GMRES solve-time column is the relevant iterative-solver cost.

For comparison, the previous exact Block Thomas end-to-end Renewal medians were 0.0423 s and 0.3753 s. Thus this GMRES implementation is substantially slower at N=3. Its benefit is a complete matrix-free solve and a lower peak RSS in this run, not speed.

## Interpretation

The full physical resolvent has now passed the matrix-free GMRES reconstruction check for every nonzero age-state RHS column at both tested age dimensions. This closes the completeness gap in the earlier Krylov feasibility test.

The forward block Gauss-Seidel preconditioner reduces the iteration counts relative to block Jacobi. However, GMRES remains much slower than exact Block Thomas for N=3. For this small interface count, the direct block factorization is the preferred solver. Matrix-free Krylov should be retained as a scalability route for larger N or larger age dimensions, where dense Schur-block storage becomes limiting.

## Reproducibility

- All-RHS driver SHA-256: \`6fae6f08ba1d98dace977882d5d13387c352d9e576a8d0b6ec0cc5a9bcd5c971\`
- Full-resolvent driver SHA-256: \`0f02e8f172b2fb189c7eb8cd75f22add2cd9aec1bb9ce326f21656814a4ddec6\`
- Matrix-free operator module SHA-256: \`0a07080c1c1ae920474e5912261d4247d8c1bfbf51f17e85c5c163de4a681226\`
- Fixed model input SHA-256: \`a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212\`
- All-RHS timing result SHA-256: \`dc52f6c47d7508ab093ece0a061d97495a8254990de14412378427f8d305b224\`
- Full-resolvent result SHA-256: \`e77a9d17ba7b4a917836a247782117af7995f2902fd625aaaef4eb500684fdd6\`

Execution was local CPU-only, with single-thread BLAS. No GitHub Actions runner was used.
