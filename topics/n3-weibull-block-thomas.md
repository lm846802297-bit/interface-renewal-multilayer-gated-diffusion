# N=3 Weibull Renewal solver: interface-paired Block Thomas benchmark

## Purpose

Replace the dense factorization of the N=3 Renewal source system with an interface-paired block Thomas solve. The two source points belonging to each interface are grouped into one block, giving N blocks of size \(2d\), where \(d\) is the joint age-state dimension.

## Exact structure

For the corrected N=3 source matrix, the maximum absolute entry outside the three block diagonals is exactly zero. The block sizes are 128 for d=64 and 432 for d=216.

The Block Thomas solution is compared against dense LU on the exact same assembled source matrix and each probe-dependent right-hand side.

## Results

| Age bins per physical gate state | d | Source unknowns | Block size | Direct FV median | Renewal Block Thomas median | FV/Renewal |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 64 | 384 | 128 | 0.07651 s | 0.04231 s | 1.81x |
| 3 | 216 | 1296 | 432 | 0.86010 s | 0.37531 s | 2.29x |

Three independent runs per method; medians reported. These are a fresh run of the same fixed N=3 input. Absolute wall times vary from the previous run, while the speedup is now measured with the Block Thomas implementation.

## Dense-LU equivalence and residuals

- Block off-band maximum: exactly zero.
- Block versus dense solution relative difference: \(1.67\times10^{-14}\) for d=64 and \(2.51\times10^{-14}\) for d=216.
- Maximum block-system relative residual: \(1.85\times10^{-13}\).
- Minimum physical Renewal resolvent entry: \(2.29\times10^{-6}\) for d=64 and \(1.64\times10^{-9}\) for d=216.
- Relative difference from the direct space-age FV solution remains 0.670--0.671%, unchanged from the dense Renewal calculation.

## Factorization timing

| d | Block factorization | Dense factorization |
|---:|---:|---:|
| 64 | 1.466 ms | 1.692 ms |
| 216 | 32.582 ms | 41.081 ms |

The source solve and physical reconstruction also agree to floating-point precision. The optimized implementation uses the same source matrix, same probe-dependent right-hand sides, and same Brownian first-hit reconstruction as the accepted corrected N=3 solver.

## Interpretation

The N=3 Block Thomas integration improves the end-to-end comparison to 1.81x and 2.29x over direct space-age FV at the tested age resolutions. This replaces the previous dense-source timings. The advantage is now present at both tested resolutions.

The method retains the joint age-state dimension and the \(2^N\) gate-state factor. The improvement comes from exploiting exact locality in interface direction, not from eliminating the gate configurations.

## Reproducibility

- Exact source: local file \`n3_weibull_block_thomas.py\`
- Source SHA-256: \`f6175a4ed8fb8058b5d6b4c761c8842fa5d5868783f22b2a94a10c5c401ac864\`
- Input SHA-256: \`a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212\`
- Native result SHA-256: \`6c1857828e1df349db092ba45984093ab0028834f92198c0359012065c6db471\`
- Platform: Linux 6.18.64 x86_64, Intel Xeon Platinum 8573C, Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, single-thread BLAS.
- Peak RSS: 219024 KiB.
