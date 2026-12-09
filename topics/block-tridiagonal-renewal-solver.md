# Interface-paired Block Thomas solver for the renewal system

## Result

The \(2N\)-source renewal system is exactly block tridiagonal after grouping the left/right source points belonging to each interface. Each block has dimension \(2M\times2M\), \(M=2^N\).

The specialized block Thomas solver has been implemented and validated against dense LU and sparse SuperLU.

| N | M | Unknowns | Block Thomas (ms) | Dense LU (ms) | Sparse LU (ms) | Dense/block speedup | Sparse/block speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 16 | 0.152 | 0.044 | 0.177 | 0.29x | 1.16x |
| 3 | 8 | 48 | 0.175 | 0.092 | 0.392 | 0.52x | 2.25x |
| 4 | 16 | 128 | 0.901 | 1.241 | 0.749 | 1.38x | 0.83x |
| 5 | 32 | 320 | 2.825 | 5.517 | 7.088 | 1.95x | 2.51x |
| 6 | 64 | 768 | 18.545 | 37.743 | 47.232 | 2.04x | 2.55x |
| 7 | 128 | 1792 | 147.179 | — | 377.906 | — | 2.57x |
| 8 | 256 | 4096 | 1029.901 | — | 3805.785 | — | 3.70x |

Times are medians of five runs, CPU-only, with BLAS limited to one thread. Dense LU was limited to N<=6 because larger dense matrices were not included in this run.

## Numerical equivalence

- Exact off-band block maximum: zero.
- Maximum relative block-vs-dense solution difference for N<=6: \(3.92\times10^{-14}\).
- Maximum relative block-vs-sparse solution difference for N<=8: \(8.12\times10^{-14}\).
- Maximum relative block residual: \(3.49\times10^{-13}\).

## Interpretation

For small N, optimized dense LU remains competitive. From N=5 onward, block Thomas is about 1.95--2.04 times faster than dense LU in this implementation. Against sparse SuperLU, it is 2.5--3.7 times faster for N=5--8.

The algorithm reduces interface-direction factorization work from dense \(O(N^3M^3)\) to block-tridiagonal \(O(NM^3)\), while retaining the \(M=2^N\) gate-state factor. It therefore removes an additional polynomial factor in the number of interfaces, not the exponential gate-configuration factor.

## Next implementation improvement

The current Block Thomas prototype stores dense \(2M\times2M\) blocks. The next optimization is to exploit internal gate-state tensor/spectral structure within each block, and to add a switching-age representation for Weibull \(k>1\).
