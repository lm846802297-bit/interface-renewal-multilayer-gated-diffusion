# End-to-end Block Thomas Renewal benchmark provenance

**Run date:** 2026-12-08  
**Execution:** local ChatGPT Linux container, CPU only  
**CPU:** Intel Xeon Platinum 8573C; 5 visible CPUs  
**Platform:** Linux 6.18.64, x86_64, glibc 2.41  
**Python:** 3.13.5  
**NumPy:** 2.3.5  
**SciPy:** 1.17.0  
**BLAS:** one thread  
**Timing:** five complete runs per method; median total wall time

## Exact source and inputs

- Executed solver source SHA-256: \`a1fcefc98206e4a5fcd7e5b5c924e1abc50d0c8eb27e840ad12fea8f4924805f\`
- Dense reference dependency SHA-256: \`42ce335e62ed4ef5e36034b7b1d1dfb379b2bf568a92fef744e5b0046e985336\`
- Input manifest SHA-256: \`44f3cd1ded20940c8d3caadc21c65adec6b3ba10894f626fa1b7f933d417694b\`
- Native result JSON SHA-256: \`05fbdc22043293acae7dd0a3af1f6faf25694a04aa7a8fa1033cd2f2fb8c22b5\`
- Compressed source archive SHA-256: \`262ffb019a0e48ed81f8cb3cf13c75e57083652a59deedf7e4c7d7e1e03ef421\`
- Compressed native result SHA-256: \`94f1312a901eb77c8b89921d857d7d31c4807062379e8b53d1ca6dd5888efffe\`

## Numerical acceptance

- Block off-band maximum: exactly zero by construction.
- Maximum block linear residual over N=2--8: \(3.62\times10^{-13}\).
- Maximum relative difference versus same-matrix dense batched solve, N=2--7: \(3.24\times10^{-13}\).
- Maximum relative difference versus independent legacy dense Renewal implementation, N=2--6: \(1.76\times10^{-12}\).
- Minimum sampled physical resolvent entry remains positive for all N=2--8.

## Timing interpretation

The end-to-end timer includes analytic Green/FPT kernel and block-band assembly, factorization, one batched solve for all layer probes, and physical resolvent reconstruction. Dense LU uses the same block bands converted to a dense coefficient matrix and the same batched right-hand sides. The independent legacy implementation is an additional solution cross-check, not the primary timing comparator.

The block method is not uniformly faster at small N. It gives a measured 1.25--1.40x speedup at N=5--7. Dense N=8 was not run. This is the measured end-to-end result; the coefficient-only timing advantage should not be substituted for it.
