# Full-resolvent matrix-free GMRES provenance

## Environment

- Execution: local ChatGPT Linux container, CPU-only.
- Platform: Linux 6.18.64 x86_64, glibc 2.41.
- CPU: Intel Xeon Platinum 8573C; 5 visible CPUs.
- Python 3.13.5; NumPy 2.3.5; SciPy 1.17.0.
- BLAS threads: 1.
- GMRES: rtol=1e-10, atol=1e-13, restart=60, maxiter=250.
- Preconditioner: forward block Gauss-Seidel \(P=D+L\), diagonal blocks LU-factored once.

## Fingerprints

- All-RHS driver SHA-256: \`6fae6f08ba1d98dace977882d5d13387c352d9e576a8d0b6ec0cc5a9bcd5c971\`
- Full-resolvent driver SHA-256: \`0f02e8f172b2fb189c7eb8cd75f22add2cd9aec1bb9ce326f21656814a4ddec6\`
- Matrix-free operator module SHA-256: \`0a07080c1c1ae920474e5912261d4247d8c1bfbf51f17e85c5c163de4a681226\`
- Fixed input SHA-256: \`a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212\`
- All-RHS result SHA-256: \`dc52f6c47d7508ab093ece0a061d97495a8254990de14412378427f8d305b224\`
- Full-resolvent result SHA-256: \`e77a9d17ba7b4a917836a247782117af7995f2902fd625aaaef4eb500684fdd6\`

## Acceptance

- Solved every nonzero RHS column for all four probes: 256/256 at d=64 and 864/864 at d=216.
- All GMRES flags zero.
- Maximum relative residual below \(1.0\times10^{-10}\).
- Full physical resolvent relative difference from exact Block Thomas below \(5.0\times10^{-11}\).
- All reconstructed entries positive.
- Direct FV relative difference remains approximately 0.67%.

## Resource records

- d=64: GMRES solve 1.6035 s; total validation 1.7879 s; peak RSS 123664 KiB.
- d=216: GMRES solve 24.1219 s; total validation 26.3217 s; peak RSS 222264 KiB.

The all-RHS script separately records 256 and 864 successful solves. The full-resolvent script independently reconstructs the complete physical resolvents and compares them with both Block Thomas and direct FV.

## Interpretation

The full GMRES route is numerically complete for the tested N=3 models. It is slower than exact Block Thomas at this N. The direct block solver remains the production choice for N=3; matrix-free GMRES is a candidate for larger interface counts or age dimensions.
