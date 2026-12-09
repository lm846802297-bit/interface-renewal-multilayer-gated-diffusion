# Matrix-free GMRES prototype provenance

- Execution: local ChatGPT Linux CPU, no CI.
- Platform: Linux x86_64; Python 3.13; NumPy/SciPy.
- BLAS threads: 1.
- Tested N=3; joint age dimensions 64 and 216; block sizes 128 and 432.
- All four spatial probe positions; four selected age-state RHS columns per probe. Full RHS column sweep not yet run.
- GMRES rtol=1e-13, atol=1e-14, restart=50, maxiter=500; block-Jacobi preconditioner.

## SHA-256

- GMRES driver: \`ca969611b2898ff04444a20f38fbcc24d05960c355a95017b2df1416f9c07fcf\`
- Matrix-free operator module: \`0a07080c1c1ae920474e5912261d4247d8c1bfbf51f17e85c5c163de4a681226\`
- Block Thomas reference: \`564085f905010a8b0e3ad664aaf417cef6f12453b1d3de21ac244b959efef6cf\`
- Fixed model input: \`a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212\`
- Native result: \`5c7ca704bf84cf2036e15f1428e29371643a7985b741a7c9a4b48cc6a3d7f5cb\`
- Archive: \`22f479e78956501dc6cc16beaca77aa86608c16ebe136ba3e68ed1a03c1613b8\`

## Results

- d=64: maximum residual \(4.96\times10^{-12}\); maximum relative difference from Block Thomas \(1.58\times10^{-11}\); all GMRES flags zero.
- d=216: maximum residual \(4.90\times10^{-12}\); maximum relative difference from Block Thomas \(2.51\times10^{-11}\); all GMRES flags zero.

This is an operator-action/Krylov feasibility test. It is not a complete physical resolvent benchmark because only four selected age-state RHS columns per probe were solved. The next acceptance stage must solve every RHS column and reconstruct all probe resolvents.
