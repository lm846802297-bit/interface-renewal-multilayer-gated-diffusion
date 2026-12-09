# N=2 boundary-matrix verification

This record independently checks the four physical gate configurations CC, CO, OC, and OO for a three-layer/two-interface system.

## Acceptance checks

1. Generic edge-by-edge assembly agrees with the four explicit matrices in the manuscript.
2. The low-frequency coefficients of the internal and outer-edge transfer factors agree with their symbolic expansions.
3. The configuration Laplacian and finite-epsilon capacity matrix are symmetric in the stated positive weighted inner product.
4. The Laplacian is nonnegative and the capacity matrix is positive definite.
5. Sampled sector points have nonsingular boundary matrices.
6. High-frequency rows are strictly diagonally dominant in the declared sector and parameter sample.

## Exact source and inputs

- Source: `verify_n2_boundary_matrix.py`
- Source SHA-256: `876e1b5974803b9dbf97ddfe9847051519da2d4fc407e5fd1d6775dd97bb228e`
- Input: `inputs.json`
- Input SHA-256: `1429a43d4e043b0fb63da7f55f0b4fcd43a85ba5ed14de590dba735bf3d77441`
- Native result: `results.json`
- Native result SHA-256: `541ffcbf42e3581f19eac3bc6b39dcb7f8253710a2e3aaf518dd54c2149e96ee`

## Environment

- Python 3.13.5
- NumPy 2.3.5
- SymPy 1.14.0
- Linux x86_64, glibc 2.41

## Results

- All four explicit matrices agree with generic edge assembly exactly at the sampled complex frequencies (maximum absolute discrepancy (0)).
- All three symbolic (k^2) coefficient identities pass.
- Weighted symmetry errors for (L_g) and (C_{g,epsilon}) are below (2.3\times10^{-16}).
- The limiting capacity matrices are positive definite in all four configurations; the smallest sampled eigenvalue is (0.1123456790).
- The minimum sampled finite-epsilon capacity eigenvalue is (0.1075767196).
- All 700 sampled sector matrices are nonsingular; the smallest sampled singular value is (3.0345841711\times10^{-11}).
- All 1680 high-frequency row tests pass; the smallest diagonal-dominance margin is (0.0058650858).
- The finite-epsilon low-frequency expansion residual divided by (|s|^2) remains bounded in the declared sample.

This is an independent finite-dimensional consistency check. The analytic proof in Section 5.8 establishes the general finite-(N) result; the sampled checks do not replace that proof. No stochastic transport scan or new physical benchmark was run.
