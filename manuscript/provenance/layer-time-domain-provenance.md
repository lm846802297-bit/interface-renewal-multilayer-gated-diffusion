# Time-domain layer occupation provenance

## Scientific task and method

Compute \(P_j(t)\), the probability that the particle occupies diffusion layer \(j\) at time \(t\), from the layer-integrated Renewal resolvent. The complex Laplace-domain source system is solved with interface-paired block-tridiagonal elimination. At each Talbot node, the same source coefficient matrix is used for all \(N+1\) integrated layer right-hand sides. The contracted observable is evaluated for the stationary product age law and all deterministic gate configurations with each age in its first age bin.

The fixed Talbot inversion uses degree 16 for the primary data. Degree 12 at selected times checks contour-order convergence. Both \(\epsilon/\ell=0.01\) and \(0.005\) use degree 16 for the time-series Richardson extrapolation. At \(t=12\), a separate offset scan at \(0.01,0.005,0.0025\), all at degree 16, checks the zero-offset equilibrium recovery.

An independent direct finite-volume generator is evolved with \(e^{tA}\) using `scipy.sparse.linalg.expm_multiply`, with 4 and 8 spatial cells per layer. The FV comparison shares the same age generator as the Renewal calculation, and independently checks the spatial discretization and layer integration.

## Inputs

Input manifest SHA-256: `482b86b595f1218d3859d39efa94840bbd1f2a8eee19fd0521dff96dc7a2fd5a`.

- N=2: \(D=(0.7,1.2,0.5)\), \((k_C,\tau_C)=(1.5,0.8)\), \((k_O,\tau_O)=(1.8,1.1)\), 3 equal-width layers.
- N=3: \(D=(0.7,1.2,0.5,1.0)\), \((k_C,\tau_C)=(1.4,0.8)\), \((k_O,\tau_O)=(1.8,1.05)\), 4 equal-width layers.
- Unit total interval; reflecting outer boundaries.
- Initial particle position: \(x_0=0.31\ell\) in the first layer.
- Time samples: `[0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 12.0]`.
- Primary age grids: N=2: 6 bins per gate state; N=3: 3 bins per gate state. Coarser grids 4 and 2 are retained for refinement comparisons.
- Talbot degrees: 12 and 16.
- Restart offsets: \(\epsilon/\ell=0.01,0.005\) for the full time series; \(0.0025\) at \(t=12\).
- Direct FV: 4 and 8 spatial cells per layer.

## Source fingerprints

The exact local execution sources and outputs are identified by SHA-256. These are the byte-level fingerprints of the calculation archived in the local reproducibility package.

- Main executed solver: `layer_time_domain.py`, SHA-256 `71f30542a78f509a8d163916a93372a2eee54a7e19a7aa09dc6caacf8f622eb1`.
- Single-point runner: `run_one.py`, SHA-256 `a8e67599d9ae615a3c10bebd6f2eab6c0ad709b44a8064fd8a59e925057d833e`.
- FV runner: `run_fv.py`, SHA-256 `0727c1e7011bc79a8ea21fc0f6b2cd62511aea15a85c55cbb3b55a5552a5f30e`.
- Results/figure assembler: `analyze_results.py`, SHA-256 `0be9e14c51b94b60cd188c06c849131c73df4597d8ec44f6a9383d36798abd4e`.
- Plotting source: `plot_transient_layer_occupation.py`, SHA-256 `50ab69bffe3834386adc4d7aaba1338e6d458ed5fe05b1f55e70ae99b7d542d2`.
- Compact-data plotting source: `plot_layer_time_domain.py`, SHA-256 `05142029c48d178fdfb4aae220b482a8717d96e05b614e57680880119de33444`.
- Packaging/provenance builder: `update_archive.py`, SHA-256 `8f119f4b4fac64c21e88ff032cbdb7ebaf9901cf6a7073de1f55064f6ea1b0b4`.
- Input manifest: `layer_time_domain_inputs.json`, SHA-256 `482b86b595f1218d3859d39efa94840bbd1f2a8eee19fd0521dff96dc7a2fd5a`.
- Aggregated numerical result: `layer_time_domain_results.json`, SHA-256 `ed65920eeb3f06e702ecec03f581f396b93ddfe2a8dfa71725bcb5f306450749`.
- Native arrays: `layer_time_domain_native.npz`, SHA-256 `cc29e10c41b29ea17514614c7ec51a6f6a92567a07f6cd0c690cc72b18c93efd`.
- Long-form data: `transient_layer_occupation.csv`, SHA-256 `19e8203d79677c60cb5726891f5fa6898c0ae3d2f517e55ab9b5f2ec49941c55`.
- Compact curve data: `layer_time_domain_curve_data.json`, SHA-256 `8c10feed35448e937cf79bae0780fe6ba8381a41689381b8c77d7bff1864bdd1`.

## GitHub branch references

The following repository objects are the reproduction copies committed on `manuscript/full-paper-integration`. Git blob IDs identify the exact repository bytes; the SHA-256 fingerprints above identify the exact local execution artifacts preserved in the reproducibility package.

- `manuscript/code/layer_time_domain.py`: portable repository copy, Git blob `402088b60da07f31e37e433e4080872aa05e60e9`.
- `manuscript/code/run_layer_time_domain_point.py`: Git blob `3e7f328b5673dcc29f036d386af9135c6fbe5dfa`.
- `manuscript/code/run_layer_time_domain_fv.py`: Git blob `c236c6463bcfc2ed5c3bc66eca903cb912c0569c`.
- `manuscript/plotting/plot_layer_time_domain.py`: Git blob `011fb424defc656035c044572152da1d9c99522e`.
- `manuscript/figure-data/layer-time-domain-curve-data.json`: Git blob `6881a0fb905007380ac20dbfb094d39bcc707d53`.
- `manuscript/provenance/layer-time-domain-inputs.json`: Git blob `641d126a857f7a5369683bc4c5121e29712ab34d`.
- `manuscript/provenance/layer-time-domain-summary.md`: Git blob `8d66cd4fcd45abdc870e93a61cfc9043f951e404`.

The complete local reproducibility package retains the exact executed source bytes, native NPZ arrays, full run JSON records, and generated figures. The repository copy uses script-relative output directories and repairs the line-ending corruption in the repository upload; these changes do not alter the numerical algorithms or the archived execution fingerprints. The GitHub source files provide the repository-side reproduction implementation and plotting entry points.

## Runtime environment

- Execution: local ChatGPT Linux CPU environment; no GitHub Actions used.
- OS/platform: `Linux-6.18.64-x86_64-with-glibc2.41`.
- CPU: AMD EPYC 9V74 80-Core Processor; 5 CPUs visible to the process.
- Python: `3.13.5`; NumPy `2.3.5`; SciPy `1.17.0`.
- BLAS: OpenBLAS, 5 threads.

## Acceptance results

### N=2

- Talbot degree-16 mass error: 1.702e-11; Richardson-curve mass error: 3.708e-11.
- Minimum Talbot-16 occupation value: 1.720700e-03; minimum Richardson value: 1.719105e-03.
- Maximum degree-12/16 relative difference: 1.579e-08.
- Maximum Renewal versus direct FV(8 cells) relative curve difference: 0.2373%.
- Maximum Richardson-extrapolated Renewal versus direct FV(8 cells) difference: 0.0812%.
- Maximum direct-FV 4-to-8-cell difference: 0.1328%.
- Maximum age-grid change across all tested initial conditions: 3.2342%.
- Source residual at \(s=0.8+0.2i\): 1.527e-13; matrix mass-identity residual: 1.821e-13.
- Direct FV mass error: 6.173e-13.

### N=3

- Talbot degree-16 mass error: 4.143e-11; Richardson-curve mass error: 2.947e-11.
- Minimum Talbot-16 occupation value: 8.547919e-05; minimum Richardson value: 8.438390e-05.
- Maximum degree-12/16 relative difference: 1.691e-08.
- Maximum Renewal versus direct FV(8 cells) relative curve difference: 0.2523%.
- Maximum Richardson-extrapolated Renewal versus direct FV(8 cells) difference: 0.0502%.
- Maximum direct-FV 4-to-8-cell difference: 0.1002%.
- Maximum age-grid change across all tested initial conditions: 3.3215%.
- Source residual at \(s=0.8+0.2i\): 2.456e-13; matrix mass-identity residual: 4.229e-13.
- Direct FV mass error: 2.685e-12.

## Additional age-resolution diagnostic

N=2 at \(t=1\), \(\epsilon/\ell=0.01\), degree 16: 6-to-8 age-bin relative change is 1.0067% for the stationary product initial law and 2.2920% across all five initial conditions. N=3 age-grid refinement beyond 3 bins per state is not included in this run set.

## Interpretation and remaining numerical refinement

The sampled time-domain profiles, Talbot-order comparison, probability conservation, positivity, and direct-FV spatial comparison pass the fixed checks. The main remaining numerical refinement is age resolution, particularly for deterministic gate-age initial conditions. This affects the precision of the transient curves and is kept distinct from the verified spatial Renewal reduction and probability-conservation identities.

## Third-offset first-order convergence check

The additional targeted check evaluates the stationary-initial layer-occupation vector at \(t=1\) for three offsets, \(\epsilon/\ell=0.01,0.005,0.0025\), with Talbot degree 16. Within each N model, the same discretized stationary product age law and the same initial particle position \(x_0=0.31\ell\) are used at all offsets.

- N=2 (six age bins per gate state): full-vector difference ratio 2.0101516233; deepest-layer difference ratio 2.0118086113; successive Richardson-estimate relative difference \(5.6902\times10^{-6}\).
- N=3 (three age bins per gate state): full-vector difference ratio 2.0108362053; deepest-layer difference ratio 2.0098664176; successive Richardson-estimate relative difference \(6.3110\times10^{-6}\).
- Maximum probability-mass errors over all initial gate configurations: \(8.34\times10^{-12}\) (N=2) and \(2.17\times10^{-11}\) (N=3).

The full vectors at all three offsets and all deterministic initial gate configurations are stored in offset_convergence_native.npz; the machine-readable summary is offset-convergence-results.json.

Source and run fingerprints:
- Solver Git blob SHA-1: 402088b60da07f31e37e433e4080872aa05e60e9.
- Solver SHA-256: 8c29397ae49bb994d6e1f6b94ee36ef706de0ba6caedea49c9a12579f3f33655.
- Runner SHA-256: 966c5975e8b83719be00e48c8ecce50e165c05dbe12073aeb64f80a7e98fe83f.
- Input manifest SHA-256: 3ef34b95f53136126bc4b614faaacaa25345da89c8feb9e3323f3c2eb21bb91b.
- Native JSON SHA-256: f1a6f10f12825b49bcfc6152c3ac27596a29eacaff04a39dc9773957e3416ae1.
- Native NPZ SHA-256: 270db3af89b82ae536377af4636b2916033f3836394400ba121f414f2660d9e6.
- Environment: Linux x86_64, Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, OpenBLAS single-threaded.

All predeclared acceptance checks pass. This is a pointwise order check at the common reference time \(t=1\); it supports the first-order Richardson estimate used for the sampled curves.

