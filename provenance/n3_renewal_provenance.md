# N=3 renewal validation provenance

**Run date:** 2026-12-07  
**Repository branch:** research/multilayer-stochastic-gated-interfaces  
**Model:** four heterogeneous diffusion layers, three independent Markov-gated internal interfaces, eight gate configurations.

## 1. Exact source fingerprints

| Executed source | SHA-256 | Git blob SHA |
|---|---|---|
| code/validate_n3_renewal.py | 5f83fad5c21c2ea6e8810a64eca18c806993f9d91aabbc2e5ff0fba9d181faa3 | 0f703702b17410e23da87e9b90e26bc65fc7a2b8 |
| code/compare_n3_renewal_to_fv.py | 6edae23cea331ec1e75c0afb38f365282897ba8aa7430f0b7dc996f05d84faa0 | cbf320e140b14918cf7238fc1fbe265de0bd56fa |

## 2. Inputs and native outputs

| Artifact | SHA-256 |
|---|---|
| Renewal input manifest | 5124df0ded577dae778f4b82af70cde5fdd88defb364cc5cfddc81804106d337 |
| FV comparison input manifest | f482d36c063ea09360654d8076d69fae0289550c4b7524d1fcf2db772e64f603 |
| Native n3_renewal_validation.json | 4625d2259c6156fb1a50b844af06f8e70e6c8c5bfb1bab1b965e94a1a8cc77a0 |
| Native n3_renewal_fv_comparison.json | 380121dc29db044ce9bb31482646eb63b2b6f5d89ee581e97d0797b0ff3b3673 |

The JSON files preserve the numerical values, mesh/offset scans, diagnostics, and runtime metadata. The source files are archived byte-for-byte with the Git blob identifiers above.

## 3. Runtime environment

- Environment: ChatGPT Linux container
- Platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Execution: CPU only

Reproduction commands:

~~~bash
python code/validate_n3_renewal.py
python code/compare_n3_renewal_to_fv.py
~~~

## 4. Model parameters

\[
(a_0,a_1,a_2,a_3,a_4)=(0,0.25,0.50,0.75,1),
\]

\[
(D_1,D_2,D_3,D_4)=(0.70,1.20,0.50,1.00).
\]

\[
(\alpha_1,\alpha_2,\alpha_3)=(1.30,0.60,0.90),
\qquad
(\beta_1,\beta_2,\beta_3)=(0.80,1.10,0.40).
\]

The Laplace parameter is \(s=0.70\). Gate-state order is

\[
(CCC,CCO,COC,COO,OCC,OCO,OOC,OOO).
\]

## 5. Full 384-dimensional versus reduced 48-dimensional system

The full vectorized system has dimension

\[
2N(2^N)^2=6\times64=384.
\]

The row-factorized system has dimension

\[
2N2^N=6\times8=48,
\]

with eight right-hand sides. The same reduced matrix is used for all current gate-state rows.

At four spatial probes and two offsets, the maximum absolute difference between the source matrices from the two formulations was

\[
6.47\times10^{-14}.
\]

The gate generator had column-sum residual below \(3.4\times10^{-16}\), and the tensor spectral projectors reconstructed the generator with infinity-norm residual \(1.61\times10^{-15}\).

## 6. Renewal mass and positivity

For \(s=0.7\), the target integrated resolvent mass for every initial gate configuration is

\[
1/s=1.4285714285714286.
\]

| \(\epsilon\) | Maximum mass residual | Minimum sampled resolvent entry |
|---:|---:|---:|
| 0.02 | \(6.02\times10^{-14}\) | \(3.12\times10^{-5}\) |
| 0.01 | \(1.20\times10^{-13}\) | \(3.02\times10^{-5}\) |

All eight initial gate states were checked.

## 7. Independent finite-volume comparison

The finite-volume code independently assembles the spatial/gate generator. At each internal face:

- open gate: harmonic Fick conductance
  \[
  g=\left(\frac{h}{2D_-}+\frac{h}{2D_+}\right)^{-1};
  \]
- closed gate: zero conductance.

The four meshes were \(h=0.01,0.005,0.0025,0.00125\). The initial point mass at \(x_0=0.1325\) was linearly distributed to the two nearest cell centers. Full \(8\times8\) resolvent matrices were compared at six spatial probes.

Finite-volume mesh refinement, maximum relative difference from the finest mesh:

| \(h\) | Maximum probe difference |
|---:|---:|
| 0.01 | \(4.07\times10^{-5}\) |
| 0.005 | \(6.73\times10^{-6}\) |
| 0.0025 | \(2.35\times10^{-6}\) |
| 0.00125 | reference |

Across these meshes, the maximum total-mass residual was \(4.45\times10^{-12}\), the maximum generator column-sum residual was \(1.75\times10^{-10}\), and the minimum finite-volume resolvent entry was positive.

Renewal-to-FV maximum relative Frobenius errors:

| \(\epsilon\) | Maximum relative error |
|---:|---:|
| 0.01 | \(3.6283\times10^{-2}\) |
| 0.005 | \(1.7855\times10^{-2}\) |
| 0.0025 | \(8.8572\times10^{-3}\) |
| 0.00125 | \(4.4112\times10^{-3}\) |

A log-log fit gives empirical offset slope

\[
p_{\rm emp}=1.0131545.
\]

This is consistent with first-order offset convergence for this benchmark.

## 8. Acceptance status

**Passed:**

1. The eight-state gate generator has the expected tensor-product spectrum.
2. The full 384-dimensional system and reduced 48-dimensional system agree to double-precision roundoff at the tested probes.
3. All eight initial gate configurations satisfy the renewal mass identity to \(1.2\times10^{-13}\).
4. The sampled renewal and finite-volume resolvents are positive.
5. The finite-volume generator conserves mass.
6. The independent FV resolvent comparison shows first-order convergence as \(\epsilon\) decreases.

**Not established by this numerical run:**

- a time-domain inverse-Laplace comparison;
- a Monte Carlo trajectory comparison;
- uniform-in-space error bounds for N=3;
- parameter-uniform conditioning estimates as N increases.

The N=3 benchmark verifies the algebraic reduction and numerical consistency of the finite-offset renewal system. The fixed-s analytical limit theorem is recorded separately; this run is an independent numerical test of its N=3 implementation.
