# Numerical provenance: two-gate renewal system

**Run date:** 2026-12-07  
**Repository branch:** research/multilayer-stochastic-gated-interfaces  
**Purpose:** verify the finite-\(\epsilon\) matrix renewal algebra and compare its resolvent with an independently assembled finite-volume discretization of the target switching-diffusion PDE.

## 1. Source and output fingerprints

| Artifact | SHA-256 |
|---|---|
| code/validate_two_gate_renewal.py | 9fb4e7f8022473857aa943c108c330bd8794a4a6378c72d42276fb89c6bab98c |
| data/two_gate_renewal_validation.json | f36929639469cb3db7f5e9a7bdf3a10f979c73ac887e3b97214170c5d38aae44 |
| code/compare_renewal_to_fv.py | b5c9eb4035b29ff07c10bcc4b804f95d34f60109716a85797e1ac7c72d35aa2d |
| data/renewal_fv_comparison.json | 4abbb4a20a9d190737d2404a4b06073607b50747e31b8f98e67c802d5eb5a27e |

Input fingerprints:

- Finite-\(\epsilon\) renewal benchmark: e3f36d5fe45f09d7b068c3f2a0b3b96aa5d774511c4684a81d5b28d6f968c145
- Renewal/PDE comparison benchmark: 36aa63cea254db99e881de8f9f80b4d85033c676cd21f12c96eccf5de823c81a

The archived code and JSON outputs preserve the executed source and native output bytes.

## 2. Runtime environment

- Environment: ChatGPT Linux container
- OS/platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: INTEL(R) XEON(R) PLATINUM 8573C
- Visible CPUs: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Execution: CPU only

Commands:

~~~bash
python code/validate_two_gate_renewal.py
python code/compare_renewal_to_fv.py
~~~

## 3. Fixed model parameters

\[
(a_0,a_1,a_2,a_3)=(0,0.4,0.7,1),
\qquad (D_1,D_2,D_3)=(0.7,1.2,0.5).
\]

\[
(\alpha_1,\beta_1)=(1.3,0.8),
\qquad
(\alpha_2,\beta_2)=(0.6,1.1).
\]

Laplace parameter \(s=0.7\); gate-state order \((CC,CO,OC,OO)\).

## 4. Finite-\(\epsilon\) renewal algebra check

- Offsets: \(\epsilon=0.04,0.02,0.01\).
- Four restart source points: \(a_1-\epsilon,a_1+\epsilon,a_2-\epsilon,a_2+\epsilon\).
- Four \(4\times4\) matrix-valued source resolvents are assembled into a \(64\times64\) linear system at each spatial quadrature point.
- Matrix functions are evaluated using the four tensor-product spectral projectors of the Kronecker-sum gate generator.
- Spatial integration uses 36-point Gauss–Legendre quadrature on segments split at every restart source and the initial point.

Results:

| \(\epsilon\) | Maximum total-mass residual | Minimum sampled resolvent entry |
|---:|---:|---:|
| 0.04 | \(6.44\times10^{-15}\) | \(6.19\times10^{-5}\) |
| 0.02 | \(4.86\times10^{-14}\) | \(5.94\times10^{-5}\) |
| 0.01 | \(5.37\times10^{-14}\) | \(5.82\times10^{-5}\) |

For every one of the four initial gate basis states,

\[
\mathbf 1^T\int_{a_0}^{a_3}
\mathsf R^{(\epsilon)}(x,s\mid x_0)\,dx
=\frac1s\mathbf 1^T
\]

to the residuals shown. All sampled resolvent entries were positive.

## 5. Independent finite-volume cross-check

The finite-volume code independently assembles the spatial/gate generator. At an internal face:

- open gate: harmonic Fick conductance
  \[
  g=\left(\frac{h}{2D_-}+\frac{h}{2D_+}\right)^{-1};
  \]
- closed gate: zero conductance.

The four initial gate basis states are solved simultaneously. The initial point mass at \(x_0=0.1725\) is linearly distributed to the two nearest cell centers. The renewal and finite-volume resolvents are compared as full \(4\times4\) matrices at six interior points \(x=(0.1,0.3,0.5,0.6,0.8,0.9)\).

Finite-volume steps \(h=0.01,0.005,0.0025,0.00125\) give maximum probe differences from the finest grid:

| \(h\) | Maximum relative difference |
|---:|---:|
| 0.01 | \(3.14\times10^{-5}\) |
| 0.005 | \(4.68\times10^{-6}\) |
| 0.0025 | \(1.80\times10^{-6}\) |
| 0.00125 | reference |

Across these meshes, the maximum total-mass residual is \(1.20\times10^{-10}\), the maximum generator column-sum residual is \(1.17\times10^{-10}\), and the minimum finite-volume resolvent entry is positive.

Renewal-to-finite-volume maximum probe errors:

| \(\epsilon\) | Maximum relative Frobenius error |
|---:|---:|
| 0.01 | \(2.2153\times10^{-2}\) |
| 0.005 | \(1.0958\times10^{-2}\) |
| 0.0025 | \(5.4496\times10^{-3}\) |
| 0.00125 | \(2.7174\times10^{-3}\) |

A log-log fit over these four offsets gives an empirical slope of approximately \(1.009\), consistent with first-order offset convergence for this benchmark.

## 6. Scope of the validation

**Passed in this run:**

1. The four-state generator has zero column sums and the expected eigenvalues \(0,-1.7,-2.1,-3.8\).
2. The four tensor spectral projectors sum to the identity and reconstruct \(Q\).
3. The finite-\(\epsilon\) renewal resolvent is positive at all sampled points.
4. The finite-\(\epsilon\) renewal resolvent conserves total probability to the reported quadrature precision.
5. The independent finite-volume generator conserves mass and the finite-volume solution remains positive.
6. The renewal resolvent approaches the finite-volume PDE resolvent as \(\epsilon\) decreases, at the six tested spatial points and the fixed Laplace parameter.

**Not yet established by this run:**

- a rigorous \(\epsilon\to0\) resolvent-convergence theorem;
- uniform-in-space error bounds;
- inverse-Laplace/time-domain convergence;
- Monte Carlo trajectory validation;
- parameter-uniform results or general \(N\).

The numerical comparison supports the proposed interface limit and fixes a quantitative benchmark for the analytic convergence proof. It is not itself that proof.
