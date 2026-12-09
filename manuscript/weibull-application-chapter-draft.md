# Weibull-gated multilayer diffusion: numerical application and comparison

## 1. Purpose and scope

This section applies the finite-\(N\) interface Renewal representation to multilayer diffusion with independent, non-exponential Weibull gates. The numerical objective is to compare the Renewal source-point formulation with a direct space-age finite-volume (FV) discretization of the same finite-offset model.

The comparison addresses three separate questions:
1. How many spatial-age unknowns are required by each formulation?
2. Does the Renewal solution reproduce the direct space-age FV resolvent?
3. How does the finite-offset solution approach the zero-offset interface model?

Runtime is reported as an implementation-dependent result, separately from the structural reduction in unknown count.

## 2. Common numerical formulation

For \(N\) interfaces, there are \(N+1\) diffusion layers. Let \(M_a\) denote the dimension of the discretized joint gate-age state and let \(n_x\) denote the number of spatial cells per layer in the direct FV method.

The direct space-age discretization carries a spatial-age state at every cell:
\[
\boxed{M_{\rm FV}=(N+1)n_xM_a.}
\tag{1}
\]

The Renewal formulation eliminates layer-interior Brownian propagation and retains the two restart/source points adjacent to each interface:
\[
\boxed{M_{\rm Ren}=2NM_a.}
\tag{2}
\]

Consequently,
\[
\boxed{
\frac{M_{\rm FV}}{M_{\rm Ren}}
=\frac{(N+1)n_x}{2N}.
}
\tag{3}
\]
This is a structural count of the spatial-age unknowns in the two discretizations. It is distinct from the \(2^N\) gate configurations already contained in \(M_a\). The Renewal representation reduces spatial unknowns; it does not remove the joint gate-state factor.

Both methods use the same upwind age generator for each comparison. The Renewal source equations are solved with interface-paired Block Thomas elimination. The physical resolvent is reconstructed with the probe-dependent source right-hand side and the first-hit kernel from the fixed initial point.

## 3. Two-interface Weibull model

### 3.1 Parameters and discretization

The N=2 benchmark uses
\[
(k_C,\tau_C)=(1.5,0.8),\qquad
(k_O,\tau_O)=(1.8,1.1),
\]
and three diffusion layers with
\[
(D_1,D_2,D_3)=(0.7,1.2,0.5).
\]
The Laplace parameter is \(s=0.7\), the age cutoff is 11, and the comparison uses eight spatial cells per layer. Two age resolutions are used: four and six bins per physical gate state, giving \(M_a=64\) and \(M_a=144\).

### 3.2 Unknown counts

| Age bins per gate state | \(M_a\) | Direct FV unknowns | Renewal source unknowns | Reduction factor |
|---:|---:|---:|---:|---:|
| 4 | 64 | 1,536 | 256 | 6 |
| 6 | 144 | 3,456 | 576 | 6 |

The sixfold reduction follows directly from (3), with \(N=2\) and \(n_x=8\).

### 3.3 Resolvent agreement and finite-offset convergence

At \(\epsilon/L=0.01\), the full-probe relative differences between the corrected Renewal and direct FV results are
\[
6.3205\times10^{-3}\quad(M_a=64),
\qquad
6.2973\times10^{-3}\quad(M_a=144).
\]
The maximum age-marginal relative differences are \(0.7219\%\) and \(0.7269\%\), respectively. The maximum Renewal source-system residual is \(2.96\times10^{-13}\), and the minimum sampled Renewal entry is positive.

The finite-offset scan is:

| \(\epsilon/L\) | Full-probe error, 4 bins | Full-probe error, 6 bins |
|---:|---:|---:|
| 0.04 | 2.6543% | 2.6462% |
| 0.02 | 1.2964% | 1.2921% |
| 0.01 | 0.6321% | 0.6297% |
| 0.005 | 0.3051% | 0.3038% |

The empirical adjacent refinement slopes are 1.03--1.05, consistent with first-order finite-offset convergence over the tested range.

### 3.4 Runtime

For the corrected six-bin benchmark, the three-run median was 0.33498 s for direct FV and 0.34948 s for Renewal, giving
\[
t_{\rm FV}/t_{\rm Ren}=0.959.
\]
Thus the N=2 test demonstrates the sixfold reduction in spatial-age unknowns and resolvent agreement, while the current Renewal implementation is marginally slower at this resolution. The structural reduction and wall-clock speed are reported separately.

## 4. Three-interface Weibull model

### 4.1 Parameters and discretization

The N=3 benchmark uses three independent alternating Weibull gates with
\[
k_C=1.4,\quad k_O=1.8,\quad
\tau_C=0.8,\quad\tau_O=1.05.
\]
There are four diffusion layers with
\[
(D_1,D_2,D_3,D_4)=(0.7,1.2,0.5,1.0).
\]
The Laplace parameter is \(s=0.8\), the age cutoff is 8.4, and each layer has eight spatial FV cells. The two age resolutions use two and three bins per physical gate state, giving \(M_a=64\) and \(M_a=216\).

### 4.2 Unknown counts

| Age bins per gate state | \(M_a\) | Direct FV unknowns | Renewal source unknowns | Reduction factor |
|---:|---:|---:|---:|---:|
| 2 | 64 | 2,048 | 384 | 5.333 |
| 3 | 216 | 6,912 | 1,296 | 5.333 |

Again, the reduction is exactly the factor predicted by (3), now with \(N=3\) and \(n_x=8\).

### 4.3 Resolvent agreement and finite-offset convergence

At \(\epsilon/L=0.01\), the full-probe relative differences are
\[
0.6709\%\quad(M_a=64),\qquad
0.6699\%\quad(M_a=216).
\]
The maximum source-system residual is \(1.87\times10^{-13}\). The minimum Renewal entries are positive for both age resolutions.

The finite-offset scan is:

| \(\epsilon/L\) | Full-probe error, 2 bins | Full-probe error, 3 bins |
|---:|---:|---:|
| 0.04 | 2.8161% | 2.8105% |
| 0.02 | 1.3750% | 1.3724% |
| 0.01 | 0.6709% | 0.6699% |
| 0.005 | 0.3240% | 0.3238% |

The empirical adjacent refinement slopes are 1.03--1.05, again consistent with first-order finite-offset convergence.

### 4.4 Block Thomas performance

Pairing the two source points at each interface gives a block-tridiagonal source system. The Block Thomas solution was checked against dense LU on the same source matrix and probe-dependent right-hand sides. The maximum block off-band entry is exactly zero, the Block Thomas/dense-LU solution differences are below \(2.6\times10^{-14}\), and the maximum block-system residual is \(1.85\times10^{-13}\).

The three-run median timings are:

| Age bins per gate state | Direct FV median | Renewal + Block Thomas median | \(t_{\rm FV}/t_{\rm Ren}\) |
|---:|---:|---:|---:|
| 2 | 0.07651 s | 0.04231 s | 1.81 |
| 3 | 0.86010 s | 0.37531 s | 2.29 |

The N=3 benchmark therefore shows a runtime advantage at both tested age resolutions for the Block Thomas implementation. These timings are specific to the recorded model, discretization, hardware and run protocol; the structural unknown-count reduction in Section 4.2 is the formulation-level result.

## 5. Consolidated comparison

| Quantity | N=2 | N=3 |
|---|---:|---:|
| Diffusion layers | 3 | 4 |
| Spatial cells per layer | 8 | 8 |
| Renewal source points | 4 | 6 |
| Spatial-age unknown reduction | 6.00x | 5.33x |
| Full-probe error at \(\epsilon/L=0.01\) | 0.630% | 0.670% |
| Empirical finite-offset order | 1.03--1.05 | 1.03--1.05 |
| Best reported Block Thomas speedup | No speedup in corrected N=2 timing | 2.29x at 3 age bins/state |

The two models provide complementary evidence. N=2 isolates the basic two-interface construction and confirms the spatial unknown reduction. N=3 demonstrates the same formulation with three independent non-exponential gates and shows an end-to-end speed advantage for the interface-paired Block Thomas implementation at the tested resolutions.

## 6. Interpretation

The numerical results support the following conclusions.

First, the Renewal formulation replaces spatially distributed unknowns by \(2N\) interface source functions. For the tested models this reduces the spatial-age unknown count by factors of six (N=2) and \(5.33\) (N=3).

Second, the corrected Renewal resolvents agree with direct space-age FV at the sub-percent level for \(\epsilon/L=0.01\), and the error decreases approximately linearly as the offset is reduced.

Third, the computational benefit depends on the solver and resolution. The N=2 corrected timing does not show a speedup, whereas the N=3 Block Thomas implementation is 1.81--2.29 times faster in the tested cases. The paper therefore attributes the robust result to the structural reduction and reports runtime gains only where measured.

The calculations retain the full joint gate-state and age-state dimensions. Their purpose is to validate the interface Renewal reduction in non-Markovian multilayer diffusion, rather than to claim removal of the exponential number of gate configurations.

## 7. Reproducibility and archived records

The corrected numerical records are maintained in the physics-research-incubator repository.

### N=2

- Fixed input SHA-256: 806c10e3f182ce4841bdc3437dc2275381710867b1c6a3e9566c5d4c91388f32
- Corrected source SHA-256: 05fdb16c1c190ce5502edd856b0bab64718cac53af714e580f72eb2b2904e542
- Native result SHA-256: e32106b7cf9c3ef9686295eeda1aa6ab3ba65454e20a912398717be06d0369f8
- Corrected archive SHA-256: b5144ad2415f844c2d0eab32716e337103f24336cd4b91d1851386415aea740b

### N=3

- Fixed input SHA-256: a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212
- Block Thomas source SHA-256: f6175a4ed8fb8058b5d6b4c761c8842fa5d5868783f22b2a94a10c5c401ac864
- Native result SHA-256: 6c1857828e1df349db092ba45984093ab0028834f92198c0359012065c6db471

The N=2 and N=3 models have different physical parameters, Laplace parameters and age grids. Their timing values are therefore presented as separate model-specific benchmarks, not as a controlled scaling curve in \(N\).
