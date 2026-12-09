# Corrected N=3 Weibull Renewal versus direct space-age FV benchmark

## Scope

This is the first accepted N=3 full space-age comparison. Three independent alternating Weibull gates are coupled to four heterogeneous diffusion layers. Direct space-age FV and Renewal use the same upwind age generator. Renewal analytically eliminates layer-interior Brownian propagation and solves the 2N interface source functions.

## Corrections applied

The initial N=3 prototype failed positivity. Two implementation defects were identified and corrected:

1. In the source equation, transition matrices multiplying source resolvent blocks must be transposed when assembling the linear system for the transposed block unknowns.
2. For a source point in layer j, the first-hit kernel to its left interface j-1 must be evaluated in layer j, not layer j-1.

The source right-hand side is also probe-dependent: for every observation point x, assemble the block RHS from G_j(x,y_i), solve the common source matrix, and compose the resulting interface continuation matrix with the first-hit matrix from the fixed initial point x0. This is the same reconstruction rule used in the corrected N=2 solver.

## Fixed model

- N=3, four equal spatial layers, reflecting exterior boundaries.
- Independent Weibull gates: k_C=1.4, k_O=1.8; tau_C=0.8, tau_O=1.05.
- Diffusion coefficients D=(0.7,1.2,0.5,1.0).
- Laplace parameter s=0.8; age cutoff 8.4.
- Age bins per physical gate state: 2 and 3, giving joint age dimensions 64 and 216.
- Eight spatial FV cells per layer.
- Initial position at 31% of the first layer; probes at 69% of each layer.
- epsilon/L=0.01 in the main comparison; separate epsilon scan at 0.04, 0.02, 0.01, 0.005.
- Three independent timing runs; medians reported.

## Main results

| Age bins per gate state | Joint age dimension | Direct FV unknowns | Renewal source unknowns | Direct FV median (s) | Renewal median (s) | FV/Renewal | Relative probe error | Minimum Renewal entry |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 64 | 2,048 | 384 | 0.1204 | 0.1962 | 0.614x | 0.6709% | 2.287e-6 |
| 3 | 216 | 6,912 | 1,296 | 1.5208 | 0.7337 | 2.073x | 0.6699% | 1.644e-9 |

The source-point method reduces spatial unknowns by a factor 32/6 = 5.33 in both rows. Runtime advantage appears at the higher tested age resolution; at the smaller age resolution, dense-kernel overhead makes Renewal slower.

## Finite-offset convergence

| epsilon/L | Full probe relative error, 2 age bins | Full probe relative error, 3 age bins |
|---:|---:|---:|
| 0.04 | 2.8161% | 2.8105% |
| 0.02 | 1.3750% | 1.3724% |
| 0.01 | 0.6709% | 0.6699% |
| 0.005 | 0.3240% | 0.3238% |

Adjacent empirical slopes are approximately 1.03--1.05, consistent with first-order finite-offset convergence.

## Numerical checks

- Minimum direct FV resolvent entries are positive for both age grids.
- Minimum Renewal resolvent entries are positive for both age grids.
- Maximum Renewal source-system residual: 1.87e-13.
- Tensor spectral matrix functions were independently checked against direct inversion for N=3; relative errors are below 3.5e-15.

## Interpretation

The corrected N=3 Renewal solver passes physical positivity and linear residual checks and reproduces the direct FV resolvent to about 0.67% at epsilon/L=0.01. Its finite-offset error decreases linearly with epsilon. At three age bins per physical gate state it is about 2.07 times faster than direct FV; at two bins it is slower. This resolution-dependent performance is expected for a dense source prototype and motivates further block/tensor optimization.

The experiment retains the full 2^N discrete gate-state factor and the joint age-state factor. It demonstrates spatial source-point reduction, not elimination of exponential gate-state complexity.

## Reproducibility

The exact corrected source, fixed input, native result, epsilon scan, report and provenance are archived in:

- artifacts/n3_weibull_corrected_archive.tar.gz
- Archive SHA-256: d46dcd5b663af8cc45f565f5736b6e28a23043091bdbc710b670252c74c35189
- Source SHA-256: c18f8c7a698177272c755b57d368fe66f03f0b2449b468abeed2648e4008ed80
- Input SHA-256: a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212
- Native result SHA-256: 1087676e668586db371ffe899e6f918cb705941483992987407a6cd623b49c42
