# Transient layer occupation: N=2 and N=3

## Main result

The layer-integrated Renewal resolvent was inverted at eight discrete times using the fixed Talbot contour (degree 16). The corresponding degree-12 results provide an independent contour-order check. For each model, the inversion was carried out for the stationary product distribution of the discretized Weibull gate-age processes and for every deterministic gate configuration with each age in its first bin.

The displayed values below are first-order restart-offset Richardson numerical estimates
\[
P_j^{(0)}(t)\simeq 2P_j(t;\epsilon/\ell=0.005)-P_j(t;\epsilon/\ell=0.01),
\]
where both offsets now use Talbot degree 16. They are evaluated at the listed time points; lines in the figure connect these sampled values.

| t | N=2: layers 1, 2, 3 | N=3: layers 1, 2, 3, 4 |
|---:|---|---|
| 0.1 | (0.746676, 0.214176, 0.039149) | (0.719137, 0.221651, 0.052012, 0.007200) |
| 0.25 | (0.624307, 0.269550, 0.106143) | (0.614862, 0.257126, 0.096314, 0.031698) |
| 0.5 | (0.522701, 0.303231, 0.174068) | (0.506564, 0.282108, 0.141912, 0.069415) |
| 1 | (0.417149, 0.327436, 0.255416) | (0.384822, 0.286279, 0.194940, 0.133959) |
| 2 | (0.350403, 0.333412, 0.316185) | (0.292191, 0.266135, 0.233861, 0.207813) |
| 4 | (0.334081, 0.333356, 0.332563) | (0.254732, 0.251959, 0.248247, 0.245062) |
| 8 | (0.333333, 0.333337, 0.333330) | (0.250060, 0.250028, 0.249979, 0.249933) |
| 12 | (0.333331, 0.333337, 0.333331) | (0.249998, 0.250003, 0.250002, 0.249997) |

## Numerical validation

- Talbot degree 12 versus 16: maximum relative difference is below \(1.7\times10^{-8}\) for both models.
- Talbot degree-16 mass-conservation error: \(1.71\times10^{-11}\) (N=2) and \(4.15\times10^{-11}\) (N=3).
- Richardson-extrapolated mass-conservation error: \(3.71\times10^{-11}\) (N=2) and \(2.95\times10^{-11}\) (N=3).
- All sampled Renewal occupation values are positive.
- Direct finite-volume semigroup mass errors: \(6.18\times10^{-13}\) (N=2) and \(2.69\times10^{-12}\) (N=3).
- Renewal at \(\epsilon/\ell=0.01\) versus direct FV with 8 cells per layer: maximum relative curve differences are 0.2374% (N=2) and 0.2523% (N=3).
- Richardson-extrapolated Renewal versus direct FV with 8 cells per layer: 0.0812% (N=2) and 0.0502% (N=3).
- Direct FV refinement from 4 to 8 cells per layer changes the curves by at most 0.1329% (N=2) and 0.1002% (N=3).
- Complex-s source residuals are below \(2.5\times10^{-13}\); full gate-resolvent identity residuals are below \(4.3\times10^{-13}\).

## Age-grid convergence

The primary age grids are 6 bins per gate state for N=2 and 3 bins per gate state for N=3. The stationary-initial curve changes by at most 1.56% (N=2, 4-to-6 bins) and 1.41% (N=3, 2-to-3 bins) at the tested times. Across all deterministic initial gate configurations, the corresponding maximum changes are 3.23% and 3.32%.

An additional N=2 check at \(t=1\), \(\epsilon/\ell=0.01\), and Talbot degree 16 compares 6 and 8 age bins per state. The stationary-initial relative difference is 1.007%, and the difference across all five initial conditions is 2.292%. This supports the same qualitative profiles while identifying age resolution as the main remaining source of numerical variation, especially for deterministic gate-age initializations. The N=3 3-to-4-bin refinement is now complete at t=(0.1,0.5,1,4,12): the stationary-initial curve changes by 1.4486%, 0.6265%, 0.5037%, 0.0870%, and 5.61e-5%, respectively; the maximum across deterministic initial gate configurations is 1.5986%, 3.3743%, 2.9808%, 0.2316%, and 1.00e-4%. Direct FV with four spatial cells per layer reproduces the same age-grid trend. Talbot degree-12/16 differences are below 2.2e-8, and probability-mass errors are below 2.4e-11 for Renewal and 8.1e-14 for FV. The four-bin calculation quantifies the residual early-time age-discretization sensitivity; no five-bin calculation is included in this stage.

## Initial gate-configuration dependence

For N=3 at \(t=0.5\), the zero-offset-extrapolated profiles for the all-closed and all-open initial states are
\[
P_{CCC}(0.5)=(0.635148,0.250938,0.086898,0.027016),
\]
\[
P_{OOO}(0.5)=(0.350713,0.284232,0.210593,0.154462).
\]
At \(t=4\), they have moved much closer:
\[
P_{CCC}(4)=(0.256568,0.252713,0.247563,0.243155),
\]
\[
P_{OOO}(4)=(0.252163,0.250900,0.249200,0.247736).
\]
The early-time spatial distribution therefore retains a clear dependence on the initial gate configuration, which relaxes as the gate-age process evolves.

## Third-offset first-order convergence check

At \(t=1\), the stationary product initial age law and \(x_0=0.31\ell\) are held fixed while the offset is reduced through \(\epsilon/\ell=0.01,0.005,0.0025\), with Talbot degree 16.

| \(N\) | \(\epsilon/\ell\) | \(P(t=1)\) |
|---:|---:|---|
| 2 | 0.01 | (0.417814236, 0.326365703, 0.255820061) |
| 2 | 0.005 | (0.417481451, 0.326900768, 0.255617781) |
| 2 | 0.0025 | (0.417315828, 0.327166937, 0.255517235) |
| 3 | 0.01 | (0.385569642, 0.285496250, 0.194521945, 0.134412163) |
| 3 | 0.005 | (0.385195575, 0.285887769, 0.194730921, 0.134185735) |
| 3 | 0.0025 | (0.385009620, 0.286082569, 0.194834734, 0.134073077) |

The successive full-vector difference ratios are 2.0102 (N=2) and 2.0108 (N=3); the deepest-layer ratios are 2.0118 and 2.0099. The successive Richardson estimates differ by \(5.69\times10^{-6}\) and \(6.31\times10^{-6}\) in relative Euclidean norm. Maximum probability-mass errors over all initial gate configurations are \(8.34\times10^{-12}\) and \(2.17\times10^{-11}\). All predeclared acceptance checks pass.

## Zero-offset equilibrium recovery

At \(t=12\), a second first-order Richardson extrapolation using \(\epsilon/\ell=0.005\) and \(0.0025\) gives:
- N=2: \((0.33333287, 0.33333426, 0.33333287)\); distance to equal-layer equilibrium = 1.140e-06; offset-halving ratio = 2.010.
- N=3: \((0.25000023, 0.25000093, 0.25000029, 0.24999856)\); distance to equal-layer equilibrium = 1.756e-06; offset-halving ratio = 2.011.

The target is \(1/(N+1)\) in every layer. The extrapolated distances are \(1.14\times10^{-6}\) (N=2) and \(1.76\times10^{-6}\) (N=3), with offset-halving ratios close to 2, consistent with first-order finite-offset error.

## Scope

These are sampled time-domain occupation probabilities, not a continuous-time closed-form solution. The Renewal and direct FV solvers use the same discretized Weibull age generator; their comparison independently validates the spatial discretization and the layer-integration reconstruction. Age-grid sensitivity is reported separately above.


## N=3 four-bin refinement archive

The N=3 age-grid refinement inputs, result summary, selected raw curves, FV reference data, and provenance are stored in manuscript/provenance/n3-age4-refinement-* and manuscript/figure-data/n3-age4-refinement-*. The plotting source is manuscript/plotting/plot_n3_age4_refinement.py.


## Final manuscript figures

The eleven numbered figures have been generated as local vector PDFs and PNGs from the committed plotting sources and archived figure data. Figures 1-6 use plot_paper_figures_1_to_6.py; Figure 7 and the gate/diffusion diagnostic use plot_layer_occupation.py; Figures 8-9 use plot_layer_time_domain.py; Figure 10 uses plot_n3_age4_refinement.py. The replacement Figure 11 uses manuscript/verification/figure11_matched_mean/plot.py and its paired continuous-clock benchmark. The 24 PDF/PNG SHA-256 fingerprints for the original 2026-12-10 build are recorded in manuscript/provenance/figure-build-manifest-20261210.json; the replacement Figure 11 PDF/PNG fingerprints are in manuscript/verification/figure11_matched_mean/SHA256SUMS. Figure 11 is the corrected matched-mean continuous-clock comparison, stored separately under manuscript/verification/figure11_matched_mean/ with its paired native results, scripts, environment, validation log, and SHA256SUMS. The earlier age-bin figure and arrays remain available as a historical record.
