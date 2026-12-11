# Supplementary Note S2. Detailed time-domain layer-occupation validation

We reconstruct the time-dependent layer occupation probabilities by numerically inverting the complex-\(s\) layer-integrated Renewal resolvent with the fixed Talbot contour [10--12]. The primary inversion degree is 16; degree 12 is used at representative times as an independent contour-order check. After age discretization, the one-gate age generator is a finite matrix; its computed spectrum lies in the closed left half-plane, and the joint age spectrum is obtained by Kronecker sums. The fixed Talbot contour is accepted node by node: at every quadrature node the block interface source system must be solvable, its relative linear residual must be below \(10^{-10}\), and the contracted gate-age mass identity must be below \(10^{-10}\). For the shortest and longest sampled times, the largest node-wise source residuals are \(2.16\times10^{-13}\) (N=2) and \(3.69\times10^{-13}\) (N=3); the corresponding mass-identity residuals are \(7.17\times10^{-13}\) and \(2.63\times10^{-12}\). The degree-12/16 comparison tests quadrature-order stability on the accepted discretized contour. Nodewise solvability, the relative residual, and the contracted gate-age mass identity are the operational acceptance checks for the finite age discretization. The node coordinates and residual records are retained in \`reproducibility_minimal/results/talbot_contour_node_checks.json\`. The time series is evaluated at
\[
t\in\{0.1,0.25,0.5,1,2,4,8,12\}.
\]
For each model, the stationary product distribution of the discretized Weibull gate-age generators is used as the primary initial age law. All deterministic gate configurations with every gate age in its first age bin are also evaluated.

The finite-offset values at \(\epsilon/\ell=0.01\) and \(0.005\) are both computed with Talbot degree 16. The reported zero-offset curves are first-order Richardson numerical estimates based on
\[
P_j^{(0)}(t)\simeq 2P_j(t;\epsilon/\ell=0.005)-P_j(t;\epsilon/\ell=0.01).
\]
Their first-order offset dependence is checked independently at \(t=1\) using the same stationary initial age law and the third offset \(\epsilon/\ell=0.0025\), as reported below.
An independent direct finite-volume evolution is obtained from the sparse joint spatial-age generator using \(\exp(tA)\) via \`scipy.sparse.linalg.expm_multiply\`. Four and eight spatial cells per layer are used for the spatial refinement check; the Renewal and FV calculations share the same upwind Weibull age generator.

For the stationary product initial age law, the Richardson-extrapolated layer occupations are:

| \(t\) | N=2: \((P_1,P_2,P_3)\) | N=3: \((P_1,P_2,P_3,P_4)\) |
|---:|---|---|
| 0.1 | (0.746676, 0.214176, 0.039149) | (0.719137, 0.221651, 0.052012, 0.007200) |
| 0.25 | (0.624307, 0.269550, 0.106143) | (0.614862, 0.257126, 0.096314, 0.031698) |
| 0.5 | (0.522701, 0.303231, 0.174068) | (0.506564, 0.282108, 0.141912, 0.069415) |
| 1 | (0.417149, 0.327436, 0.255416) | (0.384822, 0.286279, 0.194940, 0.133959) |
| 2 | (0.350403, 0.333412, 0.316185) | (0.292191, 0.266135, 0.233861, 0.207813) |
| 4 | (0.334081, 0.333356, 0.332563) | (0.254732, 0.251959, 0.248247, 0.245062) |
| 8 | (0.333333, 0.333337, 0.333330) | (0.250060, 0.250028, 0.249979, 0.249933) |
| 12 | (0.333331, 0.333337, 0.333331) | (0.249998, 0.250003, 0.250002, 0.249997) |

The stationary-initial time-domain trajectories and direct-FV comparisons are shown in Figure 8.

For N=2, the original deterministic initial gate state \((O,C)\), with both ages in their first bins, gives
\[
\begin{aligned}
P(0.5)&=(0.457690,0.379926,0.162384),\\
P(2)&=(0.347652,0.334214,0.318134),\\
P(4)&=(0.333978,0.333354,0.332667).
\end{aligned}
\]
For N=3, the all-closed and all-open initial configurations give
\[
P_{CCC}(0.5)=(0.635148,0.250938,0.086898,0.027016),
\]
\[
P_{OOO}(0.5)=(0.350713,0.284232,0.210593,0.154462).
\]
At \(t=4\), these profiles are
\[
P_{CCC}(4)=(0.256568,0.252713,0.247563,0.243155),
\]
\[
P_{OOO}(4)=(0.252163,0.250900,0.249200,0.247736).
\]
The complete eight-configuration profiles at \(t=0.5\) and \(4\) are shown in Fig. 9. The early-time layer distribution retains a clear dependence on the initial gate configuration; the profiles approach the common width-proportional equilibrium as the gate-age process evolves.

The numerical checks give:
- Maximum relative Talbot degree-12/16 difference: \(1.58\times10^{-8}\) for N=2 and \(1.69\times10^{-8}\) for N=3.
- Maximum Richardson-curve mass errors: \(3.71\times10^{-11}\) and \(2.95\times10^{-11}\).
- All reconstructed Renewal layer occupations are positive.
- Direct-FV mass errors: \(6.18\times10^{-13}\) and \(2.69\times10^{-12}\).
- Maximum Richardson-extrapolated Renewal versus direct FV(8 cells/layer) relative curve differences: \(0.0812\%\) and \(0.0502\%\).
- Direct-FV refinement from four to eight cells per layer changes the curves by at most \(0.1329\%\) and \(0.1002\%\).
- The complex-\(s\) source residuals are below \(2.5\times10^{-13}\), and the full gate-resolvent mass-identity residuals are below \(4.3\times10^{-13}\).

The age-grid refinement is reported separately. Increasing from four to six bins per gate state for N=2 and from two to three for N=3 changes the stationary-initial curves by at most \(1.56\%\) and \(1.41\%\), respectively. Across all deterministic initial gate configurations, the maximum changes are \(3.23\%\) and \(3.32\%\). An additional N=2 check at \(t=1\) gives a \(1.007\%\) change in the stationary-initial profile between six and eight age bins per state. We also refined N=3 from three to four age bins per gate state at \(t=(0.1,0.5,1,4,12)\), using the same finite offset \(\epsilon/\ell=0.01\) and Talbot degree 16 for both age grids. The stationary-initial Renewal curves change by \(1.4486\%,0.6265\%,0.5037\%,0.0870\%,5.58\times10^{-5}\%\), respectively. The maximum over the eight deterministic initial gate configurations is \(1.5986\%,3.3743\%,2.9808\%,0.2316\%,1.00\times10^{-4}\%\). Direct FV with four spatial cells per layer reproduces the same age-grid trend. Talbot degree-12/16 differences are below \(2.2\times10^{-8}\), the degree-16 mass error is below \(2.4\times10^{-11}\), and the direct-FV mass error is \(8.1\times10^{-14}\). Thus the four-bin refinement confirms the transient profiles and quantifies the remaining early-time age-discretization sensitivity. The N=3 age-grid refinement is summarized in Figure 10.

A targeted third-offset check tests the first-order error law for the same time-domain observable at \(t=1\). For each \(N\), all three offsets use the same stationary product initial age law, the same initial particle position \(x_0=0.31\ell\), the primary age discretization, and Talbot degree 16. The resulting stationary-initial layer-occupation vectors are:

| \(N\) | \(\epsilon/\ell\) | \(P(t=1)\) |
|---:|---:|---|
| 2 | 0.01 | (0.417814236, 0.326365703, 0.255820061) |
| 2 | 0.005 | (0.417481451, 0.326900768, 0.255617781) |
| 2 | 0.0025 | (0.417315828, 0.327166937, 0.255517235) |
| 3 | 0.01 | (0.385569642, 0.285496250, 0.194521945, 0.134412163) |
| 3 | 0.005 | (0.385195575, 0.285887769, 0.194730921, 0.134185735) |
| 3 | 0.0025 | (0.385009620, 0.286082569, 0.194834734, 0.134073077) |

Let \(\Delta_{01}=P(0.01)-P(0.005)\) and \(\Delta_{12}=P(0.005)-P(0.0025)\). The successive full-vector difference ratios are 2.0102 (N=2) and 2.0108 (N=3); the corresponding deepest-layer scalar ratios are 2.0118 and 2.0099. The Richardson estimates from the two adjacent offset pairs differ by \(5.66\times10^{-6}\) and \(6.31\times10^{-6}\) in relative Euclidean norm. The maximum probability-mass errors over all initial gate configurations are \(8.34\times10^{-12}\) and \(2.17\times10^{-11}\). These values verify first-order offset convergence for the selected time, initial age law, and layer-occupation observable.

At \(t=12\), a second offset extrapolation using \(\epsilon/\ell=0.005\) and \(0.0025\) gives
\[
\begin{aligned}
N=2:\quad &(0.33333287,0.33333426,0.33333287),\\
N=3:\quad &(0.25000023,0.25000093,0.25000029,0.24999856).
\end{aligned}
\]
Their distances to the equal-width equilibrium vectors are \(1.14\times10^{-6}\) and \(1.76\times10^{-6}\). The offset-halving difference ratios are 2.010 and 2.011, consistent with first-order finite-offset error.