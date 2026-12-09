# N=3 independent Gillespie Monte Carlo provenance

**Run date:** 2026-12-07  
**Model:** four heterogeneous layers, three independent Markov gates, eight gate configurations.  
**Purpose:** independently validate the continuous-time Markov-chain representation of the finite-volume switching-diffusion generator used in the N=3 renewal/PDE comparison.

## 1. Exact source and input fingerprints

| Artifact | SHA-256 |
|---|---|
| code/n3_gate_mc.cpp | 5ba18eb768f435d36b9f3e22fe0cffdc75a78022d688ee0b4e736f5b43ff7d0e |
| code/compare_n3_mc_to_fv.py | 54541474ed486f345f6ba8bbc489c66c9ba97eca82a0aa670d0309790d2ba6cc |
| Raw trajectory CSV | d87a712a3bc0cbd107058d03db6b23e86db973788da189589258e148bb50c696 |
| Input manifest | 8ca3201d284a4b85c2bf013ca0b2ff399482e69334d5192f7f63e01a807ac2b0 |
| Aggregate comparison JSON | 2451136c4462f6f3c72d85602e2a3baa817182d55ca207c3fd880cb26180a5f6 |

The raw CSV contains 1,024 state/initial-condition rows and is 52,088 bytes. It was generated locally and its SHA-256 is recorded above; the archived C++ source, fixed seed, run parameters and aggregate JSON allow exact rerunning in the same standard-library environment.

## 2. Runtime environment

- Environment: ChatGPT Linux container
- Platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Compiler: g++ 14.2.0
- C++ flags: -O3 -std=c++17 -march=native
- RNG: std::mt19937_64
- Seed: 20261207

Reproduction:

~~~bash
g++ -O3 -std=c++17 -march=native code/n3_gate_mc.cpp -o n3_gate_mc
./n3_gate_mc 5000
python code/compare_n3_mc_to_fv.py
~~~

## 3. Model and trajectory construction

\[
(a_0,a_1,a_2,a_3,a_4)=(0,0.25,0.50,0.75,1),
\]

\[
(D_1,D_2,D_3,D_4)=(0.7,1.2,0.5,1.0).
\]

\[
(\alpha_1,\alpha_2,\alpha_3)=(1.3,0.6,0.9),
\quad
(\beta_1,\beta_2,\beta_3)=(0.8,1.1,0.4).
\]

The spatial lattice has 16 cells of width \(h=0.0625\), four cells per layer. The gate state order is \((CCC,CCO,COC,COO,OCC,OCO,OOC,OOO)\).

The Gillespie CTMC uses:

- within-layer left/right jump rate \(D_j/h^2\);
- open-interface jump rate \(g/h\), with
  \[
  g=\left(\frac{h}{2D_-}+\frac{h}{2D_+}\right)^{-1};
  \]
- zero spatial crossing rate at a closed interface;
- independent gate transition rates \(C\to O:\beta_r\) and \(O\to C:\alpha_r\);
- reflecting outer boundaries.

The initial point \(x_0=0.1325\) is linearly distributed between cell centers 0.09375 and 0.15625, with weights 0.38 and 0.62. For each of the eight initial gate states, 5,000 independent trajectories were simulated to \(T_{\max}=12\). Discounted occupation during each exponential holding interval was integrated exactly:

\[
\int_t^{t+\Delta t}e^{-su}\,du
=\frac{e^{-st}-e^{-s(t+\Delta t)}}{s},
\qquad s=0.7.
\]

The analytic omitted tail mass is

\[
e^{-sT_{\max}}/s=3.2123903454\times10^{-4}.
\]

## 4. Monte Carlo versus deterministic finite-volume resolvent

The deterministic finite-volume resolvent was independently solved on the same 16-cell mesh. Monte Carlo occupation times were divided by cell width to obtain density values before comparison.

Results across all cells, all eight current gate states and all eight initial gate states:

- Relative Frobenius error: \(1.7355\%\).
- Maximum absolute entry error: \(3.0284\times10^{-2}\).
- Mean absolute z-score: 0.773.
- Median absolute z-score: 0.654.
- Fraction of entries within two Monte Carlo standard errors: 95.51%.
- Minimum Monte Carlo density estimate: positive.

For each of the eight initial gate configurations, the total discounted occupation was

\[
1.428250189536887\ldots
=\frac{1-e^{-sT_{\max}}}{s},
\]

with maximum mass residual \(8.88\times10^{-16}\).

The deterministic finite-volume generator had column-sum residual \(8.53\times10^{-14}\), and its resolvent remained positive.

## 5. Interpretation and scope

The independent Gillespie trajectories agree with the deterministic finite-volume switching-diffusion resolvent within the reported Monte Carlo uncertainty. This validates the finite-volume gate-switching generator and provides an independent stochastic check of the numerical PDE benchmark.

The Monte Carlo test is a discrete-space CTMC validation. The continuous-space renewal limit is established separately by the fixed-Laplace resolvent analysis and the \(\epsilon\)-offset convergence tests.
