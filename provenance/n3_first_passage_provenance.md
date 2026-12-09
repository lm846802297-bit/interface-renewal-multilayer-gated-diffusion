# N=3 first-passage time-domain validation provenance

**Run date:** 2026-12-07  
**Model:** four heterogeneous diffusion layers, three independent two-state Markov gates, eight joint gate configurations.  
**Target:** first hitting of the right endpoint; left endpoint reflecting.

## 1. Mathematical formulation

For gate state \(\sigma\), define

\[
u_{j,\sigma}(x;s)=\mathbb E_{x,\sigma}[e^{-sT_R}],
\qquad \Re s>0,
\]

where \(T_R\) is the first hitting time of the right endpoint. In layer j the backward equation is

\[
D_j u_j''+(Q^T-sI)u_j=0.
\]

The outer boundary conditions are

\[
u_1'(a_0;s)=0,\qquad
u_{N+1}(a_{N+1};s)=\mathbf 1.
\]

For an internal interface \(a_r\), the finite-offset restart conditions are statewise:

- closed gate: \(u_\sigma(a_r^-)=u_\sigma(a_r-\epsilon)\) and \(u_\sigma(a_r^+)=u_\sigma(a_r+\epsilon)\);
- open gate:
  \[
  u_\sigma(a_r^-)=u_\sigma(a_r^+)
  =p_{r,-}u_\sigma(a_r-\epsilon)+p_{r,+}u_\sigma(a_r+\epsilon),
  \]
  with \(p_{r,-}=D_r/(D_r+D_{r+1})\) and \(p_{r,+}=D_{r+1}/(D_r+D_{r+1})\).

Taking \(\epsilon\to0\) gives reflecting derivatives in closed states and, in open states, continuity plus Fick derivative matching:

\[
u_\sigma(a_r^-)=u_\sigma(a_r^+),\qquad
D_r u_\sigma'(a_r^-)=D_{r+1}u_\sigma'(a_r^+).
\]

The first-passage transform, CDF and density are

\[
\widehat f_\sigma(s)=u_{1,\sigma}(x_0;s),
\]

\[
F_\sigma(t)=\mathcal L^{-1}\!\left[\frac{\widehat f_\sigma(s)}s\right](t),
\qquad
f_\sigma(t)=\mathcal L^{-1}[\widehat f_\sigma(s)](t).
\]

The mean \(m_{j,\sigma}(x)=\mathbb E_{x,\sigma}[T_R]\) solves

\[
D_jm_j''+Q^Tm_j=-\mathbf1
\]

with the limiting interface conditions, reflecting left boundary and \(m_{N+1}(a_{N+1})=0\).

## 2. Exact model parameters

\[
(a_0,a_1,a_2,a_3,a_4)=(0,0.25,0.50,0.75,1),
\]

\[
(D_1,D_2,D_3,D_4)=(0.7,1.2,0.5,1.0),
\]

\[
(\alpha_1,\alpha_2,\alpha_3)=(1.3,0.6,0.9),
\quad
(\beta_1,\beta_2,\beta_3)=(0.8,1.1,0.4),
\]

\[
x_0=0.1325.
\]

Gate-state order is \((CCC,CCO,COC,COO,OCC,OCO,OOC,OOO)\). Time points are \(0.1,0.25,0.5,1,2,4,8,12\). Talbot inversion degrees are 24 and 32. Finite offsets are \(0.005,0.0025,0.00125\). Finite-volume meshes are \(h=0.0125,0.00625,0.003125\).

## 3. Time-domain inversion and PDE comparison

The inverse-Laplace calculation was compared with an independently assembled finite-volume semigroup using the exact discrete generator. At the finest mesh \(h=0.003125\), over all eight initial gate states and all eight times:

- Maximum relative density error, limiting BVP versus FV: \(1.442\times10^{-5}\).
- Maximum relative CDF error, limiting BVP versus FV: \(3.594\times10^{-5}\).
- Maximum relative Talbot degree-24/32 difference: \(8.84\times10^{-9}\) for density and \(4.09\times10^{-10}\) for CDF.
- Maximum error in \(F(t)+S(t)=1\): \(1.64\times10^{-6}\).
- All sampled first-passage densities were positive; the CDF was increasing at all sampled times.

At \(\epsilon=0.00125\), the maximum relative differences from the finest FV calculation were \(0.8403\%\) for density and \(1.2017\%\) for CDF. These offset errors decrease as \(\epsilon\) is reduced.

The finite-volume CDF mesh differences from the finest mesh were \(5.43\times10^{-4}\) for \(h=0.0125\) and \(2.12\times10^{-4}\) for \(h=0.00625\).

## 4. Renewal-resolvent identity check

For the survival transform

\[
\widehat S(s)=
\int_{a_0}^{a_4}\mathbf1^T
\mathsf R(x,s\mid x_0)\,dx,
\]

the first-passage transform obeys

\[
\widehat f(s)=1-s\widehat S(s).
\]

At \(s=0.7\), \(\epsilon=0.00125\), and 12-point segmented Gauss-Legendre integration, the integrated matrix renewal resolvent and the independent backward BVP gave:

- Relative difference: \(6.5232\times10^{-13}\).
- Maximum absolute difference: \(2.7925\times10^{-13}\).

This directly connects the first-passage calculation to the matrix-valued renewal resolvent.

## 5. Mean first-passage times

The limiting inhomogeneous backward BVP gives:

| Initial gate | Mean \(T_R\) |
|---|---:|
| CCC | 6.8673893842 |
| CCO | 6.3032180561 |
| COC | 6.6289874744 |
| COO | 5.7878941737 |
| OCC | 6.2289679131 |
| OCO | 5.1303435066 |
| OOC | 5.6247336874 |
| OOO | 3.2233280508 |

For stationary independent initial gates, the product stationary weights are used, with

\[
\pi_r(C)=\frac{\alpha_r}{\alpha_r+\beta_r},\qquad
\pi_r(O)=\frac{\beta_r}{\alpha_r+\beta_r}.
\]

The stationary-initial-gate mean first-passage time is

\[
\mathbb E_\pi[T_R]=6.0105654760.
\]

The independent finite-volume mean at \(h=0.003125\) differs from the continuum BVP mean by \(3.412\times10^{-6}\) in relative Euclidean norm.

## 6. Independent Gillespie first-passage validation

A separate C++ Gillespie CTMC simulator was run on a 16-cell grid with \(h=0.0625\). The left boundary is reflecting; the right boundary is absorbing. The absorbing jump rate from the last cell is \(2D_4/h^2\). Each of the eight initial gate configurations used 10,000 trajectories, for 80,000 total trajectories. The RNG is std::mt19937_64 with seed 20261208.

Compared with the exact finite-volume CTMC:

- Mean absolute CDF z-score across 48 state/time points: 0.6723.
- Median absolute CDF z-score: 0.5635.
- 97.92% of CDF points lie within two Monte Carlo standard errors.
- Maximum absolute CDF difference: 0.01112.
- For each initial gate state, the Monte Carlo mean hitting time lies within 0.81 standard errors of the exact finite-volume mean.
- Stationary-mixture mean: 6.00037 (Monte Carlo) versus 6.01823 (finite volume).

The raw 80,000-hit-time CSV is attached to the conversation; its SHA-256 is recorded below.

## 7. Source, input and raw-data fingerprints

| Artifact | SHA-256 |
|---|---|
| code/n3_first_passage.py | fc8ebefb82311e45029ccaccecdf9873340d0760ebe5d95c295187ae2295c009 |
| code/validate_n3_fpt_renewal_identity.py | 7fa343f225adcb5ae0265c6957561aafc863e5d035d6f149b095a9010fc14536 |
| code/n3_fpt_mc.cpp | 77d6a3161056cc916fdfb0c76de2934fe9301fb2bbb1de40450535e708d39b6e |
| code/analyze_n3_fpt_mc.py | c141e109c1a3303b74d32f59af58a4b395cdc057ab7a4272f89af90862b1ee2e |
| First-passage input manifest | 2f061f5984acb907afa06849b74053774097185ec3ee00e932c45fdf89829ff4 |
| Full native first-passage JSON | 6b254854eff1ab445b0bf724dd9015e6cbb4dfd949a404fd7409310309ae62a0 |
| Renewal/BVP identity output | a821b4cb238f04029e12bce505d8c2d8e211762dfa348b110a6c79ae4c7955ed |
| Raw Gillespie hit-time CSV | b4e9a6b0cce0e8938de7b11e8e9b362efe0be3e825bc49226dbd912e822fe70f |

## 8. Runtime environment and reproduction

- Environment: ChatGPT Linux container
- OS: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPUs: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- C++ compiler: g++ 14.2.0
- C++ flags: -O3 -std=c++17 -march=native

Reproduction commands:

~~~bash
python code/n3_first_passage.py
python code/validate_n3_fpt_renewal_identity.py
g++ -O3 -std=c++17 -march=native code/n3_fpt_mc.cpp -o n3_fpt_mc
./n3_fpt_mc 10000
python code/analyze_n3_fpt_mc.py
~~~

The raw trajectory CSV is preserved as a conversation attachment; the source, summary data, CDF curves, renewal/BVP identity result, Monte Carlo aggregate comparison and this provenance record are archived in the research branch.
