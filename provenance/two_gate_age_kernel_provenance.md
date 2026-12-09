# Two-gate semi-Markov age-kernel provenance

**Run date:** 2026-12-08  
**Project branch:** research/semimarkov-single-interface  
**Model:** two independent alternating semi-Markov gates coupled to one common Brownian first-arrival time.

## 1. Exact source and input fingerprints

| Artifact | SHA-256 | Git blob SHA |
|---|---|---|
| Executed source: \`code/validate_two_gate_age_kernel.py\` | \`96e93c11af413b10e82993fdc6063c1b06489a173a5c69a69f04356feb5b7ccc\` | \`65e27ea8daa8436d41eb639700242f295f186d42\` |
| Single-gate dependency: \`code/validate_single_gate_age_kernel.py\` | \`3d92af19357e00f85c54ab3d264e61072b0aee3e1c01b6b73ecd6b09e849aa91\` | \`64140e6bc28afe7932568e0b5b79e374c89bb161\` |
| Input manifest | \`4234609e5ee5575e1a3b838b779d0109ec4b3ac20651b5c4dec4c175041e3df8\` | — |
| Local native result JSON | \`12859e81720b63f70bb1335a0f09ecc35dac114ceb7db54d25cee4a29bd94503\` | — |
| Archived validation JSON | numerical values retained; normalized JSON serialization | \`24566db351205f9625d41d3d8878a23298e0cdbd\` |

The repository JSON retains the numerical values and runtime metadata from the local run. Its JSON whitespace was normalized during repository upload; the local native output hash is recorded separately.

## 2. Runtime environment

- Environment: ChatGPT Linux container
- OS/platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Execution: CPU only
- Runtime: 0.5489 seconds

## 3. Fixed non-Markov inputs

Gate 1:

\[
\tau_{1,C}=0.8,\quad \tau_{1,O}=1.1,\qquad
k_{1,C}=1.6,\quad k_{1,O}=2.1.
\]

Gate 2:

\[
\tau_{2,C}=0.9,\quad \tau_{2,O}=0.7,\qquad
k_{2,C}=1.4,\quad k_{2,O}=1.8.
\]

Initial states and ages:

\[
(G_1,A_1)=(C,0.25),\qquad
(G_2,A_2)=(O,0.4).
\]

Final time \(T=3\). Marginal age kernels use \(dt=5\times10^{-4}\) and \(1.25\times10^{-4}\), with a 40-switch truncation. Independent joint Monte Carlo uses 300,000 trajectories and seed 20261208.

## 4. Joint probability and Monte Carlo validation

State order is \((CC,CO,OC,OO)\). The fine-grid product age kernel gives

\[
P(CC,CO,OC,OO)
=
(0.2392289990,\ 0.1812723400,\ 0.3296826333,\ 0.2498122830).
\]

The joint total mass is \(0.9999962553\). The two marginal age-kernel mass defects are \(3.31\times10^{-7}\) and \(3.41\times10^{-6}\).

The independent joint Monte Carlo probabilities are

\[
(0.2389800000,\ 0.1811500000,\ 0.3290066667,\ 0.2508633333).
\]

The four absolute z-scores are

\[
(0.320,\ 0.174,\ 0.788,\ 1.328).
\]

All four joint probabilities lie within 1.33 Monte Carlo standard errors of the product age-kernel result.

## 5. Exponential joint Markov limit

Gate transition rates are

\[
(\beta_1,\alpha_1)=(1.3,0.7),\qquad
(\beta_2,\alpha_2)=(0.8,1.1),
\]

where \(\beta_r\) is \(C\to O\) and \(\alpha_r\) is \(O\to C\). The joint column generator is

\[
Q_{12}=Q_1\otimes I_2+I_2\otimes Q_2.
\]

At \(T=2.5\), the age-kernel product and the exact matrix exponential \(e^{Q_{12}T}\) differ by at most

\[
2.43\times10^{-9}
\]

on the fine grid.

## 6. Shared Brownian first-hit time

For \(s=0.9\), \(L=0.4\), \(D=0.7\), and \(d=0.15\), the joint Markov first-hit kernel is evaluated as

\[
\widehat f(d,sI-Q_{12}).
\]

Its Frobenius distance from the Kronecker product of the two separately Laplace-transformed single-gate kernels is

\[
0.1047075171.
\]

This confirms the common-time structure: the joint kernel integrates \(P_{1,t}\otimes P_{2,t}\) against one Brownian first-hit density and one Laplace factor.

## 7. Reproduction

Run from the repository root:

~~~bash
python code/validate_two_gate_age_kernel.py
~~~

The script imports the single-gate age-kernel routines from \`code/validate_single_gate_age_kernel.py\` and writes \`data/two_gate_age_kernel_validation.json\`.
