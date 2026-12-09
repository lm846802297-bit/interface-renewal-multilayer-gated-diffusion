# N=3 slow-gating averaging provenance

**Run date:** 2026-12-07  
**Project branch:** research/multilayer-stochastic-gated-interfaces  
**Model:** four diffusion layers, three independently switching Markov-gated interfaces, reflecting left boundary, absorbing right boundary.

## 1. Source and data fingerprints

| Artifact | SHA-256 / Git fingerprint |
|---|---|
| Locally executed source | e7a41c747f3d80d550f4d0cad278bef3da6a01cec4d6411987045bee6c21d992 |
| Repository source file | dc18e6bf66adc386860637991ba58d27205fa9af7497eaeb9b81b74d01e8ee0f |
| Git blob: code/n3_slow_gating_asymptotics.py | d7cd0aace12ee0dc0f582df21e12e18d85e24f49 |
| Input manifest | 7d0aa22de740fa38e63533c46a9fb9c098556d7a9f2cd3e1aa8563ae5ccc0df4 |
| Full native local output JSON | 4fa842ce90f3821cfa4e50a8a1228843626587c4b748ff0631c2c2d6eca9d5c3 |
| Git blob: data/n3_slow_gating_summary.json | b409496f8c05711089693329e7ac05bbf58d1ac1 |

The JSON summary retains the executed-source fingerprint and the repository-source fingerprint separately. The full native result file is preserved as a conversation artifact at /mnt/data/n3_slow_gating_results.json.

## 2. Runtime environment

- Environment: ChatGPT Linux container
- OS/platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Execution: CPU only
- Runtime: 26.92 seconds

Reproduction command:

~~~bash
python code/n3_slow_gating_asymptotics.py
~~~

## 3. Input parameters

\[
(a_0,a_1,a_2,a_3,a_4)=(0,0.25,0.50,0.75,1),
\]

\[
(D_1,D_2,D_3,D_4)=(0.7,1.2,0.5,1.0),
\]

\[
(\bar\alpha_1,\bar\alpha_2,\bar\alpha_3)=(1.3,0.6,0.9),
\qquad
(\bar\beta_1,\bar\beta_2,\bar\beta_3)=(0.8,1.1,0.4),
\]

\[
x_0=0.1325.
\]

Mean scan uses \(h=0.03125\); CDF scan uses \(h=0.125\); projection identity uses \(h=0.03125\). Mean-rate values are \(\gamma=0.01,0.005,0.002,0.001,0.0005\); slow-time CDF values use \(\gamma=0.1,0.05,0.02,0.01\).

## 4. Numerical acceptance

1. Reduced state count: 12, equal to \(N2^{N-1}\).
2. Reduced generator column-balance residual: \(3.89\times10^{-16}\).
3. Projection identity \(CB=I\): \(4.44\times10^{-16}\).
4. Fast-generator null residual \(L_{\rm diff}B\): \(1.42\times10^{-14}\).
5. Projected generator residual \(CQB-R\): \(2.00\times10^{-15}\).
6. Full finite-volume \(\gamma\mathbb E[T_R]\) converges to the reduced-chain mean coefficients for all seven closed initial configurations.
7. Full finite-volume slow-time CDF converges to the reduced-chain CDF as \(\gamma\downarrow0\).
8. The all-open physical mean converges to the rare-closure formula \(4.3519171149\).

The finite-volume tests are independent of the analytic overlap-length construction of the reduced generator. The projection identity directly checks the effective generator on the finite-volume fast-equilibrium subspace.

## 5. Key results

- Slow mean coefficient for stationary initial gate states:
  \[
  \sum_\sigma\pi_\sigma\mu_\sigma=3.5532888956.
  \]
- Initial all-open probability under stationary gates: \(0.0758457229\), producing an atom at zero in the slow-time limiting FPT distribution.
- Stationary slow-time median: \(2.48162885\).
- Stationary slow-time 90% quantile: \(8.34797274\).
- All-open initial physical mean limit:
  \[
  \lim_{\gamma\downarrow0}\mathbb E_{OOO}[T_R]=4.3519171149.
  \]

The distinction between the slow-time distribution and the unscaled all-open mean is retained in the research note: rare closure events have probability \(O(\gamma)\) but can produce an \(O(\gamma^{-1})\) delay.

## 6. Archived artifacts

- code/n3_slow_gating_asymptotics.py: repository runner.
- data/n3_slow_gating_summary.json: reduced generator, CDFs, mean scans, projection residuals, and all-open mean limit.
- topics/multilayer-stochastic-gated-slow-limit.md: derivation and theorem.
- /mnt/data/n3_slow_gating_results.json: full native local output.
