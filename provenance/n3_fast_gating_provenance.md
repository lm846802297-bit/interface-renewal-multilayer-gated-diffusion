# N=3 fast-gating asymptotic validation provenance

**Run date:** 2026-12-07  
**Model:** four heterogeneous diffusion layers, three independent Markov-gated interfaces, reflecting left boundary and absorbing right boundary.

## 1. Exact fingerprints

| Artifact | SHA-256 / Git fingerprint |
|---|---|
| Executed source: fast_gating_asymptotic_validation.py | 1a1ed8035c5917d6162e4cd32a504a5bea2cfe32b507d0bc04e4cf5ca4cfa50a |
| Input manifest | cda694228ff9de2d1ed002b932bfbefe5139abc8f2527f9cddfb8cce1b98c12e |
| Full native JSON | feb7990a6b95b8c5a4aeb7f267a84a74a489b86a98a98ee8073f020d16fb06b6 |
| Compressed native JSON | 6ea1f7fe57e2cefeaf4c87a1fd656f271033b5af3e979ad31d497d3e05871787 |
| Git blob: code/fast_gating_asymptotic_validation.py | 9fb51f1a80979965d1e268b404fa5ee5f2a5739d |
| Git blob: data/n3_fast_gating_validation.json.gz | b5a64c85cf26b0d1479e2ca38736a8d5316ca8c7 |

The repository source import was corrected to match the executed source exactly; its SHA-256 is 1a1ed8035c5917d6162e4cd32a504a5bea2cfe32b507d0bc04e4cf5ca4cfa50a. The compressed native result decompresses byte-for-byte to the JSON whose SHA-256 is listed above.

## 2. Runtime environment

- Environment: ChatGPT Linux container
- OS/platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Execution: CPU only
- Runtime: 14.26 seconds

Reproduction command:

~~~bash
python code/fast_gating_asymptotic_validation.py
~~~

## 3. Input parameters and scans

\[
(a_0,a_1,a_2,a_3,a_4)=(0,0.25,0.50,0.75,1),
\]

\[
(D_1,D_2,D_3,D_4)=(0.7,1.2,0.5,1.0),
\]

\[
(\bar\alpha_1,\bar\alpha_2,\bar\alpha_3)=(1.3,0.6,0.9),
\quad
(\bar\beta_1,\bar\beta_2,\bar\beta_3)=(0.8,1.1,0.4),
\]

\[
x_0=0.1325.
\]

Laplace parameters: \(s=0.2,0.7,2.0\).  
Gate rates: \(\gamma=64,256,1024,4096,16384\).  
Finite-volume mesh refinement reaches \(h=0.0003125\).

## 4. Numerical acceptance

1. The first-order coefficient \(C(s)\) from the transfer-matrix derivative agrees with direct finite differences in the contact resistance to within \(9\times10^{-6}\) absolute error for all three tested s values.
2. At \(\gamma=16384\), the full finite-volume first-passage transforms agree with the contact-resistance transfer model to relative errors below \(1.6\times10^{-5}\).
3. At the same rate and finest mesh, the eight initial-gate transforms have a maximum spread below \(1.8\times10^{-14}\).
4. The mean first-passage Richardson extrapolations at \(\gamma=1024,4096,16384\) agree with the first-order square-root formula to absolute differences below \(3.1\times10^{-8}\).
5. The small-s check \(-C(s)/s\) converges to the analytic mean correction \(\sum_{a_r>x_0}a_r\rho_r\).

6. After second-order Richardson extrapolation in the finite-volume mesh, the quantity
   \[
   \gamma\left[\widehat f_\gamma(s)-\widehat f_{\rm open}(s)-C(s)/\sqrt\gamma\right]
   \]
   remains bounded over \(\gamma=1024,4096,16384\) for \(s=0.2,0.7,2.0\); its largest tested magnitude is 8.38.

## 5. Main results

\[
(\rho_1,\rho_2,\rho_3)
=(2.3639311917,0.9735230897,4.7641620717).
\]

\[
m_{\rm open}=0.6414776786,\qquad
m_1=4.6508658965.
\]

Thus

\[
\mathbb E[T_R]
=
0.6414776786+\frac{4.6508658965}{\sqrt\gamma}
+O(\gamma^{-1})
\]

for the benchmark initial position.

The full native result stores every tested gamma, mesh, Laplace parameter, initial-gate transform, stationary average, gate spread, mean, and Richardson extrapolation.
