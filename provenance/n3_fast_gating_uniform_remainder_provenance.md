# N=3 fast-gating local-resistance surrogate provenance

**Run date:** 2026-12-07  
**Model:** four heterogeneous diffusion layers, three independent two-state Markov gates, reflecting left boundary and absorbing right boundary.

## Fingerprints

| Artifact | SHA-256 |
|---|---|
| Executed source | 360d7c89c8648d8edfc27d1211b357b1da87555119c5c791d393cbc4fde55a85 |
| Input manifest | e1e806ab4ae9eff161366a83a52441736207ebf8f03e666a5d775f195c197852 |
| Full native JSON | 38de0e6fc83d4b1f4c91636b95250a9a6a8eb09792f7543c8fd20150f4029f40 |
| Compressed native JSON | 366e8ba6dda9eca3837907be99839ddfb7df31d9e6cbe6f5416ca9a60a756f94 |

## Environment

- ChatGPT Linux container
- Linux 6.18.64, x86_64, glibc 2.41
- AMD EPYC 9V74 80-Core Processor
- Python 3.13.5
- NumPy 2.3.5
- SciPy 1.17.0
- Runtime: 13.77 seconds

## Reproduction

~~~bash
python code/fast_gating_uniform_remainder.py
~~~

## Fixed benchmark

\[
(a_0,\ldots,a_4)=(0,0.25,0.50,0.75,1),
\]

\[
D=(0.7,1.2,0.5,1.0),\quad
\bar\alpha=(1.3,0.6,0.9),\quad
\bar\beta=(0.8,1.1,0.4),\quad x_0=0.1325.
\]

The sampled compact Laplace set is the rectangle \(0.2\le\Re s\le2\), \(|\Im s|\le1\), evaluated on a 3-by-3 grid. Gate rates are \(\gamma=64,256,1024,4096,16384\).

## Numerical checks

- The decoupled local-resistance transfer surrogate was evaluated on all 45 gamma/Laplace-grid pairs. It is exact for that scalar surrogate, not an exact reduction of the full multi-gate switching-diffusion problem.
- The largest sampled value of \(\left|\gamma(F_\gamma-F_0-C/\sqrt\gamma)\right|\) was 10.6903.
- Full space-gate finite-volume generators were independently solved at complex Laplace parameters.
- Two-grid Richardson maximum relative errors were \(1.75\times10^{-6}\), \(4.72\times10^{-9}\), \(2.62\times10^{-9}\), and \(1.70\times10^{-8}\) at gamma 256, 1024, 4096, and 16384 respectively.
- The largest initial-gate spread at gamma 16384 was \(1.07\times10^{-14}\).
- Source was syntax-checked with python -m py_compile before archiving.

The archived 9-point remainder scan is for the scalar local-resistance surrogate only. The former claim that it proves a compact-uniform remainder theorem for the full multi-gate model has been withdrawn. The N=2 full backward-BVP comparison is archived in fast_gating_modal_coupling_review.md.
