# N=3 age-grid refinement provenance

## Task

Increase the N=3 Weibull gate-age discretization from three to four age bins per physical gate state. Compare the stationary product age law and all eight deterministic initial gate configurations at matched times. Compare the four-bin Renewal curves with the archived three-bin results and an independent direct finite-volume evolution.

## Fixed inputs

- Diffusion coefficients: D=(0.7, 1.2, 0.5, 1.0).
- Weibull parameters: k_C=1.4, tau_C=0.8, k_O=1.8, tau_O=1.05.
- Four equal-width layers on [0,1]; reflecting outer boundaries.
- Initial particle position: x0=0.31 ell in the first layer.
- Age cutoff: 8.4; four bins per gate state; age-bin width 2.1.
- Restart offset: epsilon/ell=0.01.
- Talbot degree 16 at t=(0.1,0.5,1,4,12); degree 12 checks at t=0.5,4.
- Direct FV: four spatial cells per layer at the same five times.
- Initial conditions: stationary product age law and CCC, CCO, COC, COO, OCC, OCO, OOC, OOO, with ages in their first bins.

## Age-grid convergence

| Time | Stationary initial age: relative change 3 to 4 bins | Maximum over deterministic initial gates |
|---:|---:|---:|
| 0.1 | 1.4486% | 1.5986% |
| 0.5 | 0.6265% | 3.3743% |
| 1 | 0.5037% | 2.9808% |
| 4 | 0.0870% | 0.2316% |
| 12 | 0.0000561% | 0.0001000% |

The age-grid changes are largest at early times and decrease as the gate-age process evolves. The stationary-initial curve changes by 1.4486% at t=0.1, while the maximum over deterministic gate configurations is 3.3743% at t=0.5. By t=4, the maximum is 0.2316%; by t=12, all differences are below 1e-6 in relative norm. Direct FV at the same four-cell spatial grid gives the same age-grid trend.

## Numerical checks

- Talbot degree 12 versus 16: maximum relative difference 2.15e-8.
- Degree-16 probability-mass error: at most 2.31e-11.
- All degree-16 layer occupations are positive.
- Direct-FV four-cell mass error: 8.06e-14; all FV layer occupations are positive.
- Renewal versus direct FV (four cells/layer), stationary initial age: relative curve difference 0.086% to 0.253%.
- Direct-FV age-grid changes from three to four bins at the same spatial grid agree with the Renewal age-grid trend.

## Source, data, and environment fingerprints

- Solver source: manuscript/code/layer_time_domain.py; SHA-256 71f30542a78f509a8d163916a93372a2eee54a7e19a7aa09dc6caacf8f622eb1.
- Original executed Talbot runner SHA-256 (local archived runner): 75ec1923cd3de4248344d56344d8f3bc3cf3a96f812de6f97dd487ae244fcb34.
- Portable repository Talbot runner: `manuscript/code/run_n3_age4_point.py`; Git blob `cf0341bb4ce7037b195fa4184caeedc5b32125b9`; imports the solver relative to the script and writes outputs under `manuscript/code/outputs/`.
- Original executed FV runner SHA-256 (local archived runner): 3818e8070a0ee554bb40f0c2779085c33e02dc1c5510a1b6eac89c84e54971e6.
- Portable repository FV runner: `manuscript/code/run_n3_age4_fv4.py`; Git blob `d3955d44b7c3f892a2e65b6f74998cb2945a45c0`; imports the solver relative to the script and writes outputs under `manuscript/code/outputs/`.
- Input manifest: manuscript/provenance/n3-age4-refinement-inputs.json; SHA-256 b1daf2b6003202153239d72d626f8f50f135ad7a90e59b3d4dd2f354817cbae1.
- Numerical summary: manuscript/figure-data/n3-age4-refinement-summary.json; SHA-256 43b5e15e3c165550b4536f2ddcb5243cdd6577286822ac691c8fc50318fd1841.
- Curve data: manuscript/figure-data/n3-age4-refinement.csv; SHA-256 1e17d1374c70326c6b07ca5917cce4679600b544981cdec2a52fee208395b5ac.
- Plotting source: manuscript/plotting/plot_n3_age4_refinement.py; SHA-256 1d3d8c5694eefc0c8a5919190637fd7830e7dabb4011d16c8f0ed48dd1d1970e.

Execution used the local ChatGPT Linux CPU environment: Linux 6.18.64 x86_64, AMD EPYC 9V74, five visible CPUs, Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. No GitHub Actions were used.

The complete native result JSON (SHA-256 a1d7b054ee1cbd5b3641b336294808c07f8450e5dc6dcbfb29aa939ebee01a26), raw arrays for all nine initial conditions, individual Talbot outputs, FV output, native NPZ, and generated figures are included in the downloadable reproducibility package associated with this calculation record.
