# Continuous-age Weibull gating: direct space-age FV versus Renewal source solver

## Correction to the previous benchmark

The earlier Renewal reconstruction used a source right-hand side fixed at the initial spatial point and reused it for every observation probe. The renewal source equation is probe-dependent: for each observation point \(x\), each source block must use the layer Green matrix \(G_j(x,y_i)\), solve the common source system, and then compose the resulting interface continuation matrix with the first-hit matrix from the fixed initial point \(x_0\).

The corrected implementation now follows that order. The previous 3.09x speedup claim and previous sub-percent comparison are superseded and should not be used.

## Model

- \(N=2\) independent alternating Weibull gates; \((k_C,\tau_C)=(1.5,0.8)\), \((k_O,\tau_O)=(1.8,1.1)\).
- Three diffusion layers with \(D=(0.7,1.2,0.5)\), reflecting outer boundaries.
- Laplace parameter \(s=0.7\); age cutoff 11.
- The same upwind age-grid generator is used by direct FV and Renewal.
- Eight spatial cells per layer.
- Age bins per physical gate state: 4 and 6; joint age dimensions 64 and 144.
- Initial gate states (O,C), initial ages in first bins, \(x_0\) at 31% of the first layer; probes at 69% of each layer.

## Corrected results at \(\epsilon/L=0.01\)

| Age bins per gate state | Direct FV time (s) | Renewal time (s) | FV/Renewal speed ratio | Full-probe relative error | Age-marginal max error | Minimum Renewal entry |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.1142 | 0.1648 | 0.69x | 0.6321% | 0.7219% | \(3.99\times10^{-9}\) |
| 6 | 0.5895 | 0.8942 | 0.66x | 0.6297% | 0.7269% | \(1.89\times10^{-12}\) |

A separate three-run isolated timing at 6 age bins gave direct FV median 0.33498 s and Renewal median 0.34948 s, so FV/Renewal = 0.959. The corrected implementation therefore shows no runtime advantage for this N=2 case. It does reduce the spatial unknown count, but dense source-system assembly, spectral matrix functions and repeated probe solves offset that reduction.

The corrected Renewal and direct FV probe matrices are nonnegative.

## Finite-offset convergence

| \(\epsilon/L\) | Full-probe relative error, 4 age bins | Full-probe relative error, 6 age bins |
|---:|---:|---:|
| 0.04 | 2.6543% | 2.6462% |
| 0.02 | 1.2964% | 1.2921% |
| 0.01 | 0.6321% | 0.6297% |
| 0.005 | 0.3051% | 0.3038% |

Adjacent empirical slopes are 1.03--1.05, consistent with \(O(\epsilon)\).

## Additional checks

- Age-grid change, 4 to 6 bins per physical state: 6.42% in the selected age-marginal observable.
- Spatial-grid changes at 6 age bins: 6 to 8 cells/layer 1.694%; 8 to 10 cells/layer 1.096%.
- Tensor spectral inverse versus direct dense inverse: relative error \(2.15\times10^{-15}\).
- Maximum Renewal source linear residual: \(2.96\times10^{-13}\).
- Minimum sampled Renewal entry: \(1.88\times10^{-12}\).

## Interpretation

The corrected benchmark confirms positivity and first-order finite-offset convergence. It does not demonstrate a speedup over direct FV for N=2 at the tested resolutions. The source-point method reduces spatial unknowns, while the current dense Renewal implementation retains substantial matrix-function and source-solve overhead.

The next performance target is a matrix-free age-state operator and batched block-tridiagonal solve. N=3 expansion should follow only after the same probe-dependent reconstruction and positivity checks pass.

## Reproducibility

The exact corrected source, fixed input, native result, report and provenance are archived in:

- \`artifacts/corrected_weibull_n2_archive.tar.gz\`
- Archive SHA-256: \`b5144ad2415f844c2d0eab32716e337103f24336cd4b91d1851386415aea740b\`
- Corrected source SHA-256: \`05fdb16c1c190ce5502edd856b0bab64718cac53af714e580f72eb2b2904e542\`
- Input SHA-256: \`806c10e3f182ce4841bdc3437dc2275381710867b1c6a3e9566c5d4c91388f32\`
- Native result SHA-256: \`e32106b7cf9c3ef9686295eeda1aa6ab3ba65454e20a912398717be06d0369f8\`
