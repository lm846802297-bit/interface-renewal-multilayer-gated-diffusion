# Corrected N=2 Weibull Renewal benchmark provenance

- Execution: ChatGPT Linux local CPU, no CI.
- CPU: Intel Xeon Platinum 8573C; 5 visible CPUs.
- Platform: Linux 6.18.64 x86_64, glibc 2.41.
- Python 3.13.5; NumPy 2.3.5; SciPy 1.17.0.

## Exact fingerprints

- Corrected executed source SHA-256: \`05fdb16c1c190ce5502edd856b0bab64718cac53af714e580f72eb2b2904e542\`
- Canonical input SHA-256: \`806c10e3f182ce4841bdc3437dc2275381710867b1c6a3e9566c5d4c91388f32\`
- Corrected native result SHA-256: \`e32106b7cf9c3ef9686295eeda1aa6ab3ba65454e20a912398717be06d0369f8\`
- Three-run timing source SHA-256: \`b769a7a62565107898e88f09b76120a91419eca380e4a372173685699e4c9bd5\`
- Three-run timing input SHA-256: \`0ef3b3135bed9697e2b3b8d145680dd0ad7583a13645ca9ce27dae717a634ae2\`
- Corrected archive SHA-256: \`b5144ad2415f844c2d0eab32716e337103f24336cd4b91d1851386415aea740b\`

## Numerical results

- Full-probe relative error at \(\epsilon/L=0.01\): 0.6321% (4 age bins), 0.6297% (6 age bins).
- Maximum age-marginal relative error at \(\epsilon/L=0.01\): 0.7219%, 0.7269%.
- Finite-offset slopes: 1.03--1.05.
- Maximum source-system relative residual: \(2.96\times10^{-13}\).
- Minimum sampled Renewal entry: \(1.88\times10^{-12}\).
- Tensor spectral inverse relative error: \(2.15\times10^{-15}\).
- Six-bin isolated timing: direct FV median 0.33498 s; Renewal median 0.34948 s; FV/Renewal = 0.9585.

## Correction record

The earlier implementation formed a fixed initial-point source right-hand side and reused it for every observation probe. The correct source equation depends on the observation point \(x\) through \(G_j(x,y_i)\). The corrected implementation constructs a probe-dependent right-hand side, solves \(H X(x)=B(x)\), forms the interface continuation matrices, and composes them with the first-hit kernel from the fixed initial point \(x_0\). The previous 3.09x speedup claim is superseded.
