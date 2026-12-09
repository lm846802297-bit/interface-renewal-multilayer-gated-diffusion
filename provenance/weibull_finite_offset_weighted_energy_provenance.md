# Weibull finite-offset weighted-energy validation provenance

Run date: 2026-12-08  
Execution: local ChatGPT Linux container, CPU only  
Project branch: research/weibull-joint-core-closure

## Exact fingerprints

| Artifact | SHA-256 |
|---|---|
| code/validate_weibull_finite_offset_weighted_energy.py | 21b29b6ccab97fe8e30074ceb8ff857a14bc9ce16913c2e91ae13227f8f2240a |
| data/weibull_finite_offset_weighted_energy_inputs.json | ffbc3e95fe652dbdfacf4db4bc58aed4d87be82ecdc1a104d75a79f89c88e9dd |
| data/weibull_finite_offset_weighted_energy_validation.json | 3a8297eb2a738f06c446b09be7d4fdb1aa0f88a195ee58799f2146f4e5693f0c |

## Runtime environment

- OS: Linux 6.18.64, x86_64, glibc 2.41
- CPU: Intel Xeon Platinum 8573C
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Hardware: CPU
- Runtime: 22.2850 s
- Random seed: 20261208

## Fixed inputs

- Layer lengths: [0.83, 1.07, 0.94, 1.21]
- Diffusion coefficients: [1.0, 2.0, 0.7, 1.5]
- Offsets: [0.04, 0.02, 0.01, 0.005]
- Boundary identity trials: 10,000
- Weighted norm-bridge trials: 2,500 per epsilon per layer
- Boundary-corrector trials: 2,500 per epsilon
- Gauss-Legendre quadrature order: 180
- Weibull tilt: eta=0.4
- Weibull cases: (k,tau)=(1,0.8),(1.4,0.8),(2,1.1),(3,0.9)

## Numerical checks

1. Closed-interface energy boundary residual: exactly 0 over 10,000 random complex trials.
2. Open-interface variance identity maximum absolute residual: 4.55e-13 over 10,000 trials.
3. Common invariant-measure boundary identity maximum absolute residual: 3.67e-15 over 10,000 trials.
4. Weighted-to-unweighted norm bridge: maximum sampled left/right ratio 0.261501 over 10,000 profiles across four epsilon values and four layers.
5. Boundary residuals divided by epsilon^2 remained bounded; fixed-profile corrector coefficients remained bounded; corrected residuals were below 2.2e-19.
6. The exponentially tilted Weibull hazard moment formula agreed with adaptive quadrature to maximum absolute error 2.28e-13.

## Reproduction

Run from the artifact root:
python code/validate_weibull_finite_offset_weighted_energy.py

The numerical checks validate the displayed algebraic identities and scaling lemmas; they do not replace the functional-analytic proof of the generator core and resolvent theorem.
