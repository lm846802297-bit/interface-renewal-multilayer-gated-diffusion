# N=3 Weibull age-state factorization validation

## Scope

This experiment validates the independent-gate component of the continuous-age N=3 model. It is a prerequisite check for the full spatial Renewal solver, not a full space-age solver benchmark.

Three independent alternating Weibull gates are simulated with exact residual-life sampling. The empirical eight-state joint distribution is compared with the tensor product of the three empirical marginals. The exponential \(k=1\) limit is independently checked against the eight-state Kronecker-sum matrix exponential.

## Fixed parameters

- N=3
- Final time: 3.0
- Initial states: (C,O,C)
- Initial ages: (0.20, 0.35, 0.10)
- Scales: (0.8,1.1), (0.9,0.7), (1.0,0.85)
- Shapes: (1.4,1.8), (1.6,2.0), (1.3,1.7)
- 500,000 trajectories; seed 20261208

## Results

- Maximum absolute difference between the empirical joint state distribution and the tensor product of empirical marginals: \(7.3094\times10^{-4}\).
- Maximum difference measured in joint-state standard errors: 1.524.
- Exponential-limit Kronecker-sum versus product-semigroup maximum absolute error: \(2.22\times10^{-16}\).
- Exponential-limit probability mass error: \(1.33\times10^{-15}\).

The Weibull result is consistent with statistical fluctuations for 500,000 independent trajectories. The exponential limit agrees with the exact Kronecker-sum construction to floating-point precision.

## Boundary of this validation

This confirms the independent N=3 age-process factorization and the Markov limit. It does not validate the common-Brownian-first-hit Renewal coupling or the full spatial-age resolvent. Those remain the next solver acceptance tasks.
