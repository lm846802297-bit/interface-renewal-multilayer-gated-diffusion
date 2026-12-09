# Layer-integrated occupation calculation provenance

## Task

Compute the Laplace transforms of the particle's occupation probabilities in each diffusion layer for the existing corrected N=2 and N=3 Weibull benchmarks. The Renewal method uses the exact layer-integrated killed Green kernel and the same \(2N\)-source coefficient matrix as the pointwise resolvent. Direct space-age finite volume is used as an independent spatial discretization check.

## Exact source and input

- Executed source: \`manuscript/code/layer_occupation_executed.py\`
- Executed source SHA-256: \`446735f7c8bd323d00df5fdbf4ea0a467e7578092efadf74641af135e0cfcb6c\`
- Input file: \`manuscript/provenance/layer-occupation-inputs.json\`
- Input SHA-256: \`0823f81cab44461bcf7d61255f0a3919355fbcde0f78be9ccfd59876593386e7\`
- Native local result SHA-256: \`5de09c9b27aa49ffd189ed687aad09ca5a68c1216ac35a9e7c942373d238a22b\`
- Compact repository result: \`manuscript/provenance/layer-occupation-results.json\`

## Environment

- Execution: local ChatGPT Linux container, CPU-only.
- CPU: Intel Xeon Platinum 8573C; 5 visible CPUs.
- Platform: Linux 6.18.64 x86_64, glibc 2.41.
- Python 3.13.5; NumPy 2.3.5; SciPy 1.17.0.
- No GitHub Actions were used for the calculation.

## Model and initial conditions

Both models have unit total length and equal-width layers. The offset is \(\epsilon/\ell=0.01\), where \(\ell=1/(N+1)\) is the layer width. The particle starts at \(x_0=0.31\ell\) in the first layer. The primary initial gate-age law is the product of the stationary distributions of the discrete upwind Weibull age generators. The N=2 original fixed initial gate state \((O,C)\), with both ages in their first bins, is also evaluated as a separate initial-condition check.

- N=2: \(D=(0.7,1.2,0.5)\), \(k_C=1.5\), \(\tau_C=0.8\), \(k_O=1.8\), \(\tau_O=1.1\), \(s=0.7\), age bins/state \(4,6\), age cutoff \(11\).
- N=3: \(D=(0.7,1.2,0.5,1.0)\), \(k_C=1.4\), \(\tau_C=0.8\), \(k_O=1.8\), \(\tau_O=1.05\), \(s=0.8\), age bins/state \(2,3\), age cutoff \(8.4\).
- Direct FV: 8 spatial cells per layer; same upwind age generator as Renewal.

## Results and acceptance checks

For the finer age grids:
- N=2, \(s=0.7\): Renewal \(\widehat P_j=(0.676493,0.429614,0.322465)\); direct FV \((0.675943,0.430908,0.321720)\).
- N=3, \(s=0.8\): Renewal \(\widehat P_j=(0.563181,0.325663,0.209174,0.151981)\); direct FV \((0.562578,0.326507,0.209501,0.151414)\).
- Maximum layerwise relative discrepancy: 0.3004% for N=2 and 0.3746% for N=3.
- Probability conservation: \(\sum_j\widehat P_j=1/s\), with Renewal row-mass errors \(4.5\times10^{-13}\) (N=2) and \(1.7\times10^{-12}\) (N=3).
- Maximum Renewal source residual: \(2.1\times10^{-13}\).
- All integrated resolvent matrix entries are positive.
- Analytic layer-integrated Green formula versus adaptive quadrature: maximum relative error \(5.6\times10^{-11}\) (N=2), \(5.4\times10^{-11}\) (N=3).
- Age-grid change in Renewal occupation vector: 0.574% (N=2, 4 to 6 bins/state); 0.341% (N=3, 2 to 3 bins/state).

## Physical interpretation

The normalized Laplace-weighted occupation shares \(s\widehat P_j(s)\) are:
- N=2: \((0.473545,0.300730,0.225725)\).
- N=3: \((0.450545,0.260531,0.167340,0.121585)\).

The initial layer has the largest discounted occupation share, and the share decreases across successive layers. The N=2 fixed initial gate state \((O,C)\) gives a distinct share vector \((0.432505,0.347609,0.219886)\), showing the effect of initial gate configuration on transient occupation.

All gate/diffusion time-scale ratios exceed one in these benchmarks, so the mean residence time of each gate state is longer than the characteristic diffusion time across a layer.

## Scope

These are Laplace-domain occupation observables at the stated \(s\) values. They are not time-domain curves \(P_j(t)\). The Renewal and direct FV solvers share the same discretized age generator; the comparison independently checks the spatial discretization and the layer-integration reconstruction.


## Plotting source and figure fingerprints

- Plotting source: \`manuscript/plotting/plot_layer_occupation.py\`
- Plotting source SHA-256: \`6676f070c53037069e9343ffa0a2facf4a7c3866623ef9d6899f76f411f682b7\`
- Figure data: \`manuscript/figure-data/layer-occupation-laplace.json\`
- Figure data SHA-256: \`74e1a12c32de1f473e6e8bce24dd3828515b9ce675f906052ff7287d143243ad\`

Generated locally from the archived plotting source and figure data:
- \`layer_occupation_shares.pdf\`: SHA-256 \`6c698bb7ad8f95100b2e8c62895a2b687f6d9caf1d00a4853846484dfbd56e6d\`
- \`layer_occupation_shares.png\`: SHA-256 \`bff5a249b4020a93f9b5eea0daaf510b8323de54ee8eb1d04ae6c1d3fb7ff7aa\`
- \`gate_diffusion_timescales.pdf\`: SHA-256 \`b5ab7c8f2940a9d3cc517ab1fa427851c58ea5f746a2493661f093ba40ea7984\`
- \`gate_diffusion_timescales.png\`: SHA-256 \`c9e088e8123369daf2015a9ce12d3e3bae7b80b039c58cb7084e676d3cae16a1\`

The repository compact numerical result has SHA-256 \`1a7e443a7e730db1b8c184e574cf4b02c171697da0e6f58baf19e33a2d1385e4\`. The local native result file is separately identified above by its own hash.


## Portable repository source

The local executed source SHA-256 above identifies the exact calculation source. The repository copy uses a script-relative outputs directory for generated results; this portability-only change does not alter the numerical algorithm or the archived local execution fingerprint. The current Git blob for manuscript/code/layer_occupation_executed.py is 40e6f2d7b66ae9d83536659fc3cb9b4988a99a8f.
