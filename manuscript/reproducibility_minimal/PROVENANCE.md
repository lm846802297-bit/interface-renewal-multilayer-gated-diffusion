# Provenance: matched-mean gate-memory control

## Model and run

- Model: N=3, four layers, D=(0.7, 1.2, 0.5, 1.0).
- Weibull gate parameters: (kC,tauC)=(1.4,0.8), (kO,tauO)=(1.8,1.05).
- Mean dwell times: muC=0.72913867, muO=0.93375107.
- Exponential control rates: lambdaC=1/muC, lambdaO=1/muO.
- Initialization: CCC, all gate ages zero; x0=0.31 ell in first layer.
- Age discretization: four bins/state, cutoff 8.4.
- Spatial FV: eight cells/layer (32 spatial cells total).
- Sample times: 0.1, 0.25, 0.5, 1, 2, 4, 8.

## Execution environment

- Python 3.13.5
- NumPy 2.3.5
- SciPy 1.17.0
- Linux x86_64; AMD EPYC 9V74; 5 allocated CPUs; 5.8 GiB RAM visible.

## Re-execution fingerprints

- Weibull runner SHA-256: a1f5eca54a097a42fa9a0bb78d45650ebee41510e40e4725e6976f241822586d
- Exponential runner SHA-256: 35b98ae34aecba65cda514853421f56e7c5aa92b75eb234c20d02d48d33e1b4c
- Solver SHA-256: 71f30542a78f509a8d163916a93372a2eee54a7e19a7aa09dc6caacf8f622eb1
- Weibull native JSON SHA-256: bcda391764ec7904fa182d96b5cc87da7952234974674a269e4d6c44d0c28316
- Exponential native JSON SHA-256: 643a4e2f1ec9f82bbeecd6852cb483f4c2580a4aae5ff28760eb4f889aca73d4
- Comparison JSON SHA-256: 03080e1e4b49e6ee842f4f8774692262a00105286ea259219d1033dcd5e523ad
- Figure PDF SHA-256: 662903d582584c5ff338f90a3495377cf4514740e5aa7802225529d7ec676242
- Figure PNG SHA-256: ac968987f31833cdf94143d19b5ad6efd1d783838f2b7019d9bac5caa5101808

## Numerical checks

- Weibull probability-mass error: 3.83e-13; minimum layer occupation: 6.33e-5.
- Exponential probability-mass error: 9.39e-14; minimum layer occupation: 2.39e-5.
- At t=1, P4(Weibull)=0.0910413 and P4(exponential)=0.0564466.
- Maximum full-vector relative Euclidean difference on the sampled window: 19.7726% at t=1.

The runner scripts were re-executed locally. The archived native arrays and comparison values agree with the re-execution to the displayed precision.
