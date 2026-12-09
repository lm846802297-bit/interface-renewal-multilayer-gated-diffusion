# Age-dependent Weibull finite-offset corrector provenance

**Run date:** 2026-12-08  
**Execution:** ChatGPT Linux container, CPU only  
**Command from repository root:** `python code/validate_weibull_age_dependent_corrector.py`

## Exact fingerprints

- Source SHA-256: `77b08fdfa17b8a5ad6ff0a5d10f6a162af161404593370fdeb82022a7939c88f`
- Input SHA-256: `2ee71a91bdc9a403e13083f7221a8d3b9c62eca431769c0873973aea89a75f3d`
- Native result SHA-256: `ac4498632b410b898ae51fce1dda060fc1c1bba329aaefe376d26cc437e34abd`

## Runtime environment

- OS: Linux 6.18.64, x86_64, glibc 2.41
- CPU: Intel Xeon Platinum 8573C; 5 logical CPUs visible
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Hardware: CPU only
- Runtime: 0.00945 s
- Fixed seed in input manifest: 20261208 (the validation is deterministic)

## Fixed inputs

- Diffusion coefficients: (1, 2)
- Weibull parameters: C: (k,tau)=(1.4,0.8); O: (k,tau)=(2,1.1)
- Age bump scales: C=1.4, O=1.7
- Spatial correction support: delta=0.25
- Offsets: 0.04, 0.02, 0.01, 0.005
- Adaptive quadrature tolerances: 1e-12 absolute and relative

## Results

- Closed-state residual divided by epsilon squared: at most 0.408.
- Open-state residual divided by epsilon squared: at most 0.016.
- Corrected boundary residual: at most 1.36e-20.
- Age-generator correction norm divided by epsilon: at most 7.574e-3.
- Age-transport correction norm divided by epsilon: at most 2.493e-3.
- Spatial diffusion correction norm divided by epsilon: at most 1.924.
- Corrector coefficients remain bounded, with maximum observed magnitude 0.419.

The validation checks the age dependence in the local corrector and includes the spatial diffusion, age-transport, and Weibull reset/killing contributions in the correction residual. It is a focused numerical cross-check of the correction scaling; the general estimates are established by the analytic bounds in Section 7 of the theorem.
