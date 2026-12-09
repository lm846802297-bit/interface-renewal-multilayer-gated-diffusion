# Weibull age-Hilbert moment validation provenance

**Run date:** 2026-12-08  
**Branch:** research/weibull-age-hilbert-structure  
**Execution:** ChatGPT Linux container, CPU only

## 1. Exact fingerprints

| Artifact | SHA-256 / Git identity |
|---|---|
| Executed source SHA-256 | 22f32b4695813465facdd155c70a647e64c172174ee7ab9d314897e23495da59 |
| Archived source Git blob | 82db9a79c0e91b2be7a98774f75ff903e12ee80d |
| Input manifest SHA-256 | a2cfe4a893d32a89c3d0e34bc0e6669b1f545cf1e2a61e4ad2d0525bd5d86d53 |
| Local native result JSON SHA-256 | cad489a951bb129f9f672177dea1ec4f0d16b579f0bb1bfc2cf7c07480e6eb61 |
| Archived result Git blob | 4cf57f36fcb266288fcfb57697a53fa5484c30d8 |

The archived JSON retains all numerical values and runtime metadata; repository JSON indentation was normalized.

## 2. Runtime environment

- Platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Runtime: 0.00627 seconds
- Hardware: CPU

## 3. Inputs

Weibull \((k,\tau)\) cases:

\[
(1,0.8),\ (1.4,0.8),\ (2,1.1),\ (3,0.9),\ (1,1.5).
\]

Moment orders: \(p=1,2,3\). Numerical integration uses SciPy adaptive quadrature on \([0,\infty)\) with absolute and relative tolerances \(10^{-12}\).

## 4. Results

The exact formula

\[
\int_0^\infty h(a)^p\Psi(a)\,da
=
k^{p-1}\tau^{1-p}
\Gamma\left(p-\frac{p-1}{k}\right)
\]

was compared with direct numerical quadrature for all 15 combinations.

- Maximum absolute difference: \(3.55\times10^{-15}\).
- Maximum relative difference: \(1.89\times10^{-15}\).

## 5. Reproduction

From the repository root:

~~~bash
python code/validate_weibull_age_hilbert_moments.py
~~~

The script writes data/weibull_age_hilbert_moment_validation.json.
