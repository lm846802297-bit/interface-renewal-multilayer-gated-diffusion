# Age-projection graph-bound validation provenance

**Run date:** 2026-12-08  
**Branch:** \`research/semimarkov-age-graph-domain\`  
**Execution:** ChatGPT Linux container, CPU only

## 1. Exact fingerprints

| Artifact | SHA-256 / Git identity |
|---|---|
| Executed source SHA-256 | \`2d5dce28cb5e956f31a88861a728278134f1db7a7d105bef5cc581a0a1083eb6\` |
| Archived source Git blob | \`f387d3ccec40671f6445f0c4ed3d4d05ca95b794\` |
| Input manifest SHA-256 | \`abf215c781bf7fcf8ffda08425f36aa427bca98f9517aac4d9145e13534daada\` |
| Local native result JSON SHA-256 | \`d32da78d53481071e7909ae4b4cb418133088e99f5db1cc7b6e88a9e298e0fd2\` |
| Archived result Git blob | \`b371b20f9551d56d57d97e176cac680efa446605\` |

The archived JSON was normalized for repository presentation; the numerical values and environment fields are retained. The local native JSON fingerprint above refers to the exact file emitted by the executed script.

## 2. Runtime environment

- Platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Runtime: 0.17433044 seconds
- Hardware: CPU

## 3. Fixed inputs

- Erlang-2 gate phase rates: \(\lambda_C=1.3\), \(\lambda_O=0.8\).
- Closed-phase projection: \(\operatorname{diag}(1,1,0,0)\).
- Weibull weighted-space parameter: \(\eta=0.7\).
- Weibull cases: \((k,\tau)=(1,0.8),(1.4,0.8),(2,1.1),(3,0.9)\).
- Singular test: \(k=0.7,\tau=0.8\), minimum ages \(10^{-2},10^{-4},10^{-6},10^{-8}\).
- Random graph-norm vectors: 10,000, seed 20261208.
- Weibull supremum grid: 1,000,001 points on \([0,100]\).

## 4. Results

- Erlang-2 commutator spectral norm: \(1.3\), exactly equal to \(\max(\lambda_C,\lambda_O)\).
- Two-gate Kronecker commutator identity Frobenius residual: \(0\).
- Maximum sampled graph-norm ratio: \(1.1981760635\); analytic bound: \(2.3\).
- Weibull \(k\ge1\) analytic weighted-hazard bounds agree with the numerical grid to absolute differences below \(1.1\times10^{-9}\).
- For Weibull \(k=0.7\), the weighted hazard increases from \(3.2352\) at age \(10^{-2}\) to \(205.5583\) at age \(10^{-8}\), confirming divergence at age zero.

## 5. Reproduction

From the repository root:

~~~bash
python code/validate_age_projection_graph_bound.py
~~~

The script writes \`data/age_projection_graph_bound_validation.json\`.
