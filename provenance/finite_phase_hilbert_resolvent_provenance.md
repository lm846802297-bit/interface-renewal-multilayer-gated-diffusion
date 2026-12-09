# Finite-phase Hilbert resolvent validation provenance

**Run date:** 2026-12-08  
**Branch:** \`research/semimarkov-hilbert-resolvent\`  
**Execution:** ChatGPT Linux container, CPU only

## 1. Exact fingerprints

| Artifact | SHA-256 / Git identity |
|---|---|
| Executed source SHA-256 | \`44ff5471ae397206b20e3f3882284521ab4e6c7097d04181cbe06b506b19e3be\` |
| Archived source Git blob | \`6d2030a06edf4cc943b3fdbfa13466e75942d1b8\` |
| Input manifest SHA-256 | \`5de5660c5b20af9dda625d03dad863fd6e5859c1c0057696cbbbbdb96262e7c5\` |
| Local native result JSON SHA-256 | \`360a9fd9caf3c4621f15f80cea52ef9c4ab09e3d40a40b3fa9bf44a305f69040\` |
| Archived result Git blob | \`e1716d2ead34c220effc8d0fb1ad6125b0fe5a83\` |

The native JSON was emitted by the executed source. Its values are preserved in the archived JSON; JSON indentation was normalized for repository storage.

## 2. Runtime environment

- Platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Runtime: 2.8205 seconds
- Hardware: CPU

## 3. Fixed physical and numerical inputs

- One interface separating two layers of length 0.5 each.
- Diffusivities \(D_-=1\), \(D_+=2\).
- Alternating Erlang-2 gate \(C_1\to C_2\to O_1\to O_2\to C_1\).
- Phase rates \(\lambda_C=1.3\), \(\lambda_O=0.8\).
- Laplace parameter \(s=1\).
- Phase-state order: \(C_1,C_2,O_1,O_2\).
- Stationary phase weights:
  \[
  (0.1904761905,\ 0.1904761905,\ 0.3095238095,\ 0.3095238095).
  \]
- Discrete Hilbert norm: layer mesh width times stationary phase probability.
- Interior second-order centered finite differences; second-order one-sided outer Neumann conditions; exact grid-aligned finite-offset sampling.

## 4. Offset scan

At 100 intervals per layer, \(h=0.005\), and 792 unknowns, the largest singular values of the weighted discrete resolvent at \(s=1\) are:

| \(\epsilon\) | Largest singular value |
|---:|---:|
| 0.100 | 1.0335107528 |
| 0.050 | 1.0159330043 |
| 0.025 | 1.0073874659 |
| 0.010 | 1.0025176424 |

The discrete generator's maximum real eigenvalue is within \(1.2\times10^{-11}\) of zero for all four offsets.

## 5. Spatial grid refinement

At fixed \(\epsilon=0.05\), the largest singular value is:

| Intervals per layer | Grid spacing | Unknowns | Largest singular value |
|---:|---:|---:|---:|
| 50 | 0.01000 | 392 | 1.0150654909 |
| 100 | 0.00500 | 792 | 1.0159330043 |
| 200 | 0.00250 | 1592 | 1.0164012223 |
| 400 | 0.00125 | 3192 | 1.0166442138 |

The sequence is convergent under spatial refinement. The finite-difference experiment is an independent numerical check of the operator-norm estimate; the uniform bound itself is proved analytically in the associated theory note.

## 6. Reproduction

From the repository root:

~~~bash
python code/validate_finite_phase_hilbert_resolvent.py
~~~

The script writes \`data/finite_phase_hilbert_resolvent_validation.json\`.
