# Single-interface semi-Markov age-kernel provenance

**Run date:** 2026-12-08  
**Project branch:** research/semimarkov-single-interface  
**Model:** one internal interface, two alternating semi-Markov gate states, independent Brownian motion on each side.

## 1. Exact source and input fingerprints

| Artifact | SHA-256 | Git blob SHA |
|---|---|---|
| Executed source: \`code/validate_single_gate_age_kernel.py\` | \`4b563890fc3affa4b354813f26670da65f8c478f562efad8a92b877390e96488\` | \`62a89120147e6f7a7bd4825f20d6d7919ddac030\` |
| Input manifest | \`32a6834cf3bd9217c951c81cfda81df1c592217b1071a32f3780f16106eeddbd\` | — |
| Local native result JSON | \`21edcc733701b3fb5b9fe070dba0dd3e69761c19ebf4b1235b1580787b156242\` | — |
| Archived validation JSON | \`733c23b69792d2ee0d851a3b3c22094e93ebec90b539c264ab6b41949c45a00d\` | \`4681d63ec357a9fdc45c0aaa98ea500f577c9d18\` |

The archived summary retains the main numerical results and runtime metadata from the local run. Intermediate per-switch contribution arrays are omitted from the compact summary; the local native output hash is recorded separately.

## 2. Runtime environment

- Environment: ChatGPT Linux container
- OS/platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Execution: CPU only
- Runtime: 0.2572 seconds

## 3. Fixed inputs

### Non-Markov Weibull test

\[
\tau_C=0.8,\quad k_C=1.6,\qquad
\tau_O=1.1,\quad k_O=2.1.
\]

Initial state \(C\), initial age \(a_0=0.25\), final time \(T=3\). Renewal path expansion was evaluated with \(dt=5\times10^{-4}\) and \(2.5\times10^{-4}\), truncating after 40 switches. An independent Monte Carlo run used 250,000 trajectories and seed 20261208.

### Exponential limit

\[
\beta=1.3,\qquad \alpha=0.7,\qquad T=2.5.
\]

The age-kernel path expansion was compared against the exact two-state matrix exponential \(e^{QT}\) at the same two time steps.

### Brownian first-arrival examples

| Side | \(L\) | \(D\) | Distance to interface \(d\) | \(s\) | \(\widehat f(d,s)\) |
|---|---:|---:|---:|---:|---:|
| Left | 0.4 | 0.7 | 0.15 | 0.9 | 0.9418954313 |
| Right | 0.6 | 1.2 | 0.20 | 0.9 | 0.9319348485 |

## 4. Numerical results

- Non-Markov fine-grid state probabilities: \(P(C)=0.4205025416\), \(P(O)=0.5794964518\).
- Fine-grid total probability: \(0.9999989933\); mass defect \(1.01\times10^{-6}\).
- Monte Carlo state probabilities: \(0.42066\), \(0.57934\); standard error \(9.87\times10^{-4}\) for each state.
- Absolute differences between path expansion and Monte Carlo: \(1.57\times10^{-4}\) and \(1.56\times10^{-4}\), both below 0.17 standard errors.
- Non-Markov mass defect decreases from \(3.07\times10^{-6}\) at \(dt=5\times10^{-4}\) to \(1.01\times10^{-6}\) at \(dt=2.5\times10^{-4}\).
- Exponential-limit maximum state-probability error decreases from \(3.75\times10^{-8}\) to \(9.39\times10^{-9}\).
- Exponential-limit mass defect magnitude decreases from \(6.41\times10^{-8}\) to \(1.60\times10^{-8}\).
- Weibull stationary state probabilities: \((0.4240318806,0.5759681194)\); stationary joint age density normalization equals 1.

## 5. Reproduction

~~~bash
python code/validate_single_gate_age_kernel.py
~~~

The script writes \`data/single_gate_age_kernel_validation.json\` and prints the main numerical checks.
