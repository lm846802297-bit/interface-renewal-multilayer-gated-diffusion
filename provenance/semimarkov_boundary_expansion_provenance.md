# Semi-Markov matrix-valued boundary expansion provenance

**Run date:** 2026-12-08  
**Branch:** research/semimarkov-single-interface  
**Validation:** finite-offset boundary-row expansion for an alternating Erlang-2 phase-type gate.

## 1. Exact fingerprints

| Artifact | Fingerprint |
|---|---|
| Executed source SHA-256 | d519812a72e248ba84a8195e1edc19fe4f565092347dbe735d1619f41b0c5040 |
| Git blob for archived source | b0c0459691087465337a10fba9bc332498c52b21 |
| Input manifest SHA-256 | e1f1c479125cdb2e19c9e2030e40a6c4eea662a2fa8a9d4df987e5a2bab02eb3 |
| Local native JSON SHA-256 | c9fc247c39ce868e1be04e3fb167f56d07c3d7dcf91931348a061cb682980923 |
| Git blob for archived JSON | 55801b38cb4253245924c8bf8c50eecfbbde82b8 |

The archived JSON preserves the computed values and runtime metadata. The local native JSON fingerprint is retained separately from its Git blob identifier.

## 2. Runtime environment

- Environment: ChatGPT Linux container
- Platform: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Execution: CPU only
- Runtime: 0.008761 seconds

## 3. Fixed model and inputs

The non-exponential gate is represented by an alternating Erlang-2 phase-type chain

\[
C_1\to C_2\to O_1\to O_2\to C_1,
\]

with phase rates \(1.3\) in the closed state and \(0.8\) in the open state. The gate-state projections are

\[
P_C=\operatorname{diag}(1,1,0,0),\qquad P_O=I-P_C.
\]

The generator uses the column-probability convention. Since the gate-state projections do not commute with the phase generator, the check evaluates full matrix-valued boundary rows.

Diffusivities and open-state restart weights are

\[
D_-=0.7,\qquad D_+=1.2,
\]

\[
p_-=\frac{D_-}{D_-+D_+},\qquad
p_+=\frac{D_+}{D_-+D_+}.
\]

Laplace points:

\[
s\in\{0.4,\ 0.9+0.3i,\ 1.7+0.8i\}.
\]

Offsets:

\[
\epsilon\in\{0.04,0.02,0.01,0.005,0.0025\}.
\]

The boundary traces were chosen with nonzero complex closed-state components and nonzero open-state Fick current, satisfying the target zero-offset interface conditions exactly.

## 4. Numerical results

Maximum residual norms across the three Laplace points:

| \(\epsilon\) | Closed-state residual | Open-state weighted flux residual |
|---:|---:|---:|
| 0.04 | \(3.397\times10^{-3}\) | \(1.694\times10^{-3}\) |
| 0.02 | \(8.491\times10^{-4}\) | \(4.239\times10^{-4}\) |
| 0.01 | \(2.123\times10^{-4}\) | \(1.060\times10^{-4}\) |
| 0.005 | \(5.307\times10^{-5}\) | \(2.652\times10^{-5}\) |
| 0.0025 | \(1.327\times10^{-5}\) | \(6.630\times10^{-6}\) |

Log-log fitted slopes for the residuals at \(s=0.4\) are:

- Closed left: 1.99971
- Closed right: 2.00044
- Open weighted flux: 1.99916

The scaled residuals divided by \(\epsilon^2\) converge to the predicted second-order Taylor coefficients. Their coefficient-error slopes are approximately 0.97–1.04, consistent with first-order convergence of the scaled coefficients.

The open continuity residual is exactly zero to numerical precision because the prescribed limiting traces satisfy \(P_O(v_--v_+)=0\).

## 5. Reproduction

From the repository root:

~~~bash
python code/validate_semimarkov_boundary_expansion.py
~~~

The script writes data/semimarkov_boundary_expansion_validation.json and prints the maximum boundary residuals at each offset.
