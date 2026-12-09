# Fast-gating modal-coupling review provenance

**Purpose:** check whether the decoupled local-resistance transfer model is an exact finite-\(\gamma\) reduction for multiple Markov-gated interfaces.

## Exact fingerprints

| Artifact | SHA-256 |
|---|---|
| Executed source | ee6bf9d551f96912332ac829876ee2ac8e35fa3bbadbdf735e704575ff1e9619 |
| Input manifest | 779f086f2895bcfb8dc96119586edc00ef825b3d5c81d616fa4a49565c1472d3 |
| Native result JSON | 800d8430d40b995ac0e1692081b720ef40dd7738a88c6162885836cd896db74e |

## Runtime environment

- Environment: ChatGPT Linux container
- OS: Linux 6.18.64, x86_64, glibc 2.41
- CPU: AMD EPYC 9V74 80-Core Processor
- Visible CPU count: 5
- Python: 3.13.5
- NumPy: 2.3.5
- SciPy: 1.17.0
- Runtime: 0.0552 seconds

## Reproduction

~~~bash
python code/review_fast_gating_modal_coupling.py
~~~

## Fixed model

\[
(a_0,a_1,a_2,a_3)=(0,1/3,2/3,1),\qquad D_1=D_2=D_3=1,
\]

\[
\bar\alpha=(1.3,0.6),\qquad \bar\beta=(0.8,1.1),\qquad s=0.7,\qquad x_0=0.1.
\]

The full model is solved as a \(24\times24\) backward boundary-value system for the four gate states in each of the three layers. At each internal interface, closed states have zero derivative on both sides; open states have continuous value and continuous \(D\)-weighted derivative. The right boundary is absorbing and the left boundary is reflecting.

The comparator is the scalar transfer-matrix model obtained by treating each interface's local boundary layer independently.

## Results

| \(\gamma\) | Full BVP | Local-resistance surrogate | Absolute difference |
|---:|---:|---:|---:|
| 1 | 0.3805532327 | 0.3249152929 | 0.0556379397 |
| 4 | 0.5173631760 | 0.5002489252 | 0.0171142508 |
| 16 | 0.6127521505 | 0.6112150071 | 0.0015371434 |
| 64 | 0.6679016453 | 0.6678799814 | \(2.1664\times10^{-5}\) |
| 256 | 0.6986266776 | 0.6986266693 | \(8.2632\times10^{-9}\) |

The full BVP linear-system residual is at most \(2.91\times10^{-11}\) over the displayed scan.

**Conclusion:** the local-resistance formula is not an exact finite-\(\gamma\) reduction for \(N=2\). It is a large-\(\gamma\) local approximation in this benchmark. This numerical check does not establish a general \(O(\gamma^{-1})\) remainder theorem.
