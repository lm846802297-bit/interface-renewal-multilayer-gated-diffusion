# Supplementary Note S3. Extended numerical benchmark records

This note retains the complete age-grid dimensions, offset scans, probe-error tables, and timing measurements underlying Sections 6.2 and 6.3 of the main article.

## S3.1 Two-interface Weibull benchmark (main-text Section 6.2)

The N=2 benchmark uses
\[
(k_C,\tau_C)=(1.5,0.8),\qquad
(k_O,\tau_O)=(1.8,1.1),
\]
with three equal-width diffusion layers
\[
(D_1,D_2,D_3)=(0.7,1.2,0.5),\qquad \ell=\frac13,
\]
so the total interval has unit length and the restart offset is \(\epsilon=0.01\ell\) in the main comparison.
The Laplace parameter is \(s=0.7\), the age cutoff is 11, and each layer has eight spatial FV cells. Four and six age bins per physical gate state give \(M_a=64\) and \(144\).

| Age bins per gate state | \(M_a\) | Direct FV unknowns | Renewal source unknowns | Reduction |
|---:|---:|---:|---:|---:|
| 4 | 64 | 1,536 | 256 | 6.00x |
| 6 | 144 | 3,456 | 576 | 6.00x |

The corrected N=2 driver defines a stacked-probe relative Frobenius discrepancy
\[
E_{\rm stack}(\epsilon)=
\frac{\left(\sum_{x\in\mathcal P}\|R_{\rm Ren}(x;\epsilon)-R_{\rm FV}(x)\|_F^2\right)^{1/2}}
{\left(\sum_{x\in\mathcal P}\|R_{\rm FV}(x)\|_F^2\right)^{1/2}},
\tag{S3.1}
\]
where \(\mathcal P\) contains one observation point in each of the three diffusion layers. The age-state columns are all included. At \(\epsilon/\ell=0.01\), this discrepancy is \(0.6321\%\) and \(0.6297\%\) for four and six age bins per physical gate state. The maximum over the three probes of the corresponding gate-configuration age-marginal relative error is \(0.7219\%\) and \(0.7269\%\). The maximum source-system residual is \(2.96\times10^{-13}\), and the minimum sampled Renewal entry is positive.

The offset-dependent Renewal--FV probe discrepancy is:

| \(\epsilon/\ell\) | Full-probe error, 4 bins | Full-probe error, 6 bins |
|---:|---:|---:|
| 0.04 | 2.6543% | 2.6462% |
| 0.02 | 1.2964% | 1.2921% |
| 0.01 | 0.6321% | 0.6297% |
| 0.005 | 0.3051% | 0.3038% |

The empirical slopes of the reported Renewal--FV probe discrepancy across adjacent offset values are 1.03--1.05. For the corrected six-bin timing, the three-run median is 0.33498 s for direct FV and 0.34948 s for Renewal, so this N=2 implementation does not show a runtime advantage. The sixfold structural reduction and the wall-clock timing are distinct results.

## S3.2 Three-interface Weibull benchmark (main-text Section 6.3)

The N=3 benchmark uses three independent alternating Weibull gates with
\[
k_C=1.4,\quad k_O=1.8,\quad
\tau_C=0.8,\quad\tau_O=1.05,
\]
and four equal-width diffusion layers
\[
(D_1,D_2,D_3,D_4)=(0.7,1.2,0.5,1.0),\qquad \ell=\frac14,
\]
with unit total length and main-comparison offset \(\epsilon=0.01\ell\).
The Laplace parameter is \(s=0.8\), the age cutoff is 8.4, and each layer has eight spatial FV cells. Two and three age bins per physical gate state give \(M_a=64\) and \(216\).

| Age bins per gate state | \(M_a\) | Direct FV unknowns | Renewal source unknowns | Reduction |
|---:|---:|---:|---:|---:|
| 2 | 64 | 2,048 | 384 | 5.33x |
| 3 | 216 | 6,912 | 1,296 | 5.33x |

For the N=3 Weibull benchmark, the relative resolvent discrepancy is computed from the four-probe arrays
\[
\mathcal R_{\rm Ren}=\bigl(R_{\rm Ren}(x_0),\ldots,R_{\rm Ren}(x_3)\bigr),
\qquad
\mathcal R_{\rm FV}=\bigl(R_{\rm FV}(x_0),\ldots,R_{\rm FV}(x_3)\bigr),
\]
using
\[
\boxed{
E_{\rm rel}(\epsilon)
=\frac{\|\mathcal R_{\rm Ren}(\epsilon)-\mathcal R_{\rm FV}\|_F}
{\|\mathcal R_{\rm FV}\|_F}.
}
\tag{S3.2}
\]
The Frobenius norm includes all four observation probes and every joint gate-age matrix entry. The probe locations are \(x_j=(j+0.69)\ell\), \(j=0,1,2,3\), with \(\ell=1/4\); the initial particle position is \(x_{\rm init}=0.31\ell\). Thus this is a stacked full-resolvent relative error, not an age-marginal error or an operator-norm estimate. The N=3 source uses the probe-dependent right-hand side \(B_i(x)=G_j(x,y_i)\), one common source-matrix factorization, and a separate reconstruction at each probe.

At \(\epsilon/\ell=0.01\), this metric is \(0.6708945\%\) and \(0.6699350\%\) for two and three age bins per physical gate state. The maximum source-system residual is \(1.87\times10^{-13}\), and all sampled Renewal entries are positive. The numerical inputs and executed source are included in the versioned reproducibility materials.

The offset-dependent Renewal--FV probe discrepancy is:

| \(\epsilon/\ell\) | Full-probe error, 2 bins | Full-probe error, 3 bins |
|---:|---:|---:|
| 0.04 | 2.8161% | 2.8105% |
| 0.02 | 1.3750% | 1.3724% |
| 0.01 | 0.6709% | 0.6699% |
| 0.005 | 0.3240% | 0.3238% |

The empirical slopes of the reported Renewal--FV probe discrepancy across adjacent offset values are 1.03--1.05.

Pairing the two source points at each interface gives a block-tridiagonal system. The Block Thomas solution agrees with dense LU to within \(2.6\times10^{-14}\), with maximum linear residual \(1.85\times10^{-13}\).

The corrected Renewal--FV comparison run records the following three-run medians:

| Age bins per gate state | Direct FV median | Renewal median | FV/Renewal |
|---:|---:|---:|---:|
| 2 | 0.12044 s | 0.19622 s | 0.614 |
| 3 | 1.52077 s | 0.73367 s | 2.073 |

A separate Block Thomas implementation benchmark, with its own three-run timing record, reports:

| Age bins per gate state | Direct FV median in Block Thomas run | Renewal + Block Thomas median | FV/Renewal |
|---:|---:|---:|---:|
| 2 | 0.07651 s | 0.04231 s | 1.808 |
| 3 | 0.86010 s | 0.37531 s | 2.292 |

The two timing tables are distinct benchmark records, not a single matched run series. Both show the expected resolution dependence: at the smaller age dimension the Renewal implementation may be slower, while at the larger dimension the block implementation is faster. We therefore report the structural unknown-count reduction as the formulation-level result and treat runtime as implementation- and protocol-dependent. The three timing protocols are displayed separately in Figure 4.