# Supplementary Note S1. Independent \(N=2\) boundary-matrix audit

This note records the explicit two-interface boundary matrices used in the general sectorial argument and the independent finite-dimensional verification of their assembly.

## S1.1 Explicit configuration matrices

**The four \(N=2\) configurations.** Put
\[
\eta_j=1-\frac{\cosh(k_j(\ell_j-\epsilon))}{\cosh(k_j\ell_j)}
\quad (j=1,3),\qquad
d_2=1-\frac{\sinh(k_2(\ell_2-\epsilon))}{\sinh(k_2\ell_2)},
\quad
q_2=\frac{\sinh(k_2\epsilon)}{\sinh(k_2\ell_2)}.
\]
With the vertex orders displayed below, direct substitution of the four projected boundary rows in Section 5.1 gives
\[
\mathsf M_{CC}=
\begin{pmatrix}
\eta_1&0&0&0\\
0&d_2&-q_2&0\\
0&-q_2&d_2&0\\
0&0&0&\eta_3
\end{pmatrix},
\quad (v_{1,-},v_{1,+},v_{2,-},v_{2,+}),
\]
\[
\mathsf M_{CO}=
\begin{pmatrix}
\eta_1&0&0\\
0&d_2&-q_2\\
0&-p_{2,-}q_2&p_{2,-}d_2+p_{2,+}\eta_3
\end{pmatrix},
\quad (v_{1,-},v_{1,+},v_2),
\]
\[
\mathsf M_{OC}=
\begin{pmatrix}
p_{1,-}\eta_1+p_{1,+}d_2&-p_{1,+}q_2&0\\
-q_2&d_2&0\\
0&0&\eta_3
\end{pmatrix},
\quad (v_1,v_{2,-},v_{2,+}),
\]
and
\[
\mathsf M_{OO}=
\begin{pmatrix}
p_{1,-}\eta_1+p_{1,+}d_2&-p_{1,+}q_2\\
-p_{2,-}q_2&p_{2,-}d_2+p_{2,+}\eta_3
\end{pmatrix},
\quad (v_1,v_2).
\tag{S1.1}
\]
These are the complete boundary matrices for \(N=2\), including both the side-specific closed-state rows and the diffusion-weighted open-state rows. The diagonal symmetrizers for the four configurations, in the same vertex orders, are
\[
\begin{array}{c|c|c}
\mathbf g&\mu&\dim\ker L_{\mathbf g}\\ \hline
CC&(1,1,1,1)&3\\
CO&(1,p_{2,-},1)&2\\
OC&(1,p_{1,+},1)&2\\
OO&(p_{2,-},p_{1,+})&1
\end{array}
\tag{S1.2}
\]
The kernel dimensions equal the number of connected components of the corresponding boundary-vertex forest.

## S1.2 Zero-frequency limit and independent verification

Using the explicit matrices and symmetrizers in Supplementary Note S1.1, we record the zero-frequency graph-Laplacian limit and the compressed capacity coefficients for the independent two-interface audit.

At zero frequency,
\[
d_2(0)=q_2(0)=\frac{\epsilon}{\ell_2},
\qquad \eta_1(0)=\eta_3(0)=0.
\]
Thus the four matrices reduce to the corresponding weighted graph Laplacians multiplied by \(\epsilon\). The kernel dimensions are \(3,2,2,1\), respectively: each connected component contributes one constant mode.

For completeness, the compression of the first frequency coefficient to the componentwise-constant kernel is strictly positive. Its vertex row sums are
\[
\begin{array}{c|c}
\text{configuration}&\text{capacity row sums}\\ \hline
CC&
\left(\dfrac{\ell_1}{D_1},
\dfrac{\ell_2}{2D_2},
\dfrac{\ell_2}{2D_2},
\dfrac{\ell_3}{D_3}\right)\\[2mm]
CO&
\left(\dfrac{\ell_1}{D_1},
\dfrac{\ell_2}{2D_2},
p_{2,-}\dfrac{\ell_2}{2D_2}
+p_{2,+}\dfrac{\ell_3}{D_3}\right)\\[2mm]
OC&
\left(p_{1,-}\dfrac{\ell_1}{D_1}
+p_{1,+}\dfrac{\ell_2}{2D_2},
\dfrac{\ell_2}{2D_2},
\dfrac{\ell_3}{D_3}\right)\\[2mm]
OO&
\left(p_{1,-}\dfrac{\ell_1}{D_1}
+p_{1,+}\dfrac{\ell_2}{2D_2},
p_{2,-}\dfrac{\ell_2}{2D_2}
+p_{2,+}\dfrac{\ell_3}{D_3}\right).
\end{array}
\tag{S1.3}
\]
Every entry is strictly positive. Since the capacity coefficient is symmetric in the \(\mu_g\)-weighted inner product, its compression to the kernel is positive definite. This verifies the low-frequency nondegeneracy required in Lemma 5.12 for all four two-interface configurations.

An independent implementation assembles the matrices edge by edge and compares them with the four configuration formulas in Section 5.8. For the fixed test input
\[
(\ell_1,\ell_2,\ell_3)=(0.73,0.91,0.68),\quad
(D_1,D_2,D_3)=(0.42,1.35,2.10),\quad
\epsilon=0.013,
\]
the two assemblies agree exactly at all seven sampled complex frequencies. The weighted symmetry errors are below \(2.3\times10^{-16}\), and the smallest limiting capacity eigenvalue is \(0.1123456790\). The independent script also checks 700 sector-frequency matrices and 1680 high-frequency row tests; all sampled tests pass. These finite-dimensional checks validate the explicit assembly and its numerical conditioning for the declared test set. The general sectorial theorem continues to rest on the analytic estimates of Section 5.8.

The source, fixed inputs, native results, and execution environment for this independent matrix check are included in the versioned reproducibility materials. This operator-matrix verification is separate from the N=2 Weibull transport benchmark in Section 6.2.