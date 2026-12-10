# Figure 11: matched continuous dwell means

This benchmark replaces the original age-bin comparison, not the other
Renewal/FV comparisons. The historical figure, native arrays and original
migration hashes remain unchanged. The earlier 19.8% full-vector separation
is not a matched-mean effect estimate. For the historical age chain,
the conditional expected time to switch from bin i obeys
m_i = (1 + a_i m_(i+1))/(h_i + a_i), with advancement rate a_i=0 in the
last bin. The resulting age-zero means (closed/open) are
0.4750472 and 0.5072918, rather than 0.7291387 and 0.9337511.

The replacement uses four equal layers of width 0.25, diffusion coefficients
(0.7, 1.2, 0.5, 1.0), initial position 0.31 layer widths from the left,
three closed gates at age zero, and Weibull (shape, scale) pairs (1.4, 0.8)
and (1.8, 1.05) for closed and open dwell times. The exponential scales
are the corresponding continuous Weibull means. Reflecting outer faces
and harmonic open-interface conductances define the zero-offset
finite-volume approximation. Conditional probability is propagated by
matrix exponentials between gate switches. No age bins or fixed time steps
are used. The 8,192 independent draw pairs share inverse-transform variates
across laws and the two meshes. Within each pair the three gate draws are
independent streams of successive draws from the seeded generator.

Run from the repository root:

    cd manuscript/verification/figure11_matched_mean
    node recompute.mjs | cmp benchmark.json
    python check.py
    python plot.py

The bundled JSON stores all four layer occupations and paired standard
errors at each time: wm = Weibull mean, em = exponential mean,
d = wm - em, se = paired standard error. A deterministic sparse joint
exponential-gate evolution is an independent algorithmic check of the
exponential control on the same spatial meshes. Figure 11(b) shows
pointwise normal-approximation Monte Carlo intervals, not simultaneous or
continuum intervals. The signed differences concern snapshot occupation,
not the first-arrival CDF. Node 24.22.3; plotting and check use Python,
Matplotlib, NumPy and SciPy (see environment.txt).
