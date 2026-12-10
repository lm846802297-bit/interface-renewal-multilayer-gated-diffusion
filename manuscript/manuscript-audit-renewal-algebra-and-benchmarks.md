# Manuscript audit record: Renewal algebra and benchmark provenance

## Scope

This audit checks the general-\(N\) source equations against the age-extension formulation, verifies the finite-state row factorization, and reconciles the N=2/N=3 timing records used in the manuscript.

## 1. Source-operator order

The finite-state forward matrix convention stores final gate state in rows and initial gate state in columns. A first-hit matrix \(F_{j,r}\) maps the initial gate-state column to the arrival-state column. The restart propagation matrix \(B_{r,s}\) maps the arrival-state column to the final observation-state row. The chronological composition is therefore
\[
B_{r,s}F_{j,r}.
\]

In the backward age-function convention, the same chronology is represented by
\[
\mathcal K_{j,r}^{(N)}\mathcal B_{r,s},
\]
where \(\mathcal B\) first applies the restart rule to the value at the arrival state and \(\mathcal K\) propagates the initial age state up to the common Brownian first-hit time. These are dual conventions; mixing their multiplication orders is incorrect.

For each source point \(i\), arrival interface \(r\), and arrival side \(s\), expansion of
\[
B_{r,s}=U_{r,s}P_r^C+
(p_{r,-}U_{r,-}+p_{r,+}U_{r,+})P_r^O
\]
gives
\[
R_{i,r,s,-}=(\mathbf1_{\{s=-\}}P_r^C+p_{r,-}P_r^O)F_{i,r},
\quad
R_{i,r,s,+}=(\mathbf1_{\{s=+\}}P_r^C+p_{r,+}P_r^O)F_{i,r}.
\]
Thus \(U_i=G_i+\sum(U_{r,-}R_-+U_{r,+}R_+)\). The coefficient order in the manuscript matches the explicit N=2 equations and the general age-function renewal system.

## 2. Row factorization and dimension

Let \(m=2^N\). There are \(2N\) matrix-valued source unknowns \(U_i\in\mathbb C^{m\times m}\), hence \(2Nm^2\) scalar unknowns in the fully vectorized system.

Because all coefficients act by right multiplication, different final-state rows do not couple. For each fixed final-state row, stacking the \(2N\) row vectors gives a system of dimension \(2Nm\). The same coefficient matrix is reused for \(m\) right-hand sides. Hence the factorization dimension is \(2N2^N\), not a claim that the gate-configuration factor \(2^N\) has disappeared.

## 3. N=2 corrected Weibull benchmark

Source branch: benchmark/weibull-age-renewal-vs-fv.

- Input SHA-256: 806c10e3f182ce4841bdc3437dc2275381710867b1c6a3e9566c5d4c91388f32
- Executed source SHA-256: 05fdb16c1c190ce5502edd856b0bab64718cac53af714e580f72eb2b2904e542
- Native result SHA-256: e32106b7cf9c3ef9686295eeda1aa6ab3ba65454e20a912398717be06d0369f8
- Archive SHA-256: b5144ad2415f844c2d0eab32716e337103f24336cd4b91d1851386415aea740b

At age dimension 144, the isolated three-run medians are direct FV 0.334978029 s and Renewal 0.349475392 s, so FV/Renewal = 0.9585168. This is not a speedup. The source/provenance record explicitly supersedes the earlier 3.09x claim.

## 4. N=3 corrected Weibull Block Thomas benchmark

Source branch: benchmark/weibull-n3-age-validation.

- Input SHA-256: a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212
- Block Thomas source SHA-256: f6175a4ed8fb8058b5d6b4c761c8842fa5d5868783f22b2a94a10c5c401ac864
- Native result SHA-256: 6c1857828e1df349db092ba45984093ab0028834f92198c0359012065c6db471

The three-run medians are:
- \(d=64\): direct FV 0.076508065 s; Block Thomas Renewal 0.042309695 s; speedup 1.8083.
- \(d=216\): direct FV 0.860098208 s; Block Thomas Renewal 0.375311253 s; speedup 2.2917.

The Block Thomas solution agrees with dense LU to \(1.67\times10^{-14}\) and \(2.51\times10^{-14}\), with maximum residual \(1.85\times10^{-13}\). The block off-band maximum is zero. These timings supersede the earlier dense-source N=3 timings and are the values used in the manuscript.

## 5. Relative-error metric: source-code definition remains to be recovered

The native JSON files record the full-probe relative discrepancies and epsilon scans, but the source code defining the numerator, denominator, and probe aggregation was not recovered in the current connector file lookup. Therefore the manuscript labels these values as the archived Renewal--FV probe discrepancy and does not invent a normalization formula or identify them as an operator-norm error.

The archived values at epsilon/L=0.01 are:
- N=2: 0.6321% (4 age bins), 0.6297% (6 age bins).
- N=3: 0.6709% (2 age bins), 0.6699% (3 age bins).

The epsilon scans decrease approximately linearly over the sampled values, with archived empirical slopes 1.03--1.05. This is a numerical comparison record, not a proof of continuous-age Weibull Hilbert-resolvent convergence.

## 6. Acceptance status

| Check | Status |
|---|---|
| Matrix multiplication order | Checked against forward matrix and backward age-operator conventions |
| \(2N2^N\) row-factorization dimension | Algebraically verified |
| N=2 corrected timing and fingerprints | Verified against native JSON and provenance |
| N=3 Block Thomas timing and fingerprints | Verified against native JSON and provenance |
| Full-probe discrepancy normalization formula | Pending source-driver recovery |
| Continuous-age Weibull joint Hilbert closure | Separate pending theorem |


## 7. N=2 Markov cross-check is distinct from N=2 Weibull application

The source code code/compare_renewal_to_fv.py imports validate_two_gate_renewal.py and constructs a finite-state two-gate Markov generator \(Q\). It therefore defines the Frobenius probe error
\[
E(x)=\frac{\|R_{\rm Ren}(x)-R_{\rm FV}^{\rm fine}(x)\|_F}
{\max(\|R_{\rm FV}^{\rm fine}(x)\|_F,10^{-14})},
\qquad E_{\max}=\max_{x\in\mathcal P}E(x),
\]
for a two-gate Markov cross-check, not for the N=2 Weibull age benchmark.

The N=2 Weibull application summary and its corrected archive are separate artifacts. The Markov formula and its FV refinement diagnostics must not be transferred to the Weibull age results. The exact N=2 Weibull comparison driver must be recovered from the corrected N=2 archive before assigning its error normalization or probe aggregation in the manuscript.


## 8. Important separation: N=3 Markov cross-check versus N=3 Weibull application

The file code/compare_n3_renewal_to_fv.py and its output data/n3_renewal_fv_comparison.json belong to a separate N=3 Markov-gate cross-check. Its input uses transition rates \(\alpha=(1.3,0.6,0.9)\), \(\beta=(0.8,1.1,0.4)\), and Laplace parameter \(s=0.7\). It does not use the Weibull age model.

The N=3 Weibull application instead uses \(k_C=1.4\), \(k_O=1.8\), \(\tau_C=0.8\), \(\tau_O=1.05\), and \(s=0.8\), as recorded in data/n3_weibull_renewal_vs_fv_inputs.json. Its native summary and Block Thomas records are separate files. The Markov cross-check must not be cited as the Weibull error-definition source.

The exact N=3 Weibull comparison driver is not available as a standalone text file in the branch tree; its executed source hash is preserved in the native summary/provenance and its source is retained in the corrected archive. Until that archived driver is inspected, the N=3 Weibull error values are reported as the native archived relative-difference metric without assigning them the N=2 normalization formula.

## 9. Updated acceptance status

| Check | Status |
|---|---|
| N=2 Markov cross-check probe-error formula | Recovered from executed source; not the Weibull metric |
| N=2 Weibull exact error normalization | Pending corrected archive inspection |
| N=3 Markov cross-check separated from Weibull application | Verified from source and input JSON |
| N=3 Weibull native error values and source/input/result hashes | Verified |
| N=3 Weibull exact relative-error source formula | Still requires inspection of archived source package |


## 10. N=3 Weibull timing records are distinct

The corrected Renewal--FV summary, data/n3_weibull_renewal_vs_fv_summary.json, records medians:
- age dimension 64: FV 0.1204400 s, Renewal 0.1962176 s, ratio 0.6138;
- age dimension 216: FV 1.5207705 s, Renewal 0.7336689 s, ratio 2.0728.

The separate Block Thomas summary, data/n3_weibull_block_thomas_summary.json, records:
- age dimension 64: FV 0.0765081 s, Block Thomas Renewal 0.0423097 s, ratio 1.8083;
- age dimension 216: FV 0.8600982 s, Block Thomas Renewal 0.3753113 s, ratio 2.2917.

Both are three-run timing records with the same recorded N=3 input fingerprint, but they are distinct runs/protocol records. They must not be collapsed into one matched timing table. The manuscript now displays them separately and bases the formulation-level claim on unknown-count reduction, with runtime described as protocol-dependent.

## 11. Correction to the N=2 metric attribution

A source inspection identified that the recovered script compare_renewal_to_fv.py is a two-gate Markov model: it imports validate_two_gate_renewal.py and builds a finite-state generator \(Q\). Its Frobenius error formula is valid for that Markov cross-check only. It is not the N=2 Weibull age-model driver. The manuscript has been corrected to remove this formula and the associated Markov FV mesh-refinement values from the N=2 Weibull application section. The actual N=2 Weibull archive has now been extracted and its distinct stacked-probe metric is documented in Section 12.


## 12. N=2 Weibull error metric recovered from the corrected archive

The extracted corrected N=2 Weibull source renewal_corrected.py computes
\[
E_{\rm stack}(\epsilon)=
\frac{\|R_{\rm Ren}(\epsilon)-R_{\rm FV}\|_F}
{\|R_{\rm FV}\|_F},
\]
where the two arrays are stacked over the three observation probes (one in each diffusion layer), and the Frobenius norm includes every age-state row and column. The code applies the matrix norm to the full three-probe arrays. The age-marginal error is computed separately at each probe and reported as the maximum over the three probes.

At \(\epsilon/L=0.01\), the stacked errors are 0.6320509% and 0.6297300% for four and six age bins per physical gate state. The maximum age-marginal errors are 0.7218671% and 0.7269%. The exact source SHA-256 is 05fdb16c1c190ce5502edd856b0bab64718cac53af714e580f72eb2b2904e542; the input SHA-256 is 806c10e3f182ce4841bdc3437dc2275381710867b1c6a3e9566c5d4c91388f32. The script uses one timing repeat in this archived epsilon-scan result; the separately archived three-run timing source is the provenance record used for the timing table.

This is the N=2 Weibull age-model metric. It is distinct from the Frobenius probe metric in the N=2 Markov cross-check, whose script uses six spatial probes and a finest-FV reference.


## 13. Literature dialogue and problem positioning

Four relevant peer-reviewed works were retrieved and their DOI/title/author/year metadata were verified.

1. Bressloff (2023), *Renewal Equations for Single-Particle Diffusion through a Semipermeable Interface*, Phys. Rev. E 107, 014110, DOI 10.1103/PhysRevE.107.014110. Establishes the single-particle renewal construction for a semipermeable interface.
2. Bressloff (2023), *Renewal Equations for Single-Particle Diffusion in Multilayered Media*, SIAM J. Appl. Math., DOI 10.1137/23M1545835. Develops multilayer renewal equations for semipermeable interfaces and non-exponential local-time killing.
3. Bressloff, Lawley, and Murphy (2018), *Diffusion in an Age-Structured Randomly Switching Environment*, J. Phys. A, DOI 10.1088/1751-8121/aaca7c. Treats diffusion with age-structured switching boundary conditions at one end of a finite interval, using conditioned concentration moments.
4. Bressloff (2026), *Renewal Theory for Brownian Motion across a Stochastically Gated Interface*, J. Phys. A, DOI 10.1088/1751-8121/ae49c9. Develops the single stochastic-gated-interface renewal equation, finite-offset restart construction, and zero-offset recovery.

All four DOI records were verified against Crossref metadata.

### Defensible gap statement

The literature establishes (i) renewal methods for multilayer semipermeable interfaces, including non-exponential local-time thresholds; (ii) age-structured switching for a single switching boundary; and (iii) renewal theory for a single stochastically gated interface. The present manuscript combines the distinct structural ingredients: multiple independently gated interfaces in one multilayer single-particle diffusion process, each with its own gate/age state, while retaining the common Brownian first-hit time in the joint gate propagator. The resulting finite-\(N\) source system has exactly two restart points per interface and nearest-neighbor coupling in interface order.

This is a precise synthesis gap, not a claim that renewal theory, multilayer diffusion, or semi-Markov gating individually were absent from prior work. The manuscript introduction has been rewritten to make this literature dialogue explicit and to state the specific unresolved combination addressed here.


## 14. Physical framing and literature support

The manuscript is now framed as a mathematical-physics study of single-particle transport through serial heterogeneous layers separated by dynamic barriers. The physical model specifies:
- layer-dependent diffusivities \(D_j\);
- independently switching open/closed interfaces;
- non-exponential state residence times represented by semi-Markov gate ages;
- a diffusion-weighted open-state restart rule;
- the joint particle-gate propagator/resolvent as the central transport object.

The Introduction distinguishes non-exponential local-time thresholds in multilayer semipermeable diffusion from non-exponential chronological residence times of an open/closed gate. These are different physical memory mechanisms.

An additional physical reference was verified:
- I. Goychuk and P. Hänggi, “Fractional diffusion modeling of ion channel gating,” Phys. Rev. E 70, 051915 (2004), DOI 10.1103/PhysRevE.70.051915. The paper discusses non-exponential ion-channel residence-time distributions and compares its model with conductance data.

The model's relevant dimensionless timescale ratio is
\[
\Theta_{r,g}^{(j)}=\frac{\mu_{r,g}}{t_{D,j}},
\quad
t_{D,j}=\frac{(a_j-a_{j-1})^2}{D_j},
\quad
\mu_{r,g}=\tau_{r,g}\Gamma(1+1/k_{r,g})
\]
for Weibull gate residence times. This expresses the competition between layer diffusion and gate switching and gives the common-time first-hit kernel a direct physical interpretation.

The manuscript is explicit that N=2/N=3 calculations are representative numerical benchmarks; they establish the method's computational behavior, not a fit to a particular experimental system.


## 15. Derived physical gate statistics for the existing Weibull benchmarks

Using the archived Weibull parameters and the exact renewal mean
\[
\mu_g=\tau_g\Gamma(1+1/k_g),
\]
the stationary open probabilities are:
- N=2: \(\mu_C=0.7221962344\), \(\mu_O=0.9782154057\), \(\pi_O=0.5752815275\).
- N=3: \(\mu_C=0.7291386717\), \(\mu_O=0.9337510691\), \(\pi_O=0.5615231402\).

Since the gates are independent and identically distributed within each benchmark, the number of open gates is binomial. For N=2 the probabilities for 0, 1, 2 open gates are (0.180386, 0.488665, 0.330949), with mean 1.150563 open gates. For N=3 the probabilities for 0, 1, 2, 3 open gates are (0.084302, 0.323879, 0.414766, 0.177053), with mean 1.684569 open gates.

For a single encounter with a gate sampled from its stationary state, the left-to-right and right-to-left transmission baselines are respectively \(\pi_O p_{r,+}\) and \(\pi_O p_{r,-}\). These are encounter-level baselines, not long-time fluxes; the latter require the particle arrival statistics and correlations accumulated across repeated encounters.

Both Weibull benchmark geometries set the total interval length to one and use equal-width layers, so the reported ratios are dimensionless benchmark values. For N=2, the closed-state ratios by layer are (4.54984, 7.79972, 3.24988), and the open-state ratios are (6.16276, 10.56473, 4.40197). For N=3, the corresponding values are (8.16635, 13.99946, 5.83311, 11.66622) and (10.45801, 17.92802, 7.47001, 14.94002). These ratios use t_D,j=ell_j^2/D_j and mu_g=tau_g Gamma(1+1/k_g); dimensional experimental values require specifying the physical total length.

The layer-occupation observables \(P_j(t)\) and gate-conditioned occupations \(P_{j,\mathbf g}(t)\) are defined in manuscript Section 6.5 as integrals of the forward joint propagator. At the time of the original audit, the benchmark tables contained only pointwise resolvent probes. Layer-integrated occupation curves are now reported in Section 19, and their time-domain reconstructions in Section 20. Encounter-current time series remain outside the present numerical scope.


## 16. Equilibrium spatial occupation of the zero-offset Weibull process

The Weibull age-structure derivation establishes the invariant age measure \(\Pi_N\). For each fixed gate configuration, the zero-offset metric-graph diffusion is symmetric in spatial Lebesgue measure: open interfaces satisfy continuity and flux matching, closed interfaces are reflecting on each side, and the exterior endpoints are reflecting. The gate process evolves autonomously and preserves \(\Pi_N\). Interlacing these dynamics therefore preserves
\[
d\mu_0=dx\,\Pi_N(d\mathbf g\,d\mathbf a).
\]
The particle's equilibrium spatial density is uniform on the full interval, and the equilibrium occupation of layer \(j\) is
\[
P_j^{\rm eq}=\frac{\ell_j}{\sum_m\ell_m}.
\]
For the N=3 Weibull benchmark, the four layers are equal, so each equilibrium layer occupation is \(1/4\). This is a zero-offset invariant-measure result; it is distinct from the finite-offset Weibull Hilbert-resolvent convergence theorem, which remains unproved.


## 17. Layer-integrated Renewal system for physical occupation observables

A new exact post-processing result has been added as Proposition 3.3. For each target layer \(I_k\), define the integrated source operators
\[
\overline U_{r,\pm}^{[k]}(s)=\int_{I_k}U_{r,\pm}(x,s)\,dx.
\]
Since the first-hit kernels and restart projections do not depend on the observation coordinate \(x\), integration of the pointwise source equations leaves the same \(2N\)-source coefficient operator:
\[
\overline{\mathbf U}^{[k]}
=\overline{\mathbf G}^{[k]}+\mathbb A_N^\epsilon(s)\overline{\mathbf U}^{[k]}.
\]
The integrated killed Green operator is the Laplace transform of the layer survival probability multiplied by the common-time gate semigroup:
\[
\overline G_j(y;s)=\int_0^\infty e^{-st}\mathbb P_y(T_j>t)\mathcal T_t^{(N)}\,dt.
\]
The layer occupation resolvent is then obtained from the integrated reconstruction formula and pairing with the initial gate-age distribution and the constant final-state observable. Therefore all \(N+1\) layer-occupation resolvents require one factorization of the common interface source matrix and \(N+1\) integrated right-hand sides, rather than a source solve at every spatial observation point.

This is an exact linearity consequence of the finite-offset Renewal representation. The subsequent numerical layer-integrated results and their independent FV checks are recorded in Section 19 below; the time-domain inversion is recorded in Section 20.

## 18. Equilibrium geometry clarification

The zero-offset product invariant measure gives \(P_j^{\rm eq}=\ell_j/L_{\rm tot}\). The N=3 benchmark explicitly uses four equal-width layers, so each equilibrium occupation is \(1/4\). The available N=2 benchmark summary does not specify the layer widths; its numerical equilibrium occupations are therefore not assigned equal values. The manuscript now states this distinction.


## 19. Numerical layer-occupation calculation

The layer-integrated Renewal proposition has now been evaluated for both archived Weibull models. The calculation uses the exact source-system coefficient matrix, integrates the killed Green right-hand side over each observation layer, and reuses one factorization for all \(N+1\) target layers. Direct space-age FV is integrated over its spatial cells as an independent spatial discretization check.

Exact fingerprints:
- Executed source: `manuscript/code/layer_occupation_executed.py`; SHA-256 `446735f7c8bd323d00df5fdbf4ea0a467e7578092efadf74641af135e0cfcb6c`.
- Input: `manuscript/provenance/layer-occupation-inputs.json`; SHA-256 `0823f81cab44461bcf7d61255f0a3919355fbcde0f78be9ccfd59876593386e7`.
- Compact result: `manuscript/provenance/layer-occupation-results.json`; SHA-256 `1a7e443a7e730db1b8c184e574cf4b02c171697da0e6f58baf19e33a2d1385e4`.

For the stationary discrete gate-age initial distribution and the finer age grids:
- N=2, \(s=0.7\): Renewal \(\widehat P=(0.676493,0.429614,0.322465)\); direct FV \((0.675943,0.430908,0.321720)\).
- N=3, \(s=0.8\): Renewal \(\widehat P=(0.563181,0.325663,0.209174,0.151981)\); direct FV \((0.562578,0.326507,0.209501,0.151414)\).
- Maximum layerwise relative difference: 0.3004% (N=2) and 0.3746% (N=3).
- The Renewal and FV layer sums equal \(1/s\); the maximum Renewal row-mass errors are \(4.5\times10^{-13}\) and \(1.7\times10^{-12}\).
- Maximum Renewal source residual: \(2.1\times10^{-13}\).
- The analytic integrated Green formula agrees with adaptive quadrature to \(5.6\times10^{-11}\) (N=2) and \(5.4\times10^{-11}\) (N=3).
- Age-grid changes in the Renewal occupation vector: 0.574% (N=2, four to six bins/state) and 0.341% (N=3, two to three bins/state).

The normalized Laplace-weighted occupation shares are:
- N=2: (0.473545, 0.300730, 0.225725).
- N=3: (0.450545, 0.260531, 0.167340, 0.121585).

The N=2 original fixed initial gate state (O,C), with both ages in their first bins, was also evaluated; its Renewal occupation vector is (0.617864, 0.496585, 0.314123), agreeing with direct FV to within 0.285%.

Both benchmark geometries are equal-width: N=2 has three layers of width 1/3, N=3 has four layers of width 1/4. The offset is 1% of a layer width, \(\epsilon/\ell=0.01\). This resolves the earlier ambiguity in the N=2 archived input summary.

The gate/diffusion ratios \(\Theta=\mu_gD_j/\ell^2\) range from 3.25 to 10.56 (N=2) and 5.83 to 17.93 (N=3), so all benchmark gates are relatively persistent on the characteristic layer-diffusion time scale.

These are Laplace-domain occupation results for the stated \(s\) values. The direct FV comparison shares the same discretized age generator and independently checks the spatial discretization and layer-integration reconstruction. The time-domain occupation curves obtained by Talbot inversion and their FV semigroup validation are summarized in Section 20.


## 20. Time-domain layer occupation and independent FV validation

The layer-integrated Renewal resolvents have been inverted with a fixed Talbot contour for N=2 and N=3 at t=(0.1,0.25,0.5,1,2,4,8,12). Talbot degrees 12 and 16 agree to below 1.7e-8. The inverse curves are checked against independent direct space-age FV semigroup evolution.

For the stationary product gate-age initialization:
- The Renewal and direct-FV time-domain curves agree to within 0.0812% (N=2) and 0.0502% (N=3), using the eight-cell-per-layer FV comparison.
- Direct-FV refinement from four to eight cells per layer changes the curves by at most 0.1329% (N=2) and 0.1002% (N=3).
- The first-order offset extrapolation satisfies probability conservation with maximum errors 3.71e-11 (N=2) and 2.95e-11 (N=3).
- All sampled layer occupations are nonnegative.
- At t=12, the extrapolated N=2 and N=3 occupation vectors lie within 1.14e-6 and 1.76e-6 in Euclidean norm of the equal-layer equilibrium vectors.

All eight deterministic initial gate configurations were also evaluated for N=3. The initial gate state strongly changes early penetration into the fourth layer; the differences decay as the gate-age process evolves.

## 21. N=3 gate-age discretization refinement

The N=3 gate-age grid was increased from three to four bins per physical gate state at matched times t=(0.1,0.5,1,4,12), fixed epsilon/ell=0.01, and Talbot degree 16. The stationary-initial relative curve changes are 1.4486%, 0.6265%, 0.5037%, 0.0870%, and 5.61e-5%. The maximum over the deterministic initial gate configurations is 1.5986%, 3.3743%, 2.9808%, 0.2316%, and 1.00e-4%. Direct FV at four spatial cells per layer reproduces the same age-grid trend. Talbot degree-12/16 differences are below 2.2e-8, the degree-16 mass error is below 2.4e-11, and the FV mass error is 8.1e-14.

The four-bin calculation quantifies the residual early-time age-discretization sensitivity. The stationary-initial transient profile is stable to within 1.45% over the tested refinement, while the worst deterministic initial-gate case changes by 3.38% at t=0.5. The long-time occupation is stable to below 1e-6 in relative norm. No five-bin calculation is included in this stage.

## 22. Final figure and reference audit

The ten planned manuscript figures have been generated as vector PDFs and PNGs from the archived plotting sources and data. Figures 1-6 use the general benchmark plotting source; Figures 7-10 use the layer-occupation, transient, and age-refinement plotting sources. The exact PDF hashes and source-data Git blob IDs are in manuscript/provenance/final-figure-provenance.md.

The five references cited in the Introduction were checked against DOI metadata. The bibliography now includes complete volume, issue, and article/page information:
- Bressloff (2023), Phys. Rev. E 107(1), 014110.
- Bressloff (2023), SIAM J. Appl. Math. 83(4), 1518-1545.
- Bressloff, Lawley, and Murphy (2018), J. Phys. A 51(31), 315001.
- Bressloff (2026), J. Phys. A 59(10), 105003.
- Goychuk and Hänggi (2004), Phys. Rev. E 70(5), 051915.

The equation audit found 56 numbered equations, no duplicate equation tags, no duplicate numbered section headings, and no unmatched explicit equation references. The manuscript contains the planned figure references 1-10.


## 23. Final consolidated acceptance status (2026-12-09)

This section supersedes intermediate "pending" entries above where later source recovery or calculations resolved the item.

### Mathematical and manuscript checks

- The forward matrix and backward age-operator multiplication orders are checked.
- The \(2N2^N\) row-factorization dimension is verified.
- The layer-integrated Renewal formulation and Proposition 3.3 are included.
- The manuscript contains 56 numbered equation tags; no duplicate tags were found.
- The bibliography entries [1]–[5] are complete, each is cited, and DOI metadata were checked.
- The ten planned manuscript figure references are present. Their vector-PDF SHA-256 fingerprints match the generated local PDFs and the final-figure provenance record.

### Numerical checks

- N=2 and N=3 layer-integrated Laplace occupation calculations are archived with source, input, native-result, and environment fingerprints.
- N=2 and N=3 time-domain layer occupation curves are archived from Talbot inversion and checked against independent direct finite-volume semigroup evolution.
- Talbot degree-12/16 agreement, probability conservation, positivity, finite-volume spatial refinement, and finite-offset Richardson behavior pass the recorded numerical checks.
- N=3 age-grid refinement from three to four bins per gate state is complete for the stationary product age law and all eight deterministic gate configurations at \(t=(0.1,0.5,1,4,12)\). The exact inputs, source fingerprints, selected raw curves, FV comparison, and provenance are archived in the N3 age-four refinement files.
- The N=3 four-bin refinement changes the stationary-initial curve by at most 1.4486%; the maximum over deterministic initial gates is 3.3743%. At \(t=4\), the latter is 0.2316%, and at \(t=12\) it is below \(10^{-6}\) as a relative fraction. This closes the pre-defined three-to-four-bin refinement task; no five-bin run is part of the current acceptance scope.

### Remaining distinction

The continuous-age Weibull joint spatial-age generator closure and its finite-offset Hilbert-resolvent convergence theorem remain a separate operator-theoretic result. The current numerical paper reports the verified Renewal, stationary-measure, and transient-occupation results within their established scopes.

The manuscript-wide numerical, bibliography, equation-tag, and figure-provenance checks are complete. The remaining repository action is independent PR review; merge to main follows review rather than being part of this calculation stage.


## 24. N=3 Weibull stacked-resolvent error metric recovered

The corrected N=3 Weibull archive has been extracted and its executed solver.py inspected. This resolves the earlier pending source-definition item in Sections 5 and 9.

The driver constructs four observation probes, one in each layer:
\[
x_j=(j+0.69)\ell,\qquad j=0,1,2,3,\qquad \ell=\frac14,
\]
with initial particle position \(x_{\rm init}=0.31\ell\). At each probe it reconstructs the complete \(d\times d\) joint gate-age resolvent matrix, where \(d=2^{N}n_a^{N}\) is the discretized joint gate-age dimension. The four matrices are stacked over the probe index:
\[
\mathcal R_{\rm Ren}=
\bigl(R_{\rm Ren}(x_0),R_{\rm Ren}(x_1),
R_{\rm Ren}(x_2),R_{\rm Ren}(x_3)\bigr),
\]
and analogously for \(\mathcal R_{\rm FV}\). The exact driver computes
\[
\boxed{
E_{\rm rel}(\epsilon)=
\frac{\|\mathcal R_{\rm Ren}(\epsilon)-\mathcal R_{\rm FV}\|_F}
{\max\{\|\mathcal R_{\rm FV}\|_F,10^{-300}\}}.
}
\]
The Frobenius norm therefore aggregates all four probes and every joint gate-age matrix entry. This is the same stacked full-resolvent relative Frobenius definition used in the N=2 Weibull comparison, with the number and locations of probes determined by the layer geometry. It is distinct from the separate N=3 Markov cross-check and from any age-marginal error.

The solver uses a probe-dependent source right-hand side \(B_i(x)=G_j(x,y_i)\), one common source coefficient matrix and factorization, and a separate reconstruction for each observation probe. The direct-FV matrices are sampled at the corresponding nearest spatial grid cells.

Exact archive fingerprints:
- Corrected archive SHA-256: d46dcd5b663af8cc45f565f5736b6e28a23043091bdbc710b670252c74c35189.
- Executed solver.py SHA-256: c18f8c7a698177272c755b57d368fe66f03f0b2449b468abeed2648e4008ed80.
- Input SHA-256: a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212.
- Native result SHA-256: 1087676e668586db371ffe899e6f918cb705941483992987407a6cd623b49c42.
- Epsilon-scan result SHA-256: 41663bd9a5f4689509e06d4e2fdde350998261c1ca84529ae4aca9a3ef6e126a.

At \(\epsilon/\ell=0.01\), the metric is \(0.6708945407\%\) for two age bins/state and \(0.6699350134\%\) for three age bins/state. The four-point epsilon scans and empirical slopes remain those recorded in the native summary: \(1.03433,1.03523,1.05012\) (two bins) and \(1.03409,1.03464,1.04889\) (three bins).

The source-defined metric is now recovered. No normalization formula is inferred from the separate Markov benchmark. This closes the remaining numerical-metric provenance item.


## 25. External-review revision: theorem, observable scope, and memory control

The external review's four requested revisions have been incorporated into the manuscript and the PR branch.

1. **Theorem 5.1.** The strong-resolvent proof now works directly with the full edgewise \(H^2\) domain of the zero-offset operator. For each interface, the closed-state and open-state boundary residuals have their first-order Taylor terms cancelled by the zero-offset Neumann and flux conditions. The integral Taylor remainders satisfy the Cauchy--Schwarz estimate
   \[
   \left|\int_{a-\epsilon}^{a}(x-a+\epsilon)u''(x)\,dx\right|
   \le \epsilon^{3/2}\|u''\|_{L^2(a-\epsilon,a)}/\sqrt3.
   \]
   The boundary correction divides these \(O(\epsilon^{3/2})\) residuals by \(O(\epsilon)\), giving an \(O(\sqrt\epsilon)\) correction in the edgewise \(H^2\) graph norm. The resolvent identity and the uniform estimate then give strong convergence for arbitrary Hilbert-space data. No separately constructed regular graph core is invoked.

2. **Proposition 3.3.** The \(N+1\) integrated right-hand sides are explicitly stated for the scalar total-occupation contractions. If the full terminal gate-state/age kernel is required, a basis of final states is used, giving \(d\) right-hand sides per observation layer in a \(d\)-dimensional gate-age discretization; the same source factorization is reused.

3. **Stationarity.** Section 5.2 states product-measure invariance and the width-proportional spatial marginal. Convergence from arbitrary initial data is separated as an ergodicity question.

4. **Numerical interpretation.** The \(0.0812\%\) and \(0.0502\%\) Renewal--FV differences are explicitly identified as spatial-solver agreement at matched finite age resolution. Age-grid changes are reported separately, including the up-to-\(3.3743\%\) deterministic-initial N=3 change. The Talbot contour is accepted node by node by source-system solvability, relative residual, and contracted mass-identity checks. The degree-12/16 comparison is described as quadrature-order stability, not as a pole-location proof.

5. **Physical memory control.** Section 6.5.3 adds an N=3 direct-FV comparison between Weibull and exponential gates with matched mean closed/open dwell times, identical initialization, four age bins per state, and eight spatial cells per layer. The full occupation-vector relative difference reaches \(19.8\%\) at \(t=1\). Figure 11 and a minimal reproducibility directory with runner scripts, native JSON arrays, CSV comparison, requirements, and provenance are included in the PR.

The local external-review package contains the exact executed source and rebuilt PDF/TeX. The repository minimal-reproduction folder contains the portable runner and archived native arrays. The source fingerprints and environment record distinguish the executed local source from the repository reproduction entry point.


## 26. Contribution hierarchy and originality positioning

The manuscript now explicitly distinguishes the principal mathematical contribution from the additional physical application.

**Principal contribution:** an exact finite-\(N\) first-exit Renewal construction for a single particle diffusing through a multilayer medium with multiple independent stochastic interfaces. The particle is stopped at each layer's Brownian first-exit time; the complete collection of gate states and ages is propagated to that same random stopping time. The resulting operator-valued first-hit kernel yields exactly two restart/source functions per interface and nearest-neighbour coupling. This common-random-time coupling of spatial first-passage dynamics to the joint semi-Markov gate-age evolution is the central construction.

**Supporting mathematical results:** fixed-offset well-posedness, finite-phase Hilbert-resolvent convergence, continuous-age stationary-age invariance and contractivity, and the layer-integrated total-occupation contraction. These establish well-posedness, operator scope, and access to physical observables for the principal construction.

**Additional physical application:** the matched-mean Weibull/exponential comparison quantifies one consequence of retaining gate-age memory in the N=3 transient penetration profile. It is a physical demonstration enabled by the Renewal framework, rather than the paper's primary originality claim.

### Closest-prior-work boundary

- Bressloff (2023), multilayer semipermeable media, develops Renewal equations for multilayer snapping-out Brownian motion and transfer-matrix solution. It supplies the multilayer first-exit/Renewal ancestry, while its semipermeable local-time restart mechanism is different from a collection of autonomous open/closed semi-Markov gates whose ages evolve during a particle's transit.
- Bressloff (2026), a stochastically gated interface, develops the single-interface particle-level Renewal restart construction. It supplies the gated-interface restart ancestry; the present principal extension is the arbitrary finite multilayer sequence with independent gate histories propagated jointly to the common Brownian first-passage time.
- Bressloff, Lawley, and Murphy (2018), age-structured random switching diffusion, supplies the age-structured switching component. The present construction couples that age evolution to multiple spatially separated interfaces through the common random layer-exit time and the finite \(2N\)-source interface system.

The originality claim is therefore attached to the integrated construction and its exact finite-interface structure, not to Renewal equations, multilayer diffusion, stochastic gating, or age-structured switching considered separately. The matched-mean memory contrast is presented as a secondary physical result.



## 27. Research OS originality assessment: principal Renewal construction

### Candidate contribution

For a single Brownian particle in a heterogeneous one-dimensional medium with arbitrary finite \(N\) independently gated internal interfaces, construct an exact first-exit Renewal representation with exactly two restart/source functions per interface. The operator-valued first-hit kernel propagates the complete joint gate-state/age process to the same random Brownian first-passage time for each layer crossing. The resulting interface system is nearest-neighbour and block tridiagonal after pairing the two sources at each interface.

### Closest-prior-work comparison

| Source | Formal object and scope | Established result | Exact difference relevant to the present paper |
|---|---|---|---|
| Bressloff, *Renewal Equations for Single-Particle Diffusion in Multilayered Media*, SIAM J. Appl. Math. 83 (2023), DOI 10.1137/23M1545835 | Single-particle multilayer snapping-out Brownian motion; semipermeable interfaces; local-time killing | Multilayer Renewal equations, transfer-matrix solution, equivalence to the diffusion equation; a generalization with non-exponential local-time thresholds | The memory variable is accumulated Brownian local time controlling termination of a reflected excursion. The present model has autonomous open/closed gate residence ages that continue to evolve while the particle diffuses elsewhere, with independent gate histories at multiple interfaces. |
| Bressloff, *Renewal Theory for Brownian Motion across a Stochastically Gated Interface*, J. Phys. A 59 (2026), 105003, DOI 10.1088/1751-8121/ae49c9 | Single-particle Brownian motion across one stochastically gated interface; finite restart offset; two-state Markov gate | Particle-level Renewal construction separating first passage to the interface from the gate-dependent restart rule | The present work extends the particle-level gated-interface construction to arbitrary finite \(N\), heterogeneous layer diffusivities, and independent semi-Markov gate histories propagated jointly to each common random layer-exit time. |
| Bressloff, Lawley & Murphy, *Diffusion in an Age-Structured Randomly Switching Environment*, J. Phys. A 51 (2018), 315001, DOI 10.1088/1751-8121/aaca7c | Diffusion on a finite interval with an age-structured stochastic gate at one boundary | Age-dependent switching boundary dynamics and transform reduction of the residence-time coordinate | The present work couples multiple independently age-structured internal interfaces through a finite first-exit Renewal source system for a single particle. |

### Claim-by-claim novelty classification

- **General finite-\(N\) first-exit Renewal system:** provisionally supported as a new synthesis and technical extension. The source genealogy is the multilayer Renewal construction [2] together with the single-gated-interface Renewal construction [4].
- **Common-random-time propagation of the complete gate collection:** principal mechanism of the extension. For each layer crossing, the gate semigroup is evaluated at the same Brownian first-exit time before integration over that random time. The \(N=1\) gated-interface case is present in [4]; the new scope is the joint independent-gate construction for arbitrary finite \(N\).
- **Exactly \(2N\) restart/source functions and nearest-neighbour block structure:** structural consequence of the two-sided restart rule at each interface and the fact that a source point in a layer can first exit only through that layer's two bounding interfaces. The finite-\(N\) assembly is part of the principal construction; the number \(2N\) is not claimed as an isolated novelty detached from the stochastic coupling.
- **Fixed-offset well-posedness and finite-phase strong-resolvent limit:** separate mathematical results supporting the construction. The present proof and hypotheses should be judged independently from the novelty of the renewal architecture.
- **Layer-integrated total-occupation contraction:** derived observable-level consequence of the source system. It is a computational reduction, not the primary originality claim.
- **Matched-mean Weibull/exponential comparison:** additional physical application. It quantifies a transient consequence of non-exponential gate-age memory and is not the primary originality claim.

### Genealogy and novelty boundary

The paper inherits the first-exit/Renewal philosophy from the multilayer semipermeable-interface literature and the finite-offset restart treatment from the single gated-interface literature. The age coordinate follows the age-structured switching literature. The principal contribution is the exact composition of these components for a single particle crossing a finite sequence of heterogeneous layers: every independent gate's state and age is propagated to the same random Brownian first-exit time, and the resulting propagator is represented by a \(2N\)-source nearest-neighbour Renewal system.

The comparison distinguishes two different sources of memory. In multilayer snapping-out Brownian motion with non-exponential local-time thresholds, the random threshold is applied to accumulated boundary local time of a particle excursion. In a semi-Markov gate, the open/closed residence age is an autonomous gate variable that evolves continuously during the particle's motion, including while the particle is far from that interface. These stochastic objects have different definitions and enter the Renewal kernel differently.

### Significance assessment

The construction provides an exact finite-interface representation of the single-particle propagator while retaining the full joint gate-age state. It avoids spatial discretization of every layer for every joint gate-age state and gives a structured interface system whose size is tied to the number of interfaces. The layer-occupation and matched-mean memory calculations demonstrate two uses of the representation.

### Search and source coverage

Primary-source full text or abstract was inspected for:
- DOI 10.1137/23M1545835 (multilayer Renewal equations; full text inspected, extraction truncated after the opening sections).
- DOI 10.1088/1751-8121/ae49c9 (single stochastically gated interface; full text inspected through the introduction and model setup, extraction truncated).
- DOI 10.1088/1751-8121/aaca7c (age-structured switching diffusion; abstract inspected because full text was unavailable).

Targeted scholarly searches covered: “single particle diffusion multiple independently switching boundaries gates renewal equation multiple interfaces”; “diffusion through layered media multiple stochastically gated interfaces semi-Markov renewal”; “Brownian motion multiple gated interfaces age-dependent switching finite interface renewal”; and “non-Markovian stochastic gates diffusion multilayer particle transport renewal theory”. Search results did not identify a directly matching arbitrary-finite-\(N\) construction. This is evidence for the stated novelty boundary, not an absolute priority proof.

### Assessment decision

**Provisionally supported.** The principal contribution is the finite-\(N\) composition of multilayer first-exit Renewal dynamics with independent semi-Markov gate-age evolution at common random Brownian crossing times. The exact \(2N\)-source architecture is the mathematical realization of that composition. The matched-mean memory comparison is an additional application. The smallest remaining originality check is a targeted examination of the full technical sections and references of the closest 2026 gated-interface paper and any subsequent/preprint work on multiple gates; no new numerical scan is required.


## 28. Independent mathematical verification of the finite-\(N\) Renewal construction

This check addresses the three structural questions underlying Theorem 3.1. The verification is based on the definitions and source equations in Sections 2--4 of the current manuscript. It is a proof audit of the stated model, not a new numerical calculation.

### 28.1 Exactly two restart sources per interface for arbitrary finite \(N\)

Let \(I_j=(a_{j-1},a_j)\), \(j=1,\ldots,N+1\), and let
\[
z_{r,-}=a_r-\epsilon\in I_r,\qquad
z_{r,+}=a_r+\epsilon\in I_{r+1},
\]
with \(0<\epsilon<\frac12\min_j|I_j|\). Define \(U_{r,-}\) and \(U_{r,+}\) as the post-encounter resolvents starting from these two restart points.

The key geometric fact is independent of the gate configuration:

- A process started at \(z_{r,-}\in I_r\) is killed at its first exit from \(I_r\). Its only possible internal exit interfaces are \(a_{r-1}\) (when \(r>1\)) and \(a_r\).
- A process started at \(z_{r,+}\in I_{r+1}\) is killed at its first exit from \(I_{r+1}\). Its only possible internal exit interfaces are \(a_r\) and \(a_{r+1}\) (when \(r<N\)).
- At an outer endpoint the Brownian motion is reflected, so no additional restart source is created there.

At an encounter with interface \(r\), the arrival gate state determines the restart: closed returns to the incident side; open chooses one of the two sides with weights \(p_{r,-},p_{r,+}\). No other interface's state changes the spatial restart rule at this encounter. All other gates continue their autonomous evolution and are retained in the joint gate-age state.

Thus each physical interface contributes precisely its two post-encounter starting locations. There are \(2N\) source functions. This count is a count of spatial restart/source locations; in the semi-Markov model each source is still a function/operator on the full joint gate-age state space. It is not a claim that the continuous-age problem has only \(2N\) scalar unknowns.

**Conclusion 1: proved under the Section 2 restart rule and the admissible-offset condition.** The result holds for every finite \(N\), regardless of the number of joint gate configurations or the form of the non-explosive residence-time laws.

### 28.2 Common-random-time propagation of all gate ages

Let \(T_{j,r}\) denote the Brownian first-exit time from layer \(I_j\) through its adjacent interface \(a_r\), with density \(f_{j,r}(y,t)\). Brownian motion is independent of the autonomous gate collection. Conditional on \(T_{j,r}=t\), the gate vector has evolved for the same elapsed time \(t\) under its joint transition semigroup \(\mathcal T_t^{(N)}\). Therefore, for a bounded measurable test function \(\varphi\) of the joint gate-age state,
\[
(\mathcal K_{j,r}^{(N)}(y,s)\varphi)(z)
=
\int_0^\infty e^{-st}f_{j,r}(y,t)
(\mathcal T_t^{(N)}\varphi)(z)\,dt.
\]
For independent gates,
\[
\mathcal T_t^{(N)}
=\mathcal T_{1,t}\otimes\cdots\otimes\mathcal T_{N,t}
\]
at each fixed \(t\). In particular, on a product test function
\(\varphi(z)=\prod_{q=1}^N\varphi_q(z_q)\),
\[
(\mathcal K_{j,r}^{(N)}\varphi)(z)
=
\int_0^\infty e^{-st}f_{j,r}(y,t)
\prod_{q=1}^N(\mathcal T_{q,t}\varphi_q)(z_q)\,dt.
\]
The common integration variable \(t\) is essential. In general this is not
\[
\bigotimes_{q=1}^N
\left[\int_0^\infty e^{-st}f_{j,r}(y,t)\mathcal T_{q,t}\,dt\right],
\]
because that tensor product integrates over \(N\) independent time variables rather than the one shared Brownian first-exit time. The manuscript's warning against multiplying separately Laplace-transformed gate kernels is therefore correct.

The integral is well-defined as a weak/operator action on bounded measurable test functions: \(\mathcal T_t^{(N)}\) is a conservative Markov semigroup and hence a sup-norm contraction, while
\[
\int_0^\infty e^{-\operatorname{Re}s\,t}f_{j,r}(y,t)\,dt\le1.
\]
For the bounded-source uniqueness argument, summing over the possible first-exit sides gives
\[
\sum_{r\in\partial I_j}
\|\mathcal K_{j,r}^{(N)}(y,s)\|_{\infty\to\infty}
\le \mathbb E_y[e^{-\sigma T_j}]<1,
\qquad \sigma=\operatorname{Re}s>0,
\]
because the restart point is strictly inside a bounded layer, so \(T_j>0\) almost surely and is finite almost surely. The maximum over the finite set of \(2N\) restart points remains strictly below one.

At successive interface encounters, the augmented gate-state/age process is Markov. The gate ages are carried forward without being reset by a particle encounter; only an actual gate transition resets that gate's age. The strong Markov property of the joint particle--gate process at the layer-exit stopping time therefore permits iteration of the same first-exit decomposition after each restart.

**Conclusion 2: proved under the manuscript's autonomous-gate and Brownian/gate independence assumptions.** The gate histories are propagated at the same random Brownian stopping time. The operator-valued kernel is a single time integral of the tensor-product semigroup, not a tensor product of separate Laplace transforms.

### 28.3 Block-tridiagonal structure for every gate configuration

Group the source unknowns by interface:
\[
\mathbf U_r=(U_{r,-},U_{r,+}),\qquad r=1,\ldots,N.
\]
The first-exit equations show that:

- the equation for \(U_{r,-}\) can involve source pair \(\mathbf U_{r-1}\) and \(\mathbf U_r\);
- the equation for \(U_{r,+}\) can involve source pair \(\mathbf U_r\) and \(\mathbf U_{r+1}\).

The missing endpoint pairs are simply absent. Hence the coefficient operator has the path-graph sparsity pattern
\[
\mathbb H_N=
\begin{pmatrix}
A_1&C_1&0&\cdots&0\\
B_2&A_2&C_2&\ddots&\vdots\\
0&B_3&A_3&\ddots&0\\
\vdots&\ddots&\ddots&\ddots&C_{N-1}\\
0&\cdots&0&B_N&A_N
\end{pmatrix},
\]
where each block acts on the joint gate-state/age space. The entries depend on the full gate semigroup and on the local restart projections, but the zero pattern follows only from the one-dimensional layer adjacency graph.

Changing a gate configuration changes the action of its local closed/open projection and the evolution under \(\mathcal T_t^{(N)}\); it does not create a first-exit path from a source in \(I_r\) directly to a non-adjacent interface. Therefore the block-tridiagonal sparsity is unchanged for every gate configuration and for every age state.

For finite-state Markov gates with \(m=2^N\) joint configurations, the full matrix-valued source system has \(2Nm^2\) scalar entries. Since each equation acts by right multiplication, final-state rows decouple after transposition. Each row uses the same \(2Nm\times2Nm\) coefficient matrix, and its factorization can be reused for the \(m\) final-state rows. This row factorization is a separate algebraic reduction from the block-tridiagonal sparsity in interface order.

**Conclusion 3: proved under the one-dimensional nearest-neighbour layer geometry and local restart rule.** The block-tridiagonal structure is a property of the spatial source graph, not a restriction to a subset of gate configurations.

### 28.4 Verification boundary and manuscript action

The three structural claims are supported by the exact first-exit decomposition in (3.6), the common-time kernel (3.3), the bounded-source contraction estimate (3.8), and the row-factorized finite-state representation in Section 4. No new numerical calculation is needed for these claims.

The theorem should continue to state its model assumptions explicitly: finite \(N\); positive finite layer widths and diffusivities; independent autonomous conservative gates; non-explosion for semi-Markov gates; Brownian/gate independence; no gate reset caused by particle encounters; and the specified local closed/open restart rule. Under these assumptions, the finite-\(N\) Renewal architecture, common-random-time gate propagation, and block-tridiagonal source structure are established.

**Overall decision: the three core structural claims pass this independent proof audit.** This closes the targeted mathematical check of the finite-\(N\) Renewal construction. The separate continuous-age joint spatial operator-domain problem in Section 5.3 remains outside this theorem and does not alter the validity of the first-exit Renewal representation.


## 28. Independent structural verification of the principal finite-N Renewal theorem

The principal construction was checked directly against the definitions in Sections 2--4. This is an analytical derivation check, separate from the numerical FV/Talbot validation.

### 28.1 Common-random-time gate propagation

Let \(T_{j,r}\) denote the Brownian first-exit time through interface \(a_r\), with subdensity \(f_{j,r}(y,t)\). Brownian motion is independent of all autonomous gates. Conditional on \(T_{j,r}=t\), the full gate collection therefore evolves by the single joint transition kernel
\[
\mathcal T_t^{(N)}=\bigotimes_{q=1}^N\mathcal T_{q,t}.
\]
For a bounded measurable observable \(\varphi\), the first-hit operator is
\[
(\mathcal K_{j,r}^{(N)}(y,s)\varphi)(\mathbf z)
=\int_0^\infty e^{-st}f_{j,r}(y,t)
\int\varphi(\mathbf z')\mathcal T_t^{(N)}(\mathbf z,d\mathbf z')\,dt.
\]
For \(\operatorname{Re}s>0\), its absolute value is bounded by
\[
\|\varphi\|_\infty\int_0^\infty e^{-\operatorname{Re}s\,t}f_{j,r}(y,t)\,dt
\le \|\varphi\|_\infty.
\]
Thus the kernel integral is well-defined on bounded observables. Tonelli applies to nonnegative observables and Fubini to bounded complex observables. The tensor product is taken at fixed common \(t\), before integration over the Brownian first-hit law. The construction is therefore the correct conditional evolution of all independent gates at one shared random stopping time; it is not the product of one-gate Laplace transforms.

### 28.2 Source count and recurrence audit

For every interface \(r\), the restart rule has exactly two post-encounter locations \(z_{r,-}\) and \(z_{r,+}\). These define the \(2N\) source functions \(U_{r,-}\) and \(U_{r,+}\).

- \(z_{r,-}\in I_r\), whose only possible first-exit interfaces are \(a_{r-1}\) (when \(r>1\)) and \(a_r\). Hence its renewal equation contains only the arrival sources \(B_{r-1,+}\) and \(B_{r,-}\).
- \(z_{r,+}\in I_{r+1}\), whose only possible first-exit interfaces are \(a_r\) and \(a_{r+1}\) (when \(r<N\)). Hence its equation contains only \(B_{r,+}\) and \(B_{r+1,-}\).

The two sources belonging to interface \(r\) may couple to each other through the open-state weighted restart average \(\overline U_r\). The only off-diagonal interface-pair couplings are \(r\leftrightarrow r-1\) and \(r\leftrightarrow r+1\). Grouping unknowns as \((U_{1,-},U_{1,+}),\ldots,(U_{N,-},U_{N,+})\) therefore gives a block-tridiagonal coefficient operator for every finite \(N\). At \(r=1,N\), the missing exterior-interface terms are absent because the outer endpoints are reflecting.

### 28.3 Restart composition and operator order

In the forward matrix convention, rows are final states and columns are initial states. The first-hit matrix maps the initial gate-state column to the arrival-state column. The arrival-state projection and restart mixture are then applied before subsequent propagation, giving the ordered product \(B_{r,\pm}F_{j,r}\). In the backward age-function convention, the same chronological operation is \(\mathcal K_{j,r}^{(N)}\mathcal B_{r,\mathrm{side}}\) acting on the post-restart observable. These are two representations of the same Markov-kernel composition. The proof retains the convention-specific order and does not interchange forward matrices with backward operators.

### 28.4 Well-posedness and conclusion

For each fixed admissible \(\epsilon>0\), every restart point is strictly inside a bounded layer, so its first-exit time is almost surely positive and finite. The joint gate transition and restart rule are contractions on bounded observables. Consequently, the norm of the source update is bounded by
\[
q_\epsilon(s)=\max_i\mathbb E_{z_i}
\left[e^{-\operatorname{Re}s\,T_{j_i}}\right]<1.
\]
The finite product source system therefore has a unique bounded solution by the Neumann-series argument in Theorem 3.2. This establishes fixed-offset well-posedness for the kernel formulation.

**Assessment of the three requested checks:**
1. The two-source-per-interface construction holds for every finite \(N\), because each interface has exactly two prescribed restart locations and each restart point lies in one adjacent layer.
2. The joint gate-age semigroup is correctly propagated at the common Brownian first-exit time. The kernel integral and interchange with bounded observables are justified by the probability-kernel bound above.
3. The interface-pair coefficient system is block tridiagonal for every finite \(N\), because each source point can exit only through the two interfaces bounding its layer.

The principal finite-offset Renewal construction passes these structural checks under the stated assumptions: positive layer widths and diffusivities, autonomous independent conservative gates with measurable non-explosive transition kernels, Brownian/gate independence, the stated restart rule, and \(\operatorname{Re}s>0\). This verification does not extend the separate finite-phase strong-resolvent theorem to arbitrary continuous-age semi-Markov generators.


## 29. Research OS: transfer-matrix relation and observable contraction audit

### 29.1 Transfer matrices and Renewal sources encode different factorizations

The 2023 multilayer snapping-out Brownian-motion paper uses transfer matrices in two related places: (i) to propagate spatial ODE Cauchy data for the Laplace-transformed multilayer diffusion equation, and (ii) to solve the Laplace-transformed multilayer Renewal equations. It also proves equivalence between its Renewal equation and its corresponding multilayer diffusion equation. Its stochastic interface mechanism is local-time killing at semipermeable interfaces.

For the present finite-state Markov gate model, the zero-offset resolvent has a spatial ODE representation. In layer \(I_j\), the joint state vector \(u_j(x)\in\mathbb C^m\), \(m=2^N\), obeys
\[
D_j u_j''-(sI_m-Q_N)u_j=0
\]
away from a point source. Its Cauchy data propagate by the \(2m\times2m\) matrix exponential recorded in Section 4.1. The open/closed gate projections impose the corresponding local continuity/flux or reflecting conditions at each interface. Thus a spatial transfer formulation is available for the finite-state zero-offset boundary-value problem.

The Renewal formulation factors the same resolvent differently. It conditions on the first Brownian exit from each layer and uses the joint gate transition at that common random exit time. Its unknowns are the \(2N\) directional restart-source matrices, and its coefficient operator is block tridiagonal in interface order. The transfer formulation propagates spatial Cauchy data; the Renewal formulation propagates between event sources. In the finite-state zero-offset problem, both solve the same resolvent boundary-value problem, so uniqueness identifies the resulting resolvent.

At positive restart offset, the restart relations involve values at the interior points \(a_r\pm\epsilon\), not only local traces at \(a_r^\pm\). A transfer implementation can be formulated by splitting spatial propagation at those interior points and imposing the corresponding nonlocal relations. It is therefore not the same elementary local interface transfer matrix as in the zero-offset problem. The Renewal source system includes the offset restart relations directly.

For continuous-age semi-Markov gates, the gate generator is unbounded on the joint gate-state/age space. A formal spatial transfer object would be operator-valued and would require an operator-domain, functional-calculus, and trace theory. The present Renewal kernel only requires the joint transition kernels and the first-exit subdensity, with the bounded-observable integrability established in Section 3.1. No general continuous-age transfer-matrix equivalence theorem is claimed.

### 29.2 Total-occupation contraction in Proposition 3.3

In the forward matrix convention, the source equations have the form
\[
U_i=G_i+\sum_q U_qR_{iq}.
\]
The total-final-state contraction is the row source
\[
V_i^{[k]}=\mathbf1^T\overline U_i^{[k]}.
\]
Because the source coefficients act on the right,
\[
V_i^{[k]}=\mathbf1^T\overline G_i^{[k]}
+\sum_q V_q^{[k]}R_{iq}.
\]
This is a closed source system with one vector-valued right-hand side for each observation layer. In a \(d\)-state gate discretization, the block right-hand side contains \(2Nd\) scalar entries. The statement “one right-hand side per layer” refers to this single vector-valued solve, not to a scalar unknown. The initial distribution \(\rho_0\) is applied after solving to obtain the scalar \(\widehat P_k(s)\).

For the complete terminal gate-state/age kernel, no final-state contraction is made. The row-factorized formulation then requires one right-hand side for each of the \(d\) terminal-state rows per observation layer, while reusing the same coefficient factorization. This distinction is now explicit in Proposition 3.3.

### 29.3 Relationship classification

| Pair of formulations | Relationship | Scope |
|---|---|---|
| Zero-offset finite-state Markov spatial transfer matrix and finite-state Renewal resolvent | Alternative representations of the same resolvent boundary-value problem | Same generator, local open/closed interface conditions, outer boundary conditions, and point-source data |
| Positive-offset Renewal source system and spatial transfer propagation | Complementary formulations; transfer propagation must be augmented with interior restart-point constraints | Finite offset with restart values at \(a_r\pm\epsilon\) |
| Continuous-age Renewal kernel and operator-valued spatial transfer construction | Candidate formal correspondence; not established here | Requires an unbounded-operator transfer theory and compatible trace/domain results |
| Layer-integrated total-occupation contraction and full terminal kernel | Observable contraction versus uncontracted propagator | One vector-valued source solve per layer versus \(d\) terminal-row right-hand sides per layer in a \(d\)-state discretization |

### 29.4 Verification status

- The finite-state zero-offset spatial ODE and its Cauchy-data transfer matrix are derived in Section 4.1.
- The finite-state zero-offset Renewal/ODE identification follows from the strong-resolvent limit in Theorem 5.1 together with uniqueness of the zero-offset resolvent boundary-value problem.
- The finite-offset source system and block-tridiagonal structure are established in Theorems 3.1--3.2 and independently checked in Section 28. Remark 3.2 now records the scope of full-propagator uniqueness: the source solution determines the complete finite-offset resolvent for every bounded terminal observable. Equality of resolvents for all real (s>0) gives equality of transition expectations almost everywhere in time by Laplace-transform uniqueness; stochastic continuity on the observable class upgrades this to every (tgeq0).
- The vector-valued total-occupation contraction is now explicit in Proposition 3.3.
- A general operator-valued transfer-matrix theorem for continuous-age semi-Markov gates remains outside the present theorem set.

No new numerical calculation is required for these representation and contraction checks.


## 30. Final theorem dependency map and claim-to-evidence ledger

This section freezes the logical dependency structure for the current manuscript version. It distinguishes the general finite-offset Renewal theorem from the finite-phase operator-limit theorem and the continuous-age Weibull invariant-measure results.

### 30.1 Theorem dependency graph

\[
\boxed{
\begin{array}{c}
\text{Layer geometry, gate event rules, and restart locations}\\
\Downarrow\\
\text{Killed-layer Brownian kernels }(G_j,f_{j,r})\\
+\ \text{joint gate transition kernels }\mathcal T_t^{(N)}\\
\Downarrow\\
\text{Common-random-time first-hit kernel }\mathcal K_{j,r}^{(N)}\\
\Downarrow\\
\text{Theorem 3.1: exact }2N\text{-source Renewal representation}\\
\Downarrow\\
\text{Theorem 3.2: fixed-offset contraction and uniqueness}\\
\Downarrow\\
\text{Remark 3.2: full finite-offset resolvent reconstruction}\\
\Downarrow\\
\begin{array}{cc}
\text{Proposition 3.3: layer-observable contraction}
&
\text{Section 4: finite-state row factorization}\\
\Downarrow&\Downarrow\\
\text{Layer occupations}&\text{Computational structure}
\end{array}
\end{array}
}
\]

The operator and invariant-measure results form two separate branches from the model:

\[
\begin{array}{ll}
\textbf{Finite-phase branch:}&
\text{finite phase generator and phase-dependent diffusion forms}
\to\text{uniform resolvent estimate}
\to\text{Theorem 5.1 strong-resolvent convergence};\\[1mm]
\textbf{Continuous-age Weibull branch:}&
\text{alternating Weibull renewal laws}
\to\text{stationary age measure}
\to\text{joint age-semigroup contraction}
\to\text{zero-offset product-measure invariance}.
\end{array}
\]

These branches are not merged into a general continuous-age strong-resolvent theorem.

### 30.2 Normalized theorem statements and exact scope

| Result | Hypotheses actually used | Established conclusion | Scope/status |
|---|---|---|---|
| Theorem 3.1: exact finite-offset Renewal representation | Finite \(N\); positive layer widths and diffusivities; autonomous independent conservative Markov or non-explosive semi-Markov gates; Brownian/gate independence; stated restart rule; \(\operatorname{Re}s>0\) | First-exit decomposition gives the \(2N\) directional source equations and reconstructs the full finite-offset resolvent | General finite-offset result |
| Theorem 3.2: unique bounded source solution | Theorem 3.1 setting; fixed admissible \(\epsilon>0\); bounded layers and restart points strictly inside their layers | Strict contraction in source supremum norm and unique bounded solution | General fixed-offset result; contraction is not uniform as \(\epsilon\downarrow0\) |
| Remark 3.2: complete resolvent uniqueness | Theorem 3.1--3.2 setting; bounded terminal observables | Unique source solution determines the complete finite-offset resolvent; equality of resolvents gives equality of transition expectations a.e. in time, upgraded to every time under stochastic continuity on the observable class | Resolvent-level uniqueness general; pointwise-time statement carries the additional continuity hypothesis |
| Proposition 3.3: layer-integrated total occupation | Fixed \(\epsilon>0\), \(\operatorname{Re}s>0\), observation-independent source operator, integrable layer resolvent, and the final-state contraction | One vector-valued contracted source solve per target layer with a shared coefficient factorization | General source-space identity; finite-dimensional RHS size is \(2Nd\), not a scalar |
| Section 4: row factorization and finite-state complexity | Independent two-state Markov gates, \(m=2^N\) joint gate configurations, forward matrix convention | Final-state rows decouple; one \(2Nm\times2Nm\) factorization is reused for \(m\) row right-hand sides | Finite-state computational result |
| Section 4.1: spatial transfer representation | Finite-state Markov gates; zero-offset local interface conditions; common generator and reflecting outer boundaries | Matrix-valued spatial Cauchy-data propagation; same zero-offset resolvent as Renewal representation by uniqueness | Finite-state zero-offset equivalence |
| Theorem 5.1: strong-resolvent convergence | Fixed finite \(N\); finite-state phase-type process with strictly positive stationary phase weights; reflecting outer boundaries; \(D_j>0\); stated phase-dependent form domains | Uniform resolvent bound on compact subsets of \(\operatorname{Re}s>0\) and strong-resolvent convergence on the full Hilbert space | Finite-phase result only |
| Equations (5.16)--(5.21): Weibull age stationarity and contraction | Independent alternating Weibull gates with finite positive mean dwell times; stationary age measure | Explicit invariant state-age density and contraction of the joint age semigroup in \(L^2(\Pi_N)\) | Continuous-age Weibull result |
| Equations (5.22)--(5.23): spatial-age invariant measure | Above Weibull assumptions; zero-offset spatial diffusion symmetric on the metric graph in each gate configuration; autonomous gate-age dynamics | Product measure \(dx\,\Pi_N\) is invariant; layer equilibrium is width-proportional | Invariance established; arbitrary-initial-state ergodic convergence is not asserted |
| Numerical Sections 6.5.1--6.5.3 | Specific N=2/N=3 parameter sets and finite age/spatial discretizations | Layer resolvents, Talbot-inverted transient occupations, FV comparisons, age-grid errors, and matched-mean memory contrast | Benchmark-specific numerical evidence, not a general theorem |

### 30.3 Claim-to-evidence ledger

| Manuscript claim | Primary evidence | Independent check or qualification |
|---|---|---|
| Exactly two directional sources per interface | Section 2 restart locations; Theorem 3.1 source equations (3.6) | Section 28 source-neighbour audit |
| All gates evolve at one common Brownian first-exit time | Kernel (3.3), conditional transition argument in Theorem 3.1 | Section 28 kernel bound and Tonelli/Fubini justification |
| Block-tridiagonal interface coupling | Theorem 3.1 proof and source-point layer membership | Section 28 adjacency proof |
| Unique fixed-offset source solution | Theorem 3.2 and contraction estimate (3.8) | Neumann-series representation (3.9) |
| Full finite-offset resolvent reconstruction | Equation (3.7) and Remark 3.2 | Laplace uniqueness; pointwise-time identification requires stochastic continuity |
| Layer occupation can be solved with a shared factorization | Equations (3.10)--(3.14), Proposition 3.3 | Direct FV integration in Section 6.5.1; vector-valued RHS clarified in Section 29 |
| Finite-state row-factorized complexity | Equations (4.1)--(4.5) | Source matrices and row-wise solve structure |
| Zero-offset finite-state transfer equivalence | Section 4.1 and Theorem 5.1 identification of the limiting BVP | Same generator, interface and outer conditions; resolvent uniqueness |
| Finite-phase strong-resolvent limit | Theorem 5.1, estimates (5.6)--(5.15) | Full edgewise \(H^2\) construction and boundary correction |
| Weibull product measure is invariant | Equations (5.16)--(5.23) | Explicit separation of invariance from ergodicity |
| Numerical probability conservation and Renewal--FV agreement | Native N=2/N=3 arrays and Section 6.5 tables | Provenance records and independent direct space-age FV |
| Non-exponential memory changes transient penetration | Matched-mean control in Section 6.5.3 | Identical mean dwell times, initialization, geometry, age and spatial grids |

### 30.4 Final contribution architecture

**Principal contribution.** The exact finite-\(N\) first-exit Renewal construction couples the spatial layer-exit event to the joint state/age evolution of all independent gates at the same random Brownian first-passage time. Its event-source realization has exactly \(2N\) directional restart functions and nearest-neighbour block coupling.

**Analytical support.** Fixed-offset well-posedness and full resolvent reconstruction hold in the stated general Markov/semi-Markov setting. Strong-resolvent convergence is established for finite-phase gate processes. For continuous-age Weibull gates, the paper establishes stationary-age invariance, joint age-semigroup contraction, and zero-offset product-measure invariance.

**Observable and computational consequences.** The layer-integrated source equations reuse the same coefficient operator. The finite-state row factorization and the N=2/N=3 numerical comparisons demonstrate the computational implementation.

**Additional physical application.** The matched-mean Weibull/exponential comparison quantifies a transient consequence of non-exponential gate memory; it supports the physical significance of the principal Renewal construction without replacing it as the paper's central originality claim.

### 30.5 Pre-submission acceptance checklist

The current submission snapshot is ready for a final source-to-artifact audit when the following fixed checks pass:

1. Every theorem's hypotheses and scope match the theorem-dependency table above.
2. Every equation reference and numbered display resolves uniquely.
3. Every numerical value in the text is traceable to a native array and provenance record.
4. The final PDF contains the eleven cited figures and matches the TeX source.
5. The bibliography metadata and every technical citation are verified.
6. The ZIP includes the TeX source, PDF, figures, bibliography, minimal reproduction materials, environment record, and SHA-256 manifest.
7. The PR branch is synchronized with the intended main base and passes review before merge.

The current theorem map is a logical audit record; it does not itself certify that the final PDF/ZIP has been rebuilt from the latest manuscript commit. That artifact-level check is a separate final packaging operation.


## 31. Theorem 5.1: explicit finite-offset operator domain

The final theorem audit found that the proof used the finite-offset boundary relations but Section 5 had not displayed the complete domain \(D(\mathcal A_\epsilon)\) before stating Theorem 5.1. This has now been corrected in the manuscript.

The generator is
\[
(\mathcal A_\epsilon u)_{\sigma,j}
=D_j u_{\sigma,j}''+(Qu)_{\sigma,j}
\quad\text{in }I_j,
\]
on phase-indexed edgewise \(H^2\) functions, with reflecting outer Neumann conditions. For each interface \(a_r\), the domain contains:

- closed gate: \(u_r(a_r^-)=u_r(a_r-\epsilon)\) and \(u_{r+1}(a_r^+)=u_{r+1}(a_r+\epsilon)\);
- open gate: continuity \(u_r(a_r^-)=u_{r+1}(a_r^+)\), together with the diffusion-weighted restart relation
  \[
  p_{r,-}[u_r(a_r^-)-u_r(a_r-\epsilon)]
  +p_{r,+}[u_{r+1}(a_r^+)-u_{r+1}(a_r+\epsilon)]=0.
  \]

The manuscript states these conditions with the physical-state projections \(P_r^C,P_r^O\), so the definition covers phase-type realizations whose internal phase states map to the same physical open/closed gate configuration.

### Boundary-residual verification

The residuals used in the strong-resolvent proof are exactly the four domain rows above:
\[
\rho_{r,C,-}=P_r^C[u_0(a_r^-)-u_0(a_r-\epsilon)],
\quad
\rho_{r,C,+}=P_r^C[u_0(a_r^+)-u_0(a_r+\epsilon)],
\]
and
\[
\rho_{r,O}=P_r^O\{p_{r,-}[u_0(a_r^-)-u_0(a_r-\epsilon)]
+p_{r,+}[u_0(a_r^+)-u_0(a_r+\epsilon)]\}.
\]
The correction \(\eta_{r,-}\) cancels the left closed row and the open weighted row; \(\eta_{r,+}\) cancels the right closed row. Since both cutoffs vanish at the interface, the open continuity row is unchanged. Thus \(u_\epsilon^{\rm app}=u_0+\eta_\epsilon\) satisfies the explicitly stated finite-offset domain.

Taylor expansion of the closed rows and the open weighted row gives the derivative identities (5.7)--(5.8). In the open case, the first-order term vanishes because
\[
p_{r,-}u'_{0,-}(a_r^-)-p_{r,+}u'_{0,+}(a_r^+)=0
\]
is precisely the zero-offset flux condition divided by \(D_r+D_{r+1}\). The remaining integral remainders are bounded by Cauchy--Schwarz, yielding the stated \(O(\sqrt\epsilon)\) derivative/flux defects.

### Domain-limit check

As \(\epsilon\downarrow0\), the closed rows converge to separate zero-normal-derivative conditions. The open continuity row remains continuity, while the weighted restart row divided by \(\epsilon\) converges to
\[
p_{r,-}u'_{0,-}(a_r^-)-p_{r,+}u'_{0,+}(a_r^+)=0,
\]
equivalent to \(D_r u'_{0,-}=D_{r+1}u'_{0,+}\). These are exactly the interface conditions in \(D(\mathcal A_0)\).

**Assessment:** the missing operator-domain definition is now explicit, and the boundary correction used in Theorem 5.1 is matched row by row to that domain. This closes the definitional gap identified in the final theorem audit. The remaining proof estimates continue to be governed by (5.7)--(5.15).


## 32. Research OS v1.4.0: Hilbert-valued age trace and mixed spatial-age trace

### 32.1 Single-gate input estimate

For one alternating Weibull gate, let
\[
\pi_g(a)=\frac{\Psi_g(a)}{M},\quad
M=\mu_C+\mu_O,\quad
\Psi_g(a)=e^{-(a/\tau_g)^{k_g}},\quad
h_g(a)=\frac{k_ga^{k_g-1}}{\tau_g^{k_g}}.
\]
For \(\lambda>0\), the resolvent equation \(u=(\lambda-\mathcal L)^{-1}f\) gives
\[
u_g(0)=I_g+B_gu_{\bar g}(0),\quad
I_g=\int_0^\infty e^{-\lambda a}\Psi_g(a)f_g(a)\,da,\quad
B_g=\int_0^\infty e^{-\lambda a}\Psi_g(a)h_g(a)\,da.
\]
Integration by parts gives \(B_g=1-\lambda A_g\), with
\[
A_g=\int_0^\infty e^{-\lambda a}\Psi_g(a)\,da,
\]
so \(0<B_g<1\) and the two-state boundary matrix is invertible. Cauchy--Schwarz gives
\[
|I_g|^2\le
M\left(\int_0^\infty e^{-2\lambda a}\Psi_g(a)\,da\right)
\|f_g\|_{L^2(\pi_g)}^2.
\]
Consequently the age-zero trace is continuous in the graph norm of \(\mathcal L\).

The integration-to-infinity step is justified for resolvent solutions by the integrating-factor equation and the weighted \(L^2(\pi_g)\) condition: \(m_g(a)u_g(a)\), with \(m_g=e^{-\lambda a}\Psi_g\), has an integrable derivative and tends to zero along a sequence; its finite limit must therefore be zero. The boundary relation follows.

### 32.2 Projection commutator

For \(P_C(f_C,f_O)=(f_C,0)\),
\[
[\mathcal L,P_C]f=
(-h_C(a)f_O(0),\ h_O(a)f_C(0)).
\]
The squared norm is
\[
\|[\mathcal L,P_C]f\|_{L^2(\pi)}^2
=J_C|f_O(0)|^2+J_O|f_C(0)|^2,
\]
where
\[
J_g=\int_0^\infty \pi_g(a)h_g(a)^2\,da
=\frac{k_g}{M\tau_g}\Gamma(2-1/k_g).
\]
This is finite for \(k_g>1/2\), and in particular for the paper's regime \(k_g\ge1\). Combining it with the age-zero graph trace gives the \(L^2(\Pi)\) projection commutator estimate on \(D(\mathcal L)\), and proves \(P_C D(\mathcal L)\subset D(\mathcal L)\) for this regime.

### 32.3 Tensorization and spatial mixed trace

For the \(N\)-gate product space, fix gate \(r\) and regard all other gate coordinates as a coefficient Hilbert space \(\mathscr K_r=L^2(\Pi_{\widehat r})\). The scalar age trace estimate tensorizes to a \(\mathscr K_r\)-valued estimate by expansion in an orthonormal basis and Fubini. For a layer \(I_j\), the Bochner-domain assumption
\[
u\in H^1(I_j;D(\mathcal L_r))
\]
then implies, by the vector-valued one-dimensional trace theorem, the mixed spatial-interface/age-zero estimate (5.31). The \(L^2\) commutator estimate (5.32) follows by integrating the exact \(J_g\) identity in \(x\). Applying the spatial trace theorem to the age-trace-valued function gives (5.33).

### 32.4 Exact scope and next dependency

The mixed trace is established on \(H^1(I_j;D(\mathcal L_r))\), with the partial generator \(\mathcal L_r\) retained. It requires the mixed derivative \(\partial_x\mathcal L_r u\) in the Bochner graph norm. It is not yet an estimate in the graph norm of the full sum \(A_{\rm diff}+\mathcal L_N\).

Therefore the following implications are established:
- age-zero trace \(D(\mathcal L_r)\to L^2(\Pi_{\widehat r})\);
- \(L^2\) projection commutator and invariance of \(D(\mathcal L_r)\) under \(P_r^C\), for \(k_{r,g}\ge1\);
- Hilbert-valued tensorization;
- mixed spatial-interface/age-zero trace on \(H^1(I_j;D(\mathcal L_r))\).

The following remain open:
- control of \(\partial_x\mathcal L_r u\) by the graph norm of the full coupled operator;
- a common dense core for \(A_{\rm diff}\) and \(\mathcal L_N\) compatible with all configuration-dependent interface conditions;
- closedness/maximal dissipativity of the coupled continuous-age sum;
- a uniform finite-offset Hilbert-resolvent estimate and strong-resolvent convergence for the continuous-age Weibull model.

**Assessment:** the proposed next lemma is established as a mixed-domain trace theorem. It closes the age-zero trace step in the spatial-interface setting, while preserving the partial-generator graph norm needed for a rigorous statement. It does not yet close the common-core or joint-resolvent problem.


## 33. Research OS v1.4.0: joint-generator age trace and interface defect

### 33.1 Operator-valued resolvent trace

Fix gate \(r\) and let \(\mathscr K_r=L^2(\Pi_{\widehat r})\). The other gates generate a contraction semigroup \(\mathcal S_{\widehat r}(t)\) on \(\mathscr K_r\). For \(\lambda>0\), set
\[
\mathsf B_{r,\lambda}=\lambda I-\mathcal L_{\widehat r},
\qquad e^{-a\mathsf B_{r,\lambda}}=e^{-\lambda a}\mathcal S_{\widehat r}(a).
\]
The gate-\(r\) Weibull hazard and survival functions define bounded operator coefficients
\[
\mathsf C_{r,g}(\mathsf B)=
\int_0^\infty \Psi_{r,g}(a)h_{r,g}(a)e^{-a\mathsf B}\,da.
\]
Contractivity gives
\[
\|\mathsf C_{r,g}(\mathsf B)\|
\le \beta_{r,g}(\lambda)
=\int_0^\infty e^{-\lambda a}\Psi_{r,g}(a)h_{r,g}(a)\,da
=1-\lambda\int_0^\infty e^{-\lambda a}\Psi_{r,g}(a)\,da<1.
\]

For \(u\) in the algebraic tensor core of the product age generator and \(f=(\lambda-\mathcal L_N)u\), the gate-\(r\) age equation is an operator-valued first-order equation on \(\mathscr K_r\):
\[
\partial_a u_g-(\mathsf B_{r,\lambda}+h_{r,g}(a))u_g
=-f_g-h_{r,g}(a)u_{\bar g}(0).
\]
The integrating factor \(\Psi_{r,g}(a)e^{-a\mathsf B_{r,\lambda}}\) gives the two-state boundary system
\[
u_C(0)=I_C+\mathsf C_{r,C}(\mathsf B)u_O(0),\quad
u_O(0)=I_O+\mathsf C_{r,O}(\mathsf B)u_C(0),
\]
where
\[
I_g=\int_0^\infty\Psi_{r,g}(a)e^{-a\mathsf B}f_g(a)\,da.
\]
By Cauchy--Schwarz and contractivity,
\[
\|I_g\|_{\mathscr K_r}
\le \left[M_r\int_0^\infty e^{-2\lambda a}\Psi_{r,g}(a)\,da\right]^{1/2}
\|f_g\|_{L^2(\pi_{r,g};\mathscr K_r)}.
\]
The boundary system is invertible because the product of the two operator coefficients has norm at most \(\beta_{r,C}\beta_{r,O}<1\). The integrating-factor boundary term at infinity vanishes along a sequence by the weighted \(L^2\) condition; the integrated right-hand side is finite by the displayed Cauchy--Schwarz estimate.

The estimate first holds on the algebraic tensor core. The product of the independent contraction semigroups is a strongly continuous contraction semigroup on the Hilbert tensor product, and the algebraic tensor core is a core for its generator. The estimate therefore extends to \(D(\mathcal L_N)\):
\[
\left(\|u_C(0)\|_{\mathscr K_r}^2+\|u_O(0)\|_{\mathscr K_r}^2\right)^{1/2}
\le C_{r,\lambda}^{\rm joint}\|(\lambda-\mathcal L_N)u\|_{\mathcal H_N}.
\]
This is stronger than the previous partial-generator estimate: the age-zero trace is controlled by the graph norm of the full product age generator.

### 33.2 Joint-generator projection commutator

The exact identity
\[
[\mathcal L_r,P_r^C]u=(-h_{r,C}(a_r)u_O(0),h_{r,O}(a_r)u_C(0))
\]
and the risk-rate moments
\[
J_{r,g}=\int\pi_{r,g}h_{r,g}^2
=\frac{k_{r,g}}{M_r\tau_{r,g}}\Gamma(2-1/k_{r,g})
\]
give, for \(k_{r,g}>1/2\),
\[
\|[\mathcal L_r,P_r^C]u\|_{\mathcal H_N}
\le C_{r,\lambda}^{\rm com}\|(\lambda-\mathcal L_N)u\|_{\mathcal H_N}.
\]
In particular this applies throughout the manuscript's \(k_{r,g}\ge1\) regime. This is a genuine joint-age-generator graph estimate.

### 33.3 Interface defect identity

For smooth functions satisfying the configuration-dependent diffusion interface conditions, the spatial boundary operators at interface \(r\) commute with \(\mathcal L_q\) for \(q\ne r\): these other gates change neither the \(r\)-th open/closed projection nor the spatial coefficients and boundary conditions at \(a_r\). Hence their boundary defects vanish, and
\[
\mathfrak d_r(\mathcal L_Nu)=\mathfrak d_r(\mathcal L_ru).
\]
Writing \(T_ru\) for the age-\(r\) zero trace, the nonzero rows are:
\[
P_r^C\partial_x(\mathcal L_Nu)_\pm(a_r)
=h_{r,C}(a_r^{\rm age})P_r^C\partial_x(T_ru)_O(a_r^\pm),
\]
and
\[
P_r^O[(\mathcal L_Nu)_--(\mathcal L_Nu)_+](a_r)
=h_{r,O}(a_r^{\rm age})P_r^O[(T_ru)_{C,-}-(T_ru)_{C,+}](a_r).
\]
The open-state flux defect vanishes because the reset state is closed and its one-sided normal derivatives vanish.

If \(u\in H^2(I_r;D(\mathcal L_N))\oplus H^2(I_{r+1};D(\mathcal L_N))\), the joint trace map gives \(T_ru\in H^2(I_j;\mathscr K_r)\) on both adjacent layers. The one-dimensional spatial trace theorem controls both its value and first derivative at \(a_r^\pm\). Integrating the hazard factors uses \(J_{r,C}\) and \(J_{r,O}\), and yields
\[
\|\mathfrak d_r(\mathcal L_Nu)\|
\le C_r\|u\|_{H^2(I_r;D(\mathcal L_N))\oplus H^2(I_{r+1};D(\mathcal L_N))}.
\]
Thus the interface defect is controlled by a **joint age-generator Bochner graph norm**.

### 33.4 What this does and does not close

Established:
- age-\(r\) zero trace is bounded by the full product age-generator graph norm;
- the gate-\(r\) reset commutator is bounded by the full age-generator graph norm;
- the interface defect of \(\mathcal L_Nu\) is bounded on the mixed domain \(H^2_x(D(\mathcal L_N))\);
- other-gate generators \(q\ne r\) make no contribution to the \(r\)-interface defect, on the stated smooth common domain.

Still open:
- whether \(H^2_x(D(\mathcal L_N))\) is controlled by the graph norm of \(A_{\rm diff}+\mathcal L_N\);
- construction of a common dense core for the configuration-dependent diffusion domains and the product age generator;
- closedness/maximal dissipativity of the full spatial-age sum;
- uniform finite-offset resolvent bounds and continuous-age strong-resolvent convergence.

The key distinction is now sharper: the age-zero trace and reset commutator can be controlled by the **joint age generator**, while the remaining obstacle is the mixed spatial regularity needed to evaluate the defect at the physical interface. No estimate by the full coupled spatial-age operator graph norm is claimed.


## 34. Research OS v1.4.0: obstruction to full mixed graph-norm elliptic regularity

### 34.1 The proposed estimate

A tempting next step is
\[
\|u\|_{H^1_x(D(\mathcal L))}
\le C\bigl(\|u\|+\|(\lambda-A_{\rm diff}-\mathcal L)u\|\bigr),
\tag{34.1}
\]
which would imply the stronger \(H^2_x(D(\mathcal L))\) control needed by the classical interface-defect estimate. This estimate is false even in the interior, where the spatial and age generators commute. The obstruction is the unbounded age-frequency spectrum: the graph norm of the sum controls \(A_{\rm diff}u\) and \(\mathcal Lu\) in \(L^2\), but does not control the mixed derivative \(\partial_x\mathcal Lu\).

### 34.2 Explicit one-gate counterexample

Take \(N=1\), the spatial interval \((0,2)\), one interface at \(x=1\), and equal diffusivities \(D_1=D_2=D>0\). The outer endpoints are reflecting. For even integers \(n\), define
\[
\phi_n(x)=\cos(n\pi x/2),\qquad
\|\phi_n\|_{L^2(0,2)}=1.
\]
Then
\[
D\phi_n''=-\mu_n\phi_n,\quad
\mu_n=D(n\pi/2)^2,\quad
\|\phi_n'\|_{L^2}=n\pi/2.
\]
Because \(n\) is even, \(\phi_n'(1)=0\). Thus \(\phi_n\) satisfies both the closed-state Neumann interface conditions and the open-state continuity/flux conditions, and is a common spatial eigenfunction of the two gate-state diffusion operators.

For the alternating Weibull age generator, define
\[
q_\omega(g,a)=e^{i\omega a},\qquad g\in\{C,O\}.
\]
Then
\[
(\mathcal Lq_\omega)_g(a)
=i\omega e^{i\omega a}
+h_g(a)(1-e^{i\omega a})
=i\omega q_\omega+r_{\omega,g}(a),
\]
where, for \(k_g\ge1\),
\[
\|r_\omega\|_{L^2(\pi)}\le
2\left(\sum_g\int_0^\infty\pi_g(a)h_g(a)^2\,da\right)^{1/2}
=:C_h,
\]
uniformly in \(\omega\). Also \(\|q_\omega\|_{L^2(\pi)}=1\).

Let \(\alpha_n=\lambda+\mu_n\), choose \(\omega_n=n^4\), and set
\[
v_n=(\alpha_n-\mathcal L)^{-1}q_{\omega_n}.
\]
The age semigroup is contractive, so \(\|(\alpha_n-\mathcal L)^{-1}\|\le\alpha_n^{-1}\). From
\[
(\alpha_n-\mathcal L)q_{\omega_n}
=(\alpha_n-i\omega_n)q_{\omega_n}-r_{\omega_n}
\]
we obtain
\[
\mathcal Lv_n
=\frac{i\omega_n}{\alpha_n-i\omega_n}q_{\omega_n}
+\frac{\alpha_n}{\alpha_n-i\omega_n}
(\alpha_n-\mathcal L)^{-1}r_{\omega_n}.
\]
Consequently
\[
\|\mathcal Lv_n\|
\ge
\frac{\omega_n}{\sqrt{\alpha_n^2+\omega_n^2}}
-\frac{C_h}{\omega_n}
\longrightarrow1.
\]

Now define
\[
u_n(x,g,\mathbf a)=\phi_n(x)v_n(g,\mathbf a).
\]
Since \(\phi_n\) is a common eigenfunction of both gate-state diffusion operators,
\[
(\lambda-A_{\rm diff}-\mathcal L)u_n
=\phi_n q_{\omega_n}.
\]
Thus
\[
\|(\lambda-A_{\rm diff}-\mathcal L)u_n\|=1,
\qquad
\|u_n\|\le\alpha_n^{-1}.
\]
However,
\[
\|\partial_x\mathcal Lu_n\|
=\|\phi_n'\|_{L^2}\|\mathcal Lv_n\|_{L^2(\pi)}
\sim n\longrightarrow\infty.
\]
Therefore (34.1) fails. In particular, no estimate of the full \(H^1_x(D(\mathcal L))\) norm, and hence no estimate of the full \(H^2_x(D(\mathcal L))\) norm, can follow from the graph norm of the sum by this route.

This counterexample is an interior/mode-separation obstruction. It does not disprove a more specific estimate for the finite collection of interface defect traces; such an estimate would require a different argument that uses the boundary conditions and the smoothing of the age-zero resolvent trace.

### 34.3 Consequence for the proof strategy

The classical defect estimate in Corollary 5.3 is valid on \(H^2_x(D(\mathcal L_N))\), but that strong Bochner space is not controlled by the graph norm of the sum in general. It therefore cannot be used as the bridge to the joint operator theorem.

The next proof route should instead seek one of the following:

1. **Boundary-trace resolvent estimate:** estimate only the specific normal-derivative and continuity-defect traces appearing in \(\mathfrak d_r(\mathcal L_Nu)\), using the operator-valued age resolvent and the spatial boundary conditions. Do not demand control of the entire \(H^2_x(D(\mathcal L_N))\) norm.
2. **Weak/form realization:** define the coupled spatial-age generator through a closed sesquilinear form or a boundary-triple/extension construction in which the age-reset terms enter as boundary functionals in the appropriate trace-dual spaces.
3. **Switching-semigroup construction:** interlace the contraction semigroups for the spatial diffusion with each gate configuration, using the autonomous non-explosive Weibull gate renewal process. Then identify the generator on a dense core and prove that its restriction agrees with the formal expression \(A_{\rm diff}+\mathcal L_N\).

The third route is particularly natural for the stochastic model: at each gate transition, the particle position and all other gate ages remain unchanged, the switching gate age resets to zero, and the spatial diffusion semigroup changes to the one associated with the new gate configuration. A rigorous construction still needs measurability, non-explosion, strong continuity, and generator-identification checks.

### 34.4 Decision

The full mixed Bochner graph-norm estimate (34.1) is **false**. The classical route from the interface-defect bound to the full sum graph norm is therefore closed. The boundary-specific and weak-generator routes remain open and are the appropriate next targets. No claim about nonexistence of the full coupled Markov semigroup is made.


## 35. Research OS v1.4.0: pathwise interlacing construction of the zero-offset semigroup

### 35.1 Fixed-configuration spatial semigroups

For each gate configuration \(\mathbf g\in\{C,O\}^N\), let \(A_{\mathbf g}\) be the spatial diffusion generator on \(\mathscr H_x=L^2((a_0,a_{N+1}),dx)\), with reflecting outer boundaries and the corresponding closed/open interface conditions. Integration by parts shows that \(A_{\mathbf g}\) is self-adjoint and nonpositive. The associated semigroup \(S_{\mathbf g}(t)\) is positivity preserving, conservative, and contractive on \(\mathscr H_x\); it preserves Lebesgue measure.

### 35.2 Pathwise evolution

The autonomous product Weibull gate-age process \(Z_t=(\mathbf G_t,\mathbf A_t)\) is non-explosive. On every compact time interval it has finitely many gate transitions almost surely. Given a path with successive configurations \(\mathbf g_0,\ldots,\mathbf g_m\) and transition times \(0<\tau_1<\cdots<\tau_m<t\), define the chronological spatial propagator
\[
\mathcal U_Z(t,0)=S_{\mathbf g_0}(\tau_1)
S_{\mathbf g_1}(\tau_2-\tau_1)\cdots
S_{\mathbf g_m}(t-\tau_m).
\]
At a gate transition, the spatial coordinate is unchanged; only the spatial semigroup used for the next interval changes to the one corresponding to the new gate configuration. The gate that switches resets its own age, while the other ages continue along the same physical time path.

For \(F\in\mathcal H_N=L^2(dx\,\Pi_N)\), define
\[
(\mathcal P_tF)(\cdot,z)
=\mathbb E_z[\mathcal U_Z(t,0)F(\cdot,Z_t)].
\]

### 35.3 Semigroup and contraction

The Markov property of \(Z_t\) and the cocycle identity of \(\mathcal U_Z\) give the semigroup property. Jensen's inequality and contraction of every \(S_{\mathbf g}\) give
\[
\|\mathcal P_tF\|_{\mathcal H_N}^2
\le \int\Pi_N(dz)\mathbb E_z
\|\mathcal U_Z(t,0)F(\cdot,Z_t)\|_{\mathscr H_x}^2
\le \int\Pi_N(dz)\mathbb E_z\|F(\cdot,Z_t)\|_{\mathscr H_x}^2
=\|F\|_{\mathcal H_N}^2.
\]
The expected number of gate transitions in a stationary interval of length \(t\) is
\[
t\Lambda_N,\qquad
\Lambda_N=2\sum_{r=1}^N(\mu_{r,C}+\mu_{r,O})^{-1}.
\]
Thus the probability of at least one gate transition is at most \(t\Lambda_N\). On the no-transition event, strong continuity follows from the age-shift semigroup and \(S_{\mathbf g}(t)\). For bounded continuous test functions, the transition-event contribution tends to zero as \(t\downarrow0\); density and contraction extend this to all of \(\mathcal H_N\). Hence \(\mathcal P_t\) is a \(C_0\) contraction semigroup. Its generator \(\mathcal G\) is maximal dissipative by Lumer--Phillips.

Lebesgue invariance of each \(S_{\mathbf g}\) and stationarity of \(\Pi_N\) imply invariance of \(dx\,\Pi_N\) under \(\mathcal P_t\).

### 35.4 Generator on a dense test domain

On the dense class of age-\(C^1\) functions whose spatial components lie in \(D(A_{\mathbf g})\), and for which the reset terms are square-integrable, conditioning on zero or one gate transition in a short time interval gives
\[
(\mathcal GF)_{\mathbf g}
=A_{\mathbf g}F_{\mathbf g}
+\sum_r\partial_{a_r}F_{\mathbf g}
+\sum_r h_{r,g_r}(a_r)
\left[F_{\mathbf g^{(r)}}(\cdot,\mathbf a^{(r\to0)})
-F_{\mathbf g}(\cdot,\mathbf a)\right].
\]
This is the formal expression \(A_{\rm diff}+\mathcal L_N\) on that test domain. The test domain is dense in \(\mathcal H_N\), since each \(D(A_{\mathbf g})\) is dense in \(\mathscr H_x\) and smooth age functions are dense in the stationary age \(L^2\) space.

The proposition identifies a maximal-dissipative generator whose action agrees with the formal sum on this dense test class. It does not yet prove that the test class is a core for \(\mathcal G\), or that the closure of the algebraic operator sum on \(D(A_{\rm diff})\cap D(\mathcal L_N)\) equals \(\mathcal G\). Those are the remaining operator-identification questions.

### 35.5 Relation to the mixed-regularity obstruction

Section 34 proves that the full Bochner estimate \(H^1_x(D(\mathcal L_N))\lesssim \|u\|+\|(\lambda-A_{\rm diff}-\mathcal L_N)u\|\) is false even for an interior common spatial eigenmode. The pathwise interlacing construction avoids requiring that estimate to establish existence of a zero-offset contraction semigroup. It supplies a canonical stochastic realization and a maximal-dissipative generator. The remaining task is to identify its exact operator domain and its relation to the finite-offset family, not to force the false mixed graph-norm estimate.

### 35.6 Status

Established:
- non-explosive gate paths and finite pathwise concatenation on compact time intervals;
- a well-defined path-ordered spatial propagator;
- a \(C_0\) contraction semigroup on \(L^2(dx\,\Pi_N)\);
- invariance of \(dx\,\Pi_N\);
- maximal dissipativity of its generator;
- agreement with \(A_{\rm diff}+\mathcal L_N\) on the stated dense test domain.

Open:
- proof that the dense test domain is a core for the constructed generator;
- exact characterization of the full generator domain;
- identification with the closure of the formal sum on a specified common domain;
- finite-offset approximating semigroup/resolvent construction and strong-resolvent convergence as \(\epsilon\downarrow0\).



## 36. Research OS v1.4.0: finite-offset pathwise interlacing and continuous-age strong limit

### 36.1 Acceptance criteria

The round was accepted against these predeclared checks: complete Markov state and non-explosion; common invariant spatial measure for every fixed gate configuration; invariance and \(L^2\)-contractivity of the full finite-offset semigroup; unitary identification of the offset-dependent Hilbert spaces; fixed-configuration strong convergence from Theorem 5.1; pathwise finite-product convergence; passage to the full semigroup and Laplace resolvent. No N=2/N=3 numerical recalculation was planned.

### 36.2 Markov state and non-explosion

The complete state is \(Y_t^\epsilon=(X_t^\epsilon,\mathbf G_t,\mathbf A_t)\). At a spatial interface hit, the particle restarts according to the current gate state and the gate ages remain unchanged. At a gate transition, the particle position remains unchanged and only the switching gate age resets. The Brownian strong Markov property, autonomous gate-age process, and restart kernel define a conservative strong Markov construction.

For fixed admissible \(\epsilon\), the post-hit points form a finite set at distance at least \(\epsilon\) from every internal interface. There is therefore a uniform positive probability that the next spatial-exit time exceeds a fixed positive duration; spatial restarts cannot accumulate in finite time. Gate non-explosion is inherited from the Weibull age process.

The first-exit strong Markov decomposition gives the Renewal equations of Section 3. Theorem 3.2 uniqueness identifies the process resolvent with the finite-offset Renewal resolvent reconstructed in Theorem 3.1 and Remark 3.2.

### 36.3 Common invariant measure

Define \(w_\epsilon\) and \(\nu_\epsilon\) by (5.39)--(5.40). At each interface, \(w_\epsilon\) vanishes, its one-sided slopes are \(-1/\epsilon\) and \(+1/\epsilon\), and its derivative jumps by \(-1/\epsilon\) at both restart points. Integration by parts gives
\[
\frac{c_\epsilon}{\epsilon}\left[
D_r u_-(a_r^-)+D_{r+1}u_+(a_r^+)
-D_r u_-(a_r-\epsilon)-D_{r+1}u_+(a_r+\epsilon)
\right].
\]
The closed-state rows cancel the same-side pairs. The open-state rows cancel by continuity, the weighted restart condition, and
\((D_r+D_{r+1})p_{r,-}=D_r\),
\((D_r+D_{r+1})p_{r,+}=D_{r+1}\).
Thus \(\nu_\epsilon\) is invariant for every fixed configuration. This is a common invariant measure, not a uniqueness assertion for frozen configurations.

The normalized measures satisfy
\[
\|\nu_\epsilon-\nu_0\|_{\rm TV}
\le \frac{N\epsilon}{L_{\rm tot}-N\epsilon}\to0,
\qquad \nu_0(dx)=dx/L_{\rm tot}.
\]
The full invariant measure is \(\nu_\epsilon\otimes\Pi_N\).

### 36.4 Contraction and fixed-configuration limit

Every fixed-configuration spatial semigroup preserves \(\nu_\epsilon\), so Jensen gives \(L^2(\nu_\epsilon)\) contraction. Interlacing with the stationary gate-age process preserves \(\nu_\epsilon\otimes\Pi_N\) and gives \(L^2\) contraction of \(\mathcal P_t^\epsilon\). The stationary total gate-transition rate is
\[
\Lambda_N=2\sum_{r=1}^N(\mu_{r,C}+\mu_{r,O})^{-1}.
\]
The no-transition event and strong continuity of the spatial and age-shift semigroups give the \(C_0\) property on a dense class; contraction extends it to the full Hilbert space. The generator is maximal dissipative.

The unitary map \(\mathscr J_\epsilon\) is defined in (5.42). For a fixed configuration, Theorem 5.1 with a one-state phase space and \(Q=0\) gives strong resolvent convergence on \(L^2(dx)\). On smooth data supported away from interfaces, \(\mathscr J_\epsilon^{-1}f\to f\). The probabilistic resolvent agrees with the boundary-value resolvent on bounded data. Thus the conjugated spatial resolvents converge on a dense class; the contraction resolvent bound \(\lambda^{-1}\) extends convergence to all data. Trotter--Kato gives strong convergence of the conjugated spatial semigroups.

### 36.5 Pathwise and resolvent convergence

Couple all offsets to the same gate-age path. Almost every path has finitely many gate transitions on a compact time interval. The finite-offset path propagator is a finite product of the fixed-configuration semigroups, so it converges strongly pathwise to the zero-offset product.

Jensen's inequality bounds the full semigroup difference by the expectation of the squared pathwise difference. This converges almost surely and is dominated by \(4\|F(\cdot,Z_t)\|_{L^2(\nu_0)}^2\), integrable by stationarity of \(\Pi_N\). Dominated convergence proves (5.43). The Laplace representation of the contraction-semigroup resolvents then proves (5.44), with uniform identified resolvent norm at most \(\lambda^{-1}\).

### 36.6 Verification verdict and provenance

| Obligation | Result |
|---|---|
| Complete augmented Markov state | Verified |
| Spatial and gate non-explosion | Verified under the stated assumptions |
| Common invariant measure for every fixed configuration | Verified by integration by parts |
| Joint invariant product measure | Verified |
| Finite-offset \(L^2\) contraction and \(C_0\) property | Verified |
| Fixed-configuration strong resolvent limit | Reused from Theorem 5.1 with \(Q=0\), one phase |
| Almost-sure pathwise finite-product convergence | Verified |
| Full strong semigroup convergence | Verified after unitary identification |
| Full strong resolvent convergence | Verified by the Laplace representation |
| New numerical computation | None; N=2/N=3 archives unchanged |

Source commit: a8384384aed42227bde39e1cabd4562c2d3ea041.

Input manuscript blob: 16a2b6d2200e5e1473e1209914db8aab32e7b6b5.

Input audit blob: fd62ceb7fbbfe164fcfc17fd28d719e497f7f481.

Updated manuscript blob: 41de7dac05e06b7d6e7cb913a33b4b24387d856c.

This round is analytic. No new numerical input, executable source, hardware record, or runtime output was generated.

**Established conclusion.** The finite-offset Renewal model has a conservative Markov realization and a common invariant product measure. Its pathwise interlaced semigroups and resolvents converge strongly to the zero-offset realization after unitary identification of the offset-dependent Hilbert spaces.

**Remaining operator task.** Characterize the exact full domains and prove the core property for the formal sums \(A_{\rm diff,\epsilon}+\mathcal L_N\) and \(A_{\rm diff,0}+\mathcal L_N\). This does not affect the semigroup and resolvent convergence established here.


## 37. Research OS v1.4.0: killed-age decomposition and the common-core theorem

### 37.1 Target and acceptance criteria

**Target.** Identify the full domain of the pathwise interlaced generator and prove that the algebraic spatial-age sum is a core.

Acceptance checks:
1. Construct the no-switch age semigroup and identify a graph core.
2. Derive an age-zero trace estimate for the no-switch joint generator.
3. Prove that the reset-gain operator is relatively bounded with relative bound zero.
4. Identify the pathwise generator with the closed perturbed tensor-product generator.
5. Prove the algebraic intersection D(A_diff) intersect D(L_N) is a core at zero offset.
6. Give the finite-offset core in its natural invariant Hilbert space and distinguish it from the unweighted finite-phase boundary-value realization.

### 37.2 Killed-age semigroup and its core

For fixed gate configuration g, the no-switch age semigroup advances every age by the same physical time t and weights the path by the product of the residual survival ratios:

K_g(t)f(a) = product_r [Psi_{r,g_r}(a_r+t)/Psi_{r,g_r}(a_r)] f(a+t 1).

It is a contraction on L2(Pi_g), with generator K_g = sum_r (partial_{a_r} - h_{r,g_r}). For one gate, the unitary map U f = sqrt(pi) f transforms the no-switch semigroup into a weighted right shift with generator v' - h v/2. For Weibull shape k >= 1, h is locally bounded. A cutoff at large age followed by one-sided mollification proves that compactly supported smooth functions on the half-line form a core. Tensor products give a core for K_g.

### 37.3 Reset-gain trace estimate

Write L_N = K + B_age on the age tensor core, where B_age is the gain term that changes the gate configuration and resets the switching age to zero. The integrating-factor formula in age coordinate r gives

||gamma_{r,g} f||^2 <= M_r [integral_0^infinity exp(-2 lambda a) Psi_{r,g_r}(a) da] ||(lambda-K_g)f||^2.

For Weibull gates,

J_{r,g} = integral h_{r,g}(a)^2 pi_{r,g}(a) da
        = k_{r,g}/(M_r tau_{r,g}) Gamma(2 - 1/k_{r,g}).

This is finite for k >= 1. Summing the reset channels yields

||B_age (lambda-K)^(-1)|| <= C_N lambda^(-1/2),
C_N^2 = (N/2) sum_r M_r max_g J_{r,g}.

Thus B_age has relative bound zero with respect to K. The tensor core is preserved under the perturbation, and maximal dissipativity identifies D(L_N)=D(K) and L_N=K+B_age.

### 37.4 Joint no-switch generator and uniform perturbation estimate

For zero offset, use the spatial contraction semigroups on L2(nu_0). For finite offset, use the fixed-configuration Markov contraction semigroups on L2(nu_epsilon). Define T_g,sharp as the generator of the tensor-product semigroup S_g,sharp(t) tensor K_g(t), and T_sharp as the finite direct sum over gate configurations.

The algebraic tensor product of a spatial generator core and the age tensor core is a core for T_g,sharp. This uses the standard tensor-product semigroup core theorem cited in the manuscript (Nagel and Schlotterbeck, 1986, Section 3.7). The trace proof now uses the contraction semigroup of the spatial coordinate and the other N-1 killed ages. Its bound is unchanged by the spatial realization. Therefore

||B (lambda-T_sharp)^(-1)|| <= C_N lambda^(-1/2),

uniformly in the admissible offset. The reset gain is a zero-relative-bound perturbation of T_sharp.

### 37.5 Full domain and common core

For large lambda,

lambda - T_sharp - B
= [I - B(lambda-T_sharp)^(-1)] (lambda-T_sharp)

is onto by a Neumann series. Relative boundedness makes T_sharp+B closed on D(T_sharp) and preserves the tensor-product core. On that core, conditioning on zero or one gate transition identifies T_sharp+B with the pathwise generator. Dissipativity on the core extends by graph closure; Lumer-Phillips and maximality identify

D(G_sharp)=D(T_sharp), and G_sharp=T_sharp+B.

At zero offset, D(L_N)=D(K), and the spatial and no-switch age semigroups commute at each fixed gate configuration. Hence D(A_diff) intersect D(L_N) is contained in D(T_0), and the formal sum agrees with G_0 on this intersection. The tensor test core lies in the algebraic intersection and is a core for G_0. Therefore the closure of the algebraic spatial-age sum is exactly G_0.

The same construction gives the finite-offset algebraic core in the natural invariant Hilbert space L2(nu_epsilon tensor Pi_N).

### 37.6 Verification verdict and scope

| Obligation | Result |
|---|---|
| No-switch age semigroup | Constructed |
| One-gate age core | Proved for k >= 1 |
| Joint age tensor core | Proved |
| Age-zero trace for no-switch joint generator | Proved |
| Weibull risk-rate second moments | Finite, exact formula |
| Reset gain relative bound | O(lambda^(-1/2)), uniform in offset |
| Age generator domain | D(L_N)=D(K) |
| Full zero-offset generator domain | D(G_0)=D(T_0) |
| Zero-offset algebraic sum core | Proved |
| Finite-offset Markov algebraic core | Proved in H_epsilon |
| Unweighted finite-phase BVP core | Not identified by the weighted-space argument; Theorem 5.1 remains its separate realization |

The finite-offset result uses the natural invariant Hilbert space. It does not identify that generator domain with the edgewise-H2 domain of the unweighted L2(dx) boundary-value realization.

**Source commit:** 6efac6e8853620e658f6a968f836a96ced854b26.

**Input manuscript blob:** 41de7dac05e06b7d6e7cb913a33b4b24387d856c.

**Input audit blob:** 8bd47232eb01fe42185ec260cd3565ec946d7682.

**Updated manuscript blob:** 912a125999dd6c5daf44062c9bd12b20cb07c395.

This round is analytic. No new numerical input, executable source, hardware record, or runtime output was generated.


## 38. Research OS v1.4.0: finite-offset weighted/unweighted realization comparison

### 38.1 Acceptance criteria

The round was accepted against these checks:
1. Identify the exact relation between the unweighted finite-phase boundary-value resolvent and the invariant-space Markov resolvent.
2. Distinguish the identity embedding from the Radon--Nikodym unitary.
3. Compute the unitary-conjugate differential expression and transformed interface conditions.
4. Establish an independent graph core for the unweighted boundary-value operator.
5. State separately whether this proves C0-semigroup generation on unweighted L2(dx).

### 38.2 The two Hilbert spaces and the identity embedding

Set nu_0(dx)=dx/L_tot and r_epsilon=dnu_epsilon/dnu_0. For the finite-phase stationary distribution pi, define

H_u=L2(nu_0 tensor pi),
H_epsilon,inv=L2(nu_epsilon tensor pi).

The identity map I_epsilon f=f is bounded, with norm at most
sqrt(L_tot/(L_tot-N epsilon)). Its range is dense by truncation to {r_epsilon >= 1/n}. It is not onto: a function proportional to |x-a_r|^{-1/2} near an interface is locally square-integrable with respect to nu_epsilon, but not with respect to dx.

The weighted Markov generator G_epsilon,inv is maximal dissipative on H_epsilon,inv. Its C0 contraction semigroup is obtained by interlacing the frozen-configuration spatial semigroups along the finite-state phase path; boundedness of Q gives finitely many phase jumps on compact intervals, invariance of nu_epsilon and pi gives product invariance, and Jensen gives contraction. The unweighted boundary-value resolvent is R_epsilon,u(s), and the weighted Markov resolvent is R_epsilon,inv(s). On bounded data they agree as the same probabilistic resolvent by the Dynkin-formula identification in Theorem 5.1. Density, boundedness of I_epsilon and R_epsilon,u(s), and the contraction resolvent bound for R_epsilon,inv(s) give

I_epsilon R_epsilon,u(s)
= R_epsilon,inv(s) I_epsilon

for all Re(s)>0 and all data in H_u.

Consequently, the unweighted BVP operator is the restriction transported through I_epsilon of the weighted generator, on the set where both the state and its generator image lie in I_epsilon H_u. This is a dense-embedding intertwining, not a bounded similarity.

### 38.3 The distinct unitary conjugation

The Radon--Nikodym map J_epsilon F=sqrt(r_epsilon) F is unitary from H_epsilon,inv to H_u. Put m_epsilon=sqrt(r_epsilon), theta_epsilon=m_epsilon'/m_epsilon. On the image of the classical edgewise-H2 boundary-value domain, the conjugated spatial expression is

D_j [v'' - 2 theta_epsilon v'
      + (theta_epsilon^2-theta_epsilon')v],

while Q is unchanged because m_epsilon is phase-independent.

In the strips to the left and right of a_r, this becomes respectively

D_j [v'' + (a_r-x)^(-1)v' + 3/(4(a_r-x)^2)v],

D_j [v'' - (x-a_r)^(-1)v' + 3/(4(x-a_r)^2)v].

The ordinary interface traces of v vanish. The original finite-offset boundary rows become the weighted trace relations (5.61)--(5.63), with gamma_{r,±}v=lim v/m_epsilon. At each restart point b=a_r±epsilon, the derivative jump is

v'(b+) - v'(b-) = -v(b)/(2 epsilon).

These formulas show that the unitary-conjugate operator is distinct from the unweighted edgewise-H2 BVP operator. The boundary reset rows are atomic pure-jump Feller-Wentzell conditions; the one-interface pure-jump case and its Feller semigroup on a boundary-compatible bounded-continuous-function space are treated in Kopytko and Shevchuk (2017, Section 5). The full unitary-conjugate domain is J_epsilon D(G_epsilon,inv); the displayed trace formulas describe its image on the classical BVP subdomain.

### 38.4 Independent graph core in the unweighted realization

The unweighted BVP domain is the kernel of a finite-dimensional continuous trace map Gamma_epsilon on the direct sum of edgewise H2 spaces. Since Q is bounded and every D_j is positive, the BVP graph norm is equivalent to the direct-sum H2 norm. Smooth edgewise functions are dense in that H2 space. Correcting their finite trace residuals with smooth functions whose trace vectors span the range of Gamma_epsilon proves that the smooth boundary-compatible class is a graph core for the closed unweighted BVP operator.

This graph-core result is independent of the invariant-space core in Section 5.5. The two cores belong to different operator realizations.

### 38.5 Generator status and exact verdict

| Obligation | Result |
|---|---|
| Bounded dense identity embedding | Proved |
| Identity-embedding resolvent intertwining | Proved |
| Domain-part characterization | Proved |
| Radon--Nikodym unitary | Exact |
| Conjugated interior differential expression | Derived |
| Weighted interface traces and restart-point derivative jumps | Derived on the classical BVP image |
| Smooth graph core for unweighted BVP | Proved |
| Equality of unweighted BVP with unitary-conjugated weighted generator | False; their expressions and domains differ |
| C0-generation on unweighted L2(dx) | Not established by the compact-set first-resolvent bound alone; Hille--Yosida power-resolvent bounds or an equivalent generation theorem remain to be supplied |

The resolvent intertwining is sufficient for the finite-offset-to-zero-offset argument in Section 5.4: first use the unweighted BVP resolvent on data in the embedded space, then apply the Radon--Nikodym unitary and its separate boundary-layer estimate. It does not identify the unweighted BVP with the unitary conjugate.

**Source commit before this round:** d7eeab251d0577ba2683bdc44cbf0ae330735c52.

**Input manuscript blob:** 912a125999dd6c5daf44062c9bd12b20cb07c395.

**Updated manuscript blob:** edb70d336633a8971ba01bbda5971875912b8698.

This round is analytic. No numerical input, executable source, hardware record, or runtime output was generated.


## 39. Research OS v1.4.0: Hille--Yosida generation on unweighted finite-phase L2

### 39.1 Target and predeclared acceptance criteria

**Target.** For each fixed finite offset epsilon > 0, prove that the finite-phase finite-offset boundary-value operator generates a positive C0 semigroup on the unweighted space L2(dx tensor pi), and identify its generator domain with the stated edgewise-H2 boundary-value domain.

Acceptance checks:
1. Establish a forward L-infinity(dx) density bound for each frozen gate configuration.
2. Extend the density bound to the finite-state switching process.
3. Use Jensen's inequality to obtain local L2(dx tensor pi) boundedness.
4. Prove strong continuity on a dense class and extend it to the full Hilbert space.
5. Derive an explicit Hille--Yosida power-resolvent bound.
6. Identify the resulting generator with the Section 5.1 boundary-value operator by a common resolvent point.

### 39.2 Frozen-configuration forward density

For fixed g, regard the layers as a finite metric graph. Each internal boundary vertex b has a finite reset distribution alpha_{b,k}, z_{b,k}, with
\[
\alpha_{b,k}\ge0,\qquad \sum_k\alpha_{b,k}=1,\qquad
\operatorname{dist}(z_{b,k},\mathcal V_{\rm int})\ge\epsilon.
\]
The closed-state vertices are side-specific and have deterministic same-side resets. An open-state interface is one vertex whose reset distribution is the two-point law with weights p_{r,-}, p_{r,+}.

Let K_j(t,x,y) be the killed heat kernel on a layer, with Dirichlet conditions at internal endpoints and Neumann conditions at reflecting outer endpoints. The one-dimensional finite-interval heat-kernel estimates give, for 0<t<=T,
\[
\sup_{x,y}K_j(t,x,y)\le C_Tt^{-1/2},
\]
\[
\int_{I_j}D_j|\partial_{n_b}K_j(t,x,b)|\,dx
\le C_Tt^{-1/2},
\]
and, for every restart point z,
\[
D_j|\partial_{n_b}K_j(t,z,b)|
\le C_Tt^{-1}\exp[-|z-b|^2/(C_Dt)]
\le C_{\epsilon,T}.
\]
The last inequality uses the positive restart distance.

For a bounded initial density rho_0, let F_b^(0)(t) be the first-exit flux and F_b(t) the total flux including all previous resets. Then
\[
F_b^{(0)}(t)\le C_Tt^{-1/2}\|\rho_0\|_\infty,
\]
and conditioning on the last reset gives a finite Volterra system
\[
F_b(t)=F_b^{(0)}(t)+\sum_{b'}(R_{bb'}*F_{b'})(t),
\]
where every return kernel R_{bb'} is bounded on (0,T]. With F(t)=sum_b F_b(t), this implies
\[
F(t)\le at^{-1/2}+b\int_0^tF(s)\,ds.
\]
For G(t)=integral_0^t F(s) ds, the scalar inequality
G'(t)<=a t^(-1/2)+bG(t) gives G(t)<=2a sqrt(t) exp(bt), and hence
\[
F(t)\le C_{\epsilon,T}t^{-1/2}\|\rho_0\|_\infty.
\]

The forward density is the killed heat evolution plus the convolution of the reset flux with the heat kernel from each restart point. Since
\[
\int_0^t[s(t-s)]^{-1/2}\,ds=\pi,
\]
the frozen-configuration forward density satisfies
\[
\|S_{\mathbf g,\epsilon}^\dagger(t)\rho_0\|_\infty
\le M_{\epsilon,T}^{\rm sp}\|\rho_0\|_\infty,
\qquad 0<t\le T,
\]
with a constant uniform over the finite set of gate configurations.

### 39.3 Finite-state switching

Let S=|Sigma|, pi_min=min_sigma pi_sigma>0, pi_max=max_sigma pi_sigma, and q_*=max_sigma sum_{sigma' neq sigma}q_{sigma sigma'}. Conditional on a phase path with n jumps, the forward spatial density operator is a composition of n+1 frozen-configuration operators, hence its L-infinity norm is at most (M_{epsilon,T}^{sp})^(n+1). The phase jump count is dominated by Poisson(q_*t). Converting densities to the reference measure dx tensor pi gives
\[
\|\mathcal P_t^{\epsilon,\dagger}h\|_\infty
\le C_\pi M_{\epsilon,T}^{\rm sp}
e^{q_*t(M_{\epsilon,T}^{\rm sp}-1)}\|h\|_\infty,
\qquad
C_\pi=\frac{S\pi_{\max}}{\pi_{\min}}.
\]
In particular, the forward image of the unit density has an L-infinity bound C_{epsilon,T}^{ph}.

### 39.4 Unweighted L2 bound and strong continuity

For the backward Markov semigroup, Jensen's inequality gives
\[
|\mathcal P_t^\epsilon f|^2\le\mathcal P_t^\epsilon|f|^2.
\]
If rho_t^epsilon=P_t^{epsilon,dagger}1, then
\[
\|\mathcal P_t^\epsilon f\|_{L^2(dx\otimes\pi)}^2
\le\int|f|^2\rho_t^\epsilon\,dx\,d\pi
\le C_{\epsilon,T}^{\rm ph}\|f\|_{L^2(dx\otimes\pi)}^2.
\]
Thus the semigroup is locally uniformly bounded on the unweighted Hilbert space.

The direct sum of C_c^\infty(I_j) over all phase states is dense in L2(dx tensor pi). At each interior starting point, Brownian path continuity and the O(t) probability of a phase jump give pointwise convergence P_t^epsilon f(x,sigma) -> f(x,sigma). Boundedness of f and dominated convergence give strong continuity on this dense class. The local L2 bound extends strong continuity to the entire Hilbert space. Hence the Markov semigroup extends to a positive C0 semigroup.

### 39.5 Hille--Yosida estimate and operator identification

Set
\[
M_\epsilon=\max\{1,\sqrt{C_{\epsilon,1}^{\rm ph}}\},
\qquad \omega_\epsilon=\log M_\epsilon.
\]
The semigroup property gives
\[
\|\mathcal P_t^\epsilon\|\le M_\epsilon e^{\omega_\epsilon t}.
\]
For its generator B_epsilon^u, the Laplace representation of the resolvent powers yields
\[
\|(\lambda-B_\epsilon^{\rm u})^{-n}\|
\le\frac{M_\epsilon}{(\lambda-\omega_\epsilon)^n},
\qquad \lambda>\omega_\epsilon,\quad n\ge1.
\]
Choose lambda > max{omega_epsilon,0}. On bounded data, the resolvent of this semigroup is the probabilistic Laplace resolvent of the same process. The Dynkin-formula identification in Theorem 5.1 identifies it with the Section 5.1 boundary-value resolvent. Density and boundedness extend the equality to all of L2(dx tensor pi). Equality at one common resolvent point gives
\[
\mathcal B_\epsilon^{\rm u}=\mathcal A_\epsilon^{\rm u},
\qquad
D(\mathcal B_\epsilon^{\rm u})=D(\mathcal A_\epsilon^{\rm u}).
\]
Consequently, the smooth boundary-compatible graph core established in Section 5.6 is a generator core.

### 39.6 Verification verdict and scope

| Obligation | Result |
|---|---|
| Fixed-configuration forward L-infinity density bound | Proved by boundary-flux renewal |
| Bounded return kernel | Proved using restart distance >= epsilon |
| Finite-phase path amplification | Bounded by Poisson jump-count exponential moment |
| Unweighted L2 local boundedness | Proved by Jensen |
| Strong continuity | Proved on a dense interior smooth class and extended |
| Hille--Yosida power-resolvent estimate | Proved |
| Generator equals Section 5.1 BVP operator | Proved by resolvent identification |
| Smooth unweighted generator core | Proved, using Section 5.6 |
| Uniformity of these semigroup bounds as epsilon -> 0 | Not claimed; constants depend on the positive restart distance |

This closes the fixed-offset unweighted finite-phase L2 generation problem. The uniform finite-phase first-resolvent estimate and strong resolvent convergence as epsilon -> 0 remain the separate conclusions of Theorem 5.1. The current argument does not assert a uniform-in-epsilon semigroup bound.

The Feller--Wentzell process construction on metric graphs with restart/jump vertices is treated in Bonaccorsi, Colantoni, D'Ovidio, and Pagnini, arXiv:2209.14135v4 (2025). The specific additional estimate here is the finite boundary-flux renewal bound that yields unweighted Lebesgue L2 generation.

**Source commit before this round:** be7b42435d8c57b088d06d416432135171da690d.

**Input manuscript blob:** edb70d336633a8971ba01bbda5971875912b8698.

**Input audit blob:** d485d7335c0fb2f4dfabeb7b2545689abee0dd11.

**Updated manuscript blob:** 0e2f9c2ab9b9197b0a8a7c8e9b0d930a32d52b5b.

This round is analytic. No numerical input, executable source, hardware record, or runtime output was generated.


## 40. Research OS v1.4.0: uniform sectoriality and unweighted semigroup convergence

### 40.1 Target and acceptance criteria

**Target.** Prove a semigroup bound uniform in the finite restart offset on the original unweighted finite-phase Hilbert space, and use the existing strong-resolvent theorem to obtain compact-time strong semigroup convergence.

Acceptance checks:
1. Express the finite-offset resolvent as a finite-dimensional boundary correction of the zero-offset resolvent.
2. Derive the exact boundary matrix from edge transfer formulas.
3. Prove the low-frequency inverse estimate using the graph-Laplacian kernel and the positive capacity compression.
4. Prove compact-frequency invertibility and high-frequency diagonal dominance.
5. Bound the resolvent correction uniformly by C/|s| in a sector.
6. Deduce uniform sectoriality, add Q as a bounded perturbation, and apply Trotter--Kato.

### 40.2 Exact boundary matrix

For a fixed physical configuration g, the boundary vertices are the two side-specific endpoints of each closed interface and one glued vertex for each open interface. The layers are edges of a forest. A closed-side vertex has incidence weight 1; an open vertex has incidence weights p_{r,-}, p_{r,+} on its two incident layers. These weights are positive and sum to one at each vertex.

For an edge e=(v,w) of length ell_e with two boundary vertices, the homogeneous solution with endpoint values c_v,c_w gives the exact matrix contributions
\[
\omega_{v,e}(d_ec_v-q_ec_w),\qquad
\omega_{w,e}(d_ec_w-q_ec_v),
\]
where
\[
d_e=1-\frac{\sinh(k_e(\ell_e-\epsilon))}{\sinh(k_e\ell_e)},
\qquad
q_e=\frac{\sinh(k_e\epsilon)}{\sinh(k_e\ell_e)},
\qquad k_e=\sqrt{s/D_e}.
\]
For an edge ending at a reflecting outer boundary, the diagonal contribution is
\[
\omega_{v,e}d_e^Nc_v,\qquad
d_e^N=1-\frac{\cosh(k_e(\ell_e-\epsilon))}{\cosh(k_e\ell_e)}.
\]
At s=0, d_e=q_e=epsilon/ell_e and d_e^N=0. Thus
\[
M_{g,\epsilon}(0)=\epsilon L_g,\qquad
(L_gc)_v=\sum_{e=(v,w)}\frac{\omega_{v,e}}{\ell_e}(c_v-c_w).
\]
Because the boundary graph is a forest, there are positive symmetrizing weights mu_v satisfying mu_v omega_{v,e}=mu_w omega_{w,e} on every internal edge. Hence L_g is self-adjoint and nonnegative in the mu-weighted inner product, with kernel the vectors constant on each connected component.

For one closed side with reflecting outer endpoint, the exact scalar entry is
\[
M_C(s,\epsilon)
=1-\frac{\cosh(k(L-\epsilon))}{\cosh(kL)}
=\frac{2\sinh(k(L-\epsilon/2))\sinh(k\epsilon/2)}{\cosh(kL)}.
\]
For one open interface with reflecting outer endpoints at distances L_-,L_+, the exact entry is the positive weighted sum of the two one-sided factors:
\[
M_O(s,\epsilon)=
p_-\left[1-\frac{\cosh(k_-(L_--\epsilon))}{\cosh(k_-L_-)}\right]
+p_+\left[1-\frac{\cosh(k_+(L_+-\epsilon))}{\cosh(k_+L_+)}\right].
\]

### 40.3 Low-frequency estimate

The edge formulas yield the uniform expansion
\[
\epsilon^{-1}M_{g,\epsilon}(s)
=L_g+sC_g+O(\epsilon|s|+|s|^2).
\]
For a componentwise constant vector, the row sum of C_g at vertex v is
\[
(C_g\mathbf1)_v
=\sum_{\substack{e\sim v\\e\text{ joins two vertices}}}
\omega_{v,e}\frac{\ell_e}{2D_e}
+\sum_{\substack{e\sim v\\e\text{ ends at an outer Neumann point}}}
\omega_{v,e}\frac{\ell_e}{D_e}>0.
\]
Thus the compression of C_g to ker L_g is positive definite in the symmetrized inner product. Decomposing into ker L_g and its orthogonal complement, the complementary block has a positive spectral gap, while the Schur complement on the kernel is
\[
s\,PC_gP+O(\epsilon|s|+|s|^2).
\]
For a sufficiently small fixed s_0 and epsilon_0, this gives
\[
\|M_{g,\epsilon}(s)^{-1}\|
\le C_\theta(\epsilon|s|)^{-1},
\qquad 0<|s|\le s_0,\quad s\in\Sigma_{\pi-\theta}.
\]

### 40.4 Compact and high-frequency estimates

On a compact annulus s_0<=|s|<=s_*, epsilon^{-1}M_{g,epsilon}(s) converges uniformly to the zero-offset boundary derivative matrix N_g(s). If N_g(s)c=0, the corresponding homogeneous solution satisfies the zero-offset closed Neumann and open flux-matching conditions, hence is an eigenfunction of the self-adjoint nonpositive A_g,0 with eigenvalue s. This is impossible in the sector away from the negative real axis. Therefore
\[
\|M_{g,\epsilon}(s)^{-1}\|\le C_\theta\epsilon^{-1}
\]
on the compact annulus.

For |k_e|ell_e sufficiently large and epsilon<=ell_min/2,
\[
d_e=1-e^{-k_e\epsilon}+O(e^{-c_\theta|k_e|\ell_e}),
\quad
d_e^N=1-e^{-k_e\epsilon}+O(e^{-c_\theta|k_e|\ell_e}),
\]
and
\[
|q_e|\le C_\theta e^{-c_\theta|k_e|(\ell_e-\epsilon)}
\min\{|k_e|\epsilon,1\}.
\]
The diagonal entries are sums of positive-weight terms \(1-e^{-k_e\epsilon}\), whose real parts are bounded below by a constant times \(\min\{\epsilon\sqrt{|s|},1\}\). Off-diagonal entries are exponentially smaller. Diagonal dominance gives
\[
\|M_{g,\epsilon}(s)^{-1}\|
\le C_\theta\bigl(\min\{\epsilon\sqrt{|s|},1\}\bigr)^{-1}.
\]
Splitting at |s|=D_max epsilon^-2 yields the intermediate and high-frequency lines of (5.77).

### 40.5 Uniform resolvent correction

The zero-offset boundary residual satisfies
\[
\|B_{g,\epsilon}(s-A_{g,0})^{-1}\|
\le C\epsilon^{3/2}
\]
throughout the sector. The componentwise constant modes are annihilated by B; on their orthogonal complement the zero-offset operator has a positive spectral gap. The identity \(u''=D^{-1}(su-f)\) and the sectorial bound for \(s(s-A_{g,0})^{-1}\) give the uniform Taylor remainder estimate. At high frequency, the one-dimensional Green-kernel estimate gives
\[
\sup_x\|\delta_x(s-A_{g,0})^{-1}\|_{L^2\to\mathbb C}
\le C|s|^{-3/4},
\]
hence the combined minimum bound in (5.75). The homogeneous boundary Poisson operator has norm O(1) at bounded frequencies and O(|s|^-1/4) at high frequencies.

The exact correction formula is
\[
(s-A_{g,\epsilon})^{-1}
=(s-A_{g,0})^{-1}
-\Phi_g(s)M_{g,\epsilon}(s)^{-1}B_{g,\epsilon}(s-A_{g,0})^{-1}.
\]
In the four frequency ranges, the correction is respectively bounded by
\[
C\sqrt{\epsilon}|s|^{-1},\quad
C\sqrt{\epsilon},\quad
C\sqrt{\epsilon}|s|^{-3/4},\quad
C|s|^{-1}.
\]
The second and third expressions are also O(|s|^-1), using the fixed compact upper endpoint and \(|s|\le D_{\max}\epsilon^{-2}\). Therefore
\[
\sup_{0<\epsilon\le\epsilon_0}
\sup_{s\in\Sigma_{\pi-\theta}}
|s|\|(s-A_{g,\epsilon})^{-1}\|
\le C_\theta.
\]

### 40.6 Uniform semigroup bound and strong convergence

The frozen-configuration family is uniformly sectorial, hence its analytic semigroups are uniformly bounded. The finite-phase operator is
\[
\mathcal A_\epsilon=\bigoplus_{\sigma\in\Sigma}A_{\gamma(\sigma),\epsilon}+Q,
\]
where Q is bounded and independent of epsilon. The bounded perturbation theorem gives a uniform exponential bound on every compact time interval. Theorem 5.1 already supplies strong-resolvent convergence on the same unweighted Hilbert space. Trotter--Kato then gives
\[
\sup_{0\le t\le T}
\|e^{t\mathcal A_\epsilon}f-e^{t\mathcal A_0}f\|
\longrightarrow0
\]
for every f in H_ph.

### 40.7 Verification verdict and scope

| Obligation | Result |
|---|---|
| Exact finite-dimensional boundary matrix | Derived from edge transfer solutions |
| One-closed-side scalar matrix | Exact |
| One-open-interface scalar matrix | Exact |
| Low-frequency graph-Laplacian structure | Derived |
| Positive capacity compression on the kernel | Derived |
| Compact-annulus invertibility | Proved by zero-offset spectral exclusion |
| High-frequency diagonal dominance | Proved |
| Uniform sectorial resolvent | Proved |
| Uniform finite-phase semigroup bound | Proved |
| Compact-time strong semigroup convergence | Proved by Trotter--Kato |
| Uniformity for continuous-age Weibull gates | Not part of this theorem |

The fixed-offset forward-flux estimate in Section 5.7 remains the generation proof for each epsilon. Its constants are not used for the uniform limit. The uniform result uses the exact edge transfer matrix and the cancellation between its inverse and the vanishing zero-offset boundary residual.

The sectorial-form approach to non-local Wentzell boundary operators on L2-spaces is developed by Kunze, Mui, and Ploss (2025, arXiv:2502.03216). The present finite atomic restart evaluations are handled by the explicit finite-dimensional boundary matrix.

**Input manuscript blob:** ee623da8bcadfcc4ca49a4427ae167a19c49d34d.

**Intermediate manuscript blob after exact edge matrix and low-frequency proof:** 2c72baca27da88dbdabbb311f697a12bb51e182e.

**Intermediate manuscript blob after resolvent product estimates:** 30e70701fe1c7f78de07095bdaa567cbaf7664a7.

**Final manuscript blob after discussion integration:** a5c9228445c50568df65afc1dd82d9b89f9e876d.

**Input audit blob:** d10337be2a32b0611712954782c8a5d1eade05bd.

**Updated manuscript blob:** a5c9228445c50568df65afc1dd82d9b89f9e876d.

This round is analytic. No numerical input, executable source, hardware record, or runtime output was generated.


## 41. Research OS v1.4.0: N=2 configuration audit and manuscript-readiness review

### 41.1 N=2 explicit configuration audit

The four explicit matrices have been added to manuscript Section 5.9:
- CC: a 4 by 4 matrix, with one internal edge coupling the two middle closed-side vertices;
- CO: a 3 by 3 matrix, with the right open vertex weighted by \(p_{2,-},p_{2,+}\);
- OC: a 3 by 3 matrix, with the left open vertex weighted by \(p_{1,-},p_{1,+}\);
- OO: a 2 by 2 matrix, with both endpoints of the middle edge weighted.

The dimensions are \(4,3,3,2\), matching \(2n_C+n_O\). The positive symmetrizers are respectively
\[
(1,1,1,1),\quad (1,p_{2,-},1),\quad
(1,p_{1,+},1),\quad (p_{2,-},p_{1,+}).
\]
The zero-frequency graph Laplacian has kernel dimensions \(3,2,2,1\). The capacity row sums on these componentwise constant modes are strictly positive and are displayed in (5.88).

The repository already contained an independent verification package at
manuscript/verification/n2_boundary_matrix/; no duplicate calculation was run. Its provenance records:
- exact agreement of the generic edge assembly with all four explicit matrices at seven sampled complex frequencies;
- weighted symmetry errors below \(2.3\times10^{-16}\);
- smallest limiting capacity eigenvalue \(0.1123456790\);
- 700 sampled sector matrices nonsingular, with minimum sampled singular value \(3.0345841711\times10^{-11}\);
- 1680 high-frequency row tests passing, with minimum diagonal-dominance margin \(0.0058650858\);
- Python 3.13.5, NumPy 2.3.5, SymPy 1.14.0, Linux x86_64.

The archive identifies the source SHA-256 as
876e1b5974803b9dbf97ddfe9847051519da2d4fc407e5fd1d6775dd97bb228e,
the input SHA-256 as
1429a43d4e043b0fb63da7f55f0b4fcd43a85ba5ed14de590dba735bf3d77441,
and the native result SHA-256 as
541ffcbf42e3581f19eac3bc6b39dcb7f8253710a2e3aaf518dd54c2149e96ee.

These results verify the explicit N=2 matrix assembly, weighted symmetry, sampled sector invertibility, and sampled high-frequency diagonal dominance. They are finite-dimensional validation evidence; the general-\(N\) analytic estimates remain the proof of Theorem 5.13.

### 41.2 Manuscript-wide audit

The manuscript currently has eight main sections, eleven numerical/physical subsections in Section 6, nine references, and a separate reproducibility record. The scientific narrative is coherent: the problem is the coupling of multilayer first-passage motion to the common-time evolution of all gates; the method is the first-exit interface Renewal reduction; the mathematical result is the finite-\(N\) source system and its operator realizations; the physical application is layer-resolved transient occupation under non-exponential gate memory.

| Area | Current status | Remaining action |
|---|---|---|
| Central scientific question and novelty | Present | Final closest-prior-work comparison and citation check |
| General-\(N\) Renewal derivation | Present | Final sign, normalization, and units audit |
| Fixed-offset well-posedness | Present | Check theorem hypotheses against every kernel assumption |
| Finite-phase resolvent convergence | Present | Final proof dependency audit |
| Continuous-age Weibull invariant measure and zero-offset semigroup | Present | Keep its \(k_{r,g}\ge1\) hypothesis explicit wherever invoked |
| Continuous-age finite-offset/zero-offset convergence | Present | Verify the common-measure unitary identification and all strong-convergence topologies |
| Full zero-offset generator domain and core | Present | Final audit of reset-gain trace bounds and tensor-product core citation |
| Weighted/unweighted finite-phase realizations | Present | Check the identity-embedding resolvent identity and the stated classical-domain inclusion |
| Fixed-offset unweighted \(L^2\) generation | Present | No new work required after Theorem 5.11 |
| Uniform sectoriality and strong semigroup convergence | Present | Final line-by-line proof audit of Lemma 5.12 and Theorem 5.13 |
| N=2 four-configuration matrix validation | Present and archived | No duplicate calculation required |
| N=2/N=3 Renewal--FV numerical comparisons | Present and archived | Preserve distinct error metrics and timing protocols |
| Time-domain occupation and matched-mean control | Present and archived | Preserve age-grid and spatial-grid error statements |
| Figure source data and plotting provenance | Present | Regenerate final vector figures from pinned plotting sources |
| Final manuscript figure assets | Not present in the inspected branch path manuscript/figures/ | Add the generated PDF/SVG assets and verify figure numbering/captions |
| Reproducibility and source fingerprints | Substantial records present | Add one consolidated reproduction entry point and ensure all main numerical source/input/result hashes are indexed |
| Submission package | Not yet closed | Produce the final typeset manuscript, supplement, and clean source package |

### 41.3 Mathematical issues that still deserve a targeted proof audit

The next mathematical review should be limited to the following dependencies, rather than reopening completed derivations:
1. **Section 3 kernel conventions:** verify that every first-hit density, survival kernel, and restart kernel has the stated units and that the two directional source labels are counted exactly once.
2. **Section 5.1 finite-phase boundary operator:** check the finite-offset boundary rows, the uniform first-resolvent estimate, and the passage from bounded data to the full Hilbert space.
3. **Sections 5.2--5.5 continuous-age model:** check the stationary-age density, age-zero trace, common physical-time advancement, reset of only the renewed gate age, and the exact domain of the reset-gain operator.
4. **Section 5.6 weighted/unweighted transfer:** check that the classical edgewise-\(H^2\) BVP domain is contained in the invariant-space generator domain as used in the resolvent identification, and that the transformed trace formulas are stated on the correct classical image.
5. **Sections 5.8--5.9 sectoriality:** check the general-\(N\) edge assembly and the low-frequency Schur complement, compact-annulus spectral exclusion, high-frequency diagonal dominance, and the uniformity of constants over the finite configuration set. The N=2 script supplies an independent finite-dimensional check, not a substitute for this analytic audit.

### 41.4 Numerical and presentation issues

The numerical section already distinguishes:
- full-probe resolvent discrepancy from gate-age-marginal discrepancy;
- Renewal unknown-count reduction from wall-clock speed;
- the corrected N=3 timing from the separate Block Thomas timing;
- age-grid error from spatial-grid error;
- finite-offset values from Richardson-extrapolated zero-offset estimates.

Keep these distinctions in the final presentation. The N=2 benchmark does not show a runtime speedup; the N=3 timing advantage depends on age resolution and solver implementation. The structural unknown-count reduction is the stable formulation-level comparison.

The plotting source files, source-data JSON/CSV, and vector-PDF SHA-256 fingerprints are recorded in manuscript/provenance/final-figure-provenance.md. The inspected branch does not contain the output directory manuscript/figures/; therefore the final vector files must be generated or restored into the repository before submission. Figure 11 has its own source and PDF/PNG fingerprints in the provenance record.

### 41.5 Pre-submission acceptance criteria

The paper is ready for submission when the following fixed checks pass:
1. All five mathematical dependencies in Section 41.3 have a recorded proof-audit verdict, with any actual defect corrected in the manuscript.
2. All eleven figures are present, open correctly, have readable labels, and match the archived source data and numbering.
3. The numerical source, input, native output, environment, and parameter fingerprints are indexed in one reproduction entry point.
4. Every in-text citation resolves to the intended reference, and every reference is used appropriately.
5. The abstract, discussion, conclusion, and theorem statements agree on the exact scope of finite-phase versus continuous-age results.
6. The PR diff is reviewed as one coherent manuscript update and merge conflicts are resolved before merge.

**Current manuscript blob after Section 5.9:** b5851a07ac066d916b42badbfd1671cec66e4d34.

**N=2 verification source blob:** ae2701fa88bb5e65acfcc9c7c8f3a8327a59076b.

**N=2 verification input blob:** fdf216fcbd60ff6047c31455714c74eede05837d.

**N=2 verification result blob:** b49f10df38921cdefd68e611a85a5e7b992c8abf.

This round reuses the archived N=2 verification output and performs no new transport scan.


## 42. Research OS v1.4.0: line-by-line audit of Section 5.8

### 42.1 Acceptance criteria and verdict

The Section 5.8 proof was checked against the following fixed obligations:
1. The homogeneous correction space has dimension \(2n_C+n_O\) and is parametrized by the interface traces.
2. The exact edge transfer formulas produce the stated finite-dimensional boundary matrix.
3. The zero-frequency matrix is \(\epsilon L_{\mathbf g}\), with a positive symmetrizer on the boundary-vertex forest.
4. The finite-\(\epsilon\) first-frequency coefficient is positive definite in the same weighted inner product.
5. The compact-frequency limit matrix is invertible by exclusion of the nonpositive self-adjoint spectrum.
6. The high-frequency diagonal dominance estimate is uniform as \(\epsilon\downarrow0\).
7. The resolvent correction is \(O(|s|^{-1})\) uniformly in the offset.
8. The frozen-configuration semigroups have a uniform bound, and the finite-phase perturbation satisfies the Trotter--Kato hypotheses.

**Verdict:** the low-frequency, compact-frequency, resolvent-product, and semigroup-convergence arguments are consistent with the stated finite layered geometry. One high-frequency remainder estimate required a uniform-in-\(\epsilon\) refinement; the exact transfer identities have now been inserted in Section 5.8.

### 42.2 High-frequency correction

The previous asymptotic notation
\[
d_e=1-e^{-k_e\epsilon}+O(e^{-c|k_e|\ell_e}),
\qquad
d_e^N=1-e^{-k_e\epsilon}+O(e^{-c|k_e|\ell_e})
\]
did not display the small-offset factor in the remainders. That factor is needed when comparing the error with a leading diagonal entry of size \(O(\epsilon\sqrt{|s|})\).

The exact identities now recorded in the manuscript are
\[
d_e-(1-e^{-k_e\epsilon})
=\frac{e^{-k_e\epsilon}e^{-2k_e(\ell_e-\epsilon)}
(1-e^{-2k_e\epsilon})}{1-e^{-2k_e\ell_e}},
\]
\[
d_e^N-(1-e^{-k_e\epsilon})
=-\frac{e^{-k_e\epsilon}e^{-2k_e(\ell_e-\epsilon)}
(1-e^{-2k_e\epsilon})}{1+e^{-2k_e\ell_e}},
\]
\[
q_e=\frac{e^{-k_e(\ell_e-\epsilon)}
(1-e^{-2k_e\epsilon})}{1-e^{-2k_e\ell_e}}.
\]
For \(\epsilon\le\ell_e/2\) and \(\operatorname{Re}k_e\ge c_\theta|k_e|\), these yield
\[
|d_e-(1-e^{-k_e\epsilon})|
+|d_e^N-(1-e^{-k_e\epsilon})|
+|q_e|
\le C_\theta e^{-c_\theta|k_e|\ell_e}
\min\{|k_e|\epsilon,1\}.
\]
Thus the diagonal approximation error and off-diagonal entries have the same small-offset factor as the leading diagonal. Taking \(s_*\) large makes their relative row contribution uniformly small for every \(0<\epsilon\le\epsilon_0\). This closes the uniform diagonal-dominance step.

### 42.3 Other proof obligations

- **Correction-space dimension:** \(2(N+1)\) edgewise ODE constants minus two outer Neumann conditions and one continuity condition per open interface gives \(2N-n_O=2n_C+n_O\).
- **Zero-frequency graph:** open interfaces glue adjacent boundary vertices; closed interfaces split them. The resulting graph is a finite forest. The incidence balance relation \(\mu_v\omega_{v,e}=\mu_w\omega_{w,e}\) symmetrizes the graph Laplacian.
- **Capacity positivity:** the internal-edge coefficient block is self-adjoint in the weighted inner product and is congruent to the \(2\times2\) matrix with diagonal \(A_e\) and off-diagonal \(B_e\). Its eigenvalues are \((\ell_e-\epsilon)(\ell_e-2\epsilon)/(6D_e\ell_e)\) and \((\ell_e-\epsilon)/(2D_e)\), both positive for \(\epsilon<\ell_e/2\). Outer-edge contributions are positive diagonal terms. The manuscript now spells out the similarity and congruence steps.
- **Compact annulus:** a null vector of the limiting boundary derivative matrix would generate an eigenfunction of \(A_{\mathbf g,0}\) with eigenvalue \(s\). Self-adjoint nonpositivity excludes such an eigenvalue in the chosen sector.
- **Boundary residual:** the zero-offset closed Neumann traces and open flux matching cancel the first Taylor terms. The integral remainder gives \(C\epsilon^{3/2}\); the high-frequency point-evaluation estimate gives \(C|s|^{-3/4}\).
- **Resolvent product:** the four frequency ranges give bounds \(C\sqrt\epsilon/|s|\), \(C\sqrt\epsilon\), \(C\sqrt\epsilon|s|^{-3/4}\), and \(C/|s|\). The compact and intermediate ranges convert to \(C/|s|\) using their respective frequency endpoints.
- **Trotter--Kato:** the frozen-configuration family is uniformly sectorial. The finite phase generator \(Q\) is bounded on the finite phase space and independent of \(\epsilon\). Theorem 5.1 supplies strong resolvent convergence on the same Hilbert space, and the uniform semigroup bound supplies the compact-time hypothesis.

### 42.4 Scope and completion

The analytic proof of Theorem 5.13 is accepted after the high-frequency refinement. The archived N=2 source/input/native-result package remains an independent finite-dimensional consistency check; it was not rerun. No N=2/N=3 transport scan was repeated.

The continuous-age Weibull theory remains a separate result on its invariant Hilbert space. Theorem 5.13 concerns finite-phase gates on the unweighted \(L^2(dx\otimes\pi)\) space.

**Manuscript blob after the Section 5.8 high-frequency refinement and capacity-congruence clarification:** 1a568bc6f495e2139834d6e16f1eb2b1c6e4bbfd.

This audit closes the Section 5.8 proof-review item. The remaining mathematical review targets are Sections 3, 5.1, 5.2--5.6, as listed in Section 41.3.


## 43. Research OS v1.4.0: Section 3 Renewal-kernel and matrix-convention audit

### 43.1 First-exit and gate-evolution convention

The first-hit construction is consistent with the stochastic model: Brownian first-exit time is independent of the autonomous gate evolution, and the complete gate process is propagated to that same random time. For semi-Markov gates, the tensor-product transition acts on bounded observables in the backward convention. For finite-state gates, the source matrices use rows for final states and columns for initial states.

To make the finite-state convention explicit, Sections 3--4 now state that \(Q_N\) is the forward column generator, the transpose of the joint backward row generator \(Q\) used in Section 5.1. Thus
\[
(e^{Q_Nt})_{\sigma',\sigma}
=\mathbb P(\mathbf G_t=\sigma'\mid\mathbf G_0=\sigma),
\]
which matches the matrix product order \(B_{r,\pm}F_{j,r}\) in the source equations. The backward age-function convention remains \(\mathcal K\mathcal B U\), with the same chronological order.

### 43.2 Source equations and contraction

The two source equations in (3.6) follow the layer adjacency:
- a restart on the left side of interface \(r\) lies in layer \(I_r\) and can exit only at \(a_{r-1}\) or \(a_r\);
- a restart on the right side lies in layer \(I_{r+1}\) and can exit only at \(a_r\) or \(a_{r+1}\).

The restart projection is applied at the arrival state, before the post-restart resolvent. In the forward matrix convention this gives \(B=UP\) and then \(BF\); in the backward age-function convention it gives \(\mathcal K(\mathcal B U)\). The block-tridiagonal coupling and the \(2N\)-source count follow.

The fixed-offset contraction estimate is valid in the backward supremum norm because the gate transition and restart operators are Markov contractions and the first-exit time is strictly positive:
\[
\sum_{r\in\partial I_j}\|\mathcal K_{j,r}^{(N)}(y,s)\|
\le \mathbb E_y[e^{-\operatorname{Re}(s)T_j}]<1.
\]
For the forward matrix representation, the equivalent contraction acts on row vectors by right multiplication with the column-stochastic transition matrices. The maximum column sum is one, which is the corresponding induced row-vector supremum-norm bound.

### 43.3 Non-explosion of the finite-offset spatial restart process

Theorem 3.1 now records the spatial non-explosion argument. Every restart point is at least \(\epsilon\) from both ends of its current layer because \(\epsilon<\frac12\min_j|I_j|\). There are finitely many restart points and layer diffusivities. Therefore there are \(\delta,p>0\) such that, conditionally on the history at any restart, the next Brownian first-exit time exceeds \(\delta\) with probability at least \(p\). Conditional Borel--Cantelli implies that infinitely many excursions contain infinitely many intervals of length at least \(\delta\); their total duration diverges. Thus the spatial restart process is non-explosive. Together with the assumed non-explosion of the gates, the joint process is defined for all physical times.

### 43.4 Layer-integrated observables

The integration in (3.10)--(3.14) commutes with the source equations because the first-hit and restart operators are independent of the observation coordinate. Contracting the final-state index with the constant observable produces one row-source right-hand side per target layer. The same coefficient factorization is reused for all \(N+1\) layer-occupation transforms. The full final-state kernel would require the uncontracted row solves; this distinction is stated in the manuscript.

### 43.5 Bibliographic correction

The Talbot inversion paragraph previously cited [24--26], while the reference list contained only [1]--[9]. This unresolved citation range has been replaced by [10--12], and the following primary sources have been added:
- A. Talbot (1979), original contour method;
- J. Abate and P. P. Valkó (2004), fixed Talbot inversion and multiprecision implementation;
- J. A. C. Weideman (2006), optimized Talbot contours for parabolic PDEs.

A parser check of the current manuscript confirms that every numeric in-text citation is now represented in the reference list.

### 43.6 Section 3 verdict and remaining scope

The Section 3 stopping-time decomposition, chronological source composition, contraction, block-tridiagonal structure, and layer-integrated occupation solve are consistent after the explicit generator-orientation convention and non-explosion argument were added.

The remaining operator audit is Sections 5.2--5.6, especially the continuous-age trace estimates, the full zero-offset generator domain, and the weighted/unweighted resolvent intertwining.

**Manuscript blob after Section 3 convention, non-explosion, and citation updates:** 24fb062f3280c5b7793236a5ba779251950436c7.

This round reused the existing Renewal and N=2 verification archives. No transport simulation or numerical benchmark was rerun.


## 44. Research OS v1.4.0: continuous-age operator audit and citation closure

### 44.1 Continuous-age invariant measure and traces

The stationary Weibull state-age density
\[
\pi_{r,g}(a)=\frac{\Psi_{r,g}(a)}{\mu_{r,C}+\mu_{r,O}}
\]
is normalized jointly over the two gate states and age, and the product measure is invariant for the independent gate-age process. The hazard-moment formula in (5.24) is correct:
\[
\int_0^\infty h_{r,g}(a)^p\Psi_{r,g}(a)\,da
=k_{r,g}^{p-1}\tau_{r,g}^{1-p}
\Gamma\!\left(p-\frac{p-1}{k_{r,g}}\right).
\]
For \(k_{r,g}\ge1\), all positive finite moments used in the trace and reset-gain estimates are finite.

The Hilbert-valued age trace (5.30), mixed spatial-age trace (5.31), partial-generator commutator estimate (5.32), and joint-generator trace (5.34) have consistent domains and use. The interface-defect identities in Corollary 5.3 follow by differentiating the gate-projected interface conditions and using the closed-state Neumann and open-state continuity/flux conditions.

### 44.2 Maximal-accretive operator correction

The joint-generator age trace proof introduced
\[
\mathsf B_{r,\lambda}=\lambda I-\mathcal L_{\widehat r}.
\]
The manuscript called this operator bounded. Since \(\mathcal L_{\widehat r}\) is an unbounded Markov generator, that adjective was incorrect. The text now calls \(\mathsf B_{r,\lambda}\) maximal accretive (generally unbounded), which is the property needed for the semigroup
\[
e^{-a\mathsf B_{r,\lambda}}
=e^{-\lambda a}\mathcal S_{\widehat r}(a)
\]
and the Bochner integral defining \(\mathsf C_{r,g}(\mathsf B_{r,\lambda})\). The norm estimate \(\|e^{-a\mathsf B_{r,\lambda}}\|\le e^{-\lambda a}\) remains valid.

### 44.3 Finite-offset invariant measure and pathwise limit

The triangular density \(w_\epsilon\) has total mass \(L_{\rm tot}-N\epsilon\). Integration by parts gives the boundary contribution in Lemma 5.5; closed-state restart rows cancel side by side, and the diffusion-weighted open restart probabilities cancel the two open-state terms. Thus \(\nu_\epsilon\) is a common invariant spatial measure for every frozen configuration.

The unitary identification \(\mathscr J_\epsilon\) is the square root of the Radon--Nikodym derivative. The fixed-configuration conjugated semigroups are contractions on the common \(L^2(\nu_0)\) space. The uniform energy estimate controls their resolvent outputs on the shrinking interface strips, giving strong resolvent convergence after conjugation. Trotter--Kato then gives strong semigroup convergence for each fixed configuration. Coupling the offsets to the same gate-age path, which has finitely many switches on compact intervals almost surely, gives the joint strong limit by finite-product convergence and dominated convergence.

### 44.4 Full generator domain and common core

The no-switch age semigroup is the product of the age shifts weighted by survival ratios. Its generator is \(K=\bigoplus_{\mathbf g}K_{\mathbf g}\). The age-zero trace estimate gives the reset-gain bound
\[
\|B_{\rm age}(\lambda-K)^{-1}\|\le C_N\lambda^{-1/2}.
\]
The same trace argument with the spatial contraction semigroup included gives the offset-independent bound for \(B(\lambda-T_\sharp)^{-1}\). For sufficiently large \(\lambda\), the relative bound is below one; the Neumann range argument and Lumer--Phillips identify the full interlaced generator domain with \(D(T_\sharp)\) and establish the common core.

The finite-offset common core is in the invariant space \(\mathcal H_\epsilon\). The unweighted finite-phase boundary-value operator is a separate realization, linked to the invariant-space generator by the identity-embedding resolvent relation in Proposition 5.9. The manuscript preserves this distinction.

### 44.5 Citation and notation audit

The finite-state matrix convention in Sections 3--4 is now explicitly identified as the forward column generator \(Q_N=Q^{\mathsf T}\), while Section 5.1 uses the backward row generator \(Q\). This matches the row-final/column-initial transition matrices and the source product order \(BF\).

The Talbot contour citation [24--26] has been replaced by [10--12], with the original Talbot paper, the fixed Talbot multiprecision algorithm, and the optimized Talbot contour paper added to the reference list. A complete numeric citation scan now finds no unresolved in-text citation numbers.

### 44.6 Review verdict and remaining work

The reviewed parts of Sections 3 and 5.1--5.9 now have explicit stochastic conventions, the finite-offset non-explosion argument, the corrected maximal-accretive statement, and the uniform high-frequency matrix remainder. The continuous-age pathwise generator and its common-core argument are structurally consistent with the stated \(k_{r,g}\ge1\) hypothesis.

The remaining paper-level tasks are:
1. regenerate or restore the eleven vector figures in manuscript/figures/ from the archived plotting sources and data;
2. perform one final citation-to-claim check, including the mathematical background references [6]--[9];
3. inspect the complete PR diff and resolve the current non-mergeable PR state before merging;
4. produce the final typeset manuscript, supplement, and consolidated reproduction entry point.

**Manuscript blob after the continuous-age maximal-accretive correction:** 136867bc04bc1bba266a33734e1b5469ddc92f7d.

**Input audit blob:** 4366f9f0b08199fa1f957f8fca69b90130c613a3.

This review reused all existing numerical archives. No transport calculation was repeated.


## 45. Research OS v1.4.0: reproduction entry point and final submission-state audit

### 45.1 Consolidated reproduction entry point

Added manuscript/REPRODUCE.md and manuscript/plotting/generate_all_figures.sh. The shell script runs the four archived plotting sources, then runs the Figure 11 plotter against the existing native matched-mean arrays and copies its vector output into manuscript/figures/. It checks that all eleven numbered PDF files are present and nonempty.

The reproduction entry point separates:
- plotting-only reproduction from physical transport simulations;
- the independent N=2 operator-matrix check from the N=2 Weibull transport benchmark;
- the optional regeneration of matched-mean native FV arrays from the default use of archived native arrays.

The source files were committed, but the plotting script was not executed in this chat environment: the repository was not mounted locally and the container could not clone the GitHub repository. No figure output is claimed as generated in this round.

### 45.2 Figure-output audit

The branch still has no manuscript/figures/ directory. The GitHub Actions artifact endpoint reports zero artifacts, and the repository has no release assets. The plotting scripts, numerical source data, native arrays, and PDF fingerprints are present in the repository; the actual vector PDF/PNG outputs are not present in the inspected branch.

Therefore the figure build remains a concrete pre-submission task. The exact command is now:
\[
\texttt{bash manuscript/plotting/generate\_all\_figures.sh}
\]
from the repository root, after installing manuscript/reproducibility_minimal/requirements.txt. The output files must then be checked against manuscript/provenance/final-figure-provenance.md and committed to manuscript/figures/.

### 45.3 Pull-request review state

PR #19 remains open. The current review query returns no submitted reviews and no inline review threads. The combined commit-status query returns no CI status checks. Thus the scientific and source changes are archived on the feature branch, while independent PR review and merge to main remain pending.

### 45.4 Final audit verdict

The current manuscript has:
- the general-\(N\) Renewal derivation and fixed-offset well-posedness;
- the finite-phase resolvent and semigroup convergence theory;
- the continuous-age Weibull invariant measure, pathwise semigroup, generator domain, and common core;
- the finite-phase weighted/unweighted realization comparison;
- the uniform finite-phase sectoriality proof, including the corrected small-offset high-frequency remainder;
- explicit N=2 matrices and an independently archived finite-dimensional verification;
- N=2/N=3 numerical results, layer occupations, time-domain reconstructions, and the matched-mean memory control;
- resolved numerical in-text citations and a consolidated reproduction entry point.

The remaining submission blockers are now presentation and review tasks:
1. execute the plotting-only build and commit the eleven vector figures;
2. complete the final figure-caption and in-text figure-reference check;
3. obtain an independent review of PR #19 and resolve its current mergeability state;
4. prepare the final typeset manuscript and supplementary/reproducibility package.

No additional physical calculation is required by the current audit. Existing numerical archives are sufficient for the stated results.

**Figure-generation script blob:** db1bb5ad16025874a99ca70b84f8781b74a84445.

**Consolidated reproduction README blob:** 46cc113e9cd0c3317a228822970e1d27969769b1.

**Main manuscript blob:** 136867bc04bc1bba266a33734e1b5469ddc92f7d.

This is the final scope of the current audit round. The remaining items are fixed deliverable tasks, not new theoretical research branches.


## 46. Final handoff audit: figure references, bibliography, and reproduction state

### 46.1 Manuscript cross-references and bibliography

The current manuscript now has in-text callouts for Figures 1--11 at the corresponding construction, benchmark, occupation, transient, and age-refinement discussions. The Figure 9 and Figure 11 callouts were retained.

Two previously uncited mathematical background references now have claim-level citations:
- [6] is cited at the Hille--Yosida power-resolvent estimate in Section 5.7. The Springer chapter record confirms R. Nagel and U. Schlotterbeck, *Basic Results on Semigroups on Banach Spaces*, pp. 1--24, DOI 10.1007/BFb0074922.
- [7] is cited in the multilayer membrane-diffusion background in Section 1. The publisher's chapter record confirms Bohdan Kopytko and Roman Schevchuk, pp. 87--108, DOI 10.17512/STiCMM2017.06.

The bibliography entries have been corrected accordingly. References [8] and [9] retain their existing claim-level citations; the Talbot inversion references remain [10--12].

### 46.2 Archived plotting-data structural checks

The plotting inputs and native Figure 11 arrays were parsed directly from the PR branch. The following structural checks pass:
- all archived JSON inputs parse;
- the unknown-count data contain four N=2/N=3 benchmark rows, with structural reductions 6.00 and 5.333;
- all finite-offset discrepancy samples are positive;
- stationary gate-configuration probabilities sum to one for N=2 and N=3;
- normalized Laplace-weighted layer shares sum to one to within 4e-13 for both Renewal and direct-FV records;
- the time-domain arrays have the expected N=2 and N=3 shapes, with eight sample times;
- the N=3 deterministic-initial data contain all eight gate configurations;
- the N=3 age-refinement CSV has 31 data rows, five sample times, and the 3-bin, 4-bin, and FV4 records;
- the Weibull and mean-matched exponential native arrays use identical time samples, with mass errors 3.83e-13 and 9.39e-14;
- the archived full-occupation-vector difference reaches 19.77%, consistent with the manuscript's 19.8% statement.

These are input/archive consistency checks. They do not constitute generated-figure or rendering-hash verification.

### 46.3 Figure-build entry point strengthened

The plotting-only entry point remains:
\[
\texttt{bash manuscript/plotting/generate\_all\_figures.sh}.
\]
The script now validates all eleven PDF files and all eleven PNG files by file signature, checks the two gate/diffusion diagnostic outputs, and verifies the derived Figure 11 CSV/JSON tables. The shell syntax check passes.

Updated repository records:
- Main manuscript blob: 8d16041782e9c2d56e3bf0209cb3dad7c743ceeb.
- Figure-build script blob: 9c5d77e21abfcaff7749e31b9c8e3fb45a665ff1.
- Figure provenance blob: 079c784f30b98a1e57e89e179c227e302444065a.
- Reproduction README blob: 2f79bb92639ba97f1fbc024d58352413d3c4b3a0.

### 46.4 Actual execution state

The current Linux container cannot resolve or connect to github.com, so the private repository could not be cloned or mounted into the local workspace. A direct check of the expected Figure 1 PDF path on the PR branch returns 404. Therefore:
- the eleven PDF/PNG files have not been generated in the current execution environment;
- no new figure hashes are reported;
- no physical transport simulation was rerun;
- no GitHub Actions run or CI status is attached to the PR head.

The PR description and provenance have been corrected to state this actual status. The plotting-only build remains a fixed pre-submission deliverable.

### 46.5 PR #19 state

PR #19 remains open. The latest GitHub PR snapshot reports mergeable=true. The branch is behind main, but the compared path sets have no overlapping filenames. Current review state:
- submitted PR reviews: 0;
- inline review threads: 0;
- commit status checks: 0.

The repository's independent-review requirement remains open. Merge to main is not performed in this audit.

No additional physical calculation or theory extension is required by this handoff review. The remaining work is limited to executing the figure-only build in an environment with repository access, recording the generated PDF/PNG hashes, and obtaining an independent PR review.


## 47. Actual local figure generation and visual acceptance (2026-12-10)

The full PR snapshot was restored from the user-uploaded ZIP. Its archive commit was `c6432790526cbf1e9f18f1319aeeb2731bd759f0`, exactly matching PR #19 HEAD at the time of restoration. Fifteen key plotting-source and input Git blob fingerprints were compared between the ZIP and GitHub; all fifteen matched.

The plotting environment was:
- Python 3.13.5;
- NumPy 2.3.5;
- SciPy 1.17.0;
- Matplotlib 3.10.8;
- Linux x86_64, glibc 2.41;
- AMD EPYC 9V74 80-Core Processor, 5 visible CPUs.

The command `bash manuscript/plotting/generate_all_figures.sh` completed successfully. It produced:
- 11 numbered single-page vector PDF figures;
- 11 corresponding PNG figures;
- the additional gate/diffusion time-scale diagnostic in PDF and PNG.

The script's own validation passed for all 24 PDF/PNG files and the Figure 11 comparison tables. A separate file-level audit confirmed PDF/PNG signatures, PDF page counts, and PNG dimensions. The 11 numbered figures were visually reviewed as a contact sheet, with individual inspection of Figures 3, 4, 6, 8, 9, 10, and 11.

Two actual presentation issues were corrected in plotting source and the full figure set was regenerated:
1. Figure 3: logarithmic x-axis tick labels overlapped; the major ticks are now explicitly set and minor tick labels suppressed.
2. Figure 9: the eight-configuration legend obscured the bars in the t=4 panel; the panel now reserves upper plotting space and places the legend above the data.

The final output SHA-256 hashes, plotting-source SHA-256 and Git blob fingerprints, archived input SHA-256 and Git blob fingerprints, and execution environment are recorded in `manuscript/provenance/figure-build-manifest-20261210.json`. The manifest SHA-256 is `5176dd2c6a99664b6de7813812871a75f0b1f970bf99796936867ad1b22630b8`.

No physical transport calculation, N=2/N=3 solver, or numerical scan was rerun. The Figure 11 plot was rebuilt solely from the archived native Weibull and mean-matched exponential arrays.

The actual local build supersedes the earlier Section 46.4 statement that the figures had not yet been generated. The current remaining deliverables are to package/attach the generated binary figures to the PR record and obtain an independent PR review. The generated files are present in the local restored workspace.


### 47.1 Binary delivery bundle

The generated binary outputs, plotting sources, actual-build manifest, README, and successful build log were packaged as `manuscript-figures-20261210.zip` (approximately 1.5 MiB). The archive passed `unzip -t`.

Bundle SHA-256: `e5f5c588a850c3150f625f94281a4f2fc82092412812e482e028459fa5608eaa`.

The bundle is attached to the current ChatGPT conversation for delivery. Its PDF/PNG binaries are not committed to the GitHub PR branch; the manifest, updated plotting sources, and provenance are committed there. Direct local Git transport remains unavailable because the container cannot resolve `github.com`.

## 48. Independent pre-submission review and targeted corrections (2026-12-10)

An independent researcher reviewed the integrated manuscript at commit 3cc9c4dfd6b19724796805ca9676532494389e5d. The review found the principal first-exit decomposition, operator ordering, and compression estimate in Theorems 3.1–3.2 persuasive, with no core algebraic error. It identified three focused corrections before submission: sharpen the bounded-observable statement and the novelty description; distinguish operator-norm resolvent convergence from point-source time-domain offset error; and correct the interpretation of the matched-mean memory-control percentages.

### 48.1 Bounded-observable formulation and age atoms

Theorem 3.1 now states the semi-Markov Renewal representation on \(B_b(\mathsf E)\), with the resolvent action, killed-layer potential, backward age-function source equations, and reconstruction formula written explicitly. The finite-state matrix equations follow by choosing terminal-state indicator observables. The first-hit kernel is treated as a measure-valued transition operator. The no-switch event is recorded as an atom at the age-shifted state, with conditional survival mass \(\mathbb P(\tau_{r,g}>a+t\mid\tau_{r,g}>a)\); no ordinary age density is assumed.

The Introduction now identifies the novelty as the common-random-time propagation of all gate histories and the exact \(2N\)-source nearest-neighbour reduction for arbitrary finite \(N\). The prior multilayer Renewal and single-gate stochastic-interface comparisons remain explicit.

### 48.2 Operator-norm resolvent rate

The estimate in Section 5.1, together with graph-norm equivalence and the uniform resolvent bound on compact \(K\subset\{\operatorname{Re}s>0\}\), yields
\[
\sup_{s\in K}
\left\|(s-\mathcal A_\epsilon)^{-1}-(s-\mathcal A_0)^{-1}\right\|_{\mathcal L(\mathcal H_{\rm ph})}
\le C_{K,N,D,Q}\sqrt{\epsilon}.
\]
This is now stated as an operator-norm resolvent result for the finite-phase boundary-value realization. It is kept distinct from the point-source time-domain offset check below.

### 48.3 Third-offset time-domain convergence check

The targeted calculation uses the exact repository solver manuscript/code/layer_time_domain.py (Git blob 402088b60da07f31e37e433e4080872aa05e60e9) and holds fixed, within each N model, the stationary product initial gate-age law, \(x_0=0.31\ell\), the age discretization, the observation time \(t=1\), and Talbot degree 16. The offsets are \(\epsilon/\ell=0.01,0.005,0.0025\).

- N=2, six age bins per gate state: full-vector successive-difference ratio 2.0101516233; deepest-layer ratio 2.0118086113; successive Richardson-estimate relative difference \(5.6902\times10^{-6}\).
- N=3, three age bins per gate state: full-vector successive-difference ratio 2.0108362053; deepest-layer ratio 2.0098664176; successive Richardson-estimate relative difference \(6.3110\times10^{-6}\).
- Maximum probability-mass errors over all deterministic initial gate configurations: \(8.34\times10^{-12}\) (N=2) and \(2.17\times10^{-11}\) (N=3).

All predeclared acceptance checks pass. The raw arrays, input manifest, JSON summary, runner, and environment record are archived with the manuscript. No space-age finite-volume simulation or physical transport parameter scan was rerun in this targeted check.

### 48.4 Matched-mean memory-control correction

PR #1 replaces the historical age-bin comparison with paired continuous switching-time histories. The age-bin model's conditional expected switching times from age zero are 0.4750472 (closed) and 0.5072918 (open), rather than the continuous Weibull means 0.7291387 and 0.9337511. The historical 19.8% full-vector separation therefore does not estimate a matched-mean effect.

The corrected benchmark uses 8,192 paired histories, common inverse-transform variates, and 8- and 16-cell-per-layer spatial finite-volume meshes. Under all-closed, age-zero initialization, the 16-cell results give deepest-layer snapshot occupation contrasts (Weibull minus exponential) of -0.580 ± 0.057, +0.414 ± 0.082, and +3.019 ± 0.146 percentage points at \(t=0.5,1,2\), respectively. The maximum mesh-to-mesh contrast change is 0.0011 percentage points. These are paired Monte Carlo pointwise intervals and a two-mesh spatial sensitivity check.

### 48.5 Reproduction record

The minimal requirements now include SymPy for the independent N=2 boundary-matrix verification. REPRODUCE.md points all 24 PDF/PNG output hashes to figure-build-manifest-20261210.json; final-figure-provenance.md remains the record of plotting-source and input-data fingerprints. The third-offset calculation is directly runnable with python manuscript/code/run_layer_time_domain_offset_convergence.py.

This section supersedes the intermediate delivery status recorded in Section 47. The earlier PR #19 was merged before this dedicated-repository revision. The 24 formal PDF/PNG binaries remain a separate archive-import item. The corrected continuous-clock Figure 11 PDF/PNG and its independent benchmark are now included from PR #1.

