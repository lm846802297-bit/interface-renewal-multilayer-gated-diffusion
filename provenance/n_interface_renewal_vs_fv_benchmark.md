# N-interface renewal-vs-finite-volume benchmark provenance

**Run date:** 2026-12-08  
**Execution:** local ChatGPT Linux container, CPU only  
**Hardware:** Intel Xeon Platinum 8573C; 5 visible CPUs  
**Platform:** Linux 6.18.64, x86_64, glibc 2.41  
**Python:** 3.13.5  
**NumPy:** 2.3.5  
**SciPy:** 1.17.0

## Fixed inputs

- N = 2, 3, 4, 5, 6
- Laplace parameter s = 0.7
- 64 finite-volume cells per layer; 32 cells per layer for refinement comparison
- epsilon/layer length = 0.04, 0.02, 0.01
- D cycle = (0.70, 1.20, 0.50, 1.00)
- alpha cycle = (1.30, 0.60, 0.90)
- beta cycle = (0.80, 1.10, 0.40)
- reflecting outer boundaries; independent two-state Markov gates (Weibull k=1 special case)
- three independent full runs; report median timings

## SHA-256

- Source \`benchmark_gated_solvers.py\`: \`42ce335e62ed4ef5e36034b7b1d1dfb379b2bf568a92fef744e5b0046e985336\`
- Input manifest canonical JSON: \`93ee73fca4cde5c22c91c4f33808bdac50c78e53118fbe0ad518ccbb6f749983\`
- Input manifest file bytes: \`c5fa69c91751dab1166958bd237b4170b374483f90cbc08fcba803590a5192af\`
- Native result \`benchmark_gated_solvers_results.json\`: \`c4311fa9f09a50e94953c3ccd8861141dcf01678f79c3ca5ec0aab0c46b1a2d7\`

## Measurement conventions

- Direct FV wall time includes matrix assembly, sparse factorization, and solving all probe RHS.
- Renewal wall time includes construction of analytic Green/first-hit matrix functions, renewal coefficient assembly, dense LU factorization, and all probe RHS.
- FV memory is the exact CSC system matrix plus sparse LU L/U storage.
- Renewal memory is estimated as one dense renewal matrix plus one dense LU array of equal size.
- Accuracy is the maximum relative Frobenius difference at one probe in each layer, between finite-offset renewal and the 64-cell-per-layer local-interface FV solution.
- FV grid convergence is checked by comparing 32 and 64 cells per layer.

The renewal and FV operators are not identical at finite epsilon: the renewal model is the finite-offset model and FV is the local-interface limit. Thus the observed difference combines \(O(\epsilon)\) interface-model error and FV discretization error. The observed epsilon slope is close to one for every tested N.

The numerical experiment uses Markov gates, which are the Weibull k=1 special case. It validates the spatial source-point reduction and is not a timing benchmark for the continuous-age k>1 solver.


## Repository source artifact

The benchmark was executed from the local source whose SHA-256 is listed above. A compact repository-side reproduction implementation is archived at \`code/benchmark_n_interface_renewal_vs_fv.py\`; its Git blob SHA-1 is \`1b3a924923fd3583cee426a5d9256288191ecd83\`. The compact source is a readable reimplementation of the same model and algorithms; the exact executed source remains identified by the local SHA-256 above.

The full native result JSON is retained in the local run artifact. The repository commits the compact cross-N result summary at \`data/n_interface_renewal_vs_fv_benchmark_summary.json\`.
