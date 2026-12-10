# Reproducing the manuscript figures and numerical checks

This file is the single entry point for the archived numerical and plotting materials.

## 1. Figure-only reproduction

The figure build reads the archived JSON/CSV data and native matched-mean result arrays. It does not rerun the physical transport simulations.

From the repository root, install the plotting dependencies and run:

    python -m pip install -r manuscript/reproducibility_minimal/requirements.txt
    bash manuscript/plotting/generate_all_figures.sh

The script creates the eleven numbered vector PDFs and PNGs under manuscript/figures/. It also creates the gate/diffusion time-scale diagnostic. Before exiting, it checks the PDF and PNG file signatures for all eleven figures, verifies both diagnostic files, and checks the derived Figure 11 comparison tables. The input data are under manuscript/figure-data/; the exact plotting-source and data fingerprints are recorded in manuscript/provenance/final-figure-provenance.md.

The exact execution record for the 2026-12-10 local build, including PDF/PNG SHA-256 hashes, plotting-source hashes, input hashes, and environment, is archived in `manuscript/provenance/figure-build-manifest-20261210.json`. The earlier PDF fingerprints in the general provenance file refer to a prior rendering; use the actual-build manifest for the current output files.

The numbered outputs are:
1. figure01_renewal_architecture.pdf
2. figure02_spatial_age_unknown_counts.pdf
3. figure03_finite_offset_discrepancy.pdf
4. figure04_runtime_benchmarks.pdf
5. figure05_stationary_gate_configurations.pdf
6. figure06_interface_restart_statistics.pdf
7. layer_occupation_shares.pdf
8. transient_layer_occupation.pdf
9. n3_initial_gate_configuration.pdf
10. n3_age4_convergence.pdf
11. figure11_weibull_vs_exponential_memory.pdf

The additional diagnostic is gate_diffusion_timescales.pdf.

Figure 11 is plotted from the already archived native arrays in manuscript/reproducibility_minimal/results/. The plotting source also writes a comparison CSV and JSON beside those arrays.

## 2. Independent N=2 boundary-matrix verification

This is an operator-matrix check, not a transport simulation. From the repository root run:

    python manuscript/verification/n2_boundary_matrix/verify_n2_boundary_matrix.py

It checks the four configurations CC, CO, OC, and OO, exact versus generic edge assembly, symbolic low-frequency coefficients, weighted symmetry, capacity positivity, sampled sector invertibility, and high-frequency diagonal dominance. The fixed inputs, native results, environment, and SHA-256 values are in the same directory's PROVENANCE.md.

## 3. Re-running the matched-mean native finite-volume arrays

This is optional when the archived native arrays are already available. To regenerate them:

    cd manuscript/reproducibility_minimal
    python -m pip install -r requirements.txt
    python run_memory_weibull_age4_fv8_full.py
    python run_memory_exp_age4_fv8_full.py
    python plot_memory_control.py

The two runner scripts regenerate the Weibull and mean-matched exponential native JSON arrays. plot_memory_control.py then rebuilds Figure 11 and the comparison CSV/JSON. The model parameters, hardware, environment, input/source hashes, native result hashes, and numerical acceptance checks are recorded in PROVENANCE.md.

## 4. Main N=2/N=3 Renewal and time-domain calculations

The main calculation sources are in manuscript/code/; fixed inputs, native arrays, numerical summaries, and source fingerprints are indexed in manuscript/provenance/. The plotting-only build in Section 1 intentionally reuses those archived outputs. Re-run a physical calculation only when changing an input, changing a numerical method, or testing a specific new claim; retain the exact source, input, environment, parameters, and native output hashes with the new run.

The targeted third-offset time-domain convergence check is reproduced from the repository root with:

    python manuscript/code/run_layer_time_domain_offset_convergence.py

It evaluates the same stationary-initial layer-occupation observable at \(t=1\) for \(\epsilon/\ell=0.01,0.005,0.0025\), for N=2 (six age bins per state) and N=3 (three age bins per state), using Talbot degree 16. The input, JSON results, native NPZ arrays, and provenance are stored in manuscript/provenance/ and manuscript/reproducibility_minimal/results/.


The targeted third-offset time-domain convergence check is reproduced from the repository root with:

    python manuscript/code/run_layer_time_domain_offset_convergence.py

It evaluates the same stationary-initial layer-occupation observable at \(t=1\) for \(\epsilon/\ell=0.01,0.005,0.0025\), for N=2 (six age bins per state) and N=3 (three age bins per state), using Talbot degree 16. The input, JSON results, native NPZ arrays, and provenance are stored in manuscript/provenance/ and manuscript/reproducibility_minimal/results/.

## 5. Reproducibility layers

- Scientific data: original inputs, native arrays, JSON/CSV results, and provenance.
- Plotting source: Python scripts and their SHA-256 fingerprints.
- Presentation: PDF/PNG figures generated from the archived data.

The SHA-256 fingerprints for all 24 PDF/PNG outputs from the 2026-12-10 build are recorded in manuscript/provenance/figure-build-manifest-20261210.json. The final-figure-provenance.md file records the plotting-source and input-data fingerprints. After running the figure-only build, compare generated output files against the build manifest. A mismatch should be investigated as a plotting-source, dependency, or rendering-environment change; it does not by itself imply a change in the underlying physical calculation.
