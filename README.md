# Interface Renewal for Multilayer Diffusion with Stochastic Gates

This repository contains the research programme and manuscript for exact single-particle transport through heterogeneous multilayer media with independently switching Markov and semi-Markov interfaces.

## Scientific question

Can transport through a finite sequence of heterogeneous diffusion layers be represented by a finite interface-level Renewal system while retaining the complete joint state and age histories of all gates during each random Brownian layer-crossing time?

## Main construction

For a medium with \(N\) independently gated interfaces, the first-exit construction replaces the spatially distributed interior unknowns by exactly \(2N\) restart/source functions. Every gate is propagated to the same random Brownian first-passage time. The resulting interface system has nearest-neighbour, block-tridiagonal structure.

The research develops:
- the exact finite-\(N\) interface Renewal representation and fixed-offset well-posedness;
- operator-valued first-hit kernels for general non-explosive semi-Markov gates;
- finite-phase Hilbert-space resolvent estimates and strong resolvent convergence;
- continuous-age Weibull gate semigroups, invariant stationary-age measures, generator domains and common-core results;
- uniform finite-phase sectoriality and compact-time strong semigroup convergence;
- layer-integrated occupation transforms obtained from one common source factorization;
- N=2 and N=3 numerical comparisons with direct space-age finite-volume evolution;
- matched-mean Weibull/exponential controls quantifying transient gate-memory effects.

## Manuscript

The authoritative manuscript source is:

- [Main manuscript](manuscript/interface-renewal-multilayer-gated-diffusion-draft.md)
- [Mathematical and numerical audit record](manuscript/manuscript-audit-renewal-algebra-and-benchmarks.md)
- [Reproduction guide](manuscript/REPRODUCE.md)

The manuscript is maintained as source, together with the numerical evidence and proof records. The latest integrated source was migrated from the merged PR #19 revision of the original research repository.

## Repository structure

- manuscript/: integrated paper, earlier application chapter, numerical figure source data, proof audit, plotting sources and reproducibility scripts.
- code/: Renewal solvers, first-passage calculations, Monte Carlo comparisons and independent validation programs.
- data/: native numerical results and fixed validation inputs.
- provenance/: source/data fingerprints, run environments and numerical acceptance records.
- topics/: detailed derivations and research notes supporting the manuscript's main theorems.
- artifacts/: archived solver packages from the N-interface and Weibull benchmark studies.
- history/: source-branch snapshots and earlier topic revisions used during consolidation.

## Reproduction

From the repository root:

~~~bash
python -m pip install -r manuscript/reproducibility_minimal/requirements.txt
bash manuscript/plotting/generate_all_figures.sh
python manuscript/verification/n2_boundary_matrix/verify_n2_boundary_matrix.py
~~~

The figure-only build uses archived data and does not rerun the physical transport simulations. Numerical solvers should be rerun only when changing an input, method or scientific claim.

## Provenance and migration

The original research source was lm846802297-bit/physics-research-incubator. The integrated manuscript revision was merged through PR #19 at commit:

7adf35a5d94ae7a50208b0191817c24d8d7240ef

The source branch snapshots and their exact commit identifiers are recorded in provenance/source-branch-snapshots.json. File-level source blob identifiers and migration checks are recorded in provenance/migration-manifest.json.

The original 2026-12-10 figure archive has SHA-256:

e5f5c588a850c3150f625f94281a4f2fc82092412812e482e028459fa5608eaa

The PDF/PNG assets are tracked as a distinct binary-migration item; their individual output hashes are preserved in manuscript/provenance/figure-build-manifest-20261210.json.

## Research and review status

The integrated manuscript and its supporting research records are archived here for independent scholarly review. Please use GitHub Issues or Pull Requests for corrections so that mathematical, numerical and manuscript changes remain traceable.
