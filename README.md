# Interface Renewal for Multilayer Diffusion with Stochastic Gates

This public repository contains the integrated research programme and manuscript for exact single-particle transport through heterogeneous multilayer media with independently switching Markov and semi-Markov interfaces.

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

- [Main manuscript](manuscript/interface-renewal-multilayer-gated-diffusion-draft.md)
- [Mathematical and numerical audit record](manuscript/manuscript-audit-renewal-algebra-and-benchmarks.md)
- [Earlier Weibull application chapter](manuscript/weibull-application-chapter-draft.md)
- [Reproduction guide](manuscript/REPRODUCE.md)

## Repository structure

- manuscript/: integrated paper, earlier application chapter, numerical figure source data, proof audit, plotting sources and reproducibility scripts.
- code/: Renewal solvers, first-passage calculations, Monte Carlo comparisons and independent validation programs.
- data/: native numerical results and fixed validation inputs.
- provenance/: source/data fingerprints, run environments and numerical acceptance records.
- topics/: detailed derivations and research notes supporting the manuscript's main theorems.
- artifacts/: archived solver-package index; binary archives are listed in the migration manifest.
- history/: selected earlier versions of key research notes.

## Reproduction

From the repository root:

~~~bash
python -m pip install -r manuscript/reproducibility_minimal/requirements.txt
bash manuscript/plotting/generate_all_figures.sh
python manuscript/verification/n2_boundary_matrix/verify_n2_boundary_matrix.py
~~~

The figure-only build uses archived data and does not rerun the physical transport simulations. The PDF/PNG outputs are indexed by SHA-256 in manuscript/provenance/figure-build-manifest-20261210.json. Their original archive fingerprint and individual output hashes are recorded in manuscript/figures/README.md.

## Migration and figure assets

The full source migration record is in [MIGRATION.md](MIGRATION.md). The file-level source/target fingerprints are in provenance/migration-manifest.json. The 11 archived solver packages are committed. To import the 24 frozen PDF/PNG outputs, upload the original archive to artifacts/manuscript-figures-20261210.zip; the verified import workflow then checks every hash and commits the outputs without rerunning simulations.

## Independent review

- [External review guide](docs/REVIEW-README.md)
- [Scientific review checklist](docs/REVIEW-CHECKLIST.md)

## Provenance

The original research source was lm846802297-bit/physics-research-incubator. The integrated manuscript revision was merged through PR #19 at commit:

7adf35a5d94ae7a50208b0191817c24d8d7240ef

The source branch snapshots are recorded in provenance/source-branch-snapshots.json. The file-level migration record is provenance/migration-manifest.json. The exact source-branch selection is documented in provenance/migration-plan.json.

No physical transport simulations were rerun during migration.
