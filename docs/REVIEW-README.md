# Interface Renewal manuscript — external review guide

## Authoritative manuscript

The authoritative manuscript is the current Markdown source on the public repository's main branch:

- Repository: https://github.com/lm846802297-bit/interface-renewal-multilayer-gated-diffusion
- Manuscript: manuscript/interface-renewal-multilayer-gated-diffusion-draft.md
- Manuscript Git blob: 8d16041782e9c2d56e3bf0209cb3dad7c743ceeb
- Mathematical and numerical audit: manuscript/manuscript-audit-renewal-algebra-and-benchmarks.md
- Audit Git blob: c70e52af696b29854d13da8eacc8d37b831eb689
- Reproduction guide: manuscript/REPRODUCE.md
- Reproduction-guide Git blob: b3910067224979bba6dd68d28f6d084cff007718
- Migration record: MIGRATION.md
- Source branch snapshots: provenance/source-branch-snapshots.json

The integrated manuscript was migrated from the merged source revision 7adf35a5d94ae7a50208b0191817c24d8d7240ef in the original research repository.

## Contents

- manuscript/: integrated manuscript, application chapter, proof audit, numerical inputs/results, plotting sources and provenance.
- code/: Renewal solvers, first-passage calculations, Monte Carlo comparisons and independent validation programs.
- data/: fixed inputs and native numerical results.
- provenance/: source/data fingerprints, numerical validation records and environment details.
- topics/: detailed derivations supporting the manuscript's main results.
- artifacts/: compressed solver and benchmark archives.
- history/topic-revisions/: selected earlier versions of key theory notes.

## Figure archive

The frozen figure archive is manuscript-figures-20261210.zip.

- Archive SHA-256: e5f5c588a850c3150f625f94281a4f2fc82092412812e482e028459fa5608eaa
- Contents: 11 numbered vector PDFs, 11 PNG previews, and one diagnostic in each format.
- Output hashes and byte sizes: manuscript/provenance/figure-build-manifest-20261210.json.
- The repository includes a GitHub Actions workflow that verifies the uploaded archive and imports the 24 outputs into manuscript/figures/ without rerunning physical simulations.

The authoritative current manuscript is the Markdown source. The older TeX/PDF snapshot from 2026-12-09 predates the integrated manuscript and should not be used as the current review PDF.

## Recommended review order

1. Read the main manuscript.
2. Use the audit record to trace proof dependencies, theorem scope and numerical validation.
3. Inspect the 11 numbered PDF figures after the figure archive import workflow completes.
4. Use manuscript/REPRODUCE.md and the build manifest to trace the figure-only build and archived numerical inputs.

No physical N=2/N=3 transport simulations were rerun during repository migration or figure-only reproduction.
