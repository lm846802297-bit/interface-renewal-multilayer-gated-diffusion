# Repository migration record

## Source and destination

- Source: lm846802297-bit/physics-research-incubator
- Integrated manuscript commit: 7adf35a5d94ae7a50208b0191817c24d8d7240ef
- Target: lm846802297-bit/interface-renewal-multilayer-gated-diffusion (Public)
- Source branch snapshots consolidated: 13
- Curated current source files: 178
- Earlier topic revisions preserved: 11

## Migrated content

- 178 text/source/data/provenance files are committed.
- Every migrated text file Git blob SHA-1 value matches its original source blob exactly.
- 11 compressed research archives and native compressed result files are committed.
- All 11 binary research archive Git blob SHA-1 values match their original source blobs exactly.
- 11 earlier versions of evolving theory notes are preserved under history/topic-revisions/.
- No unrelated diffusion/Robin research notes were included.
- No physical transport simulation was rerun.

## Final figure archive import

The original figure archive contains 24 outputs: 11 numbered manuscript PDFs, 11 matching PNGs, and one diagnostic in each format. The archive is independently verified:

- Filename: manuscript-figures-20261210.zip
- Destination: artifacts/manuscript-figures-20261210.zip
- Size: 1,560,966 bytes
- SHA-256: e5f5c588a850c3150f625f94281a4f2fc82092412812e482e028459fa5608eaa

To complete the final binary step:

1. Upload the original ZIP to this repository at artifacts/manuscript-figures-20261210.zip using GitHub's Add file → Upload files interface.
2. Commit the upload to main.
3. The workflow Import verified manuscript figure archive runs automatically. It verifies the archive SHA-256, ZIP CRC, all 24 output sizes and SHA-256 values, extracts only the files listed in the build manifest, updates the migration manifest and commits the figure binaries.

The workflow never reruns physical simulations or regenerates the figures.
