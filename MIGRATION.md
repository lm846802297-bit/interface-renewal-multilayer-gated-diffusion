# Repository migration record

## Source and destination

- Source: lm846802297-bit/physics-research-incubator
- Integrated manuscript commit: 7adf35a5d94ae7a50208b0191817c24d8d7240ef
- Target: lm846802297-bit/interface-renewal-multilayer-gated-diffusion (Public)
- Source branches inspected: 12
- Curated current files: 178
- Earlier topic revisions preserved: 10

## Content migration

- 177 text/source/data/provenance files were recreated as Git blobs in the destination repository.
- Every migrated text file returned the same Git blob SHA-1 as its source object.
- 10 earlier versions of four evolving theory notes are preserved under history/topic-revisions/.
- No unrelated diffusion/Robin research notes were included.
- No physical transport simulation was rerun.

## Binary items

The migration plan also identifies 11 compressed research archives/data files and 24 figure outputs. Their original Git blob IDs or SHA-256 values and sizes are recorded in provenance/migration-manifest.json. These binary items are tracked separately until transferred into the destination Git tree.

The figure archive is manuscript-figures-20261210.zip:
- Size: 1,560,966 bytes
- SHA-256: e5f5c588a850c3150f625f94281a4f2fc82092412812e482e028459fa5608eaa

The 24 figure-output SHA-256 values are in manuscript/provenance/figure-build-manifest-20261210.json.

## Source integrity

The destination Git blob identifiers are content-addressed. For all 177 migrated text files, the destination blob SHA-1 equals the original source blob SHA-1 exactly. This provides a byte-content identity check for those files.
