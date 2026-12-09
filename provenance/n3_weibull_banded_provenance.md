# N=3 banded Renewal solver provenance

- Execution: local ChatGPT Linux CPU; no GitHub Actions.
- CPU: Intel Xeon Platinum 8573C; 5 visible CPUs.
- Platform: Linux 6.18.64 x86_64; Python 3.13.5; NumPy 2.3.5; SciPy 1.17.0.
- BLAS: single-thread.
- Repeats: 3 for direct FV and Renewal.

## Fingerprints

- Source SHA-256: \`564085f905010a8b0e3ad664aaf417cef6f12453b1d3de21ac244b959efef6cf\`
- Dense baseline SHA-256: \`f6175a4ed8fb8058b5d6b4c761c8842fa5d5868783f22b2a94a10c5c401ac864\`
- Input SHA-256: \`a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212\`
- Dense-equivalence JSON SHA-256: \`260cdd0449a3aab391792382f30b92932d8fd731615519e3bf04904b5e3fa374\`
- Isolated JSON SHA-256: \`2faa83b48cba6fd00902ad265d11a583c8dc5c32010f17ec9ed8595944007c99\`
- Archive SHA-256: \`7c5320e5e5defcdcd40cbb81560284e8b4223d381001694bf7eea34bb4770356\`

## Results

- Off-band block maximum: exactly zero.
- Banded versus dense resolvent difference: exactly 0.0.
- Maximum relative residual: \(1.6541\times10^{-13}\).
- Minimum Renewal entries: \(2.2868\times10^{-6}\) and \(1.6442\times10^{-9}\).
- Isolated peak RSS: 203020 KiB.
- Three-band storage: 917504 bytes for d=64 and 10450944 bytes for d=216.

## Storage accounting

For N=3 the full 3N-by-3N block matrix has nine blocks; the banded form has 3N-2=7 blocks. Dense block factors and temporary arrays are still present. The present implementation is therefore block-banded, not fully matrix-free.
