# N=3 Weibull Renewal: block-banded assembly without global dense H

## Result

The corrected N=3 Renewal solver now assembles only the diagonal, lower, and upper interface blocks. The global \(H\in\mathbb R^{2Nd\times2Nd}\) array is not allocated. Block Thomas operates directly on these bands.

The same source, input, and probe reconstruction are retained. An optional \`VERIFY_DENSE=1\` run imports the previous dense implementation and compares complete physical resolvents.

## Numerical equivalence

- Banded versus previous dense physical resolvent relative difference: exactly 0.0 for both tested age grids (same floating-point operations and ordering).
- Maximum block-system relative residual: \(1.65\times10^{-13}\).
- Minimum physical Renewal entries: \(2.29\times10^{-6}\) and \(1.64\times10^{-9}\).
- Direct FV comparison errors remain 0.6709% and 0.6699%.

## Storage

For N=3, the global coefficient matrix has nine interface blocks while the block-tridiagonal representation stores seven. Coefficient-block storage is reduced by \(2/9=22.2\%\):

| Joint age dimension d | Global H storage | Three-band storage |
|---:|---:|---:|
| 64 | 1.180 MiB | 0.875 MiB |
| 216 | 13.500 MiB | 9.966 MiB |

The isolated banded process peak RSS was 203020 KiB. The previous dense implementation reported 219024 KiB. The observed process peak is lower by about 7.3%; process-level RSS includes eigensystems, kernel caches, LU factors, and Python/BLAS allocations, so the structural 22.2% coefficient-storage reduction is the cleaner comparison.

## End-to-end timing

Timing varies between runs. In the isolated three-repeat run, age dimension d=216 showed Renewal about 2.0x faster than direct FV; d=64 remained slower. Performance is resolution-dependent.

## Important boundary

This is block-banded assembly, not a fully matrix-free solver. The diagonal and Schur blocks remain dense. The next step is to apply block operators without materializing dense Schur complements, using a matrix-free Krylov method with a controlled preconditioner.

## Reproducibility

- Exact source SHA-256: \`564085f905010a8b0e3ad664aaf417cef6f12453b1d3de21ac244b959efef6cf\`
- Input SHA-256: \`a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212\`
- Dense-equivalence result SHA-256: \`260cdd0449a3aab391792382f30b92932d8fd731615519e3bf04904b5e3fa374\`
- Isolated result SHA-256: \`2faa83b48cba6fd00902ad265d11a583c8dc5c32010f17ec9ed8595944007c99\`
- Archive SHA-256: \`7c5320e5e5defcdcd40cbb81560284e8b4223d381001694bf7eea34bb4770356\`
- Archive: \`artifacts/n3_weibull_banded_archive.tar.gz\`
