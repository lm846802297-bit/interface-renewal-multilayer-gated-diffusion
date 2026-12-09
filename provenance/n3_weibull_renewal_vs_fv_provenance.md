# Corrected N=3 Weibull Renewal benchmark provenance

- Execution: ChatGPT Linux local CPU, no GitHub Actions.
- CPU: Intel Xeon Platinum 8573C; 5 visible CPUs.
- Platform: Linux 6.18.64 x86_64, glibc 2.41.
- Python 3.13.5; NumPy 2.3.5; SciPy 1.17.0.
- Three independent full runs per method; medians reported.

## Exact fingerprints

- Corrected N=3 source SHA-256: \`c18f8c7a698177272c755b57d368fe66f03f0b2449b468abeed2648e4008ed80\`
- Input SHA-256: \`a6e8c279a1a08477d26e9db2f21849e0398bcec7fee63c3c6f54e3d9bfed6212\`
- Native N=3 result SHA-256: \`1087676e668586db371ffe899e6f918cb705941483992987407a6cd623b49c42\`
- Epsilon-scan native result SHA-256: \`41663bd9a5f4689509e06d4e2fdde350998261c1ca84529ae4aca9a3ef6e126a\`
- Corrected archive SHA-256: \`d46dcd5b663af8cc45f565f5736b6e28a23043091bdbc710b670252c74c35189\`

## Results

- Age dimension 64: direct FV 0.12044 s, Renewal 0.19622 s, relative error 0.00670895.
- Age dimension 216: direct FV 1.52077 s, Renewal 0.73367 s, relative error 0.00669935.
- Minimum Renewal entry: 1.64418e-9.
- Maximum Renewal source residual: 1.86906e-13.
- Finite-offset slopes: 1.03--1.05.
- Peak RSS: 206548 KiB.

## Corrections

- Probe-dependent source right-hand side: B_i(x)=G_j(x,y_i).
- Source-system coefficient blocks use the required transpose.
- A source in layer j reaches its left interface j-1 through the first-hit kernel in layer j.

The earlier failed N=3 prototype had negative resolvent entries and is superseded by this corrected source. No performance claim is based on the failed prototype.
