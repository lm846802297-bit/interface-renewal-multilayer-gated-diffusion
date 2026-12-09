# N=3 Weibull age factorization provenance

- Execution: ChatGPT Linux local CPU environment.
- CPU: Intel Xeon Platinum 8573C.
- Python: 3.13.5; NumPy: 2.3.5; SciPy: 1.17.0.
- Visible CPU count: 5.
- Runtime: 0.8152 s.
- Source SHA-256: \`51b2f85db119db54aeba0f2dbca90c038f918532553b418a87d8c0679ff7eb05\`.
- Input SHA-256: \`9292ecf216a07ec3a7b308d441438b839384826079761fef2c2a6eb71e928785\`.
- Trajectories: 500,000; seed: 20261208.
- Result: \`data/n3_weibull_age_factorization_validation.json\`.

The full spatial Renewal solver was not accepted from the initial prototype because its probe reconstruction did not yet pass physical positivity and comparison checks. No performance or resolvent-convergence claim is made from that prototype.