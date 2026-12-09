# Independent review checklist

This checklist identifies the main scientific objects in the integrated manuscript. It is a navigation aid; the manuscript and audit record remain authoritative.

## 1. Principal Renewal construction

- Verify the first-exit decomposition layer by layer.
- Check that all N independent gates are propagated to the same random Brownian first-passage time.
- Check the exact count of 2N restart/source functions.
- Check nearest-neighbour, block-tridiagonal coupling and the restart weights.
- Check fixed-positive-offset existence and uniqueness.

## 2. Semi-Markov and continuous-age formulation

- Check the joint age generator and the tensor-product transition semigroup.
- Check the distinction between forward finite-state matrix composition and backward age-function composition.
- Check the common-stopping-time first-hit kernel.

## 3. Hilbert-space results

- Check the finite-phase uniform resolvent bound and strong resolvent convergence.
- Check the continuous-age Weibull stationary-age measure and contractive interlaced semigroup.
- Check the zero-offset generator domain and algebraic common-core result.
- Check the unweighted finite-phase generation theorem, uniform sectoriality and compact-time strong semigroup convergence.

## 4. Numerical evidence

- Check N=2 and N=3 Renewal results against direct space-age finite-volume calculations.
- Check Talbot contour-order stability, source-system residuals and mass identities.
- Check spatial and age-grid refinement records separately.
- Check the matched-mean Weibull/exponential control and its reported transient differences.
- Check each numerical claim against its native result and provenance file.

## 5. Reproducibility and figures

- Check source and input fingerprints in provenance.
- Run the N=2 boundary-matrix verification when reproducing the finite-dimensional audit.
- Reproduce figures from archived data with the plotting-only build.
- Compare generated outputs with the SHA-256 records in the figure build manifest.
