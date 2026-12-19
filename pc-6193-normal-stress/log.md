# Development log

All dated events in this package are UTC. The machine-readable file trace.jsonl is a selected record of article retrieval, calculations, writing and tests. It includes metadata in place of some file contents. It omits some searches, trial routes and editing steps.

* Read the public statement and compare the static-density convention and the different microscopic sources of stress. Use the total trace at nonzero momentum. Check the bag shear and pressure against Eq. (29) and the Coulomb normalization against Eq. (41) in the cited papers.
* Apply the radial transform recursion to the radial traction. Test whether positivity already in three dimensions could suffice. A Gaussian with a polynomial prefactor separates the thresholds. A grid search reduces a five-dimensional test to two sums in one variable.
* Add the heat-kernel proof for a single sign change and a test for signed Gaussian mixtures. Check the boundary constant, Bessel recurrence, and the effect of Gaussian resolution on the Coulomb example.
* Run the local numerical tests. The finite witness has ratio greater than 1.05 and the trace and lifted transforms agree to the reported tolerances. Record the hypotheses and known model results separately from the proposed criterion.

The public [scope note](review.md) identifies the inputs used and the limitations. The record covers only the selected technical actions.
