# PC-1213 · A bulk test for strongly nonlinear optical arrays at fixed power

Denis Titov · Independent researcher

**Partial solution** to the [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1213). We study conservative, phase-equivariant one-dimensional arrays with finite-range couplings. Spatial periodicity, perturbatively small nonlinearities and a unique stationary state are unnecessary. The extra conditions are a linear bulk gap at the carrier and exclusion of nonzero localized solutions on all bulk limits at infinity up to the tested power. The second condition can be checked by a sign inequality for a class with arbitrarily large nonlinear coefficients.

1. [Evolution, bulk test and real-space formula](bulk.md). Normalized approximate solutions cannot lose mass at infinity. Actual solutions are exponentially localized. On a loop of settings the index is a cut trace, equal to a Chern number in the periodic linear limit.
2. [Nonlinear correspondence](modes.md). A difference of bulk integers counts stationary setting-ray pairs with signs at each power. A nonzero difference forces existence even at degenerate powers, with a connected set spanning the power range. In a fixed chiral chain a positive block index $m$ forces at least $m$ mutually orthogonal normalized modes at each power on the indicated sublattice. The index survives symmetry-preserving perturbations within the hypotheses.
3. [Examples and comparison](examples.md). An edge changes from one to three crossings without changing the signed count. A chiral example has a continuum of coexisting modes at one setting and power. Escaping bulk modes can destroy compactness without changing the linear gap.

A single setting in the pump need not have a mode. The pump parameter is static. No adiabatic following, time stability of each wave, or classification after the nonlinear bulk condition fails is claimed. General nonlinear media remain open. Independent mathematical and novelty review is requested.

## Reproduction

Run `python3 -B check.py` and `python3 -B stress.py` here with NumPy. See [checks.txt](checks.txt). With Lean 4.35.0 and Mathlib, run `lake env lean Crossings.lean` from a Mathlib environment with the file or its path. [Crossings.lean](Crossings.lean) covers five scalar lemmas, including the degenerate crossing. See [lean-report.txt](lean-report.txt). The infinite-dimensional results are written proofs. No official checker result is claimed.

[log.md](log.md) describes the checks. [trace.jsonl](trace.jsonl) is a selection of technical entries in UTC, and [SHA256SUMS](SHA256SUMS) covers all other files including that record.
