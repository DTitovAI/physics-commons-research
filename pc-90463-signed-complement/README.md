# An unrestricted upper bound of 108 for nine-qubit distance-two codes

Denis Titov · Independent researcher · [PC-90463](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90463)

**Partial result.** The [proof](proof.md) derives necessary conditions for all code subspaces, with no purity assumption. [Integer data](certificate.json) separate the rank-109 conditions from feasibility. Dimensions 101 through 108 have not been decided here.

## Verification

Run `python3 -B check.py` in this directory using Python 3.9 or later, with assertions enabled. This needs only the standard library and [certificate.json](certificate.json). No optimization software is used by the verifier.

The [verifier](check.py) checks multiplier signs and Gram factor dimensions, reconstructs all 109 integer coefficients, bounds the residual vector against the universal moment bound, and checks a strict contradiction. Its negative control removes the signed-complement rows. See [output](checks.txt). The written derivation of the necessary conditions requires mathematical review.

## Optional numerical reproduction

Run `python3 -B search.py` separately to try generating a certificate from scratch. The [search](search.py) was tested with Python 3.12, NumPy 2.5.5, SciPy 1.18.1, CVXPY 1.10.0 and Clarabel 0.11.1. It rounds a numerical dual and tests the result with the integer verifier, leaving the supplied certificate untouched. Solver iterations, status, basis signs, rounding and output bytes can vary. The solver warned about inaccuracy on the discovery run. No statement depends on the solver's verdict.

[Scope and internal review](review.md) · [Log](log.md) · [Selected technical record](trace.jsonl) · [File digests](SHA256SUMS)

The problem card lists expert evaluation. No official checking program is claimed.
