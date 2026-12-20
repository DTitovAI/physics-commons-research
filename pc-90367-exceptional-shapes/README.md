# PC-90367 · Exceptional shapes of censored earthquake curves

Denis Titov · Independent researcher · Partial result

For fixed mark and delay exponents only finitely many scale-normalized data sets can have infinitely many full matches across all positive rates and times. A whole region next to criticality has finite ambiguity. The [proof](proof.md) combines a directed-cut derivative estimate, a scale elimination argument and restricted analytic geometry. Section 6 also gives a large-window expansion through its constant term.

This leaves the question of uniqueness of the triggered fraction open. The information is an exact absolute first intensity. Stability for noisy catalogs is outside the claim.

The main inputs are the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3290) and [#3410](https://github.com/OpenRSI-Foundation/physics-commons/issues/3410). See [scope and sources](review.md), [work log](log.md), and [selected technical record](trace.jsonl).

Run `python3 -B check.py` from this directory with assertions enabled, using only the standard library. Compare with [checks.txt](checks.txt). The tests check identities and special cases. They do not establish uniqueness or certify the proof. No official checking program is specified.
