# PC-90398 · Eleven direct readings

Denis Titov · Independent researcher

A proposed strengthening of [PC-90398](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90398) replaces the two continuous scans by three readings on [111] and eight on [136] at eight shared instrument positions in total. The maximal sampled discrepancy controls the full discrepancy uniformly. All previously proved inverse exponents consequently survive. The constant is existential.

1. [Sampling theorem and explicit grid](proof.md)
2. [Three-point quartic certificate](quartic.md)
3. [Supporting invariant estimate](invariants.md) and [polynomial elimination](secants.md)
4. [Scope, prior work and internal challenge tests](review.md)

Use Python 3.9 and SymPy 1.13.3 with assertions enabled. In this directory run

```
python3 -B check.py
```

[check.py](check.py) verifies the first-axis determinant in exact arithmetic and calls [algebra.py](algebra.py) and [moments.py](moments.py) for the supporting estimate. Compare [output](checks.txt). The second-axis argument is analytic. The problem is marked for expert review.

[Work log](log.md) · [Selected UTC technical records](trace.jsonl) · [Checksums](SHA256SUMS)
