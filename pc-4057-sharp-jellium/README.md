# PC-4057 · Canonical thermodynamics with a sharp neutralizing background

Denis Titov · Independent researcher

Proposed resolution of the [confined problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4057) for smooth bounded domains. The one-dimensional result uses that a domain is connected. A separated pair of intervals gives a different answer in part of the range. The ground-state lattice application uses a separate cited input.

1. [Statement and proof](proof.md)
2. [Scope, literature and critical checks](review.md)
3. [Development log](log.md) and [selected technical events](trace.jsonl) in UTC
4. [Test code](check.py) and [expected output](check.txt)

## Reproduction

Run `python3 -B check.py` in this directory with Python 3 and the standard library. Leave assertions enabled. The tests use exhaustive enumeration on a finite weight grid and a numerical integral, including negative controls. Floating-point last digits may vary by platform. File digests are in SHA256SUMS.

The theorem requires mathematical review. The test is an internal diagnostic. The public card specifies expert verification. The technical record is selective and the final proof supersedes any earlier text in that record.
