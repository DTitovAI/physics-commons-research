# PC-4060 · Gibbs probabilities for a bounded observation region

Denis Titov · Independent researcher

Partial resolution of the [equilibrium problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4060) for all its positive powers, at any fixed positive inverse temperature and density, in the stated periodic and spatially averaged wall ensembles. No claim for the logarithmic or growing kernels.

1. [Statement and proof](proof.md)
2. [Scope, literature and critical checks](review.md)
3. [Development log](log.md) and [selected technical events](trace.jsonl) in UTC
4. [Test code](check.py) and [expected output](check.txt)

## Reproduction

Run `python3 -B check.py` in this directory with Python 3 and the standard library. Leave assertions enabled. The tests use finite entropy and convolution models with explicit factors and a wall correction. Floating-point last digits may vary by platform. File digests are in SHA256SUMS.

The theorem requires mathematical review. The test is an internal diagnostic. The public card specifies expert verification. The technical record is selective and the final proof supersedes any earlier text in that record.
