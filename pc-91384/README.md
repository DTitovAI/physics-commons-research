# PC-91384 · complete charging through an intermediate partition

[Proof](proof.md) · [local checks](check.py) · [expected output](check.txt) · [work log](log.md) · [selected technical record](trace.jsonl) · [checksums](SHA256SUMS).

Partial result. Any three successive fixed partitions, and more generally excursions using either one of two outside partitions between returns to a specified intermediate partition. The proof is analytic. Rigidity is proved here for finite stages only.

Run `python3 check.py` in this directory using Python 3.9 or later with assertions enabled. It uses the standard library. The script tests a cyclic incidence array, the projection obstruction and a sample local coupling. No numerical test substitutes for the geometric or probabilistic proof. No external verification is claimed.
