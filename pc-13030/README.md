# PC-13030 · Generic recovery of rational maps up to conjugation from products of multiplier lengths

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013030/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** Fix any infinite set of primes. For each degree there is a finite subset of those primes such that the absolute products of the fixed-point multipliers of the corresponding iterates, together with the product of lengths at period one, recover a generic map up to Möbius and coefficient conjugation. In particular this proves the assertion of Ji–Xie Conjecture 1.9 using the recent DAO preprint cited below. Independent complex factors turn equality into algebraic equations. At disjoint superattracting cycles of growing prime periods, a dominant off-diagonal component would force simultaneous preperiodicity for an extra critical marking. A classification of periodic correspondences with one generic factor and the nondegeneracy and nondensity theorems in the preprint rule this out.

The proof depends on the stated theorems of arXiv:2612.28537v1. Their hypotheses are checked here. The external proofs have not been independently audited. The finite choice of periods is existential. Rigidity on the exceptional set and sufficiency of just periods one and two are left open.

## Sources

[Ji and Xie, Conjecture 1.9 and Theorem 2.2, including the density input of Gauthier, Okuyama and Vigny](https://arxiv.org/pdf/2309.15382) · [Xie, Conjecture 5.11](https://arxiv.org/pdf/2511.12111#page=12) · [Ji and Xie, A proof of DAO, v1, Theorems 1.3 and 7.3(1), p. 4 for activity](https://arxiv.org/pdf/2612.28537v1) · [Comparison with the separate conjecture on periods 1 and 2](https://arxiv.org/pdf/2609.07383#page=29) · [Earlier product method](https://github.com/DTitovAI/physics-commons-research/blob/6496b8e28253cfabe243514b075bc1d32f90eadb/pc-13028/proof.md)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The first script computes norms in finite fixed-point algebras. The second exhausts invariant blocks through one leaf in five small rooted trees. These checks cannot certify the external theorems.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.
