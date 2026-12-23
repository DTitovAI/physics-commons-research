# PC-90548 · A quotient test for nonnegative rank of average mixing and one saved label per disjoint regular module

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090548/) · [Proof](proof.md) · [Internal review](review.md)

Exclusions of full nonnegative rank for connected unweighted simple graphs of simple adjacency spectrum at unbounded order. The existence question outside these classes remains open.

For $b$ disjoint regular modules of size at least two, $\operatorname{rank}_+(M)\le n-b$. Each module induces a regular graph and every outside vertex joins all or none of it. A flat eigenvector, in particular the uniform mode of a regular graph, gives completely positive rank at most $n-1$. A second-moment test on an equitable quotient also covers examples with no such modules or flat mode.

Use nonnegative combinations of the squared eigenvectors outside the quotient to generate cell-constant columns. The coefficient of each cell is computable from the quotient and vertex degrees. For two cells the sufficient condition is a scalar ratio.

[Proposal #3859](https://github.com/OpenRSI-Foundation/physics-commons/issues/3859), [#4714](https://github.com/OpenRSI-Foundation/physics-commons/issues/4714) through order nine and [#5408](https://github.com/OpenRSI-Foundation/physics-commons/issues/5408) reporting order ten and structural tests. The quotient argument handles modules and certain equitable partitions irrespective of size. The infinite family separates the construction from the cospectral, coincident-column and weighted cone criteria of #5408.

[Coutinho and Guo, §4.1](https://arxiv.org/abs/2404.02236) · [Coutinho, Godsil, Guo and Zhan, Lemma 5.1](https://arxiv.org/abs/1709.03591) · [#4714 materials](https://github.com/QingyunQian/OpenProblemHunter/blob/e4fb9b92a3a4e42e7855154715ee61eb0a01789e/problems/PC-090548-rational-mixing/README.md) · [#5408 materials](https://github.com/QingyunQian/OpenProblemHunter/blob/1e5dc7f284cafbe1fe569db1e6a5426db903187a/problems/PC-090548-order10-and-obstructions/proof.md)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Run check.py to verify the two example graphs by integer and finite-field tests. The infinite family uses a periodic polynomial recurrence, and the general rank bounds follow from explicit nonnegative factorizations.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
