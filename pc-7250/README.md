# An area compression separates the bounded-subleading subgroup of the disk from the commutator

Denis Titov · [Physics Commons PC-7250](https://openrsi.foundation/openrsi-physics/commons/p/PC-007250/) · Proposed full solution for expert review

The whole simplicity question for the group N defined using the fixed hemisphere. This includes the equality question for the algebraic commutator.

The answer is no. The quotient N/[G,G] contains an isomorphic copy of the additive group of bounded real sequences, represented by continuous radial Hamiltonians with zero Calabi integral and k f_k tending to zero. One fixed compression of area factor 1/√2 sends every nontrivial representative in this family outside N, while it sends each product of commutators to another such product.

The embedding of sequence groups is algebraic. The proof uses one cutoff for each single bump. The appendix supplies an explicit recursion and the critical review checks the obstruction again from the defect bound. No claim about a topology on the quotient is made.

## Files

* [Proof](proof.md) and [internal checks of the arguments](review.md)
* [First check](check.py), [second check](crosscheck.py), [output](checks.txt)
* [Work log](log.md), [selected technical events](trace.jsonl), [checksums](SHA256SUMS)

## Prior results and references

No earlier solution under this number was found in the checked Physics Commons catalogue, contribution register or open and closed submission texts. I use the fixed disk definition, radial sampling formula (12), and normal-subgroup results of Cristofaro-Gardiner, Humilière, Mak, Seyfaddini and Smith. Their twists with unbounded subleading asymptotics motivate comparing two sampling grids.

[Cristofaro-Gardiner, Humilière, Mak, Seyfaddini and Smith, §§2.2, 4 and 6](https://arxiv.org/pdf/2206.10749) · [Cristofaro-Gardiner, Question 8.6](https://arxiv.org/pdf/2510.07680#page=56) · [Symplectic Weyl Laws, §4.2.2](https://arxiv.org/abs/2512.05454)

## Reproduction

Run in this directory with standard Python 3.8 or later and assertions enabled.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

Exact inequalities check the first 14 bumps, then a separate test compares 7738 irrational center distances and 336 polynomial quadratures. A rational compression gives a failure control. The proof covers all grid orders analytically. The card specifies expert verification and provides no official checking program.

Text and data CC BY 4.0. Code Apache-2.0.
