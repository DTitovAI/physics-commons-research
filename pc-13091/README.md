# PC-13091 · Two moment conditions for Paz's bound

Denis Titov · Independent researcher · **Partial result**

For $n=2m$, one generator has $m$ distinct eigenvalues on two-dimensional blocks. The [main theorem](proof.md) proves the cumulative bound $2n-2$ for generating pairs with adjugate symmetry, a nonvanishing spectral overlap test and skew moment nullity at most one. Unique shortest paths with invertible edge blocks and successive degree-two deletion down to at most four vertices suffice. There are examples for arbitrarily large even sizes.

The [local criterion](examples.md) also handles generators without adjugate symmetry and allows an arbitrarily dense region beyond a particular triangle. It requires an obstruction for every starting block. The same file gives a precise limitation on inferring too much from one eigenbranch.

**Method.** In a hypothetical failure of the bound, a trace functional excludes rank one at word cost $n$. Sandwiching words of cost at most two between rank-two projectors yields two equations with weights $1$ and $\lambda$. On a graph they can force a common invariant line, contradicting generation.

**Scope.** The [original problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013091/) concerns every generating family in every size. This work does not prove the unrestricted conjecture or determine the actual worst length within either subclass. For the source of rank exclusion and the degree restriction see [Vorotnikov et al., Lemma 7.2 and Proposition 7.1](https://arxiv.org/pdf/2612.41381v1#page=16). More references are in Section 5 of the proof.

## Reproduction

Use Python 3.9 or later, standard library only, in this folder.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

Compare the combined output with [checks.txt](checks.txt). The first program checks block and graph calculations over the rationals. The second computes word spans directly by modular elimination. Both are internal tests. The card indicates expert verification and provides no official checker.

[Review](review.md) · [Work log](log.md) · [Selected technical record](trace.jsonl) · [File digests](SHA256SUMS).
