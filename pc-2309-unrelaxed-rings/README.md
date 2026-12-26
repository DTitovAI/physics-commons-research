# PC-2309 · Locality before latitude relaxation

**Proposed full solution to [the locality question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002309/).** For the unrelaxed TerracedZonal configuration, the logarithmic energy above the specified baseline equals the sum of the ring stretches plus the weighted jumps with the full seam coefficient, up to $o(N^{2/3})$. In particular its leading coefficient is approximately 0.026225.

[Kabra et al.](https://arxiv.org/abs/2611.15783) give the construction, the shape calculation, the proposed seam cost and the conditional coefficient. The contribution here is the passage from actual repaired populations and exact finite-sphere interactions to their locality formula (A). The proof derives the count and cost estimates it needs, including control of endpoint peels, and includes a derivation of the coefficient. It addresses neither the relaxed configuration nor the true minimum or the approximation guarantee of Smale's seventh problem.

- [Proof](proof.md) · [Internal review](review.md)
- [Work record](log.md) · [Selected technical events](trace.jsonl)
- Run `python3 -I -B check.py` with Python 3.10 or later. [Source](check.py) · [Output](checks.txt) · [Checksums](SHA256SUMS)

The finite comparisons are diagnostic. The asymptotic claim requires mathematical review.
