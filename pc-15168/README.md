# PC-15168 · Four faces per vertex can give two solid arrangements

**Proposed full solution to both questions, by counterexample.** In the hyperbolic plane take a regular tiling by right-angled polygons with at least 10,000 sides and four faces meeting at each vertex. Every finite rearrangement preserving the incircle packing must leave all center positions unchanged. The corresponding statement holds separately for the circumdisk covering, even allowing coincidences. The bound 10,000 is sufficient. Its optimality is not claimed.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015168/) · [Proof](proof.md) · [Adversarial checks and second counting argument](review.md)

The packing proof counts forbidden overlaps across two separated sets. In the covering proof, the new centers can cluster, so we count the union of their possible directions from the old centers. Approaching a shared vertex from inside the missing face forces coverage by a new disk.

The proof is analytic. Run `python3 -I -B check.py` from this directory for scalar and geometric checks with the standard library. [Output](checks.txt) · [Work log](log.md) · [Selected technical events](trace.jsonl) · [SHA-256 checksums](SHA256SUMS)

This is a proposal for mathematical review. The site specifies expert verification. No automated verdict or independent endorsement is claimed.
