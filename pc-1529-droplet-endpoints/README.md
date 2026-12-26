# PC-1529 · A forced monomer switch changes only finitely many items

**Proposed full solution.** The whole disagreement path has a tight length distribution uniformly in the torus side. A threshold tie can be counted in either of two coordinates with unit Jacobian. A path has only two changed monomers, so counting from edges bounds the typical part of a vertex-started path. Translating every edge incident to the origin handles even a threshold below the support of the density.

The conclusion holds in every specified joint limit. No unweighted mean length bound is asserted for general densities.

[Proof and sources](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` from this folder with Python 3.9 or later. [Expected output](checks.txt). Finite tests are supplementary. The catalogue calls for expert review.
