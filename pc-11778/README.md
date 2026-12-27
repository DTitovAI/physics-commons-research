# PC-11778 · The sharp reversible figure-eight constant on a three-punctured sphere is sqrt(4 pi / 3)

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011778/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** The optimal constant is $\sqrt{4\pi/3}$, strictly below $\sqrt{3\pi/2}$. On the three-fold torus cover, the stable norm retains the order-three symmetry, so reversibility forces a regular hexagon in the unit co-disc and the lifted area is at least $9/(4\pi)$ times the squared systole. A hexagonal model with complete ends approaches equality, and normalized stable co-discs of near-extremizing capped covers converge to that hexagon.

The proof uses the Finsler projection step of Jabbour and Sabourau, Section 5 and Remark 5.4. An extra intersection proof is supplied for strongly convex metrics. The shape statement concerns stable co-discs for the indicated markings and caps. No classification of all original metrics is claimed.

## Sources

[Jabbour and Sabourau, §§1–5](https://ems.press/content/serial-article-files/39032) · [Balacheff and Gil Moreno de Mora, §§3–5](https://ems.press/content/serial-article-files/48631) · [Sabourau, Lemma 7.1](https://arxiv.org/pdf/0907.2223)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The first script tests lattice data and affine lifts. The second computes polars using intersections of half-planes and tests independent controls. The decimal values use floating-point pi. Finite tests supplement the exact arguments in the proof.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.
