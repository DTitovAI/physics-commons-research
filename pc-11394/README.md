# PC-11394 · A minimal Cantor remnant with the original rotation vector after breakup of a separating two-torus

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011394/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** Yes. A jointly C¹ family with zero net volume flux has a rotating torus up to the threshold and no invariant torus separating the two ends for any sufficiently small positive parameter. A minimal invariant Cantor set converges to the old torus in Hausdorff distance, retains its fixed Diophantine rotation vector and has bounded deviations for every orbit. A localized vertical kick vanishes on the retained set. A weighted flux identity for the lower component of any candidate separator contradicts the kick at one of two adjacent harmonics, including their transition. Other continuations give a minimal set with circle components or exclude the original vector entirely.

This answers the possibility question in the card. The example uses compact-open C¹ dependence on the noncompact cylinder, with a frequency curve degenerating at the threshold. No generic law, assertion about an analytic standard family, classification of all remnants or result about transport in a specific KAM bubble is claimed.

## Sources

[Meiss, Questions VIII](https://arxiv.org/pdf/1501.04364#page=16) · [Meiss on destruction of tori](https://arxiv.org/pdf/1103.0050) · [Fox and Meiss on invariant tori](https://arxiv.org/pdf/1309.7226) · [Meiss, Miguel, Simó and Vieiro, §6](https://arxiv.org/pdf/1802.10484#page=25) · [Meiss and Sander on numerical thresholds](https://arxiv.org/abs/2106.15024) · [bochencs, pinned PC-11393 proof](https://github.com/bochencs/pc11393-higher-dim-symplectic-torus-remnants/blob/a649b31d9f2122249680d775ea35967961bc6964/PROOF.md)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). Tests include 343 determinant evaluations, 13 finite versions of the balance identity, 301 gap-ratio cases and five adjacent-frequency weights. They illustrate identities and check the arithmetic. The infinite construction and exclusion of all separators are proved in the text.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.
