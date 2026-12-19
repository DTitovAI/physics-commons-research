# PC-90374 · Uniform recovery from folded, unlabeled rainbow angles

Denis Titov · Independent researcher

I obtain a positive answer for the full [profile class](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90374). If the sum of the absolute errors between sorted angle lists tends to zero, the index gap tends uniformly to zero. This includes any maximum error $o(1/N)$, even for profiles changing with $N$. I do not establish recovery at the exact $C/N$ scale.

1. [Proof using two differences and transport](proof.md)
2. [Optical reduction, compactness and uniqueness of the profile from a germ](optics.md)
3. [Arithmetic rigidity of dense approximate matches](separation.md)
4. [Comparison with the proposers and internal audit](review.md)

Run `python3 -B check.py` here with standard Python 3 and compare with [checks.txt](checks.txt). Transport and residue checks use rational arithmetic. The optical expansion test uses floating point. They are diagnostics for parts of the derivation. The problem calls for expert review and has no official automated checker.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [File digests](SHA256SUMS)
