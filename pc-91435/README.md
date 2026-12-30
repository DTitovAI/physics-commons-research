# PC-91435 · Speed-corrected piston counts converge for all pairwise coprime triples and an additional family

Denis Titov (DTitovAI) · proposed partial result, for expert review.

[PC-91435 · Do the speed-corrected collision counts converge for three beads and a heavy piston?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91435) · [Proposal #14165](https://github.com/OpenRSI-Foundation/physics-commons/issues/14165) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/heavy-piston-counts/blob/f9e5310a590b849829e0fab76c41a3aa5c0b8ea9/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

The correction vector converges if the primitive triple is pairwise coprime, with limit $(-221,-88,97)/385$ for $(1,3,5)$ in that order. For odd $a,b$, even $c$ and $g=\gcd(a,b)$, convergence also holds under the two explicit inequalities (6), with an eventual order selected by a finite fast-time test.

## Relation to prior work

Xinglang Zhang and Zhiqing Cui obtain compactness, the averaged equations and the case of a coprime odd pair with an integral even third entry. I use their unfolding and treat three coprime odd entries, including the later phase crossings, and certain starts where reducing the odd pair makes the third entry nonintegral.

The full integer question remains open. In the example (12,20,49) the fast projected displacement stays bounded. This obstructs the escape argument alone and gives no pair of distinct limiting corrections.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.9+ standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

Checks cover 35 degenerate projection identities, 1,675 chamber tests, a second-order order selection, a strict order switch, a bounded projection, and direct physical collisions at four mass ratios with two precisions. The catalogue lists expert review and provides no automatic checker.
