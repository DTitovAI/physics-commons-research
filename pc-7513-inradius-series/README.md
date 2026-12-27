# PC-7513 · Partial result on effective two-sided approximation of the sharp inradius constant uniformly over convex domains

**Partial result.** Effective two-sided approximation of the sharp constant for $d\ge 2$, $1<p<q\le\infty$ and $s=1-d/p+d/q>0$, with a truncation bound uniform over bounded open convex domains of arbitrary eccentricity.

For the infimum $I(d,p,q)$, exhaustive finite maximizations yield $u_n^{-p}\le I\le l_n^{-p}$ with explicit width bound $F(d,p,q)2^{-ns}$ in (3). Translation and piecewise affine recovery give uniform control. This is a partial result. No numerical value, improved numerical bound, usable characterization of the sharp constant or extremal shape is obtained for any triple. The scheme is not computationally practical. Already for $(d,p,q)=(2,2,4)$ the first grid has $76801^{1089}-1$ nonzero arrays before the hull test, about $10^{5320}$, and (3) first beats the elementary interval width at $n=32$.

No earlier submission under PC-7513 was found in the comparison. Brasco posed the sharp-constant problem. Colbrook established large-exponent asymptotics and a bound in a supremum-norm regime. Here both sides converge for each fixed admissible triple.

The series (2) telescopes the upper approximations to the reciprocal embedding norm. Computing its coefficients still requires exhaustive maximization. The checks concern small sublists, error estimates and the cost calculation only.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007513/) · [Proof and references](proof.md) · [Internal review](review.md)

Run `python3 -I -B check.py` in this directory with assertions enabled for [finite checks](check.py). See [output](checks.txt). These checks do not verify the entire theorem.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS)

The selected record retains snapshots of the earlier formulation. This revision supersedes those claims.

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, revisions and checks.
