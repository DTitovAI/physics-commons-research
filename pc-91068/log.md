# PC-91068 · Work log

27 December 2026 UTC. Selected technical notes and reproduced outputs accompany this log in [trace.jsonl](trace.jsonl).

## Target and prior result

The minimum over unrestricted orientations, including multiple instruments at a site. The two cases addressed are 17 and 18 instruments. The observable is the specified timing-only quadratic response.

[Proposal #9467](https://github.com/OpenRSI-Foundation/physics-commons/issues/9467) by Xinglang Zhang and Zhiqing Cui gives 17 ≤ N ≤ 24 and solves the tetrahedrally invariant class. I use their moment reduction and their 24-site upper bound. I found no earlier solution by identifier in the checked catalogue, register or open and closed submission texts.

## Derivation and tests

I decomposed the measured covariance into two rank-five pieces and a rank-seven piece, then imposed the exact complement constraint on pairs. Numerical linear programs suggested the integer coefficients. I added degree-seven and degree-nine positive kernels to get a strict certificate at 18. A trial with higher-rank complements did not give a certificate at 19 or 20.

The initial interpolation idea used endpoints. A denominator can vanish on an inactive chart at such a point. Using interior nodes makes evaluation safe and the resulting polynomial is verified on the entire closed square. The finite grid used in discovery has no role in the final bound.

Reproduction commands used for the final pass are `python3 -I -B check.py` and `python3 -I -B crosscheck.py`. Both ran in the directory of the proof.

```text
17 diagonal excess 107929/15
eliminate x leaves, depth (38, 7)
eliminate y leaves, depth (636, 25)
18 diagonal excess 38258/5
eliminate x leaves, depth (41, 9)
eliminate y leaves, depth (43, 9)
Direct tensor identities: 38
17 swap 0 second grid 22 x 5, reverse split leaves 72
17 swap 1 second grid 22 x 5, reverse split leaves 1234
18 swap 0 second grid 22 x 5, reverse split leaves 69
18 swap 1 second grid 22 x 5, reverse split leaves 73
```

The exact diagonal excesses are 107929/15 and 38258/5. Subdivision gives 38, 636, 41, 43 leaves. A second implementation checks direct tensor formulas, polynomial interpolation on a different grid and the reversed subdivision order.

## Decision

No symmetry is assumed. The proof excludes two sizes and does not decide any size between 19 and 23. The original upper construction is credited to the proposers. The submission is a partial result. The scope was checked against the expert-verification card and the pinned [sources](README.md). Verification here is internal.

## Revision to the original submission

Re-derived the missing fifth-moment terms and reproduced the sign failures at coincident sites. Replaced the row for 17 using [Schuture’s correction and replacement certificate](https://github.com/OpenRSI-Foundation/physics-commons/issues/11012#issuecomment-8213203681). Exact subdivision gave 34 and 54 leaves, and the second grid and reverse subdivision passed. Removed the claim at 18.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
