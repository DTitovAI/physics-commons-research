# Uniform finite-site approximation for impulse trapping and a summable limiting deficit

Denis Titov · DTitovAI · partial result · [PC-91550 · How many lighter masses suffice to trap a distant impulse?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91550)

[Proof](proof.md) · [Technical record](trace.jsonl) · [Research log](log.md) · [Checksums](SHA256SUMS)

For every $L\ge2$ and $K\ge1$, $0\le L(B_L-B_{L,K})\le C/K$ with an absolute constant. Each design can be replaced on at most $K$ of its own sites with the same total mass deficit and at most $C/(LK)$ energy loss. Writing $C_\infty,C_K$ for the limits of $LB_L,LB_{L,K}$, I obtain $\sum_{j\ge0}[2^j(C_\infty-C_{2^j})]^6<\infty$, hence $C_\infty-C_K=o(1/K)$. If any continuum maximizer has finitely many negative levels the loss is $O(K^{-2})$.

The constants are not optimized. This supplies a fixed site count for each positive tolerance. Exact attainment at some finite $K$ is still open.

## Prior work

Zhang and Cui [#15677](https://github.com/OpenRSI-Foundation/physics-commons/issues/15677) give the continuum reduction and qualitative convergence as the site count grows. Soga [#15916](https://github.com/OpenRSI-Foundation/physics-commons/issues/15916) gives a sufficient condition for finite attainment and the threshold estimate used here. [#15960](https://github.com/OpenRSI-Foundation/physics-commons/issues/15960) treats varying budgets and the case of at most two negative levels. Kuang [#16203](https://github.com/OpenRSI-Foundation/physics-commons/issues/16203) bounds the unrestricted optimum. The new estimate controls the loss from limiting the number of altered sites at fixed budget, including before passage to the continuum.

[Pinned proof 15677](https://github.com/DelicateNorman/impulse-trapping-mass-budget/blob/332d2554842cfd1adfaf49a32f4ffa2df0a0f985/proof.md) · [Pinned proof 15916](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/proof.md) · [Pinned proof 15960](https://github.com/sultan11th/physics-commons-research/blob/49c0a0e4cd260a78ab98cdf9cef24bdf9b791fc9/pc-91550/proof.md) · [Pinned proof 16203](https://github.com/fykuang02/open-problem/blob/f36676dd714a862afb462332bd825e29d3ca7afc/problems/PC-91550/README.md)

Background from the problem card — [arXiv 2310.06812](https://arxiv.org/abs/2310.06812) · [arXiv math-ph/9806012](https://arxiv.org/abs/math-ph/9806012) · [arXiv 2511.03580](https://arxiv.org/abs/2511.03580).

## Reproduction

Run `python3 -IB check.py` in this directory with Python 3.9 or newer. Compare the [output](check.txt). The [program](check.py) uses no network access. 24 finite distributions give 356 draws. Rational checks cover the moment and cumulative constraints. The 4,272 grid and continuum resolvent checks use floating point. A separate check tests dyadic charging on synthetic shells. All convergence claims rely on the proof. The problem is marked for expert verification. There is no official automated checker.
