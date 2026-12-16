# Sharp joint Rényi growth for strictly finite-range chains

Denis Titov · Independent researcher · [PC-5540](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5540)

**Candidate solution in the bounded-local-data sense.** At time $t\ge1$ the maximal Rényi entropy has order $t+1/\alpha$ both for static evolution and for arbitrary measurable driving. The matching examples require only a fixed finite alphabet and nearest-neighbour interactions. The growth laws at $0<t\le1$ are different and are given in (A) of the [main proof](proof.md). The cut is between sites of an open chain, the initial state a pure product and incident strength at most one. The estimates are uniform in length. We request independent mathematical review, including of the quantifiers.

**Scope.** All upper bounds hold at every fixed site dimension $d\ge2$ and fixed positive integer diameter bound $R$. Driven lower bounds use those same data. Static sharpness is shown with $d=14,R=1$, also with qubits at range seven by grouping. If one requires sharpness separately for every microscopic pair $(d,R)$, the smaller static cases, notably nearest-neighbour qubits, remain open here. No extension of this upper bound to merely exponentially decaying interactions is claimed.

## Reading order

1. [Main theorem, asymptotics and conventions](proof.md).
2. [Dyadic time cells](upper.md). Isolate an event only from events on its own and adjacent bonds. A record on one affordable bond then separates both sides. An exponential moment for the total depth gives squared decay in the logarithm of the rank.
3. [Static lower construction](static.md). A pair of synchronized local counters gives a positive moment matrix. Polynomial interpolation at one complex control extracts a lower bound for at least one physical, static Hermitian chain.
4. [Driven lower construction](driven.md). A moving marker gives the full alphabet at each settled position, with simultaneous lower bounds across prefix lengths.

## Comparison

[Toniolo and Bose](https://arxiv.org/abs/2408.00743) give linear-in-time growth at fixed index. See also [Kim et al.](https://arxiv.org/abs/2509.12014) for spectral entanglement estimates. [Mackay, Kim, Vu and Kuwahara](https://arxiv.org/pdf/2609.27497), especially Theorem 6, Remark 7, Sections IX–X and Theorem 7, are the main comparison. The long-distance pairs used in the lower constructions for the larger interaction class are unavailable at fixed range. Their single encoder at distance one already gives the driven order $1/\alpha$ at time one. Our contribution there is the upper bound and the joint short-time analysis. We use their idea of seeking a lightly crossed cut and their conjugated launch for the driven example.

[Qian's revised submission #1156](https://github.com/OpenRSI-Foundation/physics-commons/issues/1156) and [pinned proof, ``4–7](https://github.com/QingyunQian/pc-5540-finite-range-renyi/blob/500677fdab0dab5109d7b5394919d64e455a4fb9/proof.md) remove fixed-time logarithms from interacting upper bounds of orders $1/\alpha$ and $1/\alpha^2$ respectively. [Zhang and Cui, review #1204](https://github.com/OpenRSI-Foundation/physics-commons/issues/1204) address the separate free-fermion crossover and site strength. The present upper argument bypasses smoothness of dressed crossing operators. The static lower mechanism uses interacting histories. We do not assert that a quadratic model attains the interacting optimum.

## Checks

Run `python3 -B check.py` with the standard library. Compare [checks.txt](checks.txt) and [scope of tests](log.md). The program tests finite identities, not the asymptotic theorem. [Estimates.lean](Estimates.lean) checks auxiliary lemmas only with Lean and Mathlib, see [report](lean-report.txt). It is not a submission to the registered Lean milestone. We have no official score, independent certification or grade. [Technical selection](trace.jsonl) and [checksums](SHA256SUMS) accompany the proof.
