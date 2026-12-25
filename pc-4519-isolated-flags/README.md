# PC-4519 · Depth-one counterexample to Metropolis mixing after optimal stabilizer sparsification

**Proposed full solution.** The counterexample alternative for general bounded-arity constant-depth circuits at the permitted ceiling budget. The problem allows examples outside QAOA.

For every fixed radius $R\ge 1$ and fixed accuracy $\delta>0$, the support is disconnected with probability tending to one. Take $m$ disjoint copies of the four-qubit gate

$$
 U=(3I+i X\otimes H^{\otimes 3})/\sqrt{10}.
$$

The two terms carry disjoint flag sectors. The minimum coefficient one-norm squared is $(8/5)^m$. The witness on binary affine supports forces the same random signed terms for **every** minimizing stabilizer expansion. With $k=\lceil (8/5)^m/\delta^2\rceil$ draws, the first flag is isolated and occurs only once with probability tending to one. A start there has total variation distance at least $1-1/k$ for all times. This also works with $m$ times as many samples, when the actual state error tends to zero in probability.

At the ceiling budget the total target mass of singleton isolated flags converges in probability to $\delta^2/(1+\delta^2)$. The exact product law mixes in polynomial time. Section 6 gives a separate limiting connectivity probability at exponentially larger budgets.

The claim concerns worst-case starts and the allowed independent sampling procedure. Padding by idle qubits also gives a family with polynomial sample count. No failure is claimed for all larger budgets, alternative algorithms or the specific QAOA instance class. The high-budget connectivity limit alone says nothing about mixing time in that window.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks all 307 affine supports of a block, enumerates small independent samples exactly and evaluates finite isolation and layer formulas. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-4519](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4519) · [Bravyi et al., section 4.2](https://arxiv.org/abs/1808.00128) · [Bravyi, Gosset and Liu](https://arxiv.org/abs/2112.08499) · [Koch](https://arxiv.org/abs/2611.06119) · [Stabilizer extent is not multiplicative](https://arxiv.org/abs/2007.04363)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
