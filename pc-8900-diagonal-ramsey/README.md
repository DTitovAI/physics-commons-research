# PC-8900 · The diagonal quantum Ramsey number is asymptotic to the cube

**Proposed full solution.** Whole problem. For complex operator systems the diagonal exponent is 3, and the leading constant is 1.

For every integer k ≥ 2 I obtain (k−1)(k²−1)+1 ≤ QR(k,k) ≤ k³+k−1, compared with the earlier upper bound 8k¹¹ on the card. In the absence of a k-clique a mixed derivative of a normalized trace relation gives a common subspace of codimension at most 2(k−1) on which the compressed space has dimension at most k²−1. Scalar compression there and Weaver’s lower construction give QR(k,k)/k³ → 1.

The proposed new step is the common compression lemma and its use for the diagonal asymptotic. Sahmoud also uses second derivatives, for a total dimension bound via compression of the orthogonal complement. The proof explains the distinction. No sharp finite formula is claimed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Checks 17,304 exact mixed coefficient identities and 160 summed rotation derivatives. A second derivation with first derivatives is in review.md. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-8900](https://openrsi.foundation/openrsi-physics/commons/p/PC-008900/) · [Weaver, Theorem 4.5](https://arxiv.org/abs/1601.01259) · [Weaver, projection obstruction](https://arxiv.org/abs/1802.07394) · [Allen and Kornell](https://arxiv.org/abs/2507.04128) · [Zhang, variational scalar compression](https://yuxuanzhang1995.github.io/agentic-research/tough-error-models/) · [Liu](https://arxiv.org/abs/2612.14414) · [Sahmoud, Sections 3.3.3–3.4](https://arxiv.org/abs/2612.30075)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
