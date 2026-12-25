# PC-4058 · Canonical and grand-canonical Riesz jellium have the same bulk limits after the chemical shift

**Proposed full solution.** Both ground energy and free energy for each fixed positive inverse temperature, fixed background and fixed chemical potential throughout the requested sub-Coulomb range. The proof applies to $d\ge3$, $0<s<d$.

With $V=L^d$, background density $\rho$ and chemical potential $\mu$, adding $\mu\rho$ to the grand potential per volume gives the neutral canonical limit. Both limits are finite and independent of shape. I reserve the large-scale part of the positive energy to penalize the squared net charge, then recover the whole bulk value from the other scales. The grand Gibbs law satisfies $\mathbb E(n-\rho V)^2=o(VL^s)$, with an exponential upper bound at volume speed on deviations of size $b\sqrt{VL^s}$ for fixed $b>0$.

Equality at and above the Coulomb exponent was already known. The comparison below it includes the range conjectured after Lewin’s Theorem 24. The companion PC-9466 uses the same bulk lemmas with a different location test. Both manuscripts give the details. No crystallization or claim of priority is made.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks exact inclusion inequalities, the actual-count self correction, smoothed Fourier scaling, Gaussian norms, factorials and conditioning costs. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-4058](https://openrsi.foundation/openrsi-physics/commons/p/PC-004058/) · [Lewin, Theorems 23–24](https://arxiv.org/abs/2202.09240) · [Lee and Rose, Example 2.1 and Theorems 4.1 and 5.4](https://arxiv.org/abs/2612.24325) · [#4419](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419) · [#2298](https://github.com/OpenRSI-Foundation/physics-commons/issues/2298)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
