# PC-2821 · Near-best spherical separation forces local triangular order and o(n²) critical energy excess

**Proposed full solution.** Both questions for every sequence with the stated chord separation, with local matching up to rotations and vanishing positional error. Pair counts are ordered.

For relative spacing loss $\epsilon_n\to0$ from $a_n=\sqrt{8\pi/(\sqrt3 n)}$, the rescaled pattern at a fraction $1-o(1)$ of sites approaches the unit triangular lattice on every fixed window. If $\epsilon_n\log n\to0$, the excess over the minimum inverse-square energy is $o(n^2)$, so both conclusions hold for the prescribed absolute error $O(n^{-2/3})$. For every $b>0$, allowing relative loss $b/\log n$ permits a sequence with lower limiting excess divided by $n^2$ at least $b/128$.

The local rotations depend on the site. Matching allows vanishing errors at window boundaries. The rate is sharp in order for the energy guarantee. No optimality of the example coefficient is claimed. The proof shares its planar Gaussian lemma with my companion PC-9153 submission and includes the full argument.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks geometric formulas, Poisson summation, Gaussian integrals, ordered normalization and empty-cap comparisons, including a failed finite-size assumption as a negative control. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-2821](https://openrsi.foundation/openrsi-physics/commons/p/PC-002821/) · [Steinerberger](https://arxiv.org/abs/2607.08049) · [Zhang](https://hexagonmath.org/pdf/2612.00494v1) · [OpenAI, Universal optimality of the triangular lattice, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf) · [Next-order energies on spheres](https://raw.githubusercontent.com/KitaKen1/riesz-energy-spheres/d539850b0e90165c6a51d5e01f88c71dce2f69ea/PDF/riesz-energy-spheres.pdf) · [#1249](https://github.com/OpenRSI-Foundation/physics-commons/issues/1249) · [#4422](https://github.com/OpenRSI-Foundation/physics-commons/issues/4422) · [#4425](https://github.com/OpenRSI-Foundation/physics-commons/issues/4425)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
