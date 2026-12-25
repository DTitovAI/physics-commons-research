# PC-14287 · Two Gibbs laws at the same activity for every sufficiently large radius in hyperbolic 3-space, with first threshold asymptotic to e per exclusion volume

**Proposed full solution.** For every sufficiently large finite radius in curvature −1, the proposed construction gives two distinct hard-sphere Gibbs laws at one and the same finite, positive and spatially constant activity. The laws can break isometry invariance.

Let V be the volume of a ball of radius 2r. For each positive tolerance and all sufficiently large real r, the product of V with an activity exhibiting nonuniqueness lies between e and e plus the tolerance. Uniqueness below e in these units then gives a limit of e for V times the infimum activity of nonuniqueness. I prescribe intensity in finite volumes and estimate the inverse response by cancelling path cuts. The resulting error bound is uniform in the domain. A periodic profile in log height, with adjustable mean and phase increment, then produces a constant activity. A dilation gives a second law with a different intensity.

This concerns the first possible nonuniqueness, without assuming monotonicity. It does not prove high-activity coexistence, distinct invariant phases or a Euclidean phase transition. The central checks are the uniform inverse estimate in Sections 3–5 and the two-parameter argument in Sections 6–7.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks cut cancellation against two finite inverse formulas, an auxiliary covariance identity and the linear Fourier signs at sample parameters. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-14287](https://openrsi.foundation/openrsi-physics/commons/p/PC-014287/) · [Bowen, Michelen and Perkins](https://arxiv.org/abs/2607.23873) · [Michelen and Perkins on recursion](https://arxiv.org/abs/2008.00972) · [connective constants](https://arxiv.org/abs/2109.01094) · [Göbel et al.](https://arxiv.org/abs/2606.28009) · [Jansen, Kuna and Tsagkarogiannis on virial inversion](https://arxiv.org/abs/1906.02322)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
