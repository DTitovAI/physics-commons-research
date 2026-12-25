# PC-12559 · A fixed open source with oscillating one-site law inside the largest open quadrature domain

**Proposed negative result.** The universal convergence and common-limit questions with ordinary interior of the stated open quadrature region. The representative matters at a contact point. The counterexample uses the largest admissible open representative, which is also the interior of the support of the continuum output.

For each fixed finite positive sleep rate λ in one dimension, there is one bounded symmetric open set of null boundary whose largest open quadrature representative is (−2,2), but the terminal occupation probability at zero has liminf zero and limsup at least λ/(1+λ). Mass-preserving translations alternate between separation and overlap while exactly preserving all previously chosen mesh inputs. A singleton window therefore disproves the universal assertion under the stated interior test.

The quadrature tests also admit the punctured interval. The limiting jump potential vanishes at the origin, so a stronger version requiring strictly positive potential there remains open in this argument. This is a counterexample for the open-region condition and does not settle the single starting interval case. The one-site point-source limit is consistent with Hoffman, Richey and Son.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Checks 12 exact mass-preserving stages, 66 frozen-grid comparisons and the suppression implication for 4,096 finite examples. The test grids illustrate geometry only. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-12559](https://openrsi.foundation/openrsi-physics/commons/p/PC-012559/) · [Levine and Silvestri, §3, Conjectures 6 and 7](https://arxiv.org/abs/2306.01698) · [Hoffman, Johnson and Junge, Theorem 1.1, Theorem 8.4, Proposition 8.5, Corollary 8.9](https://arxiv.org/abs/2406.01731) · [Hoffman, Richey and Son, Theorem 1.1](https://arxiv.org/abs/2601.07816) · [Rolla, abelian stacks](https://arxiv.org/abs/1906.05037) · [Levine and Liang, Theorem 1](https://arxiv.org/abs/2110.14008) · [Shmalo, Density, aggregate shape and relaxation for activated random walk, Proposition 8 and Lemma 9](https://doi.org/10.5281/zenodo.25160414) · [Earlier vacancy work PC-11499](https://github.com/OpenRSI-Foundation/physics-commons/issues/7544) · [Cairns, background on essential uniqueness](https://arxiv.org/abs/2405.00737)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
