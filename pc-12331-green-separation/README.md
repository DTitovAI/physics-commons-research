# PC-12331 · Uniform separation at the natural scale for every exponential Green-energy minimizer

**Proposed full solution.** The quantitative separation question in Problem 7.1.6, for all global minimizers on every connected compact Riemann surface with smooth positive probability area and any smooth Riemannian metric, for fixed $\beta>0$ and all $N\ge2$. Repetitions are allowed in the optimization.

All distinct indices in a minimizing tuple satisfy $d(w_i,w_j)\ge c/\sqrt N$. Phase variation and localized removal give a uniform maximum bound for the normalized divisor section. Its initial sublevel estimate has power $\min(\beta,2)$. For small exponents a second phase estimate uses only strictly integrable negative moments and raises this power by $\beta/2$ at each step until it reaches two. An area comparison then bounds the derivative at every zero from below, excluding near-collisions by a uniform Taylor estimate. Compactness and the fixed-degree collision theorem treat the remaining bounded degrees.

No covering bound is assumed. No uniformity as the exponent tends to zero, sharp constant or classification of the limiting configurations is claimed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script tests the power iteration with rational arithmetic and samples the phase inequality and local zero-collision models. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-12331](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12331) · [Hedenmalm and Xie, exponential Green energies, §7.1 and §8.1](https://arxiv.org/abs/2610.15004) · [Hedenmalm and Xie, uniform Green packing](https://arxiv.org/abs/2610.14990)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated. For the Green-energy work the shared technical excerpts include both companion arguments.
