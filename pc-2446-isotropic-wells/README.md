# PC-2446 · Two radial wells in regular isotropic Einstein–Vlasov matter with 2m/r below 0.345

**Proposed full solution.** Must the allowed radial set be connected with only one critical point of the effective potential for every admissible angular momentum in every isotropic equilibrium in the question?

No. I construct two regular isotropic examples, both with $\sup_r 2m(r)/r<69/200$. One has two disjoint allowed radial regions for the same angular momentum. In the other, a maximum separates two minima within one allowed component. Both effects hold for an open interval of angular momenta.

A narrow positive energy bump produces a core with surface compactness above $42/125$, placing its surface inside $6M$. Two rational enclosures check the core. A small positive isotropic tail populates the exterior orbits. Varying its cutoff puts the local maximum either above or below the allowed threshold. The final distribution is positive at every physical energy below its cutoff, and the normalized cutoff is strictly below one.

This answers the unrestricted isotropic question by counterexample. The profile is nonmonotone in energy. The known sufficient compactness bound of 1/3 remains valid. No sharp threshold, dynamical stability claim or result restricted to monotone profiles is asserted.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Two recurrences with exact fractions check the core on 5,888 and 11,776 cells. The exterior comparisons are rational. The small-tail argument is analytic. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-2446](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2446) · [Günther, Rein and Straub, §3.1.1](https://arxiv.org/pdf/2204.10620#page=17) · [Rein, end of §8](https://arxiv.org/pdf/2305.02098#page=60) · [Problem 86, #369](https://github.com/OpenRSI-Foundation/physics-commons/issues/369)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
