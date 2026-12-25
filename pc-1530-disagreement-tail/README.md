# PC-1530 · Two-sided exponential bounds for the size of a monomer–dimer disagreement component under edge resampling

**Proposed full solution.** Whole question. Quantitative upper and lower bounds for all stated laws and dimensions and every fixed positive refresh probability, counting both differing edges and changed monomers.

The probability of a component of size at least k decays exponentially in k. Formula (1) gives constants in both directions. Editing the costs around one selected dimer in just its occupying copy preserves the traversal prefix and gives a geometric bound on the number of steps with moderate neighbouring costs. A path count handles exceptional sites. An isolated alternating segment supplies the lower bound.

Krishnan and Ray proved qualitative finiteness and posed the tail question. The two bounds have potentially different exponents. No exact limiting rate or uniformity as the refresh probability tends to zero is claimed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Tests 5,916 prefix deletions, including 928 on cycle traversals, and the domination inequality on a two-point example. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-1530](https://openrsi.foundation/openrsi-physics/commons/p/PC-001530/) · [Krishnan and Ray, Definition 3.1, Theorems 1.1 and 1.3, Question 7.2](https://arxiv.org/abs/2406.13089)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
