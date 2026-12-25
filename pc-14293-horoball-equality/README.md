# PC-14293 · Equality in the invariant horoball packing bound forces a periodic orbit in hyperbolic 3-space

**Proposed full solution.** The invariant-law form of Question 64 in Bowen, Michelen and Perkins. The proposed proof covers every ergodic invariant law at the Böröczky–Florian density and also drops ergodicity.

Truncate the signed-distance cell at squared height 2/3 after normalizing one member. A planar disk and chord inequality compares each projected piece with the regular ideal tetrahedron. An invariant volume transport forces equality at every member almost surely. This gives the unit triangular lattice of tangent neighbors on every normalized horosphere. Propagation across tangent triples gives a single unmarked orbit and a discrete stabilizer of finite covolume.

The orbit statement forgets any chosen background tiles, vertex types and labels. Section 7 tests the apparent conflict with a two-size tetrahedral arrangement. The result does not concern arbitrary individual packings with informal asymptotic density, or continuity from finite radii.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script tests the local inequalities on rational inputs, rigorously brackets the comparison constant by a positive series, and checks a finite patch of the refined lattice. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-14293](https://openrsi.foundation/openrsi-physics/commons/p/PC-014293/) · [Bowen, Michelen and Perkins](https://arxiv.org/abs/2607.23873) · [Kozma and Szirmai on asymptotic Coxeter tilings](https://arxiv.org/abs/1007.0722) · [Koszul-type tilings, abstract](https://doi.org/10.1007/s10474-026-01581-3) · [Fejes Tóth, Fejes Tóth and Kuperberg](https://arxiv.org/abs/2202.10797)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
