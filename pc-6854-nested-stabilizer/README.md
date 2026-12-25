# PC-6854 · A nested hyperbolic stabilizer family with a threshold and disjointness at most 16 after initialization

**Proposed partial result.** The necessity question is answered negatively under the tiling definition on the card. This particular family also excludes universal unitary local-noise-preserving gates. Whether some other family admits such a universal set remains open here.

On a regular {5,4} hyperbolic tiling I construct a one-logical-qubit family with decoding failure tending to zero at every boundary noise rate p < 2⁻³² and D ≤ 16 after finite initialization. A conditional counting argument selects increasing Clifford encodings with distance control at every gate cut. A small-block phase and a large-block flip force every fixed bounded-spread logical unitary to preserve the logical Z axis.

The construction uses site-dependent tensors, cycle bonds and many idle boundary qubits. It gives a finite but costly prescription, with no perfect-tensor assumption, efficient construction or noisy-circuit threshold claimed. The gate statement uses the unitary convention of Webster et al., Corollary 1. Section 6 specifies an extension with an additional effective noise assumption.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

Checks counting inequalities, Pauli pullbacks in small codes, corona counts and the CNOT contraction. The large initial search is justified by proof and is not run. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-6854](https://openrsi.foundation/openrsi-physics/commons/p/PC-006854/) · [Webster et al., Sec. II.B](https://doi.org/10.1103/PhysRevResearch.4.013092) · [Jochym-O’Connor et al.](https://arxiv.org/abs/1710.07256) · [Cree et al.](https://arxiv.org/abs/2103.13404) · [Steinberg et al.](https://arxiv.org/abs/2504.10386) · [Dua et al.](https://arxiv.org/abs/2610.06730)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
