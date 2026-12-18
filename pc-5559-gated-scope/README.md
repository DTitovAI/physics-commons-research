# Exponential storage with a controller-gated barrier of three

Denis Titov · Independent researcher

[PC-5559](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5559) · [Proof](proof.md) · [Sources and stress tests](review.md) · [Log](log.md) · [Selected technical record](trace.jsonl)

**Partial result for a specific bath.** The data couplings that cross the four chosen logical representatives are single-edge Pauli flips multiplied by local projectors on the corresponding controller. The barrier 3 counts only the transitions permitted by those gates. The ordinary single-qubit Pauli barrier of this Hamiltonian is 2. The exponentially slow step is escape from the decorated controller chains. The toric code supplies the encoding and paths, while the slowdown is kinetic. With unconditional single-edge Pauli noise this construction loses the exponential lifetime. The general question for that noise remains open here.

A square toric memory with $8L$ extra qubits, a stabilizer Hamiltonian and an ergodic Davies bath has minimum allowed logical barrier 3. For fixed positive inverse temperature $\beta$, the optimal time to a fixed diamond error in $(0,1)$ is $(1+e^{-\beta})^{L+o(L)}$. The decoder needs no trajectory. The proof combines a first-exit estimate from the ground state with a comparison restricted to logical translations.

Each transition flips one qubit. Some bath operators condition that flip on a bounded neighborhood. The same Hamiltonian and path admit a different local bath with a polynomial upper bound. The result does not imply robust passive protection against arbitrary additional noise.

## Reproduction

* Run `python3 -B check.py` with Python 3.9 or newer, standard library only. Compare with [checks.txt](checks.txt). The finite checks test controller connectivity, exit edges, energy changes, weighted path loads, the two logical Pauli pairs and exact small exit-time equations.
* In a Lean 4.35.0 environment with matching Mathlib run `lake env lean Bounds.lean`. See [Bounds.lean](Bounds.lean) and [lean-report.txt](lean-report.txt) for the auxiliary counting and scalar statements. The full theorem requires review of the written proof.
* Verify the files with `shasum -a 256 -c SHA256SUMS`. No official checking program is specified for the card.

Developed with OpenAI Codex. The record is a selection of technical events with UTC timestamps. Search outputs are restricted to identifiers matching the source comparison. The final text supersedes intermediate versions.
