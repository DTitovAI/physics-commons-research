# Bulk pressure and Gibbs-state preparation at a free surface

Denis Titov · Independent researcher · [PC-6968](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6968)

**Proposed negative answer for independent review under the card's bulk-density criterion.** A fixed finite-range interaction with identical spins has an analytic limiting pressure and a positive-temperature surface where sublinear-range preparation fails. The global trace distance from all allowed preparations is at least $1/4-o(1)$ in five dimensions and tends to one in six. Classical input correlations are unrestricted. The infinite-lattice interaction is translation invariant, and restriction to the sample leaves one free face carrying the obstruction.

**Conventions matter.** With uniform nontrivial spins, the unnormalized free-energy density has a pole at zero inverse temperature. The example just described uses the pressure, or equivalently the free energy with the infinite-temperature entropy pole removed. Section 6 gives a separate literal variant if one-dimensional inactive sites are permitted. Neither example addresses a condition also excluding surface transitions.

Read the [construction and proof](proof.md), [source comparison and internal review](review.md), [technical log](log.md) and [selected research record](trace.jsonl). The tests cover the switches, the expansion constants, small cubical complexes and a two-qubit measurement.

## Reproduction

* Run `python3 check.py` from this directory with Python 3.12 and NumPy. See [code](check.py) and [output](checks.txt). Floating-point checks use tolerances. No quantum hardware or network is needed.
* With Lean 4.35.0 and matching Mathlib run `lake env lean Bounds.lean`. [Lemmas](Bounds.lean) and [local report](lean-report.txt) address auxiliary steps. The main result is a written proof.
* Use `shasum -a 256 -c SHA256SUMS` to verify file integrity. The checksums omit the manifest itself.

OpenAI Codex assisted with the development, literature comparison, writing and tests. The linked research record is a selected technical export. No independent review or project grade is claimed.
