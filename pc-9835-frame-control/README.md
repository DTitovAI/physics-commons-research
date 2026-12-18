# When does linear XEB certify the sampled circuit?

Denis Titov · Independent researcher

[PC-9835](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9835) · [Proof](proof.md) · [Sources and internal review](review.md) · [Work log](log.md) · [Selected technical record](trace.jsonl)

**Proposed full constructive answer for independent review.** A randomizing suffix of independent Pauli-axis rotations and a final uniform Clifford gives a finite-sample total variation bound for that same circuit. Correlated Pauli faults can occur inside every compilation block under a causal seed condition. Calibration error, circuit exception and shot confidence enter separately. See equations (1)–(3) for the capped score, (11)–(13) for raw linear XEB and robust batches, and Section 4 for physical checks.

The method controls the hidden collision score via a Pauli fourth-moment calculation. An explicit finite-history procedure works on individual circuits without exceptions. The wider collision-controlled class has sharp fourth-power shot scaling if only score values are retained. A single uncontrolled fault can otherwise leave the entire score law unchanged while changing the output distribution by TV $1/2$. Ideal probabilities are assumed available and error-model tests are additional to the score.

**Implementation clarification.** Section 4 specifies when an old frame can be averaged out in the presence of memory. Classical reuse of its label can matter just as coherent reuse can. See [review #2590](https://github.com/OpenRSI-Foundation/physics-commons/issues/2590) and the new two-identity example. The main trajectory hypothesis and bound are unchanged.

## Reproduction

* Run `python3 check.py` from this directory with Python 3.12 and NumPy. See [code](check.py) and [output](checks.txt). Floating-point checks use tolerances. No hardware or network is needed.
* With Lean 4.35.0 and matching Mathlib run `lake env lean Bounds.lean`. [Lemmas](Bounds.lean) and [local report](lean-report.txt) address auxiliary steps. The main result is a written proof.
* Use `shasum -a 256 -c SHA256SUMS` to verify file integrity. The checksums omit the manifest itself.

OpenAI Codex assisted with the development, literature comparison, writing and tests. The linked research record is a selected technical export. No independent review or project grade is claimed.
