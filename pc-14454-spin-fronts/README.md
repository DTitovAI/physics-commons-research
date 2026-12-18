# What determines a ballistic front?

Denis Titov · Independent researcher · [PC-14454](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14454)

**Proposed negative universality result and partial classification.** The same finite spectra can accompany different front exponents at identical speed and identical local Pauli probes. For a scalar hopping band represented by a finite-range spin chain, the order of a velocity maximum determines the exterior exponent. The profile with a unique maximum follows from a parity determinant. A separate fixed circuit has a well-defined ray rate with a logarithmic correction and width proportional to $\sqrt{t\log t}$.

Read [the proof](proof.md), especially Sections 4–8 for the translation-invariant family and Section 11 for the circuit. [Prior work and internal review](review.md) distinguish these claims from known single-particle and domain-wall results. General interacting dynamics remain outside the classification.

## Reproduction

Run `python3 -I check.py` here with Python 3.10 or later and NumPy. Local run with Python 3.12.14 and NumPy 2.3.5. Compare [checks.txt](checks.txt), allowing for numerical rounding. No input files, network access or random draws are required. The code checks polynomial identities, small spin chains, finite quadratures and the circuit by sector enumeration. These finite diagnostics do not certify the asymptotics.

In Lean 4.35.0 with Mathlib, run `lake env lean Bounds.lean`. [Auxiliary identities](Bounds.lean) and [report](lean-report.txt) cover selected algebra only. The problem has no automatic verifier and requires expert assessment.

[Technical log](log.md) · [Selected technical actions](trace.jsonl) · [Checksums](SHA256SUMS)
