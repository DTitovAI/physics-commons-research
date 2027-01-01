# PC-91677 · The exact quadratic limit for qubit gate conjugation as a Gaussian ball integral

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Section 2 rewrites the exact finite optimization as a radial inclusion probability. Section 3 justifies passage through the maximum. Section 4 gives a finite recipe for any positive ratio. Sections 5–6 give strict bounds, the leading large-ratio constant and a rational example.

## Reproduction

Run from this directory with Python 3.9 or later, assertions enabled.

~~~sh
python3 -IB check.py
~~~

Only the standard library and the supplied [weights](weights.json) are required. The program checks finite spin identities and encloses the infinite optimum at c=1. Its two printed integers have denominator 10^10. The optional [search](search.py) uses NumPy. Its [output](search.txt) includes the trial weights on the last line. Floating-point search differences across machines do not affect the validity of the saved certificate.

## Scope and provenance

The result is for deterministic parallel queries, unrestricted finite memory and global Haar Choi fidelity. The limit is given by a computable variational formula. The numerical enclosure uses an explicit trial law and a separate upper certificate.

[Xiaotian Li, problem proposal #17943](https://github.com/OpenRSI-Foundation/physics-commons/issues/17943) · [Adhikari, Quintino and Studziński, Optimal quantum circuits for multi-copy unitary complex conjugation](https://arxiv.org/abs/2612.18264)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
