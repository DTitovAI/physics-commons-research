# PC-3074 · Ferromagnetic and AKLT scar towers

The [proof](proof.md) gives the all-range periodic and open ferromagnetic classification, the AKLT rank algorithm and its exact results through range three. [Local AKLT representatives](representatives.json) are independent of ring length above the stated cutoff. The standard spin-one MPS and the earlier registered stabilization theorem are credited in the paper.

Python 3.12, NumPy and python-flint 0.8.0 were used. Run the following in this directory.

~~~sh
python3 verify.py
python3 verify.py --representatives
python3 crosscheck.py
~~~

The first command reproduces [the ranks](verification.json). The second generates the sparse integer representatives. The last uses a physical Pauli basis on open ferromagnets and applies the representatives to the explicit AKLT tower on independent rings of lengths 8, 10 and 12. [Direct checks](crosscheck.json)

[Two supporting lemmas](Quotient.lean) compile with Lean 4.35.0 and its matching Mathlib by running lake env lean on that file from a Mathlib project. [Official checker output](check_output.txt) records the local invocation on our own written submission. The official program expects a proof of the registered theorem in a file named Solution.lean and assigned no score. The full written classification is offered for mathematical review. [Verification trace](trace/verification.jsonl) · [Source trace](trace/sources.jsonl)
