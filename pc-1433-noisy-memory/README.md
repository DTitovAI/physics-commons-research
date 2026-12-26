# PC-1433 · A noise threshold for a one-qubit feedback memory

A thermal qubit undergoes two angle-limited exchange contacts separated by a fixed noisy interval. We optimize its ground probability after contact two. A coherent controller can process its one qubit throughout mandatory amplitude damping, with no bypass. The classical controller can use every POVM, a perfect record, arbitrary qubit preparation and adaptive read strength. Both have the same plant actuators.

[Equations (1) and (2)](proof.md) give both optima, the signed advantage and its unique zero. The optimal measurement uses two equatorial outcomes. No extra dissipative control is required on the coherent side when the plant has no added dephasing. For fixed angles and phase corrections only, the advantage can instead change sign twice.

This is a proposed full solution for the specified finite-round task. These formulas do not claim general steady-state or hardware thresholds.

* [Proof and references](proof.md) · [internal review](review.md) · [research record](log.md)
* Run `python3 -I -B check.py` with Python 3 and no third-party packages. [Code](check.py) · [output](checks.txt)
* [Selected technical events](trace.jsonl) · [checksums](SHA256SUMS)

Independent review is pending.
