# Exact atomic convexity through the sixth shell at sufficiently large charge

**Partial result for [Problem 52](https://openrsi.foundation/openrsi-physics/#task-frontier-atomic-convexity).** For 1 through 182 electrons and nuclear charge at least 10¹³, the exact second difference is strictly positive in the nonrelativistic point-nucleus model. This covers three additional entire shells. The required charge is very large. It leaves neutral lithium and the general conjecture open.

- [Proof and arithmetic conventions](proof.md) · [Sources and limits](sources.md)
- Run `python3 -IB check.py` in this directory with Python 3.9 or newer. It reads six integer witness files with the standard library, computes the integrals via [alternate.py](alternate.py) and verifies all 188 witness rows and 176 interior curvatures. [Output](alternate.txt)
- Run `python3 -IB check.py --original` for the second evaluation via [integrals.py](integrals.py). [Output](checks.txt)
- Run `python3 -IB angular.py` for additional angular identities and filled-shell trace comparisons. [Output](angular.txt)
- The optional [proposal code](propose.py) was tested on Python 3.12 with NumPy 2.3.5, SciPy 1.18.1 and Clarabel 0.11.1. For example, `python -B propose.py 4` searches shell four and checks the resulting witnesses before writing candidate4.json. This requires an unused output name. The supplied witnesses suffice for verification.
- [Energy.lean](Energy.lean) contains auxiliary scalar inequalities for the full-space reduction. Run `lake env lean Energy.lean` with the Lean and Mathlib versions in [lean-report.json](lean-report.json). The physical proof is written and the shell certificate is verified in Python.
- [Work record](log.md) · [Selected technical development](actions.jsonl) · [Version replay](replay.py). Run `python3 -IB replay.py` for local version checks.

Independent mathematical review requested.
