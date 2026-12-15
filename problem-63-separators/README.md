# Four-terminal forest covariance through separating vertices

[Problem 63](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation) · Written partial result · Denis Titov

[Manuscript](proof.md) · [Sources and comparison](sources.md) · [Research log](log.md) · [Technical action selection](actions.jsonl)

Test two **disjoint** marked edges. Delete their four endpoints and check each remaining connected component that touched all four. If its left and right attachments can be separated within the piece by one interior vertex, the theorem applies, provided every such component passes. Components touching at most three endpoints are unrestricted. An exact identity gives a nonpositive covariance and detects strictness by a common simple cycle. The general problem is open here.

## Reproduction

Run from this directory with Python 3.9 or later, using the standard library with assertions enabled.

```sh
python3 -IB check.py
python3 -IB algebra.py
python3 -IB replay.py
```

[check.py](check.py) sums actual forest weights independently of the moment formula. It checks [4,240 cases](checks.txt), including zero-covariance cases. [algebra.py](algebra.py) checks the pair and triple formulas by multiaffine interpolation on [819 inputs](algebra.txt). This is a polynomial identity check for equation (3). [replay.py](replay.py) reconstructs the recorded text changes and compares the resulting files without executing the recorded commands.

[Moments.lean](Moments.lean) checks the scalar discriminant, strict parameter bound, product identities and final sign calculation. It does not formalize the full graph argument. Run `lake env lean Moments.lean` with the Mathlib revision in [the report](lean-report.json). These are local checks. The official positive-example target requires a different kind of submission.
