# An obstruction at rank three for optical Bell measurements

[Problem 80](https://openrsi.foundation/openrsi-physics/#task-frontier-boosted-bsm-opt) · Partial result for independent mathematical review.

Suppose one Bell label is identified every time it is sent. Restrict the signal columns to outputs touched by either auxiliary photon. If this restriction has rank exactly three, the mean unambiguous success probability is strictly below $5/8$, regardless of the number of vacuum modes. This does not settle rank three without the certain label, or rank four.

* [Argument](proof.md) and [comparison](sources.md). The proof obtains a forced two-port structure and uses an exact four-count tail to control two-path interference.
* [Counts.lean](Counts.lean) proves the scalar count-tail inequality only. With Lean 4.35.0 and Mathlib use `lake env lean Counts.lean` in a configured project. [Local compiler report](lean-report.json).
* Run `python3 -IB check.py` with Python 3.9+ for a [direct expansion](check.py) and compare [checks.txt](checks.txt). All examples are real. The general proof includes complex networks.
* [Development log](log.md), [technical selection](actions.jsonl), [replay](replay.py). Run `python3 -IB replay.py` to verify the recorded file edits. This checks reconstruction only.
