# A one-photon test and a collision correction for controlled sign

[Problem 93](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-cz-3photons) · Partial result for independent mathematical review.

* For any allowed gate we obtain $P\le1/5$. This improves the $2/9$ comparison in [#807](https://github.com/OpenRSI-Foundation/physics-commons/issues/807). A separate, smaller, earlier self-reported estimate is discussed in the [comparison](sources.md).
* If the largest two singular values of the click-by-helper block have product at most $1/4$, we obtain $P\le19228225/268435456<2/27$. The proof also gives a circuit-specific test using the heralded one-data-photon transformation. No universal $2/27$ proof or new gate is claimed.

[Proof](proof.md) · [Development log](log.md) · [Technical selection](actions.jsonl).

From this directory with Python 3.9+ and the standard library run

```sh
python3 -IB check.py
python3 -IB audit.py
python3 -IB replay.py
```

[check.py](check.py) implements the Bernstein certificate. [audit.py](audit.py) reproduces the one-fifth test using a separate enumeration and positive polynomial substitutions. Compare [checks.txt](checks.txt) and [audit.txt](audit.txt). [replay.py](replay.py) checks file history only.

* With Lean 4.35.0 in a Mathlib project use `lake env lean Frontier.lean` to check the [scalar endpoints](Frontier.lean). [Compiler report](lean-report.json).
* The optional [diagnostics](diagnostics.py) use NumPy and floating point. Run `python3 -IB diagnostics.py` and compare [diagnostics.txt](diagnostics.txt). This checks identities on samples, including a known $1/16$ circuit. Only the analytical proof and exact finite reductions are used for the inequalities.
