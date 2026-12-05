# Reproducing the restricted result for PC-409

Physics Commons acknowledged this issue for written review. The following computations are the submitter’s replays of OpenPhysics-Bench at revision `c8eaa2a1b604f4106a012d66f660644cbb6a8568`. An authorized reviewer can obtain the files at the pinned revision, retaining the verifier directory layout. [Pinned verifier, rules and reference](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000409/tests/verifier) · [Task statement at the same revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000409/environment/task)

SHA-256 fingerprints for the locally replayed inputs:

- `check.py` — `76f4da61b5bf38316f8ed7a8250d38678a18f8160d57d1b68e1ef055a0880b31`
- `records.json` — `69b75eeb26fbe7ec95738b09cb0f2daae4ca7f6030ba2bbcac37443fc2f61444`
- `bulk_proof.py` — `bf6aa8cc69ed6f4b2cf1f28d8ea0ad635db07aa81640ec34ec2b8d64365c9109`

Run from this material directory, setting `VERIFY` to the recovered `tests/verifier` directory. The final line gives the benchmark’s verdict for the submitted certificate or model.

```sh
python "$VERIFY/check.py" submission
```

The main certificate returns 376280 ticks (A/L3 in this replay). For the independent second window run `python "$VERIFY/check.py" supplemental/upper-window`; it gives 203850 ticks. Each tick is one millionth of a hopping-frequency unit. The estimates 376388 and 108 follow from the analytic obstruction and the integer endpoint rules in the proof.
