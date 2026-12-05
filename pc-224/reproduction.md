# Reproducing the restricted result for PC-224

Physics Commons acknowledged this issue for written review. The following computations are the submitter’s replays of OpenPhysics-Bench at revision `c8eaa2a1b604f4106a012d66f660644cbb6a8568`. An authorized reviewer can obtain the files at the pinned revision, retaining the verifier directory layout. [Pinned verifier, rules and reference](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000224/tests/verifier) · [Task statement at the same revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000224/environment/task)

SHA-256 fingerprints for the locally replayed inputs:

- `check.py` — `4bbfa0f1dedc1951be10ae1424d496fd7cbab88493de5500a32b6c8a5769f2a5`
- `records.json` — `47bfe5840e5729d6594205f3d89d798fb5e8e78db452c0eb6fd2b2559c0e202d`

Run from this material directory, setting `VERIFY` to the recovered `tests/verifier` directory. The final line gives the benchmark’s verdict for the submitted certificate or model.

```sh
python "$VERIFY/check.py" submission
```

For the five exact rational models run `python verify_family.py "$VERIFY/check.py"` with the dependencies in the README. The decimal benchmark output is archived as provenance. The scientific submission makes a restricted feasibility claim and does not use the normalized score as evidence of a new physical result. For an independent interval disproof of full partial-wave unitarity in these examples run `python test_full_unitarity.py`.
