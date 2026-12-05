# Reproducing the restricted result for PC-49

Physics Commons acknowledged this issue for written review. The following computations are the submitter’s replays of OpenPhysics-Bench at revision `c8eaa2a1b604f4106a012d66f660644cbb6a8568`. An authorized reviewer can obtain the files at the pinned revision, retaining the verifier directory layout. [Pinned verifier, rules and reference](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000049/tests/verifier) · [Task statement at the same revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000049/environment/task)

SHA-256 fingerprints for the locally replayed inputs:

- `check.py` — `e0082e542dbd497aec55e01e084bd8ae98c59f1951a9960134f22ae4b167c788`
- `records.json` — `09d20fa5c7b7c0b9d094466154697f90eb96e4104028b205d273e3ece54a82e2`

Run from this material directory, setting `VERIFY` to the recovered `tests/verifier` directory. The final line gives the benchmark’s verdict for the submitted certificate or model.

```sh
python "$VERIFY/check.py" submission
```

The local package compares the highest verified derivative order with its reference order 4. The submitted control and tuned example both have order 6. The manuscript proves the polynomial scalar result including rank loss. Project intake did not run this benchmark. The explicit reductions can be regenerated separately with `python factors.py`.
