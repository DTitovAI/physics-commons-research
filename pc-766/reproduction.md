# Reproducing the restricted result for PC-766

Physics Commons acknowledged this issue for written review. The following computations are the submitter’s replays of OpenPhysics-Bench at revision `c8eaa2a1b604f4106a012d66f660644cbb6a8568`. An authorized reviewer can obtain the files at the pinned revision, retaining the verifier directory layout. [Pinned verifier, rules and reference](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000766/tests/verifier) · [Task statement at the same revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000766/environment/task)

SHA-256 fingerprints for the locally replayed inputs:

- `check.py` — `a96f2d7e917f9d44f4307acf3884efe4dde4dc667d56f1fb38fd2b7edff07d1a`
- `records.json` — `959b48c8310b6e573057baf0a8c762e932a23196225cd6842338eca4307cea82`

Run from this material directory, setting `VERIFY` to the recovered `tests/verifier` directory. The final line gives the benchmark’s verdict for the submitted certificate or model.

```sh
python "$VERIFY/check.py" submission
```

The format permits up to 32 intervals on either coordinate; each endpoint lies on the decimal mesh of step 10⁻¹². The optimization uses 32 damping intervals and one detuning interval. For a cell with damping limits x₋, x₊ and upper detuning y₊ the choice is a stationary bound x₊(1+y₊²) or an oscillatory bound 2(x₊+1)+2y₊²/(x₋+1). Take the larger value across all selected cells. The proof that no admissible top-face partition beats the submitted one uses the greedy reach computation in `python onset.py`. The exact output is 2124444413872506098725713/169952101408700000000000. The benchmark’s 30 is the maximum of Chen and Chen’s stationary-neutral formula on this box.
