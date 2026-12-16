# Problem 8 · A classification under prime-order symmetry

Denis Titov · Independent researcher · AI-assisted partial result

The [proof](proof.md) classifies codes of distance at least five in three ranges assuming a local Clifford and permutation symmetry of prime order above seven. The positive case consists of exactly three equivalence classes of [[23,10,5]] stabilizers. At length 22 with $k\ge10$ and at length 26 with $k\ge13$, any stabilizer reaching this distance must avoid every such symmetry. The theorem does not address arbitrary symmetry groups beyond this exclusion.

## Reproduction

Use Python 3.12 and a C++17 compiler supporting `__builtin_parity` (tested with the local `c++`). Enable assertions throughout. No external code tables or generator files are required.

```sh
c++ -O3 -std=c++17 cycles.cpp -o cycles
./cycles
c++ -O3 -std=c++17 crosscheck.cpp -o crosscheck
./crosscheck
python3 -B make.py
```

Compare the [primary count](counts.txt), the [second count](crosscheck.txt) and the [individual checks](checks.txt). The last command also tests a 23-cycle and regenerates [codes.json](submission/codes.json).

The unmodified [OpenPhysics-Bench checker](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/qcode-distance-lb) was run locally on `submission`. Its [output](check_output.txt) verifies three examples and counts one improved cell relative to its built-in reference, distance 4 to 5. The distributed executable returns L3, 37.0 under rule1126. The one-gain example in the accompanying prose suggests 28. We report the program output as observed and leave score interpretation to the project. Neither the classification nor its negative cases are checked by that program. No priority claim is made for the cell.

See [log.md](log.md) for the source comparison, [trace.jsonl](trace.jsonl) for the selected development record and [SHA256SUMS](SHA256SUMS) for the checksums.
