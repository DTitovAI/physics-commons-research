# A sharp single-detector limit for an exact optical Bell pair

Denis Titov · Independent researcher

Four single photons enter four different modes of a static passive interferometer. Both detected photons must arrive in one specified number-resolving detector, with all other herald detectors empty. For the remaining two photons to form an exact dual-rail Bell pair, the optimal unconditional probability of that event is 1/9 with any finite number of vacuum inputs. The proof gives all necessary input intensities at equality and a separate upper bound 2√3/27 for pooling successful bunched events. [Written proof](proof.md)

## Reproducing the checks

With Python 3 and SymPy installed, run these commands in this directory.

```sh
python3 verify.py
python3 crosscheck.py
python3 circuit.py
```

The first uses creation-operator polynomials and checks exact determinant identities. The second independently computes all 70 occupation probabilities with permanents and tests the singular-value obstruction on 128 rational herald rows by Sturm counts. The third prints the algebraic circuit for comparison with the included input. [Control data](verification.json) · [Independent checks](crosscheck.json) · [Exact circuit](submission/circuit.json)

In Lean 4.35.0 with Mathlib, `lake env lean Herald.lean` checks the scalar trace/determinant inequality. With separate authorized access to the task package, run `python3 -I /path/to/check.py submission` from this directory. The program recomputes 1/9 for the circuit, with L1 and score 0. The unrestricted benchmark target is 3/16. The event-specific upper bounds are submitted for mathematical review. [Supporting Lean lemma](Herald.lean) · [Official output](check_output.txt) · [Pinned checker](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-lo-bell-4photon/tree/2e8c8884ce576200c228d0b4ad077a9044359a27) · [Public benchmark card](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-bell-4photon)
