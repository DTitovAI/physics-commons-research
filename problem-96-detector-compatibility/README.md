# Four-qubit GHZ generation

**Scope.** [D41](https://openrsi.foundation/openrsi-physics/#D41) and [D42](https://openrsi.foundation/openrsi-physics/#D42) already settle the numerical optima. Here the main contribution is the restriction on which detectors can click together and a strict probability deficit on an interval of detector intensities. See the [source comparison](sources.md).

Partial written result for [Problem 96](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-ghz4-generation), local verification only. The known eight-photon construction reaches 1/128. The question asks for a universal upper bound or a strictly better exact circuit.

1. [Main proof](proof.md) gives a sharp simultaneous bound for all successes admitting a pairing of inputs such that each fired row touches at most two pairs. The pairing is forced across records. This works for arbitrary retained mixing and n ≥ 4 output qubits.
2. [Balanced case](balanced.md) excludes every joint success mixing four-entry and eight-entry rows. When the retained column Gram is half the identity and at most 44 percent of the total detector intensity is on fully populated rows, 1/128 is the sharp maximum in that class. Neither condition is automatic.
3. [Generator](build.py) produces the [reference attainment](submission/circuit.json) via `python3 -IB build.py`. [Direct checks](check.py) use `python3 -IB check.py`, [output](checks.txt). [Two-slot test](pair_test.py) uses `python3 -IB pair_test.py`, [output](mixed.txt). Run in this directory with standard Python 3.9 or later.

The [OpenPhysics-Bench verifier](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-lo-ghz4-generation) was used locally for the reference attainment, not for verification of either theorem. No general bound, formal Lean proof or expert assessment is claimed.
