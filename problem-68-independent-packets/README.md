# Six-photon sources with independent wave packets

Denis Titov · Independent researcher · Physics Commons Problem 68

The [proof](proof.md) gives an exact criterion for heralding a pure three-qubit GHZ state with fixed signal pairs in passive internal-mode-blind optics. The selected signal must survive the herald. The proof also gives a sharp five-mode GHZ fidelity ceiling. For the balanced six-photon control, the fidelity curve is the exact one-odd-photon specialization of Sparrow's sector calculation. The matched-packet control achieves an exact yield of 1/32. Optimality of 1/32 for matched packets is conditional on the reported ideal Problem 97 bound covering the mode counts, fixed rail pairs, accepted count patterns and herald-dependent corrections of this model. This is a partial result for the original ideal-construction challenge. [Sparrow, PhD thesis, §6.6.2, Eqs. (6.23)–(6.25)](https://doi.org/10.25560/67638)

Run these commands with Python 3.12. The first two require only the standard library. The third reconstructs the circuit submission.

~~~sh
python3 verify.py
python3 missing_mode.py
python3 export_circuit.py > circuit-rebuilt.json
~~~

The exact Fock controls and projected-permanent results are saved in [verification.json](verification.json) and [missing-mode-verification.json](missing-mode-verification.json). To reproduce the ideal verdict, run the authorized OpenPhysics checking program against the [submission directory](submission/circuit.json). It reports \(1/32\), L2 and zero benchmark points. Lean 4.35.0 with Mathlib checks the three scalar lemmas in [Fidelity.lean](Fidelity.lean). OpenPhysics-Bench, OpenRSI Foundation (2026), supplies the original problem and checking program. [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ghz6-heralded) · [Official output](check_output.txt)
