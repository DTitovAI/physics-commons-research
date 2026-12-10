# Heralded photonic GHZ states with one imperfect input

Denis Titov · Independent researcher · 11 December 2026

A GHZ state of $n$ photonic qubits has two coherent alternatives, with all qubits in rail zero or all in rail one. At every size $n\ge2$, a state of identical photons missing a one-particle direction has at most $3/4$ fidelity with this target, and the bound is attained. When one of $2n$ independent inputs has squared overlap $s<1$ with the common pure packet of all other inputs, every nonzero herald has fidelity strictly less than one in the passive, label-insensitive model. For the balanced cyclic circuit the conditional fidelity, including all signal occupations, is $(3+5s)/(2[n+3-(n-1)s])$. [Proof](proof.md)

The ideal all-size optimum was reported by OpenPhysics in discovery D42. This paper extends the model to imperfect wave packets. Its test circuit uses the previously known ideal rate and is reconstructed from the published optical layout. This is a post-cutoff mathematical follow-up. [OpenPhysics D42](https://openrsi.foundation/openrsi-physics/#D42) · [Earlier three-photon analysis](https://github.com/OpenRSI-Foundation/physics-commons/issues/477)

## Reproduce the controls

Run the following commands from this directory in Python 3. Both use the standard library.

~~~sh
python3 verify.py
python3 optics.py 4
~~~

The first expands the two input species in creation operators with exact integer coefficients for $n=2,3,4$. It tests the sharp missing-mode example and compares direct permanents with the vacuum formula. The second emits the four-qubit matched control in the public submission format. With access to the official checker, give it the directory named `submission`. The checker returned L2, 30/100, with 16 accepted records and total probability $1/128$. This run tests the ideal control. The all-size mismatch statements are proved in the manuscript. [Exact checks](verification.json) · [Control circuit](submission/circuit.json) · [Official output](check_output.txt)

Run `lake env lean /path/to/Fidelity.lean` in a Lean 4.35.0 Mathlib project to check four auxiliary inequalities. [Lean source](Fidelity.lean) · [Selected tool runs](trace/verification.jsonl) · [Research record](log.md)
