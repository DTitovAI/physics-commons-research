# Consecutive Floquet spacings and single-spin memory

We give a counterexample to the implication in the public question. The limiting distribution of neighboring eigenphase spacings can be prescribed in one resolved parity sector, while every eigenstate there has single-site polarization of magnitude greater than 3/4. The paper gives bounded-time nearest-neighbor implementations and a direct comparison to finite Haar CUE in the registered formulation. Pulse timing, count and spatial dependence can vary with chain size.

With Python 3.10 or later run

~~~sh
python3 verify.py
~~~

This checks finite rational cyclic spacing lists, parity trace counts, a dressed local spin and exact Majorana Lie-generator closure for three through eight spins. With the Lean and Mathlib versions in [lean-check.json](lean-check.json), run the following command in the Mathlib environment using the path to [Gap.lean](Gap.lean).

~~~sh
lake env lean Gap.lean
~~~

The local file formalizes four auxiliary statements. The participant verifier expects a proof of the positive implication; the written work gives the opposite answer. Its format verdict is in [check_output.txt](check_output.txt). The full counterexample requires mathematical review.

[Mathematical proof and sources](proof.md) · [Finite checks](verification.json) · [Official verifier run](official.json)
