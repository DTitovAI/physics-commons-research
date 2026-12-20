# Two-qubit state conversion

[Proof](proof.md) · [Scientific context and internal review](review.md) · [Work log](log.md)

The proposed counterexample uses a Bell diagonal input with weights 0.70, 0.05, 0.15 and 0.10. A mixture of eight rotations followed by two filters in the same product Kraus operators defines the deterministic SEP map. Every other implementation of the conversion would have to use isolated normalized product effects. The local-protocol obstruction includes limits. Section 7 gives a qubit-qutrit extension.

Run in this directory with Python 3.10 or later, assertions enabled. Only the last two diagnostics require NumPy.

~~~sh
python3 -B certify.py
python3 -B crosscheck.py
python3 -B matrices.py
python3 -B flag.py
~~~

The first two tests establish the numerical lemmas in §2 with exact rationals. Their expected outputs are [certify.txt](certify.txt) and [crosscheck.txt](crosscheck.txt). The direct quantum calculations [matrices.txt](matrices.txt) and [flag.txt](flag.txt) are floating diagnostics. The proofs of rigidity, exclusion of approximations, and flag reduction are mathematical.

For the separate official test use the authorized [OpenPhysics-Bench PC-2102 package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-002102) and run its tests/verifier/check.py on the local submission directory. Its target is a Lean proof of the affirmative implication. [The submitted scope note](submission/statement.md) explains the negative branch. [check_output.txt](check_output.txt) reports no Solution.lean. The program never tests the counterexample.
