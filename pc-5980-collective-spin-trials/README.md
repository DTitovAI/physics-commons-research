# A universal trial state for collective magnets

Denis Titov · Independent researcher · PC-5980

The [proof](proof.md) gives the optimal worst-case ground-space weight for one trial state independent of couplings in specified interchangeable spin groups. It also determines the worst-case weight for an arbitrarily weak perturbation that selects a spin pairing, and calculates the exact weight on the smallest registered square.

## Reproduction

Use Python 3 with its standard library and assertions enabled. Run the following in this directory.

~~~sh
python3 -B verify.py
python3 -B matchings.py
python3 -B square.py
~~~

The tests work in the computational spin basis. The first checks orthogonality, spin eigenvectors, rotated ground projectors and eigenvalues. The second averages the singlet projectors for every perfect matching through eight spins. The third builds the full four-site Hamiltonian from swaps and verifies each spectral projector. Expected outputs are [collective spin tests](verification.json), [matching averages](matchings.json) and [square spectrum](square.json).

With a Lean 4.35 and mathlib checkout, run the command below in the mathlib directory, substituting the path to the local proof file.

~~~sh
lake env lean "$SPIN_WEIGHT_LEAN"
~~~

The [four supporting lemmas](SpinWeights.lean) verify the field-energy identity, its equality case and the two sector counts. The full continuum and large-system claims are proved in writing. The [official participant program](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-005980) asks for a uniform Lean proof for all even square lattices. Its [format verdict](check_output.txt) records that this submission has no such proof. The smallest square has been checked as an exact finite instance. [Public card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5980)

OpenAI Codex assisted with comparison to the literature, derivation, computation and writing. See the [work log](log.md) and [scientific command transcript](trace/verification.jsonl).
