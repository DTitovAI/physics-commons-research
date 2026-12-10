# Ground states on widening strips of the Gaussian square-lattice spin glass

The written proof covers all ground states on the specified free-boundary strips. It proves a finite bond certificate, a width criterion for an unbounded strip, a sharp second-order weak-crossing threshold and an obstruction to the same certificate on exhaustions of the whole plane. The full Problem 61 is open. [Proof](proof.md) · [Problem 61](https://openrsi.foundation/openrsi-physics/#task-frontier-spinglass-ground-states)

Run both commands from this directory using Python 3.9 or later. No external library or downloaded dataset is required.

~~~sh
python3 verify.py
python3 crosscheck.py
~~~

The first test considers every interior and boundary spin assignment in each of 100 deterministic finite instances. The second counts short first-passage paths, checks the boundary-cycle argument on all 256 subsets of a three-by-three square containing its center, and compares two ways to compute the constrained energies of a frustrated strip. The infinite-volume probability statements are derived in the proof. [Enumeration results](verification.json) · [Transfer and path results](crosscheck.json)

With Lean 4.35.0 and the matching Mathlib project, run the following after substituting the path. Three deterministic lemmas compile locally. [Lean source](Bond.lean) · [Test transcript](trace/verification.jsonl) · [Research record](log.md)

~~~sh
lake env lean /path/to/Bond.lean
~~~
