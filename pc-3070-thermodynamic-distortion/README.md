# Static quadratic transport and thermodynamic actions

The written result answers the obstruction alternative of PC-3070 for autonomous local actions with freely rescalable clocks. It gives the optimal diameter distortion at degree one, the failure of any uniform lower comparison for higher degrees, and an exact subdivision formula. Ruogu Li had already solved a different flux-law obstruction in the official checker. [Proof and attribution](proof.md) · [Issue 236](https://github.com/OpenRSI-Foundation/physics-commons/issues/236)

Run the two commands from this directory with Python 3.9 or later. Only the standard library is used.

~~~sh
python3 verify.py
python3 crosscheck.py
~~~

The first check uses vertex distances on all connected labelled graphs with two through five vertices. The second works directly with three equal probability atoms and computes transport by permutations, followed by optimization on the space of intermediate marginal laws. It also verifies a positive three-state example with reversible rates and the cost after subdivision on 3,834 connected weighted graphs. [Graph results](verification.json) · [Marginal, rate and weighted results](crosscheck.json)

With Lean 4.35.0 and its corresponding Mathlib available, run the following from a Mathlib project, substituting the file path. The file checks four supporting lemmas, including an integer lower bound for every finite path. The written thermodynamic theorem has a wider scope. [Lean source](Subdivision.lean) · [Test transcript](trace/verification.jsonl) · [Research record](log.md)

~~~sh
lake env lean /path/to/Subdivision.lean
~~~
