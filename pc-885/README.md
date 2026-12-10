# Sequential measurements with overlapping hidden preparations

The [proof](proof.md) constructs one model in each finite dimension in which every nonorthogonal pair of pure preparations overlaps and all finite sequential outcome probabilities agree with quantum mechanics. Measurements can disturb the hidden state. Different procedures producing the same pure state can have different hidden descriptions. A construction tailored to one pair attains its optimal binary overlap. The example of two three-level states has common mass $2/5$.

Run the following in this directory with Python 3.12, NumPy and SymPy.

~~~
python verify.py
~~~

The [saved output](verification.json) includes the exact qutrit tests, 15 adaptive trees, and four preparations belonging to one common neighborhood. To check the eight auxiliary scalar lemmas, run the following from a Lean 4.35.0 Mathlib checkout at revision 56a005855ea17e0b0958f73ec801ae140b0a1679. Supply the path to this directory's Lean file.

~~~
lake env lean /path/to/Budget.lean
~~~

The [Lean output](lean-check.txt) gives the dependencies of all eight lemmas. The matrix argument and existence theorem are proved in writing. The official Lean scope in the catalogue concerns a no-go theorem. [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-885)
