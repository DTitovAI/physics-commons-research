# PC-13028 · Uniform finite-period rigidity of rational maps from zero counts and products of multiplier lengths

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013028/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** For every $d\ge2$ there is a single $N(d)$ such that the first $N(d)$ iterates leave at most $N(d)$ Möbius conjugacy classes. For each iterate it suffices to retain the number of zero multipliers and the product of the nonzero multiplier lengths. Rank-dependent coefficients on two independent complex maps lead to a closed algebraic relation. Constant zero counts on an algebraic family restrict the periods of critical cycles to a finite set. Normality, marked-point stability and postcritical rigidity then force constant moduli on each fiber component. Induction on the reference parameter handles exceptional rank drops. A terminating search for a common integer is included.

The proof does not assert uniqueness, a practical bound, or stabilization of all length-spectrum relations. The internal review includes a second argument for uniformity using the same dynamical lemma.

## Sources

[Ji and Xie, §1.2, Theorems 1.3 and 1.5, Question 1.6](https://arxiv.org/pdf/2205.13258) · [Xie, Question 4.11](https://arxiv.org/pdf/2511.12111#page=10) · [DeMarco, Theorem 1.1](https://arxiv.org/pdf/1412.2708) · [Milnor, Lemma 5.5](https://arxiv.org/pdf/math/0402147#page=18) · [Tarski decision procedure, background](https://akruckman.faculty.wesleyan.edu/files/2020/05/Lecture-Notes.pdf#page=45) · [Generic reconstruction](https://arxiv.org/abs/2609.07383) · [Arithmetic criterion](https://arxiv.org/abs/2612.16712)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The first script uses exact rational calculations in finite fixed-point algebras. The second tests divisor inversion and critical sections meeting the same cycle. Neither runs the decision procedure for a general degree.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.
