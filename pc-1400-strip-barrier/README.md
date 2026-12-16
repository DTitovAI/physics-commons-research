# PC-1400 · Spectral cost versus length of a logical transition

A sequence of gates can move a quantum memory between orthogonal ground states. How many interaction terms must be excited at once? This work gives two upper bounds without assuming local topological order.

* [Theorem 1 and proof](proof.md) show that on ordinary two-dimensional spin grids with bounded local parameters and commuting frustration-free checks, $O(1+\log N)$ possible violations at every prefix suffice. The entire circuit acts unitarily within the ground space and moves some state to an orthogonal one. Arbitrary finite length is essential to the statement. An energy barrier growing as a positive power of the number $N$ of sites is excluded under this reading of the [card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1400), including in the presence of perturbative stability.
* [Theorem 2 and proof](exact.md) give an explicit length bound for moving a particular pair of states, using [the two sweeps](length.md). The spectral ceiling is still logarithmic, the length at most exponential in side length on a square. A strip product with inverse-polynomial compression spread suffices for polynomial length. Both theorems use the physical spins alone, allow continuous gate parameters and bound the top of the occupied spectrum.
* [Length analysis](length.md) also shows how to reduce peak **expectation** given an existing exact-return attack, with a three-state flag. This last construction assumes access to the flag at each step.

## Comparison

[Landon-Cardinal and Poulin, Eqs. (2)–(4)](https://arxiv.org/abs/1209.5750) require polynomial length, allow ancillary memory and measure expected energy with a relaxed final test. Their constant bound uses local topological order. [Brown et al.](https://arxiv.org/abs/1411.6643) discuss the potential escape from that assumption. The general short-path question with fixed memory remains unresolved here. Neither theorem bounds the storage time in a thermal model.

[Bravyi and Terhal](https://arxiv.org/abs/0810.1983) already excluded macroscopic barriers in two-dimensional stabilizer codes. [Issue 1525](https://github.com/OpenRSI-Foundation/physics-commons/issues/1525) treats finite CSS tests. Here the projectors need not be stabilizer checks. The strip selection uses the invisibility argument of [Haah and Preskill](https://arxiv.org/abs/1011.3529). The new step proposed for review is to synthesize a polynomial of a projected strip operator with exact control of every intermediate check outside a logarithmic set. The faster state-specific construction uses a reversible stopping procedure in **both** directions and [perfect unitary discrimination](https://arxiv.org/abs/quant-ph/0601150) across two phase pairs. [Gharibian and Rudolph, Theorem 1.8](https://arxiv.org/abs/2206.05243) give general approximate low-expectation connectivity at potentially exponential length. The additional conclusions here are exact return and a spectral cutoff for this geometry. An earlier [syndrome path study](https://github.com/OpenRSI-Foundation/physics-commons/issues/614) motivated checking every prefix. Its bounds play no role.

## Reproduction

Run in this directory with Python 3.12 and NumPy 2.3.5.

~~~sh
python3 -B check.py
python3 -B stress.py
python3 -B phases.py
shasum -a 256 -c SHA256SUMS
~~~

[Basic checks](check.py) and [their output](checks.txt) cover the projected product, physical register and transfer recurrence. [Stress tests](stress.py) include a deliberately incomplete sweep. [Phase tests](phases.py) check close pairs and the need to handle both signs. The examples are diagnostic. [Join.lean](Join.lean) checks the algebraic join, a finite-word commutation rule and the last scalar inequality in the spread estimate. Use `lake env lean Join.lean` from a Lean 4.35.0 project with Mathlib. See the [build report](lean-report.txt) and [development record](log.md). Theorems 1 and 2 require mathematical review.
