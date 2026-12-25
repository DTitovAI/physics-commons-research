# PC-15163 · Strict increase of the hyperbolic simplicial packing bound at every radius in every dimension n ≥ 2

**Proposed full solution.** The entire all-dimension question. I propose a proof that the fraction covered by mutually tangent vertex balls in a regular geodesic simplex of side 2r increases strictly with r for every integer n ≥ 2. The remaining cases are handled without an unknown dimension cutoff.

With x = 1 − sech(2r) the density is a constant times the ratio of two positive expectations to a third, each with increasing logarithmic derivative. I bound these derivatives at opposite interval endpoints using simplex moments and explicit beta-integral tails. An exact certificate covers dimensions 4 through 79 in 133 intervals, and a single analytic estimate with a finite rational comparison covers every n ≥ 80.

The integer and rational computations in check.py are part of the proof. This is monotonicity of the local bound, with no claim of attainment by a packing. The original low-dimensional papers are not independently reverified here.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks the rational comparison for high dimensions and certifies every interval in the remaining finite range, including endpoint tails. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-15163](https://openrsi.foundation/openrsi-physics/commons/p/PC-015163/) · [T. H. Marshall, Asymptotic volume formulae and hyperbolic ball packing, 1999](https://www.acadsci.fi/mathematica/Vol24/marshall.pdf) · [G. Fejes Tóth, L. Fejes Tóth and W. Kuperberg, Ball packings in hyperbolic space](https://arxiv.org/abs/2202.10797)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
