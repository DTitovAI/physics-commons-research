# PC-91156 · Five equilibria are sharp for two Newtonian centers with an arbitrary rotation origin

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091156/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed partial result.** For two prescribed positive masses there are at most five distinct equilibria, and five occur with invertible Hessians. When the origin is off the line, one minimum is on its side, and at most one equilibrium with positive semidefinite Hessian can be on the other side. I eliminate position in favor of two positive weights. Along a chord in the high-weight region the dual second derivative, multiplied by the cube of the excess total weight, is strictly concave. This prevents two stationary endpoints with positive semidefinite Hessians. A local degree argument includes degenerate configurations. The two-center upper bound also holds for two independent positive inverse powers.

At three or more centers the dual Hessian at a nondegenerate minimum in the high-weight region has extra negative directions. No universal upper count for that case is claimed.

## Sources

[Arustamyan, Cox, Lundberg, Perry and Rosen, Theorem 3.2 and §4](https://arxiv.org/abs/2106.11416) · [Zhang and Cui, proof attached to the proposal](https://github.com/DelicateNorman/newtonian-balance-count/blob/6e4513a6da7c622ecfa8a33a6abc06d1b361681c/proof.md) · [Maxwell counterexample, a different equilibrium model](https://arxiv.org/abs/2607.27197)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The programs compare two reduced Hessians on 837 rational examples, test a separate singular instance and 5390 directional curvatures, and illustrate the three-center obstruction. The upper count follows from the proof.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.
