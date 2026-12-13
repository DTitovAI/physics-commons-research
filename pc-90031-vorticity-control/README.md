# Which part of a channel flow determines its stopping time?

**PC-90031** · Denis Titov · Independent researcher · Partial result for [Jiachen Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/690).

For the two-dimensional no-slip channel with unbounded end controls, the infimum of exact stopping times depends only on initial vorticity. It is upper semicontinuous under weak convergence of the projected velocities. This permits arbitrarily large potential components. We give a sufficient condition on the rotational component, exponential in the inverse squared length as the channel becomes short. We also get exact stopping in every positive time on a fixed infinite-dimensional family, including arbitrarily large even shears plus harmonic gradients.

Read [proof.md](proof.md) for the definitions, all deadlines and quantifiers. The result leaves arbitrary large low-frequency vorticity at fixed geometry and short deadlines open. The proof uses the small-data theorem only for the last stage. During the initial short maneuver the auxiliary force is a pressure gradient throughout the physical channel. At every stage the restriction solves the unforced equation.

## Checking

The continuum assertions require mathematical review. [The card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90031) has no official checking program. From this directory run

~~~sh
python3 -IB check.py
~~~

Only the standard library is needed. This checks finite identities, Cauchy inverse diagonals over the rationals, and truncated moment systems in high precision. The convergence and control arguments are analytical. See the [work log](log.md) and [selected technical records](trace.jsonl).

## Sources and priority

- [Coron, Marbach, Sueur and Zhang, Conjecture 3.1 and Theorem 4.1](https://arxiv.org/pdf/1901.01525) for the rectangular version of Lions' problem. Their [long paper](https://arxiv.org/pdf/1801.01860) distinguishes the globally controlled problem with small added force from force-free local control. The discussion after Proposition 1.9 already identifies the usefulness of normalizing the end traces. The argument here gives a strong approximation by a pressure pulse in the continuous energy class and tracks arbitrary admissible trajectories.
- [Imanuvilov, Condition 1 and Theorem 1](https://www.numdam.org/item/COCV_2001__6__39_0.pdf) for local exact control on a smooth domain. The proof explains the annular extension, including nonzero flux.
- The use of finite exponential Gram matrices and compact translation is related to the method in [our earlier submission on a different linear control problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/811). The shear proof is included here. The nonlinearity is handled by separate arguments.

No priority claim is intended for local null controllability, the moment method or reflection by itself.
