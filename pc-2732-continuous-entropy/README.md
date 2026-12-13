# Can two small continuous waves with identical data both be admissible?

**Denis Titov · Independent researcher · [PC-2732](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2732)**

Proposed full negative answer to the local mathematical question. There are two different quantifiers here.

1. **All convex entropies, arbitrary continuous competitors.** The [local theorem](rigidity.md) converts the inequalities to equalities for a smooth strictly hyperbolic two-field system in a small ball. The proof uses a signed one-dimensional transport identity, then differentiation with respect to a state level. Under genuine nonlinearity [the uniqueness argument](uniqueness.md) gives at most one continuous periodic solution with the specified data, without assuming even a Hölder exponent. For the polynomial flux this rules out the existence claim in the registered scope, uniformly for sufficiently small balls avoiding the degeneracy line. This part is independent of any convex integration iteration.
2. **One strictly convex entropy, the specified constructed solutions.** The [oscillation test](waves.md) shows why a nonzero second harmonic is incompatible with even one smooth strictly convex entropy inequality in the genuinely nonlinear regime of the cited iteration. The [state range proof](range.md) extends the test to a differentiable strictly convex entropy using the finite-sum estimate of that iteration. This second result concerns limits obeying the stated construction estimates and conservation laws. It neither proves existence of those limits independently nor classifies arbitrary continuous solutions under a single entropy.

For the first conclusion the systems are fixed before choosing the smallness radius. Local means that one tests all the convex pairs on the state ball, as in the question. The time interval can be any positive finite interval on which both candidate solutions are continuous up to the same initial data and stay in that ball. No bound independent of the flux or of the distance to degeneracy is claimed for the interior Lipschitz constant.

## Relation to earlier work

* [Chen, Vasseur and Yu](https://arxiv.org/pdf/2407.02927v1), Sections 3–7, supply the weak-solution iteration and example. The test here concerns convex entropy inequalities. A condition about shocks alone is a different criterion.
* [Cheng, Faile and Krupa](https://arxiv.org/pdf/2601.01349), Section 1.3 and Theorem 1.2, raise the entropy question and rule out high Hölder regularity for the nonuniqueness mechanism under their hypotheses. Here the all-entropy condition replaces any positive regularity exponent. Their broader intermediate-regularity question in Section 1.6 is not claimed solved.
* [Ancona, Marconi and Talamini](https://arxiv.org/pdf/2502.12840), in particular Section 3, give the kinetic framework and treat the isentropic class. We use the two characteristic families of entropy pairs. The signed restriction argument is used to deduce conservation starting with inequalities. [Talamini](https://arxiv.org/abs/2606.23497) studies strong traces on curves. We start with continuity and use a moving-interval balance directly.
* [Azagra, Cappello and Hajłasz](https://arxiv.org/abs/2303.06265) give a proof of the convex differentiability theorem used in the one-entropy supplement.

## Reproduction and review

Run `python3 -IB check.py` and `python3 -IB diagnostic.py` from this folder. See [exact sample output](checks.txt) and [diagnostic output](diagnostic.txt). In a Mathlib checkout at the revision in [lean-report.json](lean-report.json), run `lake env lean /path/to/Continuity.lean`. The [six Lean lemmas](Continuity.lean) concern elementary algebra, including a two-sign argument from development. They do not formalize the measure or frequency arguments. The registered Lean milestone asks for existence, opposite to the conclusion of the first proof. There is no official score here.

The most useful checks are (i) the signed transport identity with sorted endpoint paths in Section 3 of rigidity.md, (ii) the level differentiation and common full-measure set in Section 5, (iii) the mixed moment and infinite tail in waves.md and (iv) the choice of two phases and late amplitude budgets in range.md. These are written arguments submitted for scrutiny. [Technical history and scope](log.md).
