# Research log · PC-1179

29 December 2026, UTC. See [technical events](trace.jsonl) for the recorded times. This is a follow-up to [10611](https://github.com/OpenRSI-Foundation/physics-commons/issues/10611).

- Compared the card with the earlier obstruction. Set the new objective on the occupied input branch. Separating that event alone gives no formula for the conditional count.
- Identified the finite optimization for fixed recycling inputs. An initial tree-consistency argument compared two possible equilibrium decorations. To construct the actual limit we instead controlled the cost of local reciprocal iterations in the entire finite network.
- Deleting a row gives a test against independent maintenance. For many almost binding rows with zero prices, remove them simultaneously and approximate the two trial inputs by a finite mesh. Removing only one such row gives inadequate control over the adaptively chosen inputs.
- Separated the distinguished column by erasing ordinary neighbors of its users in the comparison inequalities. The error is controlled even for unbounded input-user abundances.
- Derived the negative response bound for mixed columns. A straight path in supplies would leave an unwanted variable test vector. Integrating in logarithmic coordinates gives a constant test vector. The resulting coefficient is sufficient for uniqueness in a range. Outside that range the coefficient can be negative.
- Used isolated columns twice, first in uniqueness and then to bound a crossing by two scalar response envelopes. Tested signs with ordinary numerical iteration. Replaced these estimates by four rational comparisons and dominated all mixed-column changes inside the resulting bracket.
- Checked finite graphs separately using coordinate maximization, including a deliberately incorrect growth test as a control. Checked finite non-invadable existence separately from attraction. No ecological simulations are used to infer long-time convergence.

Open points include dynamical relaxation and selection when uniqueness of the limiting feedback has not been established. The [partial technical record](trace.jsonl) omits some searches, intermediate work, commands and drafts. It is not a full session export.
