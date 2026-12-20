# Research log for YM-C11

20 December 2026, UTC. This retrospective summary is accompanied by a [selected technical record](trace.jsonl) with selected file snapshots at their modification times and actual verification runs. The selection omits earlier revisions, intermediate tool interactions and searches. It is not a full session export.

* 15:58. The temporal character expansion gave a trivial-sector mean of approximately 0.42253174. The electric sectors with nonzero highest weights have larger means. This stage alone does not force their presence.
* 16:00. The one-face score test was explored by sampled second-order cone optimization. With equal averaging over the four sides, the score costs $9u$. After rounding the coefficients, the degree-five witness gave the proved ceiling 0.7133. The numerical samples were not used to certify positivity.
* 16:03. To improve the lower estimate, splitting the transfer inner product at the joint trivial sector required a second moment. A separate cubic polynomial witness and a weighted scalar-product inequality give the 0.431 floor.
* 16:04. Variables on detours and translated sides permitted a lower score cost. The incidence check retained the corner terms even where the frames need not align. The cubic polynomial for this cost gives the 0.691 ceiling.
* 16:06. Exact tests included nonnegativity on the trace domain, a negative control at 0.690 and the two one-face laws. The latter exemplify the width lost when the common lattice realization is dropped. See [instructions](README.md).

For discovery only, the rounded coefficient search used NumPy, CVXPY and Clarabel. The three optional scripts in this package have names beginning with search. Their grids, numerics and solver versions do not enter the final rational inequalities. All verification commands use the Python standard library.

[PC-141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141), [#693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) and [#1760](https://github.com/OpenRSI-Foundation/physics-commons/issues/1760) were checked for scope. The latter also uses differentiation on additional links, there for strong-coupling decay. Here the extra derivatives reduce the marginal score budget at Wilson coupling six. The character approach uses the same positive-transfer framework as the separate YM-R11 study, with an independent argument for this group. The comparison to numerical bootstrap and the two publicly available SU(3) technical manuscripts is in [§7](plaquette.md). These sources were not used as numerical inputs.

