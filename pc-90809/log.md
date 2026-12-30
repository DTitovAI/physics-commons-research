# Research log · PC-90809

[Proposal #6353](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353) · [Pinned proof of #6426](https://github.com/sultan11th/physics-commons-research/blob/866c7b014bd0b919222010fd57482be4a1fe3eff/pc-90809/proof.md)

The earlier product mixture leaves a positive error on the second target. I tested an aggregate contraction relaxation. Its positive gaps do not correspond to physical counterexamples. I then searched over two-high mixtures with variable low coefficients.

At the tie, numerical linear programming selected the two pairs sharing the largest coefficient and two residual edges. Away from the tie a third active pair suggested a zero-error region. Solving for the zeroth, first and second moments gives the slack in §3.

I checked the complementary construction on reciprocal inputs, the endpoint inequalities for the middle diagonal, and the impossibility of a cost-exact positive mixture at a strict tie. The exploratory runs in the trace use NumPy, CVXPY with Clarabel and SciPy. Only the final rational test is needed to reproduce the diagnostics.

The rational check reconstructs the coefficients and diagonal budgets or checks limiting formulas on 4,495 ordered ratio triples. It also verifies a bracket for the uniform constant and tests the scalar inequality. The argument for arbitrary dimensions is analytic. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T16:38:17Z found the proposal and the related records discussed above. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
