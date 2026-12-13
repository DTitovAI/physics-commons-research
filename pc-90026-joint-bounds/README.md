# Upper bounds for joint SSP methods with two time scales

[PC-90026](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90026) · Denis Titov · Independent researcher · AI-assisted research with OpenAI Codex

Part (b)(ii) of [Walter Lehn's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/627) asks for independently checkable mathematical upper bounds. At $K=1/10$ the results are

| Stages, order | Previous submitted upper bound | New upper bound | Decrease |
|---|---:|---:|---:|
| 4, 3 | $4/11$ | $1971/5500$ | $29/5500$ |
| 5, 4 | $4749/11000$ | $237/550$ | $9/11000$ |

The proofs apply to every positive stiffness ratio after multiplying these new bounds by $11K/(1+K)$. They impose no matching-weight assumption. The two exact optima and improved attaining methods remain open here. These smaller upper bounds restrict the guarantees any such integrator can provide.

- [Part I](proof.md) proves the common entry bound and treats five stages with a cubic quadrature test.
- [Part II](four.md) treats four stages. The output equation rules out a surplus at the last stage. A smallest-node comparison handles large diagonals.
- [Verification](verify.py) uses only rational arithmetic for all proof constants and the polynomial certificates. Run the following from this directory with assertions enabled.

~~~
python3 -IB verify.py
~~~

Compare with [output.txt](output.txt). An optional second check in Lean 4.35.0 with Mathlib verifies six scalar lemmas, including the smallest-node contradiction. Run the command below in a Mathlib project with the revision recorded in [lean-report.json](lean-report.json).

~~~
lake env lean Budgets.lean
~~~

An optional [exact regression](control.py) uses Zhang's existing [pair43.json](https://github.com/ZZongzheng0918/pc-90026-imex-ssp-bounds/blob/v1.0.0/submission/pair43.json) and [pair54.json](https://github.com/ZZongzheng0918/pc-90026-imex-ssp-bounds/blob/v1.0.0/submission/pair54.json) from release v1.0.0. Save the two raw JSON files locally. The script verifies their hashes, all 20 and 72 colored order equations, admissibility at Zhang's rational endpoints, and selected derived identities. Neither file is needed to check the upper bounds.

~~~
python3 -IB control.py pair43.json pair54.json
~~~

[Budgets.lean](Budgets.lean) takes the indicated analytic inequalities as hypotheses. Mathematical review of the two full arguments is requested. The official numerical program takes particular tableaux and cannot certify a universal upper bound.

## Dependencies and priority

[Zhang, #732](https://github.com/OpenRSI-Foundation/physics-commons/issues/732) supplied the transition representation, the visit and rank arguments, the four-stage recurrence and the earlier bounds $4/11$ and below $0.431759$. [21iridescent, #734](https://github.com/OpenRSI-Foundation/physics-commons/issues/734) gave the comparison value $4749/11000$ by concentration and consecutive visits, and an improved five-stage witness. Both contributions are prior submissions. The quoted bounds are compared as mathematical claims. The new proofs here include their required reductions.

[Conde et al., Table 6](https://arxiv.org/abs/1702.04621) discusses optimized methods. [Gottlieb et al.](https://arxiv.org/abs/2611.07981) give general single-operator bounds and a hierarchy of acyclic moment inequalities. My earlier [explicit-method contribution #311](https://github.com/OpenRSI-Foundation/physics-commons/issues/311) motivated using a moment budget on a selected part of the transition mass. The two-color reductions used here come from the PC-90026 literature above.

[Work log](log.md) · [Technical trace](trace.jsonl). The trace selects normalized technical actions and outputs, including source and calculation records, the exploratory relaxation, edits with hashes, tests and the change from a provisional diagonal estimate to the smallest-node argument. Paths are relative and local identifiers removed. Only the final versions state the submitted results.
