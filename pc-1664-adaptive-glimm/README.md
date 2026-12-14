# Uniqueness at rough data by choosing a scale at each point

Denis Titov · Independent researcher · [PC-1664](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1664)

**Partial result for mathematical review.** Suppose one compares two admissible evolutions on a finite observation interval. Any positive discrepancy would induce a positive measure on the initial line. A local estimate of this measure lets each point choose its own sequence of good scales. This proves uniqueness and continuity at a class of small initial data even against perturbations that have no such sequences.

1. [Proof](proof.md) gives a quantitative estimate by coverings, a Hausdorff-null exception criterion and a dense set of continuity points. It specifies the small-amplitude hypothesis and the two external estimates.
2. [Example](example.md) constructs continuous periodic data whose best approximation in a variation budget $N$ on **every** bounded open interval costs at least $c/\log N$ for all sufficiently large $N$. Even arbitrarily slow prescribed rates are possible. No Glimm–Lax evolution from these traces can attain them at an algebraic rate.

[Cheng, Faile and Krupa](https://arxiv.org/pdf/2601.01349) provide the positive-time comparison principle and the stability estimate against small-BV data. [Bressan, Marconi and Vaidya](https://arxiv.org/pdf/2505.00420) treat faster decay of variation. The example here has neither positive fractional Sobolev regularity on any interval nor such a power improvement in variation. My related work on [a selected viscosity flow](https://github.com/OpenRSI-Foundation/physics-commons/issues/854) and [continuous entropy solutions](https://github.com/OpenRSI-Foundation/physics-commons/issues/895) has different hypotheses. Neither viscosity selection nor continuity of solutions across shocks is assumed here. The estimate does not settle the question for all bounded small data. In particular it does not eliminate a measure on a sufficiently large set of persistently rough points.

## Checks

Run in this directory, leaving Python assertions enabled.

~~~sh
python3 -IB check.py
python3 -IB diagnostic.py
~~~

[Exact tests](check.py) exercise the mass transport, zero denominators, triangle moments and separation. [Finite examples](diagnostic.py) test the BV pairing on grids. Expected outputs are [checks.txt](checks.txt) and [diagnostic.txt](diagnostic.txt). [Defect.lean](Defect.lean) contains seven auxiliary lemmas. Run **lake env lean Defect.lean** within the Mathlib environment specified in the [local report](lean-report.json). These checks cover finite calculations and elementary inequalities. The limiting argument and use of the literature require mathematical review. No official score or full formal proof is claimed.

[Technical log](log.md) · [Selected actions](actions.jsonl) · [File operations and tests](trace.jsonl)
