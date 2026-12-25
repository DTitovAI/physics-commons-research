# Work log for PC-12331

25 December 2026, UTC. See the [technical extract](trace.jsonl) for selected source, drafting and calculation records.

1. Checked the fixed-degree no-collision result and Problem 7.1.6 in [Hedenmalm and Xie](https://arxiv.org/abs/2610.15004) and the scope of the [companion construction](https://arxiv.org/abs/2610.14990). Checked the catalogue and both number formats in issue titles and bodies. No earlier solution was identified in those comparisons.
2. The local estimate from the work on PC-12332 gives power min(p,2). It does not directly force a lower bound on the derivative for small p. The local model with a double zero exhibits the obstruction.
3. Used the phase estimate a second time, changing the power by paying for a strictly integrable negative moment. The positive margin at each step allows a finite iteration. The quantitative derivative estimate follows from area in a disk and the uniform bound on the quadratic remainder. Checked the exact collision and bounded-degree cases separately.
4. Ran the command below. At p=1/1000 the rational test takes 3998 improvements to reach power two. The [output](checks.txt) also includes 708 sampled scalar phase inequalities and the nearly colliding pair test.

    python3 -I -B check.py

The finite checks are local diagnostics. The proof covers every fixed positive exponent. No official checking program is supplied.
