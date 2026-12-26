# PC-7513 · Computing the sharp inradius constant by a series

Proposed full solution for the value of the infimum

[Section 1](proof.md) specifies all coefficients and the geometric error bound for the full range $1<p<q\le\infty$, $s=1-d/p+d/q>0$. No PDE solver or input about the shape of the extremum is required. The formula is finite at each order but enormously costly. Identifying an optimal shape and finding a simpler expression are separate questions.

To evaluate to an absolute tolerance in principle, choose the order by (3), enumerate the integer arrays and filter their occupied sites as in §1. Compute (1) with rigorous rounding allowance for the final interval. No enumeration of the full lists is reported here.

Run `python3 -I -B check.py` with assertions enabled for small sublists and checks of the estimates. [Checks](check.py) · [output](checks.txt) · [scope audit](review.md) · [work record](log.md) · [selected technical events](trace.jsonl) · [file hashes](SHA256SUMS).
