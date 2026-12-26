# PC-1600 · A uniform length bound for admissible hyperbolic billiards

**Proposed full solution.** No such unbounded sequence exists. Every smooth simply connected table in the question admits a nonconstant periodic orbit in the prescribed wall limit, of length at most
$$
6\operatorname{arsinh}((\sqrt3/2)\sinh r)
$$
for its inradius $r$ in curvature $-1$. For genus $g$ one may substitute $\operatorname{arcosh}(2g-1)$ for $r$. The bound improves the numerical expression $6r$ for every $r>0$.

Known capacity and displacement estimates already imply qualitative boundedness. The quantitative argument connects three escape points by a hyperbolic triangle and produces an admissible limit by fixed-period minimax. The capacity of the whole closed base is a separate question.

[Proof and sources](proof.md) · [Internal audit](review.md) · [Work log](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` in this directory with Python 3.9 or later. [Expected output](checks.txt). The tests check geometry and the wall estimate on examples. The catalog calls for expert review.
