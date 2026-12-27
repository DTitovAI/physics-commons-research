# PC-1600 · A uniform length bound for admissible hyperbolic billiards

**Partial result.** [Kei Irie, Sections 2.1 and 3, Proposition 3.1(ii) and Corollary 1.6](https://arxiv.org/abs/1403.1953) already supplies the qualitative negative answer and the periodic bound $6r$ in dimension two via the admissible wall approximation. For a smooth simply connected table with inradius $r$ in curvature $-1$, the refined bound is
$$
6\operatorname{arsinh}((\sqrt3/2)\sinh r)
$$
where $r$ is measured inside the table. For genus $g$ one may substitute $\operatorname{arcosh}(2g-1)$ for $r$. The bound improves the numerical expression $6r$ for every $r>0$.

The quantitative argument connects three escape points by a hyperbolic triangle. The capacity of the whole closed base is a separate question.

[Proof and sources](proof.md) · [Internal audit](review.md) · [Work log](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` in this directory with Python 3.9 or later. [Expected output](checks.txt). The tests check geometry and the wall estimate on examples. The catalog calls for expert review.
