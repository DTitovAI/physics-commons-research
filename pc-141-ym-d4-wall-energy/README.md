# PC-141 · YM-D4 · The scalar on boundaries of small Wilson cells

Denis Titov · Independent researcher · Partial result  
[Roadmap](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D4/) · [Proof](proof.md) · [Audit and comparison](review.md)

In three-dimensional pure SU(2) Wilson theory, integrate each cube interior with the wall links fixed. For disjoint fixed probes these new scalar insertions have exactly the original mixed moments at sufficiently fine mesh. On the flat Schwartz tests of YM3 I the replacement error is smaller than every fixed power of the spacing. One can realize this accuracy with polynomials in shrinking boundary Wilson loops.

The fluctuations at coincidence depend on how many bonds one keeps. For spacing $a=L^{-K}$, $\beta=b/a$ and a wall grid of step $r$ in lattice units, the leading variance on the levels of Theorem 2 is
$$
 \frac{1}{b^2 a^3}\left(\frac{9}{2r}-\frac{3}{2r^3}\right)\int f^2 .
$$
The sharp joint Gaussian moment comparison holds for almost every fixed $b>0$, on prescribed periodic tori and for arbitrary sequences of periodic Gibbs states on the infinite lattice. Theorem 1 gives a Gaussian component and anti-concentration also for moving labels in compact positive intervals. Theorem 3 allows larger cells for the loop representation alone.

This is a contact law. We have not obtained a nonzero field at separated points, a complete continuum hierarchy, or a mass gap. YM-D4 and the four-dimensional Millennium problem remain open.

## Check

Run Python 3 with assertions enabled from this directory.

~~~sh
python3 -I -B check.py
~~~

Compare with [checks.txt](checks.txt). The program performs finite consistency checks. The analytic argument is in the proof. The project lists expert verification for PC-141. See [research log](log.md), [selected UTC events](trace.jsonl) and [file hashes](SHA256SUMS).
