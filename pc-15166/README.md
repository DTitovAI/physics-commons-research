# PC-15166 · Finite rigidity of trivalent hyperbolic circle arrangements

**Proposed partial result.** All face-incircle packings in the question are solid. The face-circumdisk coverings are solid if every polygon has at least 13 sides. The unrestricted covering question remains open here. The 1968 conjecture, as stated on [Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15166), asks for both assertions.

For packings the main new case is three different orders. Contributions at opposite ends of a common side are paired before comparing triples of cells. A stationary choice of weights with a quadratic adjustment permits certification up to coalescing orders. For coverings, planar adjacency forces angular losses on the boundary of a finite collection of exceptional cells.

* [Proof](proof.md) and [interval verification details](certificate.md)
* [Sources, including the earlier two-order proof](sources.md)
* [Internal review, limitations and optional checks](review.md)
* [Work log](log.md), [selected technical events](trace.jsonl) and [file digests](SHA256SUMS)

Run the required [certificate](check.py) from this directory using Python 3.9 or later with the standard library.

~~~sh
python3 -I -B check.py
~~~

Compare the complete output with [checks.txt](checks.txt). The final line should be `PASS`. The independent-arithmetic spot check in [crosscheck.py](crosscheck.py) uses python-flint 0.9.0 on Python 3.12. The [sensitivity test](stress.py) uses the standard library and runs variants of the local certificate in memory. These are internal checks. The catalogue provides no automated checker for this problem.

