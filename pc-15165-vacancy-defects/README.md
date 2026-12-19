# PC-15165 · One vacancy in the triangular disk packing

Denis Titov · Independent researcher

Partial result. With disk diameter one, a counterexample has covering radius strictly between $16/25$ and $49/50$ and at most twelve vertices of Delaunay degree different from six. The allowed nearest-site displacement for the rigidity theorem rises from $5/26$ to $7/25$. A separate short-bond criterion does not assume a displacement bound.

1. [Statement, angle accounting, holonomy and lower radius cutoff](proof.md)
2. [Boundary forces, a bond criterion and clipped ray estimates](mesh.md)
3. [Upper radius cutoff without any labeling assumption](insertion.md)
4. [Relation to earlier work and internal checks](review.md)
5. [Development notes](log.md) and [selected technical events](trace.jsonl)

Run from this directory with standard Python 3.9 or later.

```sh
python3 -B check.py
```

[Recorded output](checks.txt) includes rational checks and supplementary finite tests. The program does not search all packings. The card lists expert verification with no checking program.
