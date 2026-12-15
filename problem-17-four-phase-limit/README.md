# Sharp density for Kuramoto networks with at most four limiting phases

Denis Titov · Independent researcher · 15 December 2026

[OpenPhysics-Bench Problem 17](https://openrsi.foundation/openrsi-physics/#task-kuramoto-dense-graphs) · Partial analytic result for mathematical review

Consider strictly stable nonsynchronous equilibria of the homogeneous Kuramoto model on simple undirected graphs. Use minimum degree divided by $n-1$. For graph sequences whose phases converge in distribution to **any** measure on at most four points, the largest possible limiting density is
$$
 D=0.69290770636958636365\ldots .
$$
The points, weights, fine splitting and edges can all vary. There may be arbitrarily many distinct phases at finite $n$. At the optimum the phases concentrate at the corners of a square in the proportions $p:1:1:1$ up to dihedral symmetry, with $p=0.82528458\ldots$. Equivalently the upper bound applies if each phase can be assigned to one of four varying centers with mean squared error tending to zero. This follows by subsequence compactness of the centers and their four populations.

The constant and matching construction are due to [K. P. O'Keeffe, Theorem 1](https://arxiv.org/pdf/2610.21271v1). The new claim is an upper bound with rigidity. It leaves open both an improved explicit graph with at most 4,000 vertices and the global critical connectivity.

## Reading and checking

1. [The uniform case](proof.md) reduces graph stability to four masses and proves the sharp bound by testing two perturbations together.
2. [Exceptional vertices](outliers.md) replaces uniform convergence by convergence in distribution using a clipped minimization for each exceptional vertex.
3. [Cycle currents](cycles.md) removes the specified square geometry and gives a necessary circulation condition for any asymptotic improvement.
4. [Exact arithmetic verifier](certificate.py) and [subdivision data](tree.json) prove the finite inequalities used by the first two arguments. Run the following in this directory with standard Python 3.10 or later.

~~~sh
python3 -IB certificate.py
python3 -IB replay.py
~~~

Compare the first output with [outlier-checks.txt](outlier-checks.txt). The [earlier output](certificate.txt) predates the additional 3,520 inequalities. The verifier uses no external libraries. A symbolic identity in the proof treats the only zero coefficient. The graph reductions and the circulation argument require mathematical review. The second command checks the [technical record](actions.jsonl) against the supplied files.

[Development notes](log.md) · [Attribution and scope](sources.md)

