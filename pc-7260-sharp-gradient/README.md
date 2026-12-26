# PC-7260 · A sharp gradient difference for adding a density

**Proposed full solution of the [public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7260) with an improvement over [#2302](https://github.com/OpenRSI-Foundation/physics-commons/issues/2302).** That earlier submission on another problem already removed the Hartree remainder. Here the gradient cost is reduced from an unspecified multiple of $G[b+\varepsilon a]$ to
$$
 G[b+\varepsilon a]-\varepsilon G[a],\qquad G[n]=\int|\nabla\sqrt n|^2.
$$
Both numerical coefficients are optimal in the sense of Section 5. The inverse power $2/3$ on the added bulk term cannot be reduced at the stated old-density power. The same proof gives a trade-off for every old-density power in $(0,1]$.

* [Proof](proof.md) gives an exact-density kinetic trial, recalls the two-input comparison and proves both optimality statements.
* [Internal review](review.md) checks the scope and the delicate steps.
* [Development notes](log.md) and [selected technical events](trace.jsonl) document the tests and the comparison with the earlier submission.

In this directory run `python3 -I -B check.py` with Python 3.9 or later. Compare [checks.txt](checks.txt). The finite tests use only the standard library. The card calls for expert review of the analytic argument. [File checksums](SHA256SUMS) cover the other seven files.
