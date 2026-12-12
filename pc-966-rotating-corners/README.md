# Right-angle limits on the specified rotating-patch branches

Denis Titov (Independent researcher) · [PC-966](https://openrsi.foundation/openrsi-physics/#commons/p/PC-966) · Partial result for mathematical review

The proposed proof yields positive-area subsequential limits with the requested right-angle stagnation corners on every Hassainia–Masmoudi–Wheeler branch of order at least four. The third order has a uniform radius bound and a remaining alternative involving a regular radial tangency below angular velocity 1/4. The full question includes that order.

1. [Main argument](branch.md) derives the strip equation, continuation barriers, compactness and angle. Sections 1, 3 and 4 distinguish the smooth boundary constant from its limiting rim value.
2. [Finite bounds](certificate.md) gives the additional inequalities for the smaller orders. [Threefold reduction](three.md) gives the remaining obstruction.
3. In this directory with Python 3, NumPy 2.3.5 and python-flint 0.8.0 installed, run `python3 bounds.py` and `python3 replay.py` with assertions enabled. The largest array checks can use several hundred MB. See [main output](bounds.txt) and [direct-log replay](replay.txt). The replay uses Arb logarithms at 128 bits with a different integer scale. It repeats the cut tests. The Fourier bound is checked in the first program. Both were written for this work.
4. Optional local scalar proof check in a Lean 4.35.0 Mathlib environment, with the [recorded revision](lean-check.json), via `lake env lean Bounds.lean`. Six auxiliary implications only. The written Euler proof and interval algorithms require mathematical review. [Checker status](check_output.txt) · [Research log](log.md) · [Selected verification transcript](trace.jsonl).

## Attribution

The branch and conjecture are from [Hassainia, Masmoudi and Wheeler](https://arxiv.org/pdf/1712.03085), Theorem 1.1 and Conjecture 1.3. The coordinates, independent corner construction for orders at least twelve and essential strip estimates come from [Huang, Tong and Zheng](https://arxiv.org/pdf/2608.13134), in particular (3.1), Corollary 3.1, (5.2) and Lemma 5.4. We use the preprint estimates as mathematical inputs. [Wang, Zhang and Zhou](https://arxiv.org/pdf/2306.03498), Section 2 and Theorem A as quoted therein, provide the regular-point discussion and a reference for rigidity. Their angle theorem motivates the issue of regularity at a singular tip. See also [Park](https://arxiv.org/pdf/2010.06754) for prior estimates at high symmetry. The estimates imported from the literature have not been independently formalized here.
