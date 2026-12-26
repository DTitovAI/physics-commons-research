# PC-5492 · A dyadic spatial model with correlated coarse readings

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005492/) · [Proof](proof.md) · [Internal review](review.md)

**Proposed full solution.** On each square mesh a triangular transformation of two angles couples the two positive lattice directions. The dynamics also mixes backwards neighbors and aggregates four children. Microscopic kicks are independent over space and time. A deterministic input gives a random coarse field at time two with nearest-neighbor connected correlation $\alpha^2/2$ in both axial directions.

A noise component of weight $\epsilon_N$ uniform on an angle square of width $\delta_N$ suffices when $4^N\epsilon_N\delta_N^2\to\infty$. This includes kicks whose entire support shrinks to zero. For the mixture with a zero kick the condition is necessary as well. Convergence is in total variation for each fixed finite set of observations.

Run `python3 -I -B check.py` with Python 3.9 or later. [Code](check.py) · [Expected output](checks.txt) · [Log](log.md) · [Selected technical events](trace.jsonl) · [Digests](SHA256SUMS). There is no official checking program. The finite tests are internal.
