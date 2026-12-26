# PC-4588 · Distance and entropy production under momentum diffusion

**Proposed full solution for the weak control model in the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004588/).** At positive temperature T the limiting distance is the ordinary quadratic Wasserstein distance of the position marginals divided by T. It is zero for any two states with the same position law. The limiting metric action measures only the motion of this marginal.

[Proof](proof.md) gives the formula at every positive regularization, the variational limit on paths and the entropy infimum for the degenerate equation with prescribed endpoints. The upper bound uses localized damping and motion of packets by gradient controls. Following one specified path exactly is a different optimization. The proof gives examples of a strict difference in actions and a zero infimum without a minimizer.

The control can depend on position and momentum. Trajectories are weak in time with smooth positive spatial densities satisfying Poincaré at each time. There is no uniform constraint on the Poincaré constant or the derivatives of the driving potential. The statement does not concern protocols limited to a kinetic energy plus a position potential.

[Internal review](review.md) · [work log](log.md) · [selected technical record](trace.jsonl). Run `python3 -I -B check.py` in this directory with Python 3.9 or newer. [The output](checks.txt) checks finite examples and matrix identities. The argument for the infimum and the path limit is analytic.
