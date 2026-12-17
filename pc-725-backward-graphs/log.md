# Investigating global Lipschitz graphs

17 December 2026 UTC · [Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-725). The quantifier is over smooth steady forces, with the unmodified semiflow and a graph over the entire finite-dimensional plane. A low-mode history reconstruction or an inertial manifold for a modified equation does not establish this. Test global invariance at large amplitudes using the energy and enstrophy balances. The fallback goal is a class with an exact graph or an obstruction to a class of candidate graphs. Stop if the geometry of arbitrary Lipschitz graphs is out of reach.

First-mode cancellation in [PC-1636](https://github.com/OpenRSI-Foundation/physics-commons/issues/2455) suggests subtracting a fixed multiple of energy from enstrophy. This estimate distinguishes the first eigenspace from higher modes. The second question is what a finite-dimensional projection controlling pairwise distances forces on the entire graph, including its large-amplitude part.

First pass. Work in backward time and compare the Dirichlet quotient to the growth of energy. The fixed low-mode test only uses a finite-rank approximation to the base projection. An escaping solution would satisfy $D=O(\sqrt y)$ from the speed of the low projection, but the spectral variance forces a higher power if the high fraction stays strictly below $2/3$.

Second pass. At equality the power comparison alone gives no contradiction. Retaining the nonnegative remainder shows both that $D/\sqrt y$ tends to a positive constant and that the normalized high component is nearly on one thin spectral band along selected times. A fixed short shift in log energy then moves that band completely away, while the normalized vector has bounded speed in this variable. This also allows an integrable positive excess.

Stop at this condition. No small global slope is part of the public question. A return would require a mechanism forcing backward completeness for an arbitrary slope or a construction valid outside the absorbing ball. The comparison with classical backward solutions is in [review.md](review.md).

[OpenPhysics-Bench task collection](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) used locally for scope and checker invocation. The official target concerns the full question. The selected UTC technical record includes retrieval metadata, mathematical tests, file versions and local checks. It records selected steps and summaries, with the final files controlling in case of revisions.
