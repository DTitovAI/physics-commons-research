# PC-5491 · Memory up to perfect persistence selects the same finite-observation law

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005491/) · [Proof](proof.md) · [Internal review](review.md)

**Proposed full solution.** Retaining the unwrapped Gaussian state gives an exact two-step recursion. For fixed noise scale $\sigma>0$ the ideal law is unchanged for all sequences $0\le\rho_N<1$. Even reusing a single Gaussian vector at each tick gives the same weak limit. The comparison is uniform over initial data.

On the observed level $M$, the block of local times $2,\ldots,H$ for fixed $H\ge2$ approaches product Haar at order $((3+\sqrt5)/2)^{-(N-M)}$ in the dual Lipschitz distance, with both bounds uniform in the memory parameter. Arbitrary fixed lists are affine images with their deterministic constraints intact. The first random coordinate gives a strictly positive obstruction to convergence in total variation.

Run `python3 -I -B check.py` with Python 3. [Code](check.py) · [Expected output](checks.txt) · [Work log](log.md) · [Selected technical events](trace.jsonl) · [Digests](SHA256SUMS). These finite checks support the derivation. The problem is designated for expert assessment and has no official checking program.
