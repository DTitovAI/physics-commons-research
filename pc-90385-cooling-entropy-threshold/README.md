# PC-90385 · A local entropy threshold for inelastic hard spheres

Proposed full answer to [the stated near-elastic limit question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90385). The result identifies the local index with the interior fast-collision root for restitution sufficiently close to one, below one. The limiting index is (√3−1)/2. No conclusion at the exact weight is needed.

- [Main proof including nonlinear excess](proof.md)
- [Stationary tail bounds, fixed and joint limits](tails.md)
- [Quadratic coercivity on the mass and energy tangent space](coercivity.md)
- [Scope, comparison and internal checks](review.md)
- [Technical log](log.md)

The lower side and the split criterion are due to [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3374). The proposed new direction is sufficiency with no common radius. Run `python3 -B check.py` here for auxiliary checks only. Independent proof review is requested.
