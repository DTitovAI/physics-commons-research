# Comparison and internal checks

## Source of the question and the bound

[Xinglang Zhang and Zhiqing Cui, proposal #3651](https://github.com/OpenRSI-Foundation/physics-commons/issues/3651) give a precise single-frequency optimization. Their [research note, fixed revision](https://github.com/DelicateNorman/wave-array-spacing/blob/8a64d7cf625616ed4334ad1ab836986d1aac8a6a/proof.md) supplies the two-section lower coefficient $\sqrt{5/(2\pi)}$, an unrestricted upper coefficient $\sqrt{3/\pi}$ and a matching upper result for macroscopic sections under their hypotheses. It also explains why general interlacing needs a separate argument. I rely on their endpoint method and attaining controls. [The accompanying derivation](edge.md) details those ingredients and the dependence on the gap constants.

The proposed improvement in [Sections 2–5](proof.md) is the unrestricted upper coefficient $\sqrt{5/(2\pi)}$. It uses both endpoints to count the length on which the field can stay large. A local integral of the squared spherical derivative removes the contribution of poles in cells with very small field. This is also what forces a positive fraction of weak stations to have nearly maximal gaps on both sides at leading optimality.

## Literature boundary

[Stansell and Pizer](https://arxiv.org/abs/1112.3494) study attenuating line absorbers under volume constraints. [McGuinness and Thomas, Part I](https://doi.org/10.1016/j.ijome.2017.07.005) ([repository copy](https://hdl.handle.net/10468/4839)) examine the influence of spacing for small arrays under constraints. [Yang](https://arxiv.org/abs/2606.08174) studies spectral collision and superdirectivity. These are background for the physical and spectral issues. I did not find the proposed bounded-gap length count or this arbitrary-layout asymptotic in those sources. This comparison is limited to the sources checked.

## Attempts to break the argument

* A large pointwise error in replacing one meromorphic field by the other can occur near a pole. The comparison in (5) uses the larger modulus as the leading field and bounds the other derivative in the spherical metric. Neither a uniform error assumption nor a comparison by the relative field error is needed.
* Tiny nonzero residues still count as full poles in (4). Omitting the local area term would lose the claimed length improvement. The disks in (7) are fixed by separation and have disjoint interiors. The logarithm is bounded there by the absolute field, which has an integrable simple pole. Exactly zero residues are excluded from the pole count.
* Alternating gaps and arbitrarily many changes of scale are allowed. The single amplitude threshold is chosen by averaging over all stations. The active-cell lower bound on the area integral uses three circles separately in each cell. We take the strip thickness to zero after the large-array limit.
* The energy restriction used for the field estimate can be enforced by scaling down. On sequences of positive width the scaling factors stay bounded by (9), which is needed for the necessary condition on the original controls.
* Near the upper gap endpoint the sampled construction can have aliases close to the radiation edge. The second mesh stays fixed away from resonances during each large-array limit. Only then do the mesh parameters approach their endpoints.

[The script](check.py) tests the phase sign and derivative, both modulus branches, the area for one pole, a finite box flux, the counting constants and integer rounding. It includes wrong-sign and missing-pole controls. These tests do not certify the limiting estimates. Please independently check (4)–(8), the endpoint compactness argument and the literature comparison.
