# Relation to previous work and scope of the counterexample

## Question being answered

[Klatt, Steinhardt and Torquato, PNAS 2022](https://paulsteinhardt.org/wp-content/uploads/2023/02/pnas.2213633119-1.pdf) examine whether strong stealthiness and associated structural conditions are essential for gaps surviving at infinite size. Their construction imposes trivalent topology, discussed on page 2. The [Physics Commons formulation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15509) allows a general isotropic ergodic disordered network of disks and walls. The present graph has many degree-two vertices. Every extra vertex adds dielectric material outside the wall. The proof addresses that broader formulation. It does not contest a numerical observation about any particular trivalent ensemble.

The requested necessity is a conjunction. A bounded-hole network with ordinary area-order lower bounds on number variance suffices to refute it. The construction leaves open the role of the bounded-hole condition taken alone. Contrast is finite but can be extremely large. The frequency-ratio claim compares different designs. For any one design all parameters, including the point law and density, are fixed throughout the thermodynamic limit.

## Specific comparisons

* [Vynck et al.](https://doi.org/10.1103/revmodphys.95.045003) give background on spatial correlations. [Skolnick et al.](https://arxiv.org/abs/2606.22300) study gyromorphs and gap filling by localized states. [Steinegger et al.](https://arxiv.org/abs/2607.13199) optimize overlap in stealthy networks. The test here excludes the entire spectrum in an interval by a whole-plane form estimate.
* [Evan Schöpke, PC-381, issue 184](https://github.com/OpenRSI-Foundation/physics-commons/issues/184) gives a related high-contrast common-gap construction involving an elliptical inclusion. My earlier [PC-381, issue 1854](https://github.com/OpenRSI-Foundation/physics-commons/issues/1854) treats prescribing several gaps in a connected dielectric. I reuse the idea of separately controlling both forms by testing a subspace and its complement. Here the graph decoration is required to consist of a single disk radius and a single wall thickness. The logarithmic cost of a small disk and the slicing bound on the connecting walls separate the TM scales while preserving the TE estimate on faces. The randomness gives a direct lower bound on the structure factor of the actual vertices and on the covariance spectrum of the material.
* [Gloria and Penrose](https://arxiv.org/abs/1203.1140), Proposition 2.1, supply the random parking input. No optical property of that process is assumed.

## Failure tests

1. Infinite-dimensional trial spaces alone would give no exclusion. The projections are bounded on the form domain for each design, and the sign change on the two summands gives coercivity on the entire space even without an orthogonality hypothesis.
2. A crude ball-volume estimate for the TM field on walls would lose the width factor and could close the overlap. The transverse line estimate gains $w/h$. With $w=h^{7/2}$ its mass error is $o(r^2)$.
3. Replacing actual vertices by redundant marks on straight walls would leave the dielectric unchanged. Each random disk contributes a positive-area patch disjoint from every other change. The conditional spectral lower bound therefore survives testing the material itself.
4. Allowing the scale to vary with the sample could produce an apparent finite-size gap. The constants in the deterministic estimates do not depend on sample size or on the edge coins. Scaling to a prescribed density is one global dilation.

Independent mathematical review is requested, particularly of the uniform estimates and the geometric scope. The comparison does not establish a priority claim. No formal or independent verification of this proof is asserted.
