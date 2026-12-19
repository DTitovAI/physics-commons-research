# Scope, related work and attempts to falsify the restrictions

## Comparison

[PC-15165](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15165) concerns unlabeled packings and finite changes, including relocations with no continuous path. [Connelly and Dickinson](https://arxiv.org/abs/1201.5965), Section 1.3, give the planar conjecture and distinguish the torus density-gap conjecture. [G. Fejes Tóth et al.](https://arxiv.org/abs/2202.10797), Section 3, survey strong solidity and the older small-perturbation result.

The closest input is [D. Goel, expanded manuscript, Part II, Sections 6–7](https://doi.org/10.5281/zenodo.24569390). The complete hyperbolic theorem in Part I has a different geometry. Goel's Euclidean Theorem 7.1 has displacement $5/26$ for general off-lattice families and $1/5$ when each new center overlaps just three lattice disks. His Lemmas 7.2–7.4 and their proof supply the squared-side area method, the hexagon deficit, the 18 rays and the Fourier decomposition used here. The new ray estimate clips **length** excess before charging it. The resulting $7/25$ criterion requires neither the three-overlap condition nor a fixed assignment.

The intrinsic statements instead use Delaunay triangulations of the actual positions. They constrain the covering radius and the number of exceptional degrees for arbitrary relocations. Reinsertion uses no global labeling of the new triangulation by the old lattice. The $11/10$ test is separate. It asks for a labeling with controlled neighbor lengths and remains conditional on that labeling.

Two earlier studies supplied method ideas. In [Problem 16](https://github.com/OpenRSI-Foundation/physics-commons/issues/1492) deficits were passed to neighbors with a bound on simultaneous receipts. In [Problem 57](https://github.com/OpenRSI-Foundation/physics-commons/issues/1037) an area comparison was summed using the cancellation of degree terms. We use a new charge for opposite angles in a planar Delaunay mesh. Neither the three-dimensional contact-pair hypothesis nor a statistical-mechanical limit is needed here.

The search covered the card, related Commons submissions, the cited references, and queries on triangular strong solidity, a single vacancy, the covering radius and the near-lattice threshold. We did not locate these restrictions there. This is a limited comparison.

## Internal review

* Test the original vacancy. Its covering radius is one, and an empty circle can be triangulated in more than one way. Saturation is the first step. Applying the degree test before excluding the lattice vacancy would be incorrect.
* Count repeated requests. A nonobtuse triangle can receive more than one charge. The vertex table verifies the combined charge. An obtuse neighbor may have the obtuse angle elsewhere. That case has a separate area margin. All inequalities allow equality in the Delaunay angle sum.
* Check the global degree obstruction. Total signed angular defect zero alone permits a single five-seven pair. The translation component of the holonomy is essential. The metric used for this argument is the abstract equilateral metric, independent of the actual edge lengths.
* Check the two budgets of the reinsertion proof. A mixed pair in scaled lengths uses one extra $B_0$, and the later short-edge test uses the smaller actual star baseline. Nonstar faces are counted in actual units. A nearest-site assignment is never inferred from small total excess.
* Check double incidence in the fan argument. A shared face has a fixed relative complex phase. It contributes twice to the gradient but only once to the area. The gradient norm bound uses $\sqrt2$ for the shared contribution. The bond test uses the exact shared phase and a separate Fourier multiplier.
* Check the clipped area bound. On side lengths $1,1,1+2R$ at $R=7/25$, the **unclipped** comparison with the same coefficient $19/100$ fails. Capping the demand is necessary in this proof.
* [check.py](check.py) verifies the rational thresholds and corner inequalities directly. It also checks complex phases, six modes, and boundary identities on finite examples. The additional numerical tests use a fixed seed to test 160000 normalized triangle shapes and 3000 rings. They include obtuse neighbors with a second long edge. They do not establish a global theorem by sampling.

## Unresolved obstruction

There is no bound here on the number of displaced disks, distances between exceptional vertices or size of the intervening six-valent region. The bound of twelve counts exceptional **vertices of a triangulation**, not displaced disks. The hole-radius interval is necessary, with no assertion of sharpness or realizable endpoints. Exclusion of the remaining defect arrangements would require further work. A possible first test is to analyze the two positive and two negative unit defects, retaining translational holonomy and the actual area cost of the intervening strip.
