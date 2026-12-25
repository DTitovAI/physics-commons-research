# Internal review of PC-14293

## Scope audit

The statement asks about invariant laws of packings attaining the comparison density. The proof works directly in hyperbolic three-space, without assuming a periodic quotient or a prior tiling. A single lattice-stabilized orbit suffices. The argument further predicts that this orbit is the same for all maximizing laws when the point of the configuration space is only a collection of horoballs.

## Possible failure modes tested

1. **Incomplete packing or no Delaunay cells.** The clipped volume is a subset of a nearest cell. Missing volume only decreases the possible incoming mass. A member with no active site has strict deficit. For the later connectivity argument one needs a closest member of a component, which follows from the finite packing count on bounded neighborhoods.
2. **A disk with several cap cuts.** In the score inequality the dot-product numerator is $a+b-4/3-ab=-1/3-(1-a)(1-b)$. An open overlap on the boundary of a site disk would put two competitors strictly over the cutoff, contradicting the three-angle condition. Cuts touching at endpoints have no effect on the integrals.
3. **Wrong angular weighting.** Angle is not uniformly distributed on a triangle with uniform area. The tangent of the angle is uniform after normalization. Integrating the resulting reciprocal by a positive-term series gives a rational interval for the density. The script also checks a separate series using the standard Lobachevsky expression.
4. **Boundary averaging and rare defects.** Exhausting a planar cell by a large window would not justify an average for an arbitrarily chosen member. The transport instead uses hyperbolic volume in both variables and an isometry-invariant planar grid average on the leftover. A positive-volume defective cell contradicts unit incoming density almost everywhere in a realization. No common origin on all horospheres is selected.
5. **Different representations of optimality.** The example at the end of the proof tests a two-size decoration where the vertices visible in a single tetrahedron miss tangent pairs in the full packing. The script checks the refinement in a finite lattice patch. The proof uses integer generators for the full refinement. A second component or an unmarked noncongruent orbit would require a failure of the local equality test or the propagation step.
6. **Symmetry versus a lattice.** Transitivity by itself gives no volume bound. The proof separately obtains a finite stabilizer of a tangent triple and a covering by translates of a finite-volume column.

There is no automated theorem checker here. The proof should be examined independently, particularly the equality transport and the distinction between marked tilings and unmarked packings.
