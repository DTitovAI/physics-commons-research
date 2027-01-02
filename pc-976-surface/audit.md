# Coverage and reproduction

[Final statement](proof.md) · [Source list with fixed inputs](optical/sources.md) · [Selection of development records](trace.jsonl)

## Scientific checks

* Sign uses the **induced** spin lift and the index of the interior boundary problem. The selected lift need not extend. Flat cancellation uses the **least** residual over the lifts and the pointwise flat Gauss equation. The optical projection is allowed to raise a raw reading, so checking that its ball contains zero on Minkowski data is essential.
* A vanishing trace and a vanishing tensor are different. The two RMS norms use the full tensors. The bound (6) is uniform where a tensor is lost. At a tie of spin lifts, an exterior level collision or loss of all evaluation frames, the inner radius vanishes. At an internal coincidence the splitting is bounded by the signed splitting. No positive lower bound on any spectral gap is in the domain.
* The sphere calculation covers both signs of the spatial expansion. The time-symmetric decreasing-radius example in [the threshold proof](rigidity.md) has strictly dominant matter and zero mass. This excludes an unconditional rigidity claim with that calibration, even for a completely different prescription.
* The [local calculation](local.md) retains the two-plane correction $C/36$ in addition to the interior $C/60$. Omitting either changes the vacuum coefficient. Separate tests of the final radius are needed when the second form at the center is isotropic and when it is anisotropic.
* The large-cut convergence proof fixes axes by comparison trials. No compactness of constant boosts is assumed. A scalar estimate on the invariant mass would be insufficient. The local frame result (11) follows by determinant normalization, with arbitrary point frames excluded at a loss of invertibility.
* A possible stronger requirement would be an ambient tangent vector with bounded components in every regular initial frame, determined exclusively by boundary data. Equation (12) precludes this together with nonzero marginal-sphere calibration on the indicated families. A fixed reference is essential. Another possible requirement would be physical uniqueness. Equation (13) shows that even adding the two local terms (14)–(15) does not force it. No assertion of completeness for those stronger requirements is made.

## Local checks

From this directory with Python 3 and NumPy run the following commands. The last line checks file integrity on systems with shasum.

~~~sh
python3 -B -W error stress.py
python3 -B -W error angular.py
python3 -B -W error tube.py
python3 -B -W error residual.py
python3 -B -W error local.py
python3 -B -W error optical/checks.py
python3 -B -W error optical/sphere.py
python3 -B -W error optical/direct.py
shasum -a 256 -c SHA256SUMS
~~~

[stress](stress.py) · [output](stress.txt). This covers 6,161 spherical parameters, 12,000 finite input tests including different lifts, collapse limits, an incorrect norm as negative control, 1,200 inertia and boost checks in finite matrices, 1,001 rational radial nodes and 2,340 exact bisector comparisons. The algebraic samples need not all be realizable as boundary data.

[angular](angular.py) · [output](angular.txt). The two cutoffs 3 and 5 retain all azimuthal indices. The experiment excites all three momentum components. It compares the projected and pointwise transported matrices to the limiting coefficient, tests unitary changes of reference and includes a control without gain. The asymptotic theorem uses the continuum argument in [ends.md](ends.md).

[tube](tube.py) · [output](tube.txt). Both sides of the same collar, at absolute time $10^{-2},10^{-3},10^{-4}$. The pre column keeps the new inner step and sets the outer radius large, the post column applies the final bound. The numbers are RMS distances to $I/2$ in radius units. At the last time magnitude the cutoff-five value falls from about $7.125\cdot10^{-5}$ to about $7.20\cdot10^{-7}$. The fixed numerical parameters are for the angular operators. Strict DEC of the constructed spacetime is proved for sufficiently small parameters by openness, without a certified numerical range. [residual](residual.py) · [output](residual.txt) checks the mass and half-splitting coefficients of the prior rule in axial sectors. The proof uses the full elliptic gap.

[local](local.py) · [output](local.txt). A fourth-moment cubature uses the axes and the cube corners. The low-plane correction uses angular differentiation of the quadratic source, without assuming the complementary eigenvalue in the differentiation. All 276 pairwise sums with repetition from a spanning list of 23 inputs, plus 200 random combinations and their 200 rotations, check the matrix and scalar contractions. The checks include the three momentum signs, curl, curvature commutator and the two radius arguments. These test algebraic identities, without asserting geometric realization of every sampled jet.

[Earlier check details](optical/audit.md) describe the three optical programs. Results are internal diagnostics. Last digits can depend on the linear algebra implementation. There is no official checking program or independent review of this manuscript.

## Relation to earlier results

The [seven direct submissions and the analytical inputs](optical/sources.md) distinguish the signed-index construction, spin ambiguity, observer choice, flat response and exterior comparison. The present extension changes the observable as well as fixing the observer. Its continuity theorem, two-component radius estimate, local curvature coefficient, singular-value threshold, and obstructions (12)–(13) refer to the indicated definitions. The scalar-flat continuation is a separate physical postulate. This construction does not impose it.

The [review by Szabados](https://link.springer.com/article/10.12942/lrr-2004-4) describes the range of physical desiderata. [Brown, Lau and York](https://arxiv.org/pdf/gr-qc/9810003#page=1) supply a null-cut energy comparison for the local check. Related spin work includes [Reall](https://arxiv.org/pdf/2410.11956), [Raulot](https://arxiv.org/abs/2609.08720) on curvature bounds for spin fillings, and [Chow](https://arxiv.org/abs/2612.15231) on spin positivity and rigidity for other masses. Our threshold concerns the signed count of this operator. It is not a rigidity result for Wang–Yau mass. We claim no priority for the small-sphere criterion, the Bel–Robinson combination, projection theory, or the standard spectral methods themselves. This comparison is limited to the materials consulted.
