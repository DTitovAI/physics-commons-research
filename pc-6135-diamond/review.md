# Internal audit of the diamond argument

This is an attempt to falsify the argument by the same research workflow. It is not outside review.

## What must survive

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/) asks for explicit sufficient conditions in two or three dimensions. The decisive quantifiers are all sequences of exact minimizers as the particle count tends to infinity, selection of actual particles as roots, subsequential unscaled local convergence, and the full period group of the limit. The proof is for a family in three dimensions. The examples are engineered inverse-design interactions. Broader applicability to physical pair laws and the separate planar 12–6 milestone are outside the claim.

- Stability, finite attainment and no imposed minimum separation are addressed in §2. Even in the absence of strict binding one can place the finitely many limiting clusters at finite mutual distances with nonpositive cross energy.
- An energy-per-particle limit alone would not suffice. Equations (9), (10) and (14) force typical centers with simultaneously small local errors. The root is never shifted off a particle. Compactness is used only on the final frames in (2). Translation by the basis offset fails on the other site, so there is no additional period.
- A global orientation or a defect-free finite minimizer would be stronger than what is proved. The macroscopic statement allows grains and a vanishing fraction of outliers.

## Attempts to break the geometry

A first-contact-only score fails. For example the six columns specified by the triple $(3,-2,-5)$ and the three extra columns in the six-contact line of [checks.txt](checks.txt) realize six contacts with mutually allowed distances. They defeat a reward on four contacts alone. The weighted test charges missing second neighbors. In the five-contact upper estimate the margin would disappear already at reward $0.20$. The tested interval is $[0.210,0.216]$.

Two exact tetrahedral stars can have the wrong relative turn. At bond $t_1$ the outgoing steps $t_j+(2/3)t_1$, $j=2,3,4$, together with $-t_1$, also make a regular tetrahedron. But the second endpoint $(5/3)t_1+t_j$ is at squared distance $25/9$ from $t_j$. Its scaled squared distance $25/3$ is forbidden. The projection argument in §4 excludes the entire continuum of incorrect registrations up to the stated error, including small distortions. The covering argument in §5 is needed separately to exclude extra particles inside a reconstructed region.

The column rounding step must allow all distances above $63/4$ in the scaled variable. Both implementations retain the continuous interval all the way to $-10$. They test necessary conditions, with no random coordinate sampling. A graph that still contains a large clique would only be inconclusive.

### Second computation

[check.py](check.py) uses adjugates, recursive subdivision, two-sided polarization and a coloring bound. [crosscheck.py](crosscheck.py) is a separate implementation of the same geometric reduction. It uses Cramer's rule and a uniform partition of the far interval into 21 closed pieces of width $1/4$. It permits a larger product tolerance $1/384$ in place of $1/512$. All three six-contact presentations are tested, with the surviving boxes halved once more in active coordinates.

For a box with center $x$ and offset $e$, maximize $Q(e,e)$ on vertices, valid by convexity. Drop it for the lower norm bound. Bound each linear term coordinatewise. Bound $2|Q(e,f)|$ by $Q(e,e)+Q(f,f)$ for the mixed term. The lower tangent bounds for $Q(x\pm y,x\pm y)$ give the two further restrictions on products, including twice the product tolerance after dividing by two. The code uses positive units $48\cdot16^2\det M$. The clique search branches on inclusion or exclusion of a minimum-degree vertex, discarding it immediately for insufficient degree. The last two six-contact cases omitted by the first program's relabeling thus receive direct checks. Counts are 29 and 31, respectively. The shared mathematical reduction and its rounding estimates still need human review.

The second program also brackets the cap estimates by rational cosine Taylor bounds (through degrees 22 and 24) and Machin's formula. It tests the shell counts, all four stabilizers, and the following failure modes.

- With only orientation-preserving permutations, a skew rotation about the fixed bond survives. Counting reflections in (13) matters.
- Omitting a single chord of a distorted star spoils the centroid identity. Replacing the force coefficient 8 by 7 spoils scalar balance. In a patch of 864 sites with a central vacancy, 410 have full first and second stars. The path-omission identity at each of these roots passes, including near defects.

## Long distances and scale

The factor of two in (4) was checked by writing the sum over ordered pairs and removing $NJ(0)$. The constant Fourier coefficient vanishes separately on both cosets, even as the spacing varies. Subtracting the affine terms in §2 preserves the opposed slopes and leaves a residual with zero scalar derivative in (5). Smallness alone would leave an extensive error. In (12) each prefix is invertible on its image even if a word revisits a particle. The upper bound on missing states is per position. In the summed remainder the two dyadic powers after (9) are $R^{-12}$ and $R^{-14}$.

For (3), the coefficient at the logarithmic endpoint is $4\pi$ from direction integration times $\pi$ from the first variation of the crossing volume, before the energy factor. The shape proof uses the finite nonzero fractional scale only for $3<s<4$. At $s=4$ a leading logarithmic equivalent does not prove the fixed-annulus deficit tends to zero by this argument. No spherical shape is inferred for an inverse-sixth tail.

## Scope of verification

Sources and closest comparisons are in [proof.md, §10](proof.md). The internal scripts do not certify the analytic estimates, the rearrangement argument or novelty. The [official checker](check_output.txt) seeks a Lean file for a different potential and dimension. Its output gives no validation of this result.
