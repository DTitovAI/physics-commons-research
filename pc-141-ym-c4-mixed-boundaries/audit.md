# Internal checks and limits of the claims

The proofs are analytic. The controls below can expose errors in the reductions. They do not evaluate the weak-coupling Wilson integrals or replace mathematical review.

## Testing the implication

* **Missing boundary mass.** For a single excited ratio $r=1/10$, relative weight $10^6$ and $t=3$, $R_t=1/1000$ but $B_t=1000$. Equation (1) gives $p>1$. A positive two-state realization is $K=r I+(1-r)\Omega\Omega^*$ with $\Omega$ a positive unit vector close to the first coordinate and a positive end vector near the second, adjusted for this overlap ratio. This is an abstract transfer example. It diagnoses the missing information in an argument using the trace alone. It makes no claim about which Wilson spectra occur.
* **Sign and length.** The longer free denominator is the sole source of a positive interpolation error in (4). It rotates to a section of length $2n$, which is in the induction range. Replacing this denominator by a shorter length would invalidate this use of the range. The rotation of the other coordinate in the second enlargement needs the already enlarged range.
* **Extremely asymmetric supports.** The estimate using both unweighted end-vector norms may lose the area of a distant face. In (9) one first dominates the inserted kernel, then moves half of the long evolution across the absolute value by positivity. This is why the norm at time zero never needs uniform control. The transverse constants in (7) depend on a fixed bound on the aspect relative to the long distance, available at each trim.
* **Boundary interpretation.** All free faces here carry standard Wilson weights on in-box plaquettes, without exterior bonds. No conclusion is drawn about a phase selected by a prescribed boundary field.

## Testing the obstruction

* **Open paths.** The intermediate modes in (10) are raw. Projecting them all to the physical space would remove the nontrivial open-path terms. The exterior arc retains the gauge projection. Only periodic axes serve as transfer directions in the lag estimates.
* **Finite size.** The detours use distinct edges of the circle. Full turns are split into two proper subarcs. The transverse interpolation at the upper face uses a clipped rectangle in temporal gauge. A direct area estimate in the interpolation would give the borderline exponent one and incur a logarithm. The detours give $3/4$ instead.
* **Variation.** Each coefficient sees earlier bottom edges but excludes its own edge. The prefix transformation leaves the coefficient fixed. These are two distinct properties, needed respectively for the Haar Jacobian and the second derivative. No random choice of a direction inside integration by parts is needed. A basis direction is selected by its averaged squared response.
* **Normalization and sector.** A small time increment is inconclusive without a norm lower bound. Equations (18)–(20) give this bound before the infinite-time limit. The cylinder stays finite in both spatial directions during that limit. A center cut acts nontrivially on $f$ and trivially on the plaquette. Equation (21) cannot be substituted as a lower bound for the neutral correlation.

## Reproducible controls

[Exact arithmetic](certificate.py) verifies the degree-36 polynomial comparison at the endpoint and its coefficient signs, 1,200 rational spectral tests including 544 in the doubling range, the missing-mass example and a small-$b$ case. [Geometry](geometry.py) checks rotated sections for three base sizes, face trimming including a long outlier, edge usage and bounded interpolation factors. [Matrix checks](walk.py) use deterministic noncommuting $SU(2)$ and $SU(3)$ examples. They check the center transformation, the rotation group law and inverse, the differentiated winding trace and 80 face curvatures by finite differences. Only the time-zero coefficients and individual face maps are tested numerically. See [output](check_output.txt).

The comparison with earlier work is limited to the sources identified in [the statement](proof.md), the block description and the public submissions inspected. No priority certification or independent expert review is implied.
