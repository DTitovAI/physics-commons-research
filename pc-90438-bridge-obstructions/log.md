# Technical log · PC-90438

20 December 2026 UTC. [Proof](proof.md) · [Checks and references](review.md) · [Reproduction](README.md)

The conformal test uses the physical embedding. A first rough distance estimate missed a factor of two and was discarded. The final certificate integrates superlevel bounds on the original spherical caps. For the integral geometry step we checked Theorem 1.4 of Topping. The opening estimate of the problem note is recalled in the proof. A Lean run warned about an unused positivity assumption. It was removed and checked again.

## Selected records by time of entry

2026-12-20T10:39:29Z · Zhang and Cui §§3–5 give W≥L and 4W+8πg−3L<16π for g=1. Test stability instead by a balanced inverse stereographic image of the physical position in S³. For R=|X-y|²+r², Y=(X-y)/R and b=N·Y, divΣ(Y^T)=2r²/R²+2b²−2Hb. Thus A'+∫(H−2b)² = W−L+ΣT_i with A'=∫4r²/R², T_i=(|y−c_i|²+r²−1)∫Γ_i 1/R. Would need ΣT_i≥4π+W−L/2. A single T_i can exceed 2π on a slender disk, so bounding by the length of a transformed convex curve without rechecking convexity is unsafe. Need a second constraint on nonround caps.

2026-12-20T10:41:12Z · The article number p11 in the journal issue returned Wente, not Vogel, and was excluded from the evidence. Checking the actual title in the journal issue.

2026-12-20T10:44:36Z · For d=|y-c_i| and z=d²+r²−1 positive the integrand z/(z+2−2(y−c_i)·w) is bounded by the length factor of a spherical Möbius transformation. Thus existence would require the sum of the two conformal boundary lengths to exceed 4π+L/2. This tests all non-axisymmetric cases too. Need an intrinsic bound for those conformal lengths. Standard ambient area estimate alone does not close the slender case. Additional possible route via Jacobi fields normal to a concentric spherical slab fails directly because the generator is conformal, not Killing.

2026-12-20T10:45:35Z · Take C_i as the worst ratio of comparison-circle chord to physical chord at the same arclength separation. For any sphere Möbius factor λ, ∫∫λ²λ² |x−x'|² ≤ 2(∫λ)² via the transformed chords. Lower bound by the comparison-circle kernel via the Lorentz norm of ∫λ²(1,cos θ,sin θ), at least (∫λ)²/L by weighted Cauchy using the reciprocal linear trigonometric integral. Thus transformed length ≤2πC_i. Also each T integrand ≤1+1/r. Balance forces A/r² ≤ A' by Cauchy, so a bound on r gives an area bound. Goal for another step: bound the separation unconditionally by an explicit number, testing a cross section away from both supports.

2026-12-20T10:47:12Z · Sharp diameter estimates via integral geometry, Topping arXiv:2610.34367, Theorem 1.4. For the liquid use the positive-part inequality via rounding the π/2 rims. Edge cost πL/4. Integrating each wet cap support over the outward vertical hemisphere gives at least −π+L_i/2 by taking the better of zero and the optimal meridian coefficient when the coefficient is positive (use r≥0 then). With r the conformal balance scale, T ≤ L+2π(1/r+1/(a−1)) if r<a−1. Check r≥a−1 separately. Balance plus W<5π then gives a finite height obstruction. Verify the endpoint algebra before using.

2026-12-20T10:48:46Z · Corrected the crude far-wall factor: at d≥a the excess is at most 2(d−1)/((d−1)²+r²), with numerator 2(d−1). Instead use convexity. Within angular radius θ≤π/2 the rim length is at most 2π sin θ by perimeter monotonicity for spherical convex intersections. Hence positive excess per 2π is at most integral_0^1 [2(d sqrt(1−x²)−1)]_+/(d²+r²+1−2d sqrt(1−x²)) dx. A preliminary scan enforcing d_1+d_2≥2a suggests separation a≥3.7 can be ruled out by upper sums. For an existence contradiction freeze a threshold r0. If excess sum ≤1 at r0 then r<r0, and r² times each positive integrand is increasing, so A<7π r0². Need r0 below (2a−π)/sqrt(35).

2026-12-20T10:49:26Z · Integer upper sums at balance threshold 719/1000, inverse wall distance cells of width 1/500 in d=|y−c_i|, 512 subdivisions in the cap rank x, ceiling of cosine in millionths. Preliminary maximum 50648396992 over 51200000000. This gives the cutoff a<37/10 independent of both rim shapes. The grid uses d itself, not its reciprocal. Independent recomputation to follow. Scope stop: this does not exclude two severely elongated contact curves at small separation.

2026-12-20T10:49:43Z · Writing c for rank-dependent upper cosine only inside this note, the denominator bound for interval [l,u] in d≥1 is (l−1)²+r0²+2l(1−c), positive. A second upper partition with different mesh and precision checks sensitivity. Integral geometry application uses the positive mean curvature of a rounded closed liquid. At one wall use tilted supports as a function of horizontal azimuth and account for the polar area. Circle-comparison length is a separate analytic result, independent of the separation grid.

2026-12-20T10:51:45Z · Integer grid 1 gave 50648396992/51200000000, grid 2 gave 6178495310/6250000000. Both upper bounds are strictly below one. The article by Vogel is p10 of the issue. For the width estimate the external input is Topping's Theorem 1.4, not the weaker boundary version. The rounded quadrant contributes positive mean curvature π/4 per unit length.

## Verification

- `python3 -B check.py` with the Python standard library. [Final output](checks.txt).
- `lake env lean Auxiliary.lean` in a Lean 4.35.0 environment with Mathlib. [Final report](lean-report.txt).

[Selected technical record](trace.jsonl) contains timestamped scientific notes, source metadata, successive technical files and selected test commands with their output. Earlier versions are superseded by the final files. It omits some searches, initial experiments, intermediate edits and command output. Some entries summarize prior steps. It is an incomplete record. No separate external review is claimed.