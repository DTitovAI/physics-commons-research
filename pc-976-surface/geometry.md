# Geometry of the constraints and attempts to falsify the rule

[Definition](proof.md) · [Transfer](ends.md) · [Control with a jump](split.md)

## 1. Selection hypotheses and sharp constants

The prescription is phenomenological in its choice of measurement constraints. Here are precise choices under which the constants have no tuning freedom.

1. In the normal bundle fix the smallest integrated squared connection and calibrate ingoing affine scale by the round mean squared focusing term including shear, as in [the optical lemma](optical/observer.md). The spatial axes never enter either minimization.
2. Use the unsigned spin-area normalization of [the spectral calculation](optical/proof.md) on a resolved pair, and require a common concave nondecreasing response with round calibration in arbitrary symmetry frames. The sphere calculation there forces $H_a$ on nonnegative readings. For the scalar fallback take the mean of the two kinematically calibrated readings, each using the greatest corresponding signed level over unknown lifts with the most restrictive corresponding parallelism bound. Use the local spherical value of the squared time factor averaged in area, $a_0^2$.
3. At loss of the plane or of the lift require the correction to this fallback to vanish, and on approaching that set impose unit resolution in normalized label units. Explicitly, bound the RMS correction divided by $a_0$ by the least independent worst-case error of the four levels and competing lowest levels that makes the plane or lift ambiguous. That error is (3) of the definition. Also bound the correction in the same units by the available unsigned spin area. Equivalently the error features consist of the dimensionless labels and the dimensionless mean area, with independent absolute error in the max norm. Losing either the plane or all local frames makes the directional measurement unresolved. This fixes the additional minimum with $d$. A nonzero normalization error near a tie can otherwise multiply a common, nonzero reading. We constrain both the trace and the traceless part for this reason.
4. With no bilateral optical signal take a scalar center obtained by averaging a local, nonnegative, nondecreasing function of the intrinsic Gaussian curvature, homogeneous of degree one in curvature, fixed by the unit marginal sphere. These assumptions force $c_*/2$ since the density must be zero on the nonpositive half-line. Use the product of the RMS light deformations as the available bilateral signal. In the class of inequalities $|M/R-c_*I/2|_2\le L b_*$, the smallest constant compatible with **all** nonnegative mass round calibrations is $L=1/2$. On every round cut with $xy\ne0$ equality holds. Flat cancellation fits this sharp budget even on nonspherical surfaces by (5) of the definition. 
5. Each time keep the closest reading in RMS norm. Both projections are unique by strict convexity of squared distance. Scalar and vector errors consequently enter as $(\Delta E)^2+|\Delta\mathbf P|^2$ in the selected reference frame. A matrix inequality in the operator norm with the same radius would have a term of order $|\mathbf P|$ at the edge of this ball. It could suppress physical first-order momentum. The RMS norm passes [the full flux test](ends.md).

These statements give conditional selection. They neither prove each postulate compulsory in general relativity nor derive the reading as the generator of an evolution. Stability concerns the final measurement. The optical rule itself cannot select a continuous finite timelike normal on this domain by [the two-orbit argument](optical/observer.md).

## 2. A strict check near flat graphs

A possible failure of (4) is cancellation of a real matter perturbation just because the unperturbed reading is zero. We test every spherical-topology boundary of a bounded piece of a smooth compactly supported spacelike Minkowski graph, with its outward orientation. Consider smooth one-sided DEC deformations. The complete first variation of the optical calculation survives.

**Equality in the flat radius test.** In this topology $c_*\ge1$. If $c_*=b_*$, the Hilbert-space inequality (5) is an equality in the co-closed frame. Indeed the pointwise positive part is bounded by the product of half-normalized norms, and the integrated product is bounded by their RMS product. Both norms are nonzero in $L^2$. Equality forces $Y=\lambda\,\operatorname{cof}X$ with one constant $\lambda>0$ everywhere, including the common zero set by continuity. Apply a constant boost of rapidity $(\log\lambda)/2$ to make $\lambda=1$. The spatial shape operator is then umbilic and the time form trace free. Their commutator vanishes. The flat normal Ricci equation gives $dZ=0$, so the co-closed $Z$ on a two-sphere vanishes. The Codazzi equations give constant spatial curvature factor and a trace-free Codazzi tensor for the time form. The latter vanishes. Indeed in conformal coordinates its trace-free components define a holomorphic quadratic differential by Codazzi, and the square of the canonical bundle has negative degree on a sphere. The time normal is therefore parallel along the cut. It is a constant Minkowski vector, and the surface lies in its orthogonal affine hyperplane. A connected compact umbilic surface there is a round sphere. Conversely the round sphere realizes equality. The area normalization gives $x=y=1$ in the outward rest frame.

**Consequence.** On a nonround graph cut the optical ball contains an open neighborhood of zero. The signed pair is an isolated doublet at zero by [the graph index lemma and Theorem W](https://github.com/DTitovAI/physics-commons-research/blob/3caecc2c9e2870efaba9a72e1d90725ada09e07c/pc-976-response/proof.md). The gap bound has positive radius. Thus both projections leave the raw matrix unchanged for sufficiently small deformations. In the round case only the optical ball may be active. At a smooth deformation parameter $t$ the unit-sphere argument in [§2 of the limits note](ends.md) applies with $\epsilon=t$ and $R$ bounded, giving a change $O(t^2)$ in the matrix. The sphere is also a regular chart for the normal. By [the weak response calculation](optical/proof.md), in the initial normalized mean-observer axes,
$$
 M(t)=t B^\dagger J B+O(t^2),\quad
 J=\frac{1}{8\pi}\int_\Omega U_\Omega^\dagger
        (\dot\mu I+\boldsymbol\sigma\cdot\dot j)U_\Omega\,dV,\quad
 B=(\det G)^{1/4}G^{-1/2}.
$$
Here $U_\Omega$ is an initial parallel determinant-one spin frame, $G$ the mean Gram matrix of its traces in the optical frame. This test checks the physical scale on nonspherical flat backgrounds, where a spherical calibration alone is insufficient.

## 3. Dynamical strong fields

On the closed FLRW cuts in [the explicit families, §1](optical/tests.md), $x=\tau/\sqrt2$, $y=(2-\tau)/\sqrt2$ in the slice frame. The new formula gives $m/R=(1-\tau(2-\tau)/2)/2$ exactly. For the degree-two perturbation there the expansion has both signs at $\tau=0$ and the strict energy inequality persists. At the base cut $c_*=1$, $b_*=0$. Uniformly for small deformation amplitude $\eta$ and time $\tau$, $c_*=1$ by positive curvature and $b_*=O(|\eta|+|\tau|)$ by smooth co-closed reduction. Equation (6) puts **both** eigenvalues of $M/R$ within $O(|\eta|+|\tau|)$ of $1/2$. In particular mass stays strictly positive. The same estimate near the equator covers perturbations where both expansions change sign, with $b_*=O(\eta^2)$ if both tensors are $O(\eta)$.

On the [strict-DEC timelike tube](optical/interface.md) the original optical rule jumps. Now $c_*=1$ and
$$
 b_*=\frac{\kappa^2|\tau|}{1+\kappa\tau}\|I+\tau Y_\delta\|_{\rm av}.
$$
Consequently $M/R=I/2+O(|\tau|)$ from **both** sides, with a bound independent of eigenline choices. This uses the same rule as at infinity. A pure shear on just one ray also gives $M/R=I/2$ for the round intrinsic metric. For a nonspherical cut with a whole missing tensor, (4) gives a scalar even if an asymmetric tensor on the other side is nonzero. The scalar therefore takes the same value on all such one-sided data with the given metric and connection, as required by the boost orbit test.

## 4. Checks on what the construction does not imply

* The resolution and optical constraints are additional physical hypotheses. They are applied to all cuts, including positive-mass ones. Neither is inferred from DEC. They may change a raw value even if the modes used to obtain it exist.
* The exact flat zero is a one-way property. The [reversed graph construction](https://github.com/DTitovAI/physics-commons-research/blob/3caecc2c9e2870efaba9a72e1d90725ada09e07c/pc-976-response/sides.md) has a strictly dominant curved filling with boundary data also realized by the opposite side of a flat graph. On that boundary $v_1=v_2=0$ and (5) still holds by the local Gauss equation. So the present rule can give zero there. Conversely, if $c_*>b_*$ then $E/R\ge(c_*-b_*)/2>0$. This last bound concerns energy in the reference frame.
* On the nearly round shell data of [the second variation test](optical/variation.md), $X=Y=(1-\epsilon f)I$, with round intrinsic metric, $b_*=\langle(1-\epsilon f)^2\rangle$. The gap projection is inactive. For $Q$ the raw matrix, the second-order coefficient of $b_*-|I-2Q|_2$ is $\sum_{\ell\ge1}(1-2/(\ell(\ell+1)))\|f_\ell\|^2\ge0$. Here the traceless part starts at second order since the first-order perturbation compresses to $\langle f\rangle I$. Thus the optical step changes the answer by at most $O(\epsilon^3)$ in radius units. The discrepancy at order two with the extension law of [#14761](https://github.com/OpenRSI-Foundation/physics-commons/issues/14761) remains. One cannot infer that extension law from the written flux and sign checks.
* Even for an isolated pair the reference axes are part of the specification. Scalars are invariant under changes of axes. No assertion of a physical translation group acting on the finite region is needed or proved.

## 5. The checks still do not identify a unique prescription

A concrete control retains even the sharp optical bound. In the selected reference frame, keep the energy of (4) and for a constant $\lambda\ge0$ set
$$
 \mathbf P_\lambda=\frac{\mathbf P}{1+\lambda|\mathbf P|^2/R^2}.     \tag{13}
$$
This is applied in the frame fixed by the prescription, before any external Lorentz coordinate change. It commutes with rotations. It decreases the momentum norm, preserves the future cone, leaves the scalar strata unchanged and decreases distance to every scalar in the same RMS norm. The bound (6) still has best possible constant $1/2$, by spherical matching. The new zero-mass set under DEC is contained in the old one. The change is cubic at the flat origin in radius units and $O(R^{-2})$ on either asymptotic end with bounded momentum. Thus it leaves the tests of (9), the spherical answer, the weak first variation, the rigidity implications and continuity intact.

These are different masses on genuine admissible data. Fix sufficiently small $\delta>0$ on the positive side of the strict-DEC tube of §3. In the optical chart as $\tau\downarrow0$ the signed doublet remains separated from its exterior neighbors, $d$ tends to a strictly positive value and [the splitting calculation](split.md) gives a nonzero raw difference $\delta^2/72+O(\delta^3)$ at the limit. Thus the input is nonscalar for sufficiently small positive $\tau$. Both projection radii are positive there. A radial projection of positive radius about a scalar multiplies the traceless part by a strictly positive number. Consequently $|\mathbf P|>0$ on these cuts and $E^2-|\mathbf P_\lambda|^2$ strictly increases with $\lambda$.

The least-change postulate in §1 excludes the extra operation (13). The sign, calibration, flux and regularity tests alone do not imply that postulate. This example separates existence of a prescription from its physical selection.

There is also a stability characterization of the last choice. In either projection step, fix the allowed ball $D$ and its parameters. Require the updated estimate $F(U)\in D$ to satisfy, for **every** possible exact reading $V\in D$,
$$
 |F(U)-V|_2^2+|U-F(U)|_2^2\le |U-V|_2^2 .
$$
Expansion gives $\langle U-F(U),V-F(U)\rangle\le0$. This is exactly the projection condition, as seen either by differentiating squared distance along the segment to $V$ or by expanding its difference at $V$. Thus the least-change update is equivalent to requiring at least the squared size of the correction as error reduction, uniformly over feasible truths. It leaves every feasible input untouched and determines the update even outside the ball. This is a conditional measurement criterion for each fixed data set. No uniform contraction between different geometries is being assumed.
