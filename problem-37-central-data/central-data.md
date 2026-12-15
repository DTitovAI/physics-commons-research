# How much central data determines a sixth-degree elastic law?

See [prior submissions and scientific scope](sources.md). The discriminant freedom on a whole spherical slice is background. The claim here is about recovery from local data on a single equilibrium.

Supplement to [the certified example and inverse theorem](proof.md), in the same continuum model and notation. This concerns the identifiable part of the constitutive law. It does not optimize compactness. The central normalization is $u(0)=v(0)=1$, $F(1,1,1)=1$. A jet of order $k$ includes coefficients from 0 to $k$ in $x=r^2$. Statements on jets concern regular solutions with the indicated expansions, with $x\,d/dx$ acting termwise to that order.

## Sharp orders

* For the certified star, and generically in the sense below, the jets of **density and radial pressure through order 10** fix the degree-at-most-six symmetric law modulo $\mathbb R\Delta$, where $\Delta=\prod_{i<j}(X_i-X_j)^2$.
* If only **radial and tangential pressures** are supplied, order **11** suffices, assuming positive central pressure.
* On a nonempty open set of strictly causal radially stable stars near the example, neither order can be reduced for local identification throughout an open set. These lower bounds refer to the two stated data formats. They are not a per-star assertion about all exceptional laws.
* Consequently, for either sufficient set of jets of the example, the compatible causal laws for its regular branch have exactly the coefficient range in [the main theorem](proof.md). In particular, a single non-isotropic measurement of the tangential transverse squared speed on that branch fixes the last coefficient, since its slope in $\lambda$ is $4v(u-v)^4/L$.

## Proof of sufficiency

Write $q=p_t-p$, $H=\rho+p$, and $g=1-2h$. The equations imply
$$
 h_j=\rho_{j-1}/(2j+1)\quad(j\ge1),\qquad
 q=x p'+H(h+xp)/(2g).
$$
Thus the first data set gives the tangential pressure jet through 10. In the second, $2(q-xp')=H(h+xp)/g$ determines $\rho_j$ successively for $1\le j\le10$ from the coefficient of order $j+1$. Its multiplier is
$$
 1/3+p_0+(1+p_0)/(2j+3)>0.
$$
All other terms use lower density coefficients. In both formats the log-strain equation of Section 2 of the main proof determines the order-$j$ coefficient of $s=\log(u/v)$ with divisor $j+3/2$ for $j\ge1$. The volume equation then gives the coefficients of $\log v$ with divisor $j$. This recovers the common strain jets through 10.

With the strains now fixed the data consist of linear functionals of the law. Use the 23 symmetric monomial sums, omitting the orbit of $(0,2,4)$ to form a minor. For each of the 22 rows use the density at zero, the radial pressure coefficients 0 to 10 and the tangential pressure coefficients 1 to 10, in that order. For a monomial of ordered exponents $(l,m,k)$ the three evaluations use $u^l v^{m+k}$ times $1,2l-1,2m-1$, respectively. Sum once over each distinct permutation. The matrix has nonzero determinant. The [standalone calculation](pressure_rank.py) gives residues **467680, 925336, 802701** modulo **1000003, 1000033, 1000037** respectively. It works with exact rational input reduced in each field, verifies the primality and all pivots, and substitutes the strain jets back into the equations. One nonzero residue is enough. Since $\Delta$ and its gradient vanish on the spherical slice, the kernel in the 23-dimensional space is precisely its span.

For the example, every such perturbation leaves the entire spherical dynamics unchanged. The regular branch is unique within the smooth class. Indeed its coefficients through order 23 are unique by the centre solves in Section 4, including for the closed three-variable subsystem. Two solutions differing by $O(x^{24})$ agree near zero by the same weighted contraction estimate on their difference (shrink the centre interval if needed). Equivalently the Jacobian bound used there is strict at the central point so applies to both nearby trajectories. Ordinary uniqueness extends the equality to the boundary. For this global-branch conclusion assume smoothness through order 24 at the centre.

## Genericity

Use the affine 22-dimensional coefficient space of normalized laws. The same three polynomial jet equations as in the modular check work for general $F$ on replacing $Au$ by $H/2$, with $\rho=F$, $p=2uF_1-F$, $q=2vF_2-2uF_1$ on the slice. In the variables $(v,h,w)$ with $u=w^2vg$ each positive-order solve is affine in the new coefficients. Its entries depend polynomially on the law and earlier coefficients. Hence through any fixed order the solved coefficients, where the pivots are nonzero, are rational functions of the law. Through order 10 the pivots and the observation minor are nonzero at the example, so the exceptional set is contained in a proper algebraic subset. This statement is conditional on realization by a regular profile with nondegenerate central inertia. It does not assert physical feasibility of arbitrary polynomials.

## Physical interior and sharpness

We first exhibit an open set where physical conditions do not remove the ambiguity caused by too few measurements. For $\epsilon>0$ set
$$
 F^\epsilon=F_0-\epsilon\sum_i(X_i-1)^2.
$$
The normalization persists. To spell out continuous dependence at the singular centre, use the same $p,v,h,W$ system as in Section 1, with general derivatives $D,E,J,K$ as defined there. Replace $D$ by $H$ **only** in $S=2q-HP$ and in the last term $-2Hpx/g$ of $T$. The implicit solve for $u$ is smooth since $p_u=D/(2u)>0$ at the reference trajectory. At the centre symmetry still gives $q=0,K=-J,E=2J/3$ and $W_0=3(D_0+E_0)$. Section 4 gives invertible centre solves to order 23 and a strict weighted Jacobian norm bound below 24 at the base point. These properties persist for nearby laws. To see existence directly, subtract the corresponding order-23 polynomial, use the same weights on the remainder divided by $x^{24}$, and choose a ball large enough to absorb the uniformly bounded order-24 residual divided by the strict contraction margin. Shrinking the interval keeps the whole tube in that Jacobian neighborhood. The integral map is a uniform contraction continuous in parameters. It can also be used on a small complex disc with the local analytic branches, so the centre solutions have analytic jets. Away from zero ordinary continuous dependence applies up to and a little beyond the surface.

The first pressure zero is transverse, all other required energy and inertia inequalities are strict there and throughout the star, and the regular zero-frequency solution has $W>0$ through the surface. These strict tests persist, using compactness and transversality, including the radial stability proof by the quadratic-form identity. The lower acoustic bounds likewise persist. For the upper bounds, fix a point on the perturbed star. Put $C=c+dv>0$, $t=\cos^2\theta$, $a'=\sqrt{v(1-t)}$, $b'=\sqrt{ut}$. Congruence by $\operatorname{diag}(\sqrt{F_1},\sqrt{F_2})$ changes the block of identity minus the normalized squared-speed matrix to
$$
 C\binom{a'}{-b'}(a',-b')+
 2\epsilon\binom{a'}{b'}(a',b')+
 4\epsilon\operatorname{diag}(ut,v(1-t)).
$$
Indeed $F_{11}=F_{22}=-2\epsilon$, $F_{12}=C$ and $(F_1-F_2)/(u-v)=-C-2\epsilon$ by continuous extension. The matrix is strictly positive for $0<t<1$ and at both endpoints. The scalar defect times $F_2$ interpolates between $v(c+du+2\epsilon)$ and $u(C+2\epsilon)$, also positive. Thus for small fixed positive $\epsilon$ every condition is strict apart from the defining boundary equality. Compactness in radius and direction now gives an open neighborhood of strictly causal feasible laws, also with nonzero minor.

Choose a transversal to $\mathbb R\Delta$ in this neighborhood. It is open in dimension 21. The first format at order 9 yields only 19 variable numbers, since $\rho_0=1$. The second format at order 10 yields at most 20: $q_0=0$ and $2(q_1-p_1)=(1+p_0)(1/3+p_0)$ remove two of the 22 entries. The maps to the remaining coefficients are smooth. In any nonempty open subset take a point of maximal differential rank. Nearby the rank is constant, so there are positive-dimensional fibers by the constant-rank theorem. Thus neither lower-order data map can be injective on any such open subset. The full-order result distinguishes the laws on those fibers. This argument concerns exact real data without any claim of numerical conditioning or discrete file-format realizability.

## Prior work and checks

The freedom left by spherical symmetry in elastic wave propagation is known. See [Alho, Natário, Pani and Raposo, Section 3.2](https://arxiv.org/abs/2307.03146), and references there. The distinct question here is identifiability of a finite-dimensional law from the central coefficients of one self-gravitating equilibrium. The result adds a nonvanishing minor, a sharp data count in two formats and, together with the main proof, an exact interval at the example. No priority for the general observation about elasticity is claimed. The two rank checks use related equations, so they are internal checks, not external peer review.

Run `python3 -IB pressure_rank.py` for the pressure minor and see [the replay](pressure_rank.txt). See Section 4 of the main proof for the original validated physical branch and the separate local numerical benchmark check.

An additional [interval calculation](pressure_interval.py) uses the pressure-based equilibrium system from [verify.py](verify.py) instead of reducing the $(v,h,w)$ equations modulo primes. The [determinant enclosure](pressure_interval.txt) is centered at $-1.499177085269835385985\,10^{-50}$ with radius $2.80\,10^{-73}$. This confirms nonsingularity for the displayed law. It does not imply stable numerical reconstruction from noisy observations.
