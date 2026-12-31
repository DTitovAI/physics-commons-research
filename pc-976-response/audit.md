# Tests of the remaining freedom and audit of the hypotheses

## A. Varying the residual interpolation on actual data

Take the family from [C, Switches §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/c1b67fd78d99d5cfcb4a0af853b8a04b3cf68c1b/pc-976-observer/switches.md), with $R=1$. Here is the argument and the additional second-order calculation. Use the area-normalized analytic metric proportional to $\exp(2\epsilon P_2(\cos\theta))\omega$ on a sphere, with $P_2(z)=(3z^2-1)/2$ and $\epsilon$ small and nonzero. Its curvature is $1+4\epsilon P_2+O(\epsilon^2)$. Its first positive Dirac eigenvalue $\lambda>1$ by [Bär's sphere inequality and equality case](https://arxiv.org/pdf/2308.07875#page=3), with complex multiplicity two by the round gap and quaternionic symmetry. Prescribe $h=-t\gamma$, $K=0$ for small $t>0$. In a round hemisphere collar $dl^2+\cos^2 l\,\omega$, $l\le0$, add to the angular part a smooth cutoff times $\gamma-\omega-2tl\gamma$, with cutoff identically one near zero. This is a small smooth deformation of positive scalar curvature initial data with the stated boundary values.

Here $F=D_\gamma+tI$, $u_1=u_2=\lambda+t$ and $s=\lambda$. In the induced quaternionic frame of the cluster the columns have equal pointwise norm and are orthogonal. Their determinant modulus is the norm squared of one column and averages to one, so the new scale is $a=1$. The two residuals coincide by the same symmetry. Writing them as $v$, expansion of $2\mathcal A^*\mathcal A$ gives
$$
 \Phi(t)=v^2-(\lambda+t)^2
 =\inf_{\|\psi\|=1}\left(2\|\nabla\psi\|^2-\lambda^2+
 2t(\langle D_\gamma\rangle_\psi-\lambda)\right).
$$
It is concave and locally Lipschitz. At zero equality in $2\|\nabla\psi\|^2\ge\|D_\gamma\psi\|^2\ge\lambda^2$ would require a twistor spinor with $D_\gamma^2\psi=\lambda^2\psi$. The twistor square and Lichnerowicz then give $(\lambda^2-K_\gamma)\psi=0$, impossible by nonconstant analytic curvature. Compact ellipticity gives attainment, so $\Phi(0)>0$. Testing a $-\lambda$ eigenspinor gives $\Phi(t)\le\lambda^2-\langle K_\gamma\rangle_\psi-4\lambda t$. Thus there is a small crossing $t_*>0$ tending to zero with the deformation, with $\Phi'_+(t_*)\le-\Phi(0)/t_*<0$.

Let $b_0$ denote either scale $\lambda$ or 1, $u_*=\lambda+t_*$,
$$
 c=-\Phi'_+(t_*)/(2u_*)>0,\qquad
 w_*=u_*\left(\frac{u_*-b_0}{u_*+b_0}\right)^2>0.
$$
For $\delta=t-t_*\downarrow0$ from the active side, $u-v=c\delta+o(\delta)$. Thus the scalar reading satisfies
$$
 H_{b_0}(X_{b_0}(u,v))=
 H_{b_0}(u)-\frac{(u_*-b_0)c^2}{\beta w_*}\delta^2+o(\delta^2).
$$
On the other side it equals $H_{b_0}(u)$ exactly. The first derivative at the switch is independent of $\beta$. The defect in the right quadratic coefficient **doubles** on going from $\beta=1$ to $1/2$. This calculation uses only the right derivative of $\Phi$. The parameter is observable away from the crossing, including for the normalized prescription. These cuts have zero normal connection and time symmetry. Their observer is unchanged by the balancing in C.

This comparison does not force a value of $\beta$. Even the first derivative at the crossing has the opposite sign to that of the Hawking mass $R(1-\int H^2/(16\pi))/2$ on this time-symmetric path, whose derivative is $-t_*$. The Hawking mass gives one possible physical comparison (see [Anco](https://arxiv.org/pdf/gr-qc/0402057#page=21)). Matching it on general nonspherical strong-field paths is an extra axiom.

## B. Checks that could have invalidated the argument

* **Labels versus absolute values.** A pair of constant traces gives two zeros, but says nothing about their labels in isolation. The complementary index on the graph and the explicit lower bound on the other absolute values after shifting are both necessary. At the other orientation the zero modes lie below the selected pair.
* **Exact round degeneracy.** The four labels, two residuals, area and spin topology match along an interval in [E](response.md). No rounded coincidence is used. Neither the normal curvature traces nor the surface metrics need agree between the two members. A prescription using those inputs directly escapes that obstruction.
* **A varying observer.** The mean of future unit vectors can have norm greater than one. Multiplying by $1/d$ corrects that factor to first order. An unrestricted finite observer minimization is not part of the test. The weak theorem concerns the ambient spin lift of bounded flat graphs and smooth variations through DEC data.
* **Boundary preservation.** Changing only the conformal factor while keeping $K$ fixed would give a different momentum formula. In [S](sides.md) the change uses $K'=u^2K$. The zero first jet preserves both second forms and the connection, and leaves the second normal derivative free. A harmonic cutoff alone could have critical points. The strictly subharmonic correction and the strict cap are both used.
* **Topology.** The pole cap only closes a round outer sphere. The inner surface may have handles. The spin structure extending over the graph exterior extends over the new cap. No extension of every boundary spin lift is claimed.
* **Rigidity.** A single parallel spinor need not trivialize a two-dimensional spin connection. For the signed response, the index gives local flat realization from zero **energy**. Formula (10) enforces the stronger mass implication with a deliberate change of momentum. The global embedding assertion is restricted to the first orientation in S and uses the pre-existing theorem there.
* **Open domain.** Isolated low pairs with $d>0$ include the displayed round cuts, the flat backgrounds of W and the two aligned ends. On the reversed graph the selected positive pair might not be separated. The signed-level diagnostic and the old residual zeros in S need no new normalization.

## C. Reproducibility

The [scalar checks](check.py) use rational arithmetic for the calibration, the matched tuples treated as algebraic inputs, the response at a switch and the correction in (10). The ellipsoid bound is analytic. The [constraint checks](constraints.py) compute the Christoffel symbols, Ricci and momentum contractions from rational metric jets, independently of the factorized transformation in S. They use a constant starting metric in arbitrary linear coordinates, variable $K$, and include changes with zero first jet of the conformal factor. The [frame checks](frames.py) use finite weighted samples for the observer matrices and an independent round boost test. The cap sampling checks radius positivity at a mesh. Strict curvature at the flat seam is neither required nor asserted for the undeformed cap. None of these programs verifies the geometric theorems, elliptic existence, literature priority or a project grade.

## D. Check against the explicit Bergqvist comparison after changing the scale

Change the sign in A to $h=\kappa\gamma$, $0<\kappa<\lambda-1$ sufficiently small. These data are again realized by the collar. At time symmetry we still have $a=1$ by the quaternionic frame. The low pair $u=\lambda-\kappa$ gives the smallest modulus of $F$ and is positive. Contraction makes the residual cutoff inactive. Both new calibrations and (10) give
$$
 m(\kappa)=\tfrac12\big(1+(\lambda-1-\kappa)^2\big).
$$
Their limiting right derivative at $\kappa=0$ is $-(\lambda-1)<0$.

On this shear-free family use precisely the calculation for [Bergqvist (9)–(10) in C, §2](https://github.com/DTitovAI/physics-commons-research/blob/c1b67fd78d99d5cfcb4a0af853b8a04b3cf68c1b/pc-976-observer/comparison.md). To recall its dependence on the parameter, for a fixed basis $z_i$ of chiral twistor solutions put $w_i=D_-^{-1}z_i$. The propagated columns are $(z_i,\kappa w_i)$ and their alternating spin product is $\kappa d_0$ with constant $d_0\ne0$ for small deformations. The area-average Gram matrices $U,V$ of $z_i,w_i$ are independent of $\kappa$. Contracting the boundary form gives the squared mass $\det(U-\kappa^2 V)/|d_0|^2$. Here $U$ is positive definite. The scalar mass, the positive square root of this determinant ratio, therefore has limiting derivative zero. This compares limits **from the common open domain**, without defining a Bergqvist spin frame at the degenerate endpoint. The mass difference is strictly monotone on some interval $0<\kappa<\kappa_0$. Hence equality is possible there at most once. This test distinguishes the new normalization from that explicit family. It also exposes a different physical response near a marginal surface, without deciding which is preferable.
