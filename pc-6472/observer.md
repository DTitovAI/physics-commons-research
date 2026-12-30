# An operational test for the choice at the horizon

Companion to [the classical matching proof](proof.md), §§1–9 and 11. Use its units $H_*=1$ and $8\pi G=1$. Let $\mu=-V_{xx}(0)/H_*^2=3\ell'(0)$. We test the choice under the **weak baseline** of a $C^2$ metric and locally Lipschitz weak fields across a direct, fully traversable null join. Keep the same action, homogeneous halves, time orientation and remote parent condition. In particular $\ell''(0)>0$ and $0<\nu\le1/2$. No continuity of the first scalar derivatives at the join is part of this baseline.

## 1. Two distinct tests

Let $U$ be the unit tangent to one future-directed, freely falling **timelike** observer crossing the join at proper time $\tau=0$. The local matter energy density is $\mathcal E=T_{ab}U^aU^b$, or equivalently $G_{ab}U^aU^b$ in these units. At the join use the continuous geometric value. Consider

* **Rate test** — the two-sided derivative of $\mathcal E$ at this one event exists and is finite.
* **Quadratic remainder test** — for some finite real $b$, $\mathcal E(\tau)=\mathcal E(0)+b\tau+O(\tau^2)$ on both sides with the same $b$.

These are local regularity postulates. They request no particular reading, its sign, an initial field velocity, or a preferred inertial frame. A sudden change of slope in a local energy measurement is physically different from a surface delta function. The equations in weak form alone need not prohibit that change. A classical smooth spacetime and fields satisfy both tests. Neither test is implied by positive mean expansion in the child.

**Result.** For the potential family in §2 of the proof ($\mu=4$), the rate test on just one crossing forces the unique analytic history up to isometry. All crossing observers then pass. Without it there are exactly two weak histories up to isometry. With $0<\mu<10$ and the other assumptions unchanged, the quadratic remainder test on just one crossing admits a history if and only if $\mu=4$, and it is unique. The weaker rate test by itself admits competing histories for $27/4<\mu<10$.

The scalar norm and potential are in field coordinates with canonical kinetic terms. The sign of $x$ is fixed by the asymmetric potential and the two different outer tails. Derivatives along observers are invariant under coordinate changes on spacetime.

## 2. A second derivation in affine distance

In each spatially flat interior (isotropy follows in §3 of the proof) take a radial null geodesic with conserved momentum magnitude $P>0$. Measure unsigned affine distance $h$ out from the face and set $A=a/P$. With outward proper clock $s$, $dh/ds=A$. Thus $A'=H$, where primes in this section are $h$ derivatives. The original equations give

$$
 A''=-\tfrac12 A|X'|^2,\qquad
 (A^4X')'=-A^2\nabla V,\qquad
 3(A')^2=\tfrac12 A^2|X'|^2+V.
 \tag{O1}
$$

In particular the coefficient of $A A'X'$ in the undivided field equation is **four**, including the conversion of the proper acceleration. At the endpoint $A(0)=0$, $A'(0)=1$ and $X(0)=0$. The nonnegative null Ricci is $|X'|^2$. The leading operator on $h^\rho$ in the first scalar equation is $\rho(\rho+3)-\mu$, recovered here without using the velocity equations in log scale.

For $\mu=4$ the regular one-sided expansion proved in §3 allows $X'(0)=(c,0)$, $c=CP$. The first nontrivial coefficients can now be recovered independently. Write $A=h+g_3h^3+O(h^4)$ and $X=(c,0)h+f h^2+O(h^3)$. In (O1) the focusing and scalar equations give

$$
 g_3=-c^2/12,\qquad
 (10I+\nabla^2 V(0))f=-\tfrac12\nabla^3 V(0)[(c,0),(c,0)] .
$$

Since $V_{xxx}(0)=-3\ell''(0)$ and $V_{yxx}(0)=-3p''(0)$, this means $f=(Bc^2,Ec^2)$ with precisely the coefficients in (3) of the proof. Consequently

$$
 |X'|^2=c^2+\ell''(0)c^3 h+O(h^2).
 \tag{O2}
$$

A further check from $A''=-A|X'|^2/2$ gives the term $-\ell''(0)c^3h^4/24$ after $g_3h^3$ in $A$. In particular the *sign* of the first correction is meaningful even though the leading measurement is quadratic.

## 3. Timelike measurement, arbitrary boost and arbitrary gluing

A timelike geodesic that actually crosses has $P>0$ on each side. Zero momentum would be comoving and the elapsed proper time to the face would be infinite. There is no assumption of equal momenta in independently scaled coordinates. On each side take the auxiliary null distance $h$ defined with that side's value of $P$. Homogeneity makes (O1) applicable irrespective of the spatial direction and impact parameter of the timelike observer. Its two exact identities are

$$
 \frac{dh}{d|\tau|}=\sqrt{1+A^2},\qquad
 \mathcal E=3H^2+\frac{P^2}{a^2}|\dot X|^2=3(A')^2+|X'|^2 .
 \tag{O3}
$$

Indeed $|ds/d\tau|=\sqrt{1+P^2/a^2}$. The comoving scalar density is $3H^2$ and the sum of density and pressure is $|\dot X|^2$. Contraction with $U$ yields (O3). In particular $h=|\tau|+O(|\tau|^3)$. For the parent set $d_-=-C_-P_-$ and for the child $d_+=C_+P_+$. Equations (O2)–(O3) and $H=1+O(h^2)$ give

$$
 \mathcal E(\tau)=3+d_\pm^2+\ell''(0)d_\pm^3\tau+O(\tau^2).
 \tag{O4}
$$

For a $C^2$ metric, continuity of $G(U,U)$ gives $d_+^2=d_-^2$. The remote parent condition fixes $d_->0$. In particular a constant child is excluded. One-sided finite rates therefore exist and the dimensionless reading

$$
 \mathcal J_\pm =
 \frac{\mathcal E'(0^\pm)}{(\mathcal E(0)-3)^{3/2}}
 =\ell''(0)\operatorname{sgn} d_\pm
 \tag{O5}
$$

has no remaining dependence on the magnitude of the observer's momentum or the spatial rulers. This quotient is used only at $\mu=4$ with this nonconstant parent. The rate test forces $d_+=d_-$ and hence the positive child. Reflection gives the opposite outgoing rate for **every** crossing observer. A coordinate change or a change of inertial observer cannot make it pass. A timelike geodesic through any chosen regular point of the null join is transverse, since the tangent subspace of a null hypersurface contains no timelike vector.

The angular and generator matching in §7 of the proof uses only the $C^2$ metric, continuity of null Ricci and the already determined slope magnitudes. It therefore works for both signs. The two explicit realizations in §§6 and 8 exhaust the weak possibilities. Only one passes (O5). The two outer equations of state distinguish them without any reference to a coordinate description at the join.

## 4. A stress test with variable mass

For $0<\mu<10$ put $\rho=(\sqrt{9+4\mu}-3)/2$. The transverse exponent $r_+$ is strictly below one. Bounded free-fall curvature forces $Y=O(a)$ on both sides. For $\rho<1$ the integral argument of §3 leaves only constant solutions. For $1<\rho<2$, the component integrations in §11 give

$$
 Y=C a^\rho (1,0,\rho,0)+O(a^2).
$$

If $C=0$ all components are $O(a^2)$ and the zero-term contraction of §11 forces the constant solution. Otherwise the change of variable $b_0=a^\rho$ gives the same fixed point as in §3 with $M/\rho$ and $F/\rho$. The orbit is analytic in $b_0$ since $Y=O(b_0)$, with leading $x=C b_0$ and positive quadratic $y$ coefficient
$3p''(0) C^2/[2((2\rho)(2\rho+3)-6\nu)]$. Thus the two rolling signs exist, with the global limits from §4. No slow-roll approximation is used.

Let $c=C P^\rho$. On the nonconstant parent, $A=h+O(h^{2\rho+1})$, $H=1+O(h^{2\rho})$ and $X'_x=\rho c h^{\rho-1}(1+o(1))$, $X'_y=O(h^{2\rho-1})$. Hence on that side

$$
 \mathcal E(\tau)-3 = \rho^2 c^2|\tau|^{2\rho-2}(1+o(1)).
 \tag{O6}
$$

A nonconstant child gives the same form with possibly a different positive coefficient. A constant child would have $\mathcal E=3$ exactly. These exhaust the relevant one-sided possibilities.

* $1<\rho<3/2$ gives an infinite one-sided rate on the parent.
* $\rho=3/2$ gives a strictly negative incoming rate and a nonnegative outgoing one. They cannot agree, even after changing the relative spatial scales.
* $3/2<\rho<2$ gives rate zero on either side. It cannot give the quadratic remainder since $2\rho-2<2$ and the parent coefficient is positive.

For each $1<\rho<2$ the two signed child constructions with unit amplitude magnitude and the same negative parent really do give weak joins. In (4), $H-1$ and $R-1-u\zeta$ start at order $|u|^{2\rho}$, with subsequent powers of $|u|^\rho$ on each side, whereas $X=O(|u|^\rho)$. These are $C^2$ metrics with $C^1$ fields. The flux in §8 vanishes, and the completeness argument of §9 applies. For $\rho>3/2$ the metrics are $C^3$. In this entire last interval the rate test is therefore insufficient to enforce the resonant mass.

For $\rho=1$ the analytic join passes the quadratic remainder test by (O4), and the rate test has already proved uniqueness. This proves the claims and also checks the stronger smoothness assumptions of §11. Indeed, if $\rho>1$ the first field derivatives along a crossing timelike geodesic vanish at zero. For $C^2$ fields these derivatives would then be $O(|\tau|)$, inconsistent with the nonzero leading term of order $|\tau|^{\rho-1}$ on the parent. With $C^4$ metric the Einstein tensor measured along such a geodesic is $C^2$ and automatically has a quadratic remainder.

**Check the excluded endpoint.** At $\mu=10$ ($\rho=2$) one can take the example of §2 with $k=(10/3)/A_{\rm pot}$ where $A_{\rm pot}=(2+\sqrt{3})/2$ denotes the constant in that potential. A negative parent and negative child give one analytic solution in $u^2$ by the same rescaled fixed point. The opposing child sign gives a $C^1$ field with a jump in its second derivative, but still a $C^4$ metric with unit amplitudes on the sides. Indeed the order-four coefficient of $H$ is sign independent, the next possible difference is at order six, and (4) preserves those orders. Both pass the quadratic remainder test and have different outer tails. The strict upper bound on $\mu$ matters.

## 5. Interpretation and limits

For the tuned potential there is a direct operational distinction between continuity of energy itself and differentiability of the energy measured in free fall. The physical premise is that an observer traverses the would-be interface without a corner in this reading. The field equations alone in the weak class permit that corner. The premise is an admissibility rule, not an observed fact about our universe. The stronger pointwise test suffices if the potential parameter also varies over the stated interval, where a rate test alone fails. The argument neither crosses into inhomogeneous cosmologies nor proves that regular passages are likely.
