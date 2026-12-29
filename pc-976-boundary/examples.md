# Two tests that distinguish observer choices

The data and notation are those of [the variational rule](observers.md) and [the asymptotic calibration theorem](calibration.md). These examples distinguish absence of a starting-frame ambiguity from uniqueness under changes of the objective.

## 1. A radiative cut where the unweighted minimum gets the wrong mass

One tempting principle is to set $w=1$ in (O2), minimizing precisely the squared ambient derivative of the observer. Consider the metric of §6 of the [index paper](proof.md) near a cut $u=0$, at large $r$, with
$$
 U=1,\quad V=1-2M/r,\quad W=0,\qquad
 g_{AB}(u,r)=r^2\omega_{AC}\left[\exp\big(u N/r\big)\right]^C{}_B,\quad M>0.
$$
Here $N$ is a smooth symmetric trace-free endomorphism in the round metric. This exact example satisfies the displayed Bondi-area gauge and falloffs, with mass aspect $M$ and unit-area shear coefficient $C(u)=uN$. It tests those **metric hypotheses**. No global vacuum solution or spacetime energy condition is claimed for it. In the convention of [Mädler and Winicour, (42)](https://arxiv.org/pdf/1609.01731#page=12), the news tensor on this cut is $N/2$ with a lowered index.

At the cut the outgoing form is $X=I$ and the inward convention gives $Y=V I-N$ because $k=2\partial_u-V\partial_r$ and $Y=-r g^{-1}\mathcal L_k g/2$ on angular directions. Also $Z=0$. The unweighted coefficients of (O3) tend to $1/2$ and $1/2+|N|^2/4$. The unique limiting observer therefore solves
$$
             \Delta_\omega f=\sinh(2f)-|N|^2e^{-2f}/4.                \tag{O9}
$$
For every nonzero $N$ this solution is not identically zero. The stability of the regular problem gives smooth convergence. By (O8) the aligned timelike mass is not recovered. The argument uses only the leading cut data and also applies to any actual radiating end with these limits and timelike total momentum. It does not require that the explicit trial metric solve the field equations.

Here is an exact, nonsingular input giving a quantified failure. Put $z=\xi_3$, $q=1-z^2$, $c=\log 2$, and set
$$
 f=c+a q+b q^2,\qquad a=15/32,\qquad b=615/2048.
$$
Since $\Delta q=4-6q$ and $|dq|^2=4q(1-q)$,
$$
 \Delta f=4a+(16b-6a)q-20bq^2.
$$
The first two coefficients are $\sinh(2c)$ and $2a\cosh(2c)$. Hence $F(q)=\sinh(2f)-\Delta f$ vanishes to order two at zero and $F(q)/q^2\ge(20+2\cosh(2c))b>0$ by convexity. Define
$$
 N^\flat=\sqrt{2 e^{2f} F(q)/q^2}\, (2 dz\otimes dz-q\omega).
$$
The square root extends smoothly at both poles. The tensor in parentheses has trace zero and squared norm $2q^2$, so (O9) holds exactly. The dipole of $\sinh f$ vanishes by antipodal symmetry. Thus (O7) gives for the unweighted choice
$$
 \frac{\lim E_{w=1}}{M}=\frac{1}{\langle\cosh f\rangle}
     \in(0.552132900531,\,0.552132900532).
$$
For comparison the boost of (O1) tends to zero and recovers $M$. These are ratios in a constructed example, not measured astrophysical percentages.

For an exact bound put $d=aq+bq^2$ and expand $\cosh(c+d)=e^d+e^{-d}/4$. The coefficient of $d^j$ is $(1+(-1)^j/4)/j!$, positive. The moments obey $\langle q^j\rangle=\frac{2j}{2j+1}\langle q^{j-1}\rangle$ by integration by parts. Sum through degree 20 using rational arithmetic. The remaining upper bound is $(5/4)(a+b)^{21}/[21!(1-(a+b)/22)]$. See [the exact check](observer_check.py) and [the recorded output](observer_output.txt).

## 2. Two admissible weights, two genuinely different masses

A compact spatial region is the product of a round two-dimensional cap of curvature $3/4$ and a circle of radius $1/\pi$. Take the polar angle of the cap boundary to be $\pi/3$. The boundary meridian has radius one. The area of this torus is $4\pi$, so $R=1$ and the outward spatial principal curvatures are $1/2,0$. In the spacetime
$$
       -dt^2+(1+t/8)^2g_{\rm product}
$$
the slice at zero has $K=g/8$, $Z=0$. In units of $8\pi$ the density is $3/4+3/64$. The pressures along the cap are $-1/64$, and along the circle $-3/4-1/64$, by the product curvatures and the linear warp. There is no energy flux. Strict dominance holds on a neighborhood.

The traces satisfy $x=3/8$, $y=1/8$, $|X_0|^2=|Y_0|^2=1/8$. Compare the rules using $w$ from (O1) and $w/2$. Both weights satisfy the sufficient conditions in [§O6](observers.md). For either scalar value $u$ of the chosen weight on this constant-coefficient sample, the minimizing boost $t_b=e^f$ is constant by uniqueness, with
$$
              t_b^4=\frac{y^2/2+u/32}{x^2/2+u/32}.
$$
The spin structure is antiperiodic on the disk meridian and periodic on the circle. The first two frequencies of the intrinsic Dirac square are $1/4$, indexed by the two meridional half-modes. Each $2\times 2$ block has eigenvalues $-P\pm\sqrt{P^2+\nu^2-xy}$, with $P=(x t_b+y/t_b)/2$ and $\nu^2=(m+1/2)^2+\pi^2n^2$. No branch crosses zero along the path from the intrinsic Dirac operator obtained by multiplying the two diagonal entries by a common factor from zero to one, since $\nu^2>xy$. The reference can first be deformed to the intrinsic Dirac operator across a gap. Thus the two indexed levels are both
$$
             m(u)=\sqrt{P^2+1/4-xy}-P .
$$
These levels are also nearest zero in absolute value since $P>0$, so (5) is inactive. Here $w=3721/7897$. Rational fourth-root and square-root brackets give
$$
 0.280604604490 < m(w) < 0.280604604491,\qquad
 0.282273696020 < m(w/2) < 0.282273696021.
$$
The strict inequality is also algebraic. As $u$ increases, $t_b$ increases from $\sqrt{y/x}$ toward one, hence $P$ increases and the positive root decreases. A change of the external Lorentz axes cannot identify unequal masses.

Both choices therefore pass the observer-independence, sign, appropriate flat and infinity tests yet give different answers on the same strict-energy torus. This disproves uniqueness from these tests alone. It leaves open which additional physical principle, if any, would select a preferred prescription.

[The cylinder comparison](cylinder.md) gives an additional selection test with the same boundary geometry. It excludes both displayed weights under the added requirement.
