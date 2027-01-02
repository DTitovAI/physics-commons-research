# A discontinuity of the measurement, and a class obstruction

[Definition](proof.md) · [Optical chart](observer.md) · [Numerical check](sphere.py)

The nonexistence of a globally continuous observer does not alone decide continuity of the measurement. Here we give a separate obstruction for the **smaller energy-momentum eigenvalue**. It applies even on a round intrinsic metric, for strict dominant-energy fillings, and at a surface where one of the optical tensors is nonzero.

## 1. A necessary compatibility condition

Fix the intrinsic metric and the co-closed normal connection. On boundary data modulo constant boosts, suppose a scalar is invariant and continuous both at $(X_*,0)$ and at $(0,Y_*)$. Suppose its domain contains the intermediate pairs
$$
      (X_*,sY_*),\qquad(s X_*,Y_*),\qquad 0<s<1 .
$$
Then its two endpoint values must be identical. Indeed the two pairs describe the same data by the constant boost $\log s$. Thus continuous invariant scalar data cannot distinguish any of the one-sided orbits that can be joined this way. This conclusion does not assume continuity of the observer. Discarding only the double zero does not remove the obstruction.

## 2. The signed splitting and the spin-area loss

Use the unit sphere, $Z=0$, and a fixed nonzero smooth trace-free symmetric field $F$ scaled to $\langle|F|^2/2\rangle=1$. Put $z=\cos\theta$ and
$$
 Y_\delta=\frac{F+\delta z I}{\sqrt{1+\delta^2/3}},\qquad \delta>0.
$$
For $(0,Y_\delta)$ the optical frame already satisfies the constraint. More generally consider $(0,\lambda Y_\delta)$ in a chosen frame with $\lambda>0$ and set $\alpha=\lambda\delta/\sqrt{1+\delta^2/3}$. The signed operator is
$$
 T=D_\omega-\alpha z\Pi_-,\qquad
 \Pi_-=(I-\Gamma)/2,\quad \Gamma=\boldsymbol\sigma\cdot\omega_{\rm pos}.
$$
For small positive $\alpha$ the pair at $1$ remains isolated. In the Cartesian trivialization $T_0=D_\omega-I=\boldsymbol\sigma\cdot\mathbf L$ as in [the variation calculation](variation.md). Compression of the perturbation to constants gives $\langle-z\Pi_-\rangle=\sigma_3/6$, so the lower signed label satisfies
$$
 u_1=1-\alpha/6+O(\alpha^2).
$$

For the determinant use the polar frame of the entire perturbed doublet, which gives the same determinant modulus as an eigenbasis. Write $\Psi=I+\alpha S+O(\alpha^2)$ with $\langle S\rangle=0$. The expansion holds in smooth norms by the isolated contour projection and elliptic regularity on fixed smooth input modes. The off-plane equation gives
$$
 S=T_0^{-1}(I-P_{\rm const})z\Pi_-
 =\tfrac14(zI+T_0(zI))+\tfrac16(z\Gamma-\sigma_3/3).
$$
Indeed on degree one $T_0^{-1}=(T_0+I)/2$, and
$T_0(z\Gamma)=-3z\Gamma+\sigma_3$ by the anticommutation of $D_\omega$ and $\Gamma$ and $T_0(zI)=zI-\Gamma\sigma_3$. The latter is anti-Hermitian. The trace-free Hermitian part of $S$ is therefore $H=(z\Gamma-\sigma_3/3)/6$.

For singular values $s_1,s_2$ of the pointwise pair the determinant deficit is $(s_1-s_2)^2/2$ after subtracting from the pointwise half squared norm. That half squared norm has average one. The first-order singular-value shifts are the eigenvalues of the Hermitian part of $S$ with a uniform $O(\alpha^2)$ remainder by expansion of $(\Psi^\dagger\Psi)^{1/2}$. Consequently
$$
 1-d=\alpha^2\langle\operatorname{tr}H^2\rangle+O(\alpha^3)
     =\alpha^2/81+O(\alpha^3).
$$
The last coefficient is $2(1/3-1/9)/36$. In particular the scale bound $a\le1/d$ and the signed-channel upper bound in (4) imply
$$
 q_1\le H_a(u_1)\le u_1/d-u_1^2/2
     =\tfrac12-\frac{\alpha^2}{648}+O(\alpha^3).                      \tag{1}
$$
Here $0<u_1<1\le a$. The coefficient $1/648=1/72-1/81$ is for the loss in the **upper bound**. The residual might lower the actual value further.

## 3. Strict-energy example and no-go statement

Take $X_*=\kappa I$, $Y_*=\kappa Y_\delta$ for sufficiently small fixed $\kappa>0$. Both connecting paths and their endpoints are realized in strict-DEC spacetime collars as in [the observer note, §2](observer.md). The data $(X_*,0)$ are round and marginal, so $q_1=1/2$ by the round calculation. At $(0,Y_*)$ the optical scale cancels $\kappa$, giving $\lambda=1$ in §2. Fix sufficiently small positive $\delta$. Equation (1) gives $q_1<1/2$ there. The chart is regular there with a gap around the labelled pair, so
$$
 \lim_{s\downarrow0} q_1(X_*,sY_*)=
 \lim_{s\downarrow0}q_1(sX_*,Y_*)=q_1(0,Y_*)<q_1(X_*,0).
$$
Thus the proposed extension really is discontinuous at this change of stratum. It is impossible to remove this jump by merely changing the value at $(X_*,0)$ while retaining spherical matching.

**More generally**, consider any invariant rule using a finite co-closed observer continuous along $(0,\kappa Y_\delta)$ down to pure shear $\delta=0$. Retain spherical matching, the signed smaller-channel bound $q_1\le a u_1-u_1^2/2$ on $0<u_1<1$ and the spin-area ceiling $1\le a\le1/d$. At $Z=0$ co-closure forces any such boost to be constant on the cut. The resulting $\lambda$ tends to a finite strictly positive number as $\delta\to0$. Equation (1) still applies. Hence no such invariant measurement is continuous at both endpoints for every sufficiently small dipole. A repair must change at least one hypothesis or restrict the domain. This does not exclude other quasi-local definitions.

A useful test for a future alternative follows from the same calculation. To retain $q_1=1/2$ under the signed bound at the shear endpoint would require
$a\ge(1+u_1^2)/(2u_1)=1+\alpha^2/72+O(\alpha^3)$.
The unsigned area scale permits only $1+\alpha^2/81+O(\alpha^3)$. This distinguishes a scale obstruction from a failure to solve the normal gauge equation.

## 4. A single dynamical spacetime witnessing the jump

The obstruction can be realized by cuts of one smooth timelike tube. Near the equator of the unit three-sphere let $\rho=\chi-\pi/2$ increase outwards. On a fixed short time interval use
$$
 -d\tau^2+d\rho^2+
 \cos^2\rho\,\omega+\kappa\,\zeta(\rho)
       \big[(\tau+\rho)\omega+2\tau\rho\,\omega(Y_\delta\,\cdot,\cdot)\big] .
$$
The angular perturbation has smooth cutoff $\zeta$ equal to one near zero and supported away from the poles. At $\kappa=0$ the static product has strict DEC. For fixed smooth $Y_\delta$ and sufficiently small $\kappa>0$, positivity of the spatial metric and strict DEC persist uniformly by $C^2$ continuity, including on the entire compact hemispherical filling. Use the cuts $\rho=0$ with time normal $\partial_\tau$ and outward normal $\partial_\rho$. Direct differentiation gives
$$
 R=\sqrt{1+\kappa\tau},\quad \gamma=\omega,\quad Z=0,\quad
 X=\kappa(I+\tau Y_\delta)/R,\qquad Y=\kappa\tau Y_\delta/R .
$$
Indeed the half radial derivative of the angular metric is $\kappa\omega/2+\kappa\tau\,\omega(Y_\delta\,\cdot,\cdot)$ there and its half time derivative is $\kappa\omega/2$.

For $\tau>0$ the prescribed $e^f=\kappa\tau/R$ sends these tensors to $(\kappa^2\tau(I+\tau Y_\delta)/R^2,Y_\delta)$. The limit is exactly the pair in §2 with $\lambda=1$. Its exterior spectral gap and (1) imply
$$
 \lim_{\tau\downarrow0}(E-|\mathbf P|)/R < 1/2 .
$$
At $\tau=0$, $X=\kappa I,\ Y=0$, giving $(E-|\mathbf P|)/R=1/2$ by spherical calibration of the boundary data. The interior need not be spherically symmetric. The right-hand limit differs from the value at the cut in one and the same smooth spacetime. The example concerns disappearance of the entire incoming tensor. It does not affect the regular future crossing in [the dynamical tests](tests.md).
