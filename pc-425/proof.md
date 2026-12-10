# Maximum spin-curl force for two evanescent waves at a point of zero complex energy flux

Denis Titov · Independent researcher

**Theorem.** Fix the glass–water incidence condition of PC-425. Use two distinct tangential directions, arbitrary complex TE and TM amplitudes per wave, and the sum of their modal powers as normalization. At the dipole require zero complex Poynting vector and zero electric and magnetic intensity gradients along the measured horizontal axis. The maximum normalized electric spin-curl signal in the continuous model is $R(\sqrt{u_*})$, where
$$
 a=\frac{3168}{20857},\quad m=1+a,\quad
 R(c)=4m c(1-c^2)\frac{a+m c^2}{a+(1-a)c^2}
$$
and $u_*$ is the unique root in $(0,1)$ of
$$
 -1274934675u^3-11616527u^2+142186176u+10036224=0 .
$$
The maximum lies between 2.19251501121347877 and 2.19251501121347878. An admissible rationally parameterized construction achieves 2.192515011213469 to displayed precision. The registered reference is $6336/20857$, approximately 0.303783. These values are a dimensionless signal per incident modal power.

## In-plane force and magnetic node

Let $\kappa=\sqrt a$, $K=\sqrt m$ and $d=1+2a$. At the chosen point absorb any propagation phase into the amplitudes. Choose bisector axes, with tangential directions $t_\pm=(c,\pm s)$, $0\le c<1$, $s=\sqrt{1-c^2}>0$. Opposite directions are included at $c=0$. For TE amplitudes $A_1,A_2$ and TM amplitudes $B_1,B_2$, write
$$
 U=A_1+A_2,\quad h=A_1-A_2,\quad V=B_1+B_2,\quad v=B_1-B_2,\qquad
 2N=|U|^2+|h|^2+|V|^2+|v|^2 .
$$
With impedance-scaled magnetic field $G$, the Maxwell fields at the point are
$$
 E=(-s h+i\kappa cV,\ cU+i\kappa s v,\ -KV),\qquad
 G=(-s v-i\kappa cU,\ cV-i\kappa s h,\ KU).
$$
For a horizontal unit vector $e$ the signal is $2|\operatorname{Im}(E^\dagger\partial_e E)|/(KN)$. Since $\partial_e E=iK[(e\cdot t_+)E_1+(e\cdot t_-)E_2]$, the two components of $\operatorname{Im}(E^\dagger\nabla E)/K$ are
$$
 (c\|E\|^2,\ s\delta),\qquad
 \delta=\|E_1\|^2-\|E_2\|^2=\operatorname{Re}(\bar U h+d\bar V v).
$$
The cross terms in the second component have zero real part. The norm of this horizontal vector bounds the signal along any laboratory axis after multiplying by $2/N$. This upper bound also covers configurations that violate a gradient condition, so the gradient restrictions need only be checked for an attaining construction.

At $G=0$ we have $U=v=0$ and $h=-icV/(\kappa s)$. One representative for each $c$ is
$$
 A_1=-ic,\quad A_2=ic,\qquad B_1=B_2=\kappa s .
$$
Then $\delta=0$ and $\|E\|^2=4s^2m(a+m c^2)$. Orient the bisector along the laboratory $x$ axis. Both waves have the same tangential $x$-component, so $\partial_x E=iKcE$ and $\partial_x G=iKcG$. Both $x$ intensity gradients and the full complex Poynting vector vanish. Substituting $N=2[a+(1-a)c^2]$ gives $R(c)$. The electric force is positive for $0<c<1$.

## All other zero-flux configurations

The case $E=0$ has zero signal. Otherwise, for $G\ne0$ the cross-product condition $E\times\bar G=0$ gives $E=\lambda\bar G$. Put $r=|\lambda|^2$, $u=c^2$. The three component equations give
$$
 V=-\lambda\bar U,\qquad
 h-\lambda\bar v=-2i\kappa c\lambda\bar U/s,\qquad
 v-\lambda\bar h=i c(1+r)U/(\kappa s).
$$
For $c>0$ and $r\ne1$, $U=0$ would make every amplitude zero. A common amplitude scale and phase make $U=\kappa s(1-r)$ real. This may change the phase of $\lambda$, which is arbitrary. Solving for the remaining amplitudes gives
$$
 V=-\lambda U,\qquad v=ic(1+dr),\qquad h=-i\lambda c(d+r).
$$
Substitution into the fields and powers yields
$$
\begin{aligned}
 D=2N &=a(1-u)(1+r)(1-r)^2+u[r(d+r)^2+(1+dr)^2],\\
 M&=mu[(1+r)^2+4ar]+a(1-r)^2,\\
 \|E\|^2&=r(1-u)mM,\qquad
 \delta=-4\kappa^3 c s m r(1-r)\operatorname{Im}\lambda .
\end{aligned}
$$
In particular $D>0$. Now $|\operatorname{Im}\lambda|^2\le r$, so for the lab-axis signal $\rho$,
$$
 \rho^2\le\frac{16u(1-u)^2m^2 r^2 W}{D^2},\qquad W=M^2+16a^3r(1-r)^2 .
$$

At $c>0,r=1$ the component equations force $U=V=0$ and $h=\lambda\bar v$. Consequently $\rho\le2mc(1-c^2)\le4m/(3\sqrt3)<2$. At $c=0,r\ne1$ one has $h=v=0$ and zero drive. At $c=0,r=1$ we have $h=\lambda\bar v$, $V=-\lambda\bar U$ and $N=|U|^2+|v|^2$. The drive gives $\rho\le4a|Uv|/N\le2a$. The magnetic node already covers $G=0$. This exhausts the distinct-direction configurations.

## Comparing the branches in exact arithmetic

We show $\rho\le2$ for $u\in[0,1/16]$ and $\rho\le R(\sqrt u)$ for $u\in[1/16,1)$. Clearing the positive denominators in the preceding estimate reduces these two bounds to
$$
 H_1=4D^2-16u(1-u)^2m^2r^2W\ge0,\qquad
 H_2=(a+mu)^2D^2-[a+(1-a)u]^2r^2W\ge0
$$
on the respective intervals. For each polynomial of bidegree $(p,q)$ use $u=(l+ht)/(1+t)$ on its interval $[l,h]$ and multiply by $(1+t)^p$. On $0\le r\le1$ also set $r=z/(1+z)$ and multiply by $(1+z)^q$. On $r\ge1$ set $r=1+z$. Each transformed polynomial is evaluated at nonnegative $t,z$. Endpoints follow by continuity.

| Polynomial | $r$ interval | Positive coefficients | Zero coefficients | Negative coefficients |
|---|---|---:|---:|---:|
| $H_1$ | $[0,1]$ | 36 | 6 | 0 |
| $H_1$ | $[1,\infty)$ | 36 | 6 | 0 |
| $H_2$ | $[0,1]$ | 30 | 0 | 0 |
| $H_2$ | $[1,\infty)$ | 30 | 0 | 0 |

These counts include every coefficient in the rectangular bidegree grid. The [exact verifier](verify.py) constructs the polynomials directly from the displayed expressions, expands each transformed monomial by the binomial formula, and checks all coefficients. It also verifies the branch parametrization and force identities symbolically against the Maxwell fields.

Finally $R(3/5)>2$. The sign of $R'(c)$ is the sign of the cubic stated in the theorem at $u=c^2$. The cubic is positive at zero and negative at one, with exactly one sign change in descending powers. Thus $R$ attains the global maximum at $\sqrt{u_*}$. Rational bisection on $c$, followed by interval arithmetic on the positive factors of $R$, gives the reported enclosure. Taking $c=1060885/1766557$ and $s=1412532/1766557$ in the magnetic-node construction gives a unit direction and the [submitted optical design](submission/beams.json). Its shortfall from the continuous optimum is rigorously less than $10^{-13}$.

## Physical scope and prior work

Marqués, Edelstein and Serena proposed isolating the spin-curl force with counterpropagating evanescent waves. Jacob Damböck's PC-425 contribution uses a magnetic node for two propagating waves, analyzes a finite sphere and discusses calibration. The present optimization covers arbitrary superpositions of two evanescent TE/TM waves at the specified incidence angle and refractive indices, within the electric-point-dipole and modal-power conventions above. The reported gain compares the two normalized signals at those fixed conditions. An experimental isolation of the force remains a separate objective. [Marqués et al.](https://link.springer.com/article/10.1140/epjp/s13360-021-01138-z) · [Damböck, #114](https://github.com/OpenRSI-Foundation/physics-commons/issues/114) · [Physics Commons PC-425](https://openrsi.foundation/openrsi-physics/#commons/p/PC-425)
