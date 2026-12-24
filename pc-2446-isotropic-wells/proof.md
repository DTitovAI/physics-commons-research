# Two radial wells in isotropic Einstein–Vlasov matter

## 1. Claim

The answer to [PC-2446](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2446) is **no**. There are regular, asymptotically flat, spherically symmetric static solutions with
$$
 f=\phi(E),\qquad \phi>0\quad(0<E<E_0),\qquad
 \phi=0\quad(E\ge E_0),\qquad E_0<1,
 \qquad \sup_{r>0}\frac{2m(r)}r < \frac{69}{200}.
$$
One choice makes the allowed set $I_L$ disconnected. A second choice puts a nondegenerate local maximum and a nondegenerate local minimum in the **same** component of $I_L$, with another minimum to their left. In both cases the conclusions persist for an open interval of $L>0$. The constructed distribution is isotropic and nonmonotone in particle energy.

The question is raised in [Günther, Rein and Straub, §3.1.1, before Lemma 3.2](https://arxiv.org/pdf/2204.10620#page=17) and [Rein, end of the review](https://arxiv.org/pdf/2305.02098#page=60). The sufficient bound $1/3$ is consistent with these examples. The pointwise upper bound $1/2$ would not suffice.

Two features are essential. The core must have **surface** radius $R<6M$, where $M=m(R)$. Large compactness at an interior point need not imply this. The exterior test orbits must then be populated without destroying the two turning features. The core estimate adapts the energy localization used in [earlier work on Problem 86, issue 369](https://github.com/OpenRSI-Foundation/physics-commons/issues/369). No compactness conclusion from that work is assumed.

## 2. Static equations and normalization

Use units $G=c_{\rm light}=1$. Write $\ell$ for an initially unnormalized lapse and $e=\ell\sqrt{1+|v|^2}$ for the associated conserved particle energy. For $f=F(e)$ the standard static isotropic equations are
$$
 m'=4\pi r^2\rho,\qquad
 (\log\ell)'=\frac{m/r^2+4\pi r p}{1-2m/r},\qquad
 e^{2\lambda}=(1-2m/r)^{-1},
$$
$$
 \rho(\ell)=\frac{4\pi}{\ell^4}\int_\ell^\infty F(e)e^2\sqrt{e^2-\ell^2}\,de,\qquad
 p(\ell)=\frac{4\pi}{3\ell^4}\int_\ell^\infty F(e)(e^2-\ell^2)^{3/2}\,de .
$$
These follow from the momentum integrals for the energy density and radial pressure, as in [Günther, Rein and Straub, §2.1](https://arxiv.org/pdf/2204.10620#page=11). Energy conservation gives the Vlasov equation. Differentiation gives $\ell p_\ell=-\rho-p$, the isotropic pressure equation.

We use the regular branch with $m(0)=0$. For the compactly supported positive-energy inputs below the moments are locally $C^1$ in $\ell>0$ and depend continuously in that norm on the tail amplitude. This also follows by differentiating the momentum integrals on bounded momentum sets. On continuous lapse curves bounded away from zero the mass average $m/r^3=4\pi\int_0^1 t^2\rho(\ell(rt))\,dt$ is locally Lipschitz in the uniform norm. Integrating the lapse equation then gives a contraction on a small central interval, with Lipschitz constant $O(r^2)$ and denominator bounded away from zero. This proves local existence, uniqueness, regular central derivatives and continuous dependence. Continue by ordinary ODE theory on every compact regular interval. Away from zero this also gives $C^2$ convergence of the lapse as the tail amplitude tends to zero. The use of the core below never requires a general finite-support theorem.

In vacuum the mass is constant and $\ell=\ell_\infty\sqrt{1-2M/r}$. Once compact support is established, divide $\ell$ and all particle energies by $\ell_\infty$ to normalize at infinity. This leaves $m,r,L$ unchanged.

## 3. A core with a verified surface radius

Set $c=3/8$, $\epsilon=10^{-9}$ and $\ell(0)=\sqrt{1-c}$. Let $g$ be the probability density proportional to
$$
 [(e-1+\epsilon)(1-e)]_+^3
$$
on $[1-\epsilon,1]$, zero elsewhere. Use
$$
 F_*(e)=\frac{3(1-c)^2}{16\pi^2\sqrt c}\,g(e).
$$
This intermediate solution is only the core. In §5 a positive tail fills every missing energy below the final cutoff.

In this section $w=1-\ell^2$ is a lapse coordinate, unrelated to radial momentum. Set $z=r^2$, $A=m/r^3$, $D=4\pi\rho/3$, $W=4\pi p$. Then
$$
 A(r)=\frac{3}{r^3}\int_0^r D(w(s))s^2\,ds,\qquad
 -\frac{dw}{dz}=\frac{(1-w)(A+W)}{1-2zA}.                       \tag{1}
$$
Here $D,W$ increase with $w$, so $A$ decreases with radius. For $2\epsilon<w\le c$ define
$$
 D_-(w)=\frac{(1-c)^2(1-\epsilon)^2}{(1-w)^2}\sqrt{\frac{w-2\epsilon}{c}},
 \qquad
 D_+(w)=\frac{(1-c)^2}{(1-w)^2}\sqrt{\frac w c}.
$$
The support and normalization of $g$ give
$$
 D_-\le D\le D_+,\qquad (w-2\epsilon)D_-\le W\le wD_+ .
$$
Indeed $w-2\epsilon\le e^2-\ell^2\le w$ on the bump and the pressure-to-density kernel ratio for $W/D$ is $1-\ell^2/e^2$.

### Finite rational verification

[check.py](check.py) proves the following enclosures at $r_0=23/32$, with $u=2m(r_0)/r_0$ and $w_0=w(r_0)$,
$$
 1/20000<w_0<0.0012,\quad A(r_0)>0.32,\quad D(w_0)<0.023,\quad
 u>0.3368,\quad \frac{u-w_0}{1-w_0}>\frac{42}{125},\quad
 \frac{u(1-w_0)}{u-w_0}<1.01 .
$$
It also checks $2m/r<69/200$ over **every** closed integration cell. Here and below finite decimals in inequalities are rational numbers. The following specifies the entire certificate.

Use $r_i=i/8192$ through $i=5888$. At the left end of a cell write $l\le w\le h$, $A_-\le A\le A_+$. Start at $l=h=c$, $A_-=D_-(c)$, $A_+=1$. Put $z=r_{i-1}^2$, $Z=r_i^2$, $v=(r_{i-1}/r_i)^3$. Check $2ZA_+<69/200$. With
$$
 Q=\frac{A_++hD_+(h)}{1-2ZA_+},\qquad b=l-(Z-z)Q
$$
we have $b\le w\le h$ throughout the cell since $1-w\le1$ while $w>0$. The strict check $b>2\epsilon$ closes this continuation argument. Set
$$
 a=vA_-+(1-v)D_-(b),\quad
 B=\min\{A_+,vA_++(1-v)D_+(h)\}.
$$
These bracket the next mass average by (1), and $a$ also bounds $A$ below throughout the cell by monotonicity. Use the updated interval
$$
 \left[l-(Z-z)(1-b)Q,\quad
 h-(Z-z)\frac{(1-h)(a+(b-2\epsilon)D_-(b))}{1-2za}\right]
$$
for the next $w$. The code rounds stored bounds outwards at scale $10^{14}$ and uses integer square roots with both squaring inequalities checked. In the two displayed ratios involving $u,w_0$, the first is increasing in $u$ and decreasing in $w_0$, and the second has the opposite monotonicities. The exact output is in [checks.txt](checks.txt). No approximate integration values are used as hypotheses.

### From the interior estimate to the surface

With $m_0=m(r_0)$, monotonicity of mass and $p\ge0$ imply
$$
 \frac{\ell(r)^2}{1-w_0}\ \ge\ \frac{1-2m_0/r}{1-u},\qquad r\ge r_0
$$
as long as matter continues. This is the integrated lapse equation with the mass frozen at $m_0$ and pressure set to zero. Thus $\ell=1$ must be reached by radius $r_0 u(1-w_0)/(u-w_0)<1.01r_0$. There is no possible intervening breakdown. Up to that radius and before the surface, $A\ge0.32/(1.01)^3>3(0.023)\ge3D$, so $(2m/r)'=2r(3D-A)<0$. The lapse and mass remain bounded in a regular chart.

Since the bump is positive arbitrarily close to 1, this first crossing is the actual surface $R$. With $M=m(R)$,
$$
 \frac{2M}{R}\ge\frac{2m_0}{R}\ge\frac{u-w_0}{1-w_0}>\frac{42}{125},
 \qquad R/M<125/21.
$$
The vacuum continuation decreases in compactness. Denote its asymptotic lapse by $H=(1-2M/R)^{-1/2}$.

## 4. Exterior inequalities with strict margins

Keep $M$ from the unperturbed core fixed as the unit of length. Let
$$
 x=r/M,\quad a=149/25,\quad b=299/50,\quad d=897/149,\quad
 L=M^2\Lambda,\quad\Lambda=89401/7450 .
$$
In the exterior the squared effective potential divided by $H^2$ in the unnormalized coordinates is
$$
 V(x)=(1-2/x)(1+\Lambda/x^2),\qquad
 V'(x)=2(x-b)(x-d)/x^4 .
$$
Here $R/M<125/21<a<b<6<d<8$. Thus $b$ is a strict nondegenerate maximum and $d$ a strict nondegenerate minimum. Direct substitution gives
$$
 V(a)=876241377/985768802,\quad V(b)=39601/44551,\quad V(d)=358801/403650.
$$
For $K_1=357601/402300$ and $K_2=9/10$,
$$
 \max\{V(a),V(d)\}<K_1<V(b)<K_2<1-2/24 .
$$
The margin $V(b)-K_1$ is $1/120287700$. Only strict inequalities are used for the perturbation.

## 5. Put the orbits inside a regular isotropic star

For either $K=K_1$ or $K_2$, fix $C=H\sqrt K>1$ and use
$$
 F_\tau(e)=F_*(e)+\tau(C-e)_+^{5/4},\qquad \tau>0.
$$
The exponent gives a $C^1$ cutoff and satisfies the power-law condition in §2.1 of the cited paper. Keep the central lapse fixed. For all sufficiently small positive $\tau$, continuous dependence on $[0,24M]$ preserves regularity, compactness strictly below $69/200$, and $\ell_\tau(24M)>C$. Thus $\ell_\tau$ crosses $C$ at a finite radius. Outside that surface continue in vacuum, keeping the same compactness bound. At every point with $\ell_\tau<C$ there is positive density. The resulting metric is regular at the centre and asymptotically flat after normalization. In physical units $E_0=C/\ell_{\tau,\infty}<1$, and $\phi(E)=F_\tau(\ell_{\tau,\infty}E)$ is positive at every energy below it. No spatial cutoff or dependence on angular momentum is used.

The correct comparison in these coordinates is
$$
 V_\tau(x)=\ell_\tau(Mx)^2(1+\Lambda/x^2)/H^2 < K .
$$
In fact the two factors from the **new** normalization cancel on comparing with $E_0^2$. Also the strict inequality already guarantees positive density. The functions $V_\tau$ converge in $C^2$ to $V$ on compact exterior test intervals. The following deductions therefore concern actual solutions at positive tail amplitude.

* For $K_1$ the points $a,d$ are allowed and $b$ is forbidden. Thus $I_L$ is disconnected. The potential diverges at zero and exceeds the cutoff at the surface. In each of the two indicated components it has an interior minimum. Energies strictly between both test values and the cutoff (in squared units) admit separated radial regions.
* For $K_2$, $V\le V(b)<K_2$ on $[a,d]$ and on a small enlargement to the right. For small $\tau$ this interval stays allowed. The two nondegenerate critical points persist there by the signs of the first and second derivatives in small neighbourhoods. There is also a minimum to the left of $a$ in that component, since $V_\tau'(a)>0$ and the left endpoint has cutoff value.

The strict tests persist under small changes of $L$. One may also replace the tail by the flat smooth cutoff $\tau\exp[-1/(C-e)]$ for $e<C$ and zero above it, and choose a smooth probability bump in §3, if smoothness to all orders is desired. The support proof for these variants still follows from the finite-interval crossing. No assertion about the stability of these equilibria, or about monotone microscopic distributions, is needed.
