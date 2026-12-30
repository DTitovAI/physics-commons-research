# A stable toroidal example with the smooth AdS soliton as reference

Denis Titov · PC-91513 · candidate for expert review

**Claim and convention.** Take the relative Hamiltonian of the black hole above the smooth soliton in the same marked boundary torus sector, as in the flat-horizon comparison of [Surya, Schleich and Witt, equations (5)–(7)](https://arxiv.org/abs/hep-th/0101134). With this reference fixed before the variation, the answer to the [existence question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91513) is **yes** under prescription 1. In four-dimensional vacuum gravity an open family has
$\mathcal R<1$, $\kappa_T>\kappa_S>0$ and $C_P>C_V>0$.
At the example below $\mathcal R^3=4297/4320$.

The reference matters. For the same geometry with the massless Poincaré quotient assigned zero energy, $\mathcal R^3=4513/4320$. The example concerns a toroidal asymptotically locally AdS end with fixed angular identifications, as allowed by the quotient in the question. It does not claim a violation for global spherical ends or for a prescription mandating the Poincaré zero. Stability here means the four response comparisons in the question.

## 1. Boundary problem and reference

Use the Einstein–Hilbert action with $\Lambda=-3/L^2$, $P=3/(8\pi L^2)$ and $G=1$. Use dimensionless angular coordinates $x,y$ of periods $X>Y>0$ with $\omega=XY$. Mark $y$ as the filling cycle. Use the rectangular flat boundary with metric representative
$-dt^2/L^2+dx^2+dy^2$. Equivalently, in boundary coordinates $(t/L,x,y)$ its metric is fixed independently of $L$. Time for the mass and temperature is $t$ with the usual static AdS lapse $r/L$ at infinity. No external length fixing a boundary torus size in addition to $X,Y$ is introduced.

Fix the energy to be the cost of replacing the regular static vacuum cap of the marked circle by the black-hole geometry. Concretely the cap is the homogeneous double continuation of the planar vacuum solution,
$$
 ds_s^2=-r^2dt^2/L^2+dr^2/f_s+r^2 dx^2+L^2 f_sdy^2,\qquad
 f_s=\frac{r^2}{L^2}\left(1-\frac{r_s^3}{r^3}\right).
$$
The marking can also be distinguished by the spin structure bounding on $y$ and periodic on $x$ in the static torus frame. The black-hole exterior allows this choice as well. The $y$ period at a regular origin is fixed by $Y L f_s'(r_s)=4\pi$, hence
$$
 r_s=\frac{4\pi L}{3Y}. \tag{1}
$$
This follows directly by using $2\sqrt{(r-r_s)/f_s'(r_s)}$ as proper polar radius. There is no adjustable cap radius at the fixed periods. The reference has zero momentum and is invariant under Lorentz boosts in the covering $(t,Lx)$ plane. The comparison uses charges of the same asymptotic Killing fields. Fixing the charge along a black-hole branch does not require the vacuum to carry that charge.

This is the soliton reference motivated by [Horowitz and Myers](https://arxiv.org/abs/hep-th/9808079) and used in the relative-energy calculation cited above. We need no assertion that it minimizes energy over every filling. Both saddles solve the same theory at each $P$ with the same boundary data. A common finite intrinsic boundary counterterm cancels in the difference. In particular, (1) is a consequence of regularity, not an independent subtraction scale made to track $L$. The energy offset relative to a different convention below has no free function or coefficient. The choice to study energy relative to this regular vacuum is part of the specification of the thermodynamic system.

## 2. Family, charges and regularity

For $h>0$ start from
$$
 ds^2=-f\,d\bar t^2+dr^2/f+r^2(d\bar x^2+dy^2),\qquad
 f=r^2/L^2-h^3/(L^2r).
$$
For example $f'/r+f/r^2=3/L^2$ and $f''/2+f'/r=3/L^2$ give the vacuum equations for the planar ansatz. The cap follows by exchanging the time and $y$ directions by double continuation. Set
$$
 \bar t=\gamma(t-vLx),\quad \bar x=\gamma(x-vt/L),\qquad
 0<v<1,\quad \gamma=(1-v^2)^{-1/2}.
$$
Quotient **after** the boost by the fixed spatial periods. With $w=(h/r)^3$, the tangential part is
$r^2[-dt^2/L^2+dx^2+dy^2+w\gamma^2(dt/L-vdx)^2]$.
In particular $g_{xx}=r^2(1+w\gamma^2 v^2)>0$, $g_{yy}=r^2$ and
$g^{tt}=-L^2(1+w\gamma^2v^2)/(r^2(1-w))<0$ outside. Thus $t$ is a time function there. The outer horizon $r=h$ is simple. Ingoing coordinates in the covering seed make it regular, and the identification acts there freely with a nonzero spatial translation. Its generator is
$\chi=\partial_t+\Omega\partial_x=\partial_{\bar t}/\gamma$ with $\Omega=v/L$. The section area and surface gravity give
$$
 A=\omega h^2\gamma,\qquad S=A/4,\qquad T=\frac{3h}{4\pi L^2\gamma}.
 \tag{2}
$$

For clarity we compute both conserved charges. Put $K=\omega/(16\pi)$. At a large constant $r$ use mixed extrinsic curvature $\Theta=\sqrt f\,g_{\rm tan}^{-1}\partial_r g_{\rm tan}/2$. In the unboosted frame the eigenvalues are $f'/(2\sqrt f),\sqrt f/r,\sqrt f/r$. The flat-cutoff stress
$((\mathrm{tr}\,\Theta)I-\Theta-2I/L)/(8\pi)$
therefore has leading term
$h^3\operatorname{diag}(-2,1,1)/(16\pi L r^3)$ with remainder $O(r^{-6})$. For the cap the leading term is
$r_s^3\operatorname{diag}(1,1,-2)/(16\pi L r^3)$.
In a flat orthonormal boundary frame the boost sends the seed energy coefficient $2$ to $3\gamma^2-1$ and gives momentum coefficient $3\gamma^2v$. Multiplication by the asymptotic area $\omega r^2$ and the Killing normalizations $r/L$ for time and $r$ for $x$ gives, taking positive momentum along the boost,
$$
 M=\frac K{L^2}\left[h^3(3\gamma^2-1)+r_s^3\right],\qquad
 J=\frac{3K}{L}h^3\gamma^2 v. \tag{3}
$$
At $v=0$ this reproduces the matched static energy of Surya, Schleich and Witt in four dimensions. $J$ is the charge for $\partial_x$. For angle $2\pi x/X$ the charge is $XJ/(2\pi)$, an equivalent fixed quantity. Holding $J/L$ instead would change the ensemble. The $y$ momentum is identically zero.

## 3. Pressure response at fixed angular charge

Introduce
$$
 \rho^2=4S/\omega,\quad
 z=\left(\frac{JL}{3K\rho^3}\right)^2=\gamma-\gamma^{-1},
 \quad \sigma=(r_s/\rho)^3,\quad
 u=\frac{\gamma^2-1}{\gamma^2+1}.
$$
Given positive $S,P,J$, recover $L$, then $\gamma=(z+\sqrt{z^2+4})/2$, then $h=\rho/\sqrt\gamma$ and $v=\sqrt{1-\gamma^{-2}}$. This smooth inverse proves the required independence. In these variables
$$
 M=\frac{K\rho^3}{L^2}[f_0(z)+\sigma],\qquad
 f_0=3\sqrt\gamma-\gamma^{-3/2},\qquad
 f_0'=\frac{3}{2\sqrt\gamma},\qquad
 \frac{d\log\gamma}{d\log z}=u .
$$
For $S$ differentiation, $\rho^3\sigma$ is constant and $z\propto S^{-3}$. Thus
$M_S=(3K\rho^3/(2SL^2))(f_0-2zf_0')=T$.
Also $M_J=2K\rho^3 z f_0'/(L^2J)=v/L$.
At fixed $S,J$, $z\propto P^{-1}$ and $\sigma\propto P^{-3/2}$. Consequently
$$
 V=M_P=\frac{\omega\rho^3}{6}(f_0-z f_0'-\sigma/2)
       =\frac{\omega}{12}[h^3(3\gamma^2+1)-r_s^3].
 \tag{4}
$$
This proves the extended first law, including its restriction to $dJ=0$. A separate scaling check is $M=2(TS+\Omega J-PV)$.

Write $y_*=\sqrt\gamma$ and put
$$
 B_-=3y_*+y_*^{-3}-4,\qquad
 B_+=\frac{(y_*^4-1)^2}{y_*^3(y_*^4+1)}.
$$
Since $A=\omega\rho^2$, (4) gives
$$
 \mathcal R^3=1+\frac{B_--\sigma}{4},\qquad
 P(\partial_P V)_{S,J}
   =\frac{\omega\rho^3}{8}(\sigma-B_+).
 \tag{5}
$$
For the second identity, $P\partial_P y_*=-u y_*/2$ and $P\partial_P\sigma=-3\sigma/2$. The crucial overlap is
$$
 B_-<\sigma<B_+,\qquad \sigma<B_-+4.
$$
Indeed the first two inequalities give the violation and negative pressure derivative, and the last gives positive volume. There is room near unit boost factor since $B_-=6(y_*-1)^2+O((y_*-1)^3)$ and $B_+=8(y_*-1)^2+O((y_*-1)^3)$.

For the heat and compression tests let $a=M_{SS}$, $b=M_{SP}$, $c=M_{PP}$ at fixed $J$. Since $T\propto P\sqrt{S}\gamma^{-3/2}$,
$$
 a=\frac{T}{S}\frac{1+9u}{2}>0,\qquad
 b=\frac{T}{P}(1+3u/2)>0 .
$$
With $c<0$ from (5), eliminating $dS$ at fixed $T$ or $dP$ at fixed $V$ gives
$$
 \kappa_S=-c/V,\quad \kappa_T=\kappa_S+b^2/(aV),\qquad
 C_P=T/a,\quad C_V=T/(a-b^2/c).
 \tag{6}
$$
All denominators are nonzero. Both strict chains follow.

## 4. Exact state and controls

Set $Y=4\pi/3$, $X=2Y$. At the test state choose any $L>0$ and take
$$
 \rho=5^{1/3}L,\quad y_*=6/5,\quad
 h=\tfrac56 5^{1/3} L,\quad \gamma=36/25,\quad v=\sqrt{671}/36.
$$
These relations specify a point. When taking derivatives we keep the periods and the value of $J$ in (3) fixed, with $\rho$ determined by $S$. Since $r_s=L$,
$$
 B_-=\frac{193}{1080}<\sigma=\frac15<
 B_+=\frac{450241}{2074680},\qquad \mathcal R^3=\frac{4297}{4320}.
$$
For example, (6) gives
$$
 P\kappa_S=\frac{105915}{16509074},\quad
 P\kappa_T=\frac{6735915}{6840824},\quad
 \frac{C_P}{S}=\frac{1921}{3980},\quad
 \frac{C_V}{S}=\frac{7061}{2245305}.
$$
All requirements persist in an open fixed-$J$ neighborhood. In the unboosted limit $B_+=0$ so a positive soliton contribution alone fails the mechanical test. Omitting the cap in the energy convention instead sets its contribution $\sigma$ to zero in (5), and then $3y_*+y_*^{-3}\ge4$ for $y_*\ge1$. The violation needs both effects.

[Exact arithmetic check](check.py) · [output](check.txt). The check uses the original $(h,\gamma,L)$ log Jacobians to evaluate (6) independently of the $z$ substitution. The boundary prescription is a physical input specified in §1 and is not decided by this arithmetic.

## Scope relative to the literature

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14688) and the current card concern stability in relation to [Mann, Pourhassan and Dehghani, Conjecture 1](https://arxiv.org/abs/2609.14108). The example uses the vacuum option alone. It makes no change to the gauging or ensembles in [Goldstein, Jejjala and Nampuri](https://arxiv.org/abs/2612.00142). The spherical hypotheses in the global discussion of [Kumar, v4](https://arxiv.org/abs/2508.13235v4) do not cover this torus. The seed, the boost procedure and the static soliton subtraction are established ingredients. The proposed contribution is the strict overlap (5) and its explicit realization in this fixed-reference ensemble.
