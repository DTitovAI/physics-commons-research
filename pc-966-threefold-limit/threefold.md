# The outer derivative estimate at order three

This supplement proves (9) of [the branch argument](proof.md). Work on a smooth threefold profile. Use $a=2/3$, $M=22/5$, $q=2\Omega=1-ac\ge1/3$ and $H\le M$. At a graph point of height $z>0$ on its outer half set $d=\pi-x$, so $0<d\le\pi/2$. Write
$$
 W=-U_z(\pi-d,z),\quad
 V(d,z)=Q(z)/a-P(\pi-d,z),\quad
 D(z)=\int_0^z s e^{-as}\,ds.
$$
Here $W>0$ by regularity of the branch. The aim is a uniform lower bound proportional to $z$. The boundary condition gives
$$
 V=qQ(z)/a,\qquad V_z=q e^{-az}/a+W,\qquad
 V-zV_z=qD(z)-zW. \tag{10}
$$
We will use both the second and the third identities. A bound for just the third is too weak for some of the larger heights.

## 1. Use the occupied layers

Put $\gamma(s)=\pi-b(s)$ for $0<s<H$ and $\gamma(s)=\pi$ for $s\ge H$. Each occupied layer is centered at the outer tip. Thus $\gamma(s)\le d$ for $s<z$ and $\gamma(s)\ge d$ for $s>z$. In taking a derivative of a potential the source profile is fixed.

For a layer of half-width $g$ define
$$
 T(w,l)=\int_0^l\log[2(\cosh w-\cos y)]\,dy,\qquad
 j(v,d,g)=\frac1{2\pi}\int_{d-g}^{d+g}
          \frac{\sinh v}{\cosh v-\cos y}\,dy .
$$
The oriented integral defines $T$ also for negative $l$. At $w=0$ the logarithmic singularity is integrable. Put $v=|z-s|$. The contribution $V_s$ to $V=\int_0^\infty e^{-as}V_s\,ds$ satisfies, with $g=\gamma(s)$,
$$
 2\pi V_s=zg+T(s,g)-\tfrac12[T(v,d+g)-T(v,d-g)], \tag{11}
$$
$$
 2\pi\partial_z V_s=g+\operatorname{sgn}(s-z)\pi j(v,d,g) . \tag{12}
$$
Indeed the full angular layer in (1) contributes $\min(z,s)$, whose weighted integral over the full height range is $Q(z)/a$. Taking its complement to the missing sector and using $2\ell(w,y)=\log[2(\cosh w-\cos y)]-w$ gives (11). Differentiation gives (12). The Poisson mass is between zero and one. The layer potential is continuous and uniformly Lipschitz in $z$, so the exceptional slice $s=z$ causes no term on integration.

Write $G_s=V_s-z\partial_z V_s$. If $s>z$, then $G_s\le0$. At $z=0$ the logarithm in (11), integrated over an interval centered at zero, is no greater than over the interval shifted by $d$. This follows by evenness, periodicity and monotone increase in distance from zero on the circle. Hence $V_s(d,0)\le0$. As a function of $v>0$, $j(v,d,g)$ has derivative of sign
$\cos g-\cos d\cosh v$ for $0<g<\pi$. For instance, differentiate the Poisson primitive, obtaining a positive factor times $\sin g(\cos g-\cos d\cosh v)$. This sign is nonpositive for $g\ge d$ in this half-strip. For $g=\pi$ the mass is constant. Therefore $\partial_z V_s$ is nondecreasing between $0$ and $z$, proving the assertion.

## 2. A maximum principle in the layer width

Fix $0<s<z$, now with $v=z-s$. Treat $G_s$ as a function of the free half-width $0\le g\le d$. We claim
$$
 G_s(g)\le \max(0,G_s(d)). \tag{13}
$$
Use the abbreviations
$$
 C=\cosh v,\quad p=\sinh v,\quad S=\cosh s,\quad
 A=\cos d,\quad Y=\cos g,\quad L=C-AY,\quad R=Y-CA,
$$
$$
 B=(C-\cos(d-g))(C-\cos(d+g))
   =R^2+(1-A^2)p^2=C^2-1+A^2+Y^2-2CAY .
$$
In particular $L>0$, $B>R^2$, $0\le A\le Y\le1$. Equations (11) and (12) give
$$
 f=\frac{d(2\pi G_s)}{dg}
   =\log\frac{S-Y}{\sqrt B}+\tau,\qquad
 \tau=\frac{zpL}{B}>0 .
$$
Writing $u=1-Y$, so $du/dg=\sin g$, differentiation yields
$$
 B f_u=\frac{B}{S-Y}+R+\tau\left(\frac{AB}{L}+2R\right).
$$
The cancellation
$$
 AB+RL=(1-A^2)(CY-A)\ge0
$$
is the key. At any interior critical point of $G_s$, the first term of $B f_u$ equals $\sqrt B e^\tau$. Thus
$$
 Bf_u\ge \sqrt B(1+\tau)+R(1+\tau)>0.
$$
Every interior critical point is a strict local minimum. The compact interval has its maximum at an endpoint and $G_s(0)=0$. This proves (13).

We also need the minimum of $\partial_z V_s$. The function $\pi j(v,d,g)-g$ has derivative $pL/B-1$. Its numerator $pL-B$ is a concave quadratic in $Y$ and is positive at $Y=A$. Indeed there it equals
$$
 (1-A^2)p(C-p)+A^2(C-1)(p-C+1)>0.
$$
Here $C-p=e^{-v}<1$. As $g$ increases from zero to $d$, the derivative can only change from negative to positive. The maximum is at an endpoint. Define
$$
 I(v,\beta)=\arctan\!\left(\frac{\tan\beta}{\tanh(v/2)}\right)
 \quad(0<\beta<\pi/2).
$$
Use $I(v,0)=0$ and $I(v,\pi/2)=I(0,\beta)=\pi/2$ for positive $\beta$ in the latter equality. The integral of the Poisson kernel on $[0,2\beta]$ is $2I(v,\beta)$. Hence $\pi j(v,d,d)=I(v,d)\ge d$, while $j(v,d,0)=0$. This proves the minimum occurs at $g=d$. For $s>z$ the derivative (12) is increasing in $g$, and equals one for $s\ge M$.

## 3. Two inequalities with a common unknown

Integrating the lower bound for (12) just obtained, and using (10), gives
$$
 q+a e^{az} W \ \ge\ \mathcal L(z,d),
$$
$$
 \mathcal L(z,d)=\frac d\pi+\left(1-\frac d\pi\right)e^{-a(M-z)}
 +\frac a{2\pi}\left[
 \int_0^{M-z} e^{-av}(I(v,d)-d)\,dv
 -\int_0^z e^{av}(I(v,d)-d)\,dv\right]. \tag{14}
$$
In particular, the first two terms include the full tail above $M$.

For the upper bound write $t=s/z$, $r=d/z$ and $\phi(z,r,w)=I(zw,zr)$. Set
$$
 B_0(d)=\frac2d\int_0^d\log(2\cos(y/2))\,dy .
$$
Since $T(0,d)-T(0,2d)/2=-d B_0(d)$ and $\partial_v T(v,2\beta)=2I(v,\beta)$, (11)–(12) give the exact expression
$$
 F(t)=\frac{2\pi G_{zt}(d)}z=
 -rB_0(d)+2\int_0^t\phi(z,r/2,w)\,dw
 +\phi(z,r,1-t)-\int_0^{1-t}\phi(z,r,w)\,dw . \tag{15}
$$
Thus (10), the sign for $s>z$ and (13) imply
$$
 q-\frac z{D(z)}W\le\mathcal U(z,r)
 =\frac{\int_0^1 e^{-azt}\max(F(t),0)\,dt}
 {2\pi\int_0^1 t e^{-azt}\,dt}. \tag{16}
$$

The [finite integral certificate](integrals.md) proves, on the full range $0<z\le M$, $0<zr\le\pi/2$,
$$
 \mathcal U(z,r)+10^{-3}\le\max(1/3,\mathcal L(z,zr)). \tag{17}
$$
By $q\ge1/3$, $W\ge0$ and (14), the right side is at most $q+a e^{az}W$. Subtracting (16) gives
$$
 10^{-3}\le\left(a e^{az}+\frac z{D(z)}\right)W
 \le \frac{e^{aM}(aM+2)}{z}\,W ,
$$
where $D(z)\ge z^2 e^{-az}/2$. This is (9). All inequalities were applied to the smooth branch. In particular there is no assumption about the location of a limiting stagnation point. $\square$
