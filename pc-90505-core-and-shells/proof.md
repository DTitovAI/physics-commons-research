# A filled ball surrounded by infinitely many concentric shells in a power-law Riesz equilibrium

Denis Titov · Independent researcher · [Physics Commons PC-90505](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90505)

## 1. Claim and range

Use interaction $K_s(x)=|x|^{-s}/s$ for $s\ne0$, $K_0(x)=-\log|x|$ and confining field $V=\gamma |x|^\alpha/\alpha$, $\gamma>0$. The energy is the double integral of $K_s(x-y)+V(x)+V(y)$. We take the standard unique compactly supported radial equilibrium $\mu$ from the problem. In the following two ranges, both outside the single-sphere regime, the support has dimension $d$:

$$
 (d,s)=(5,-1),\quad 1<\alpha\le 3/2,\qquad
 (d,s)=(6,0),\quad 0<\alpha\le4/3 .
$$

More precisely there are a radius $a>0$ and a strictly decreasing sequence $r_j\downarrow a$, all $r_j>a$, such that

$$
 \operatorname{supp}\mu=\overline B_a\ \cup\
 \bigcup_{j\ge1}\{x:|x|=r_j\}.
$$

Each outer sphere has positive mass. On $0<|x|<a$ the density is $\Delta^3 V(x)/\kappa_d>0$, with $\kappa_5=24|\mathbb S^4|$ and $\kappa_6=64|\mathbb S^5|$ for ordinary surface areas. There is no atom in the radius law at $a$ or at zero. This includes the five-dimensional numerical calibration in the question. Neither the radii nor a general classification for arbitrary parameters are claimed.

## 2. Contact at the center

Let $U=K_s*\mu$. Averaging over a unit-mass sphere of radius $t$ at a point of radius $r$ gives, with $M=\max(r,t)>0$ and $z=\min(r,t)/M$,

$$
 k_5(r,t)=-M(1+2z^2/5-z^4/35),\qquad
 k_6(r,t)=-\log M-z^2/3+z^4/24. \tag{1}
$$

For instance the spherical mean of a smooth triharmonic function about a point, at radius $h$ inside its domain, is $f+h^2\Delta f/(2d)+h^4\Delta^2 f/(8d(d+2))$ evaluated at the center. This follows by integrating the radial Laplace equation three times for the means of $\Delta^2 f,\Delta f,f$. Apply it at distance $M$ with $h=zM$ and use symmetry in the two radii. The limit at equality follows by integrability, with the log singularity dominated near equality by a constant plus the absolute log of angular distance. Away from zero the radial potential is continuous.

The equilibrium obeys $U+V\ge F$ at every positive radius with equality on the positive supporting radii, where $F=\int(U+V)\,d\mu$. Indeed vary toward each sphere, all of finite energy, and use continuity. No atom at zero is possible for the logarithm. For $d=5$ an atom of size $b>0$ would give equality there and lower the potential by at least $br$ on moving out to $r$, whereas the field rises by $o(r)$. Here (1) is decreasing in $r$ also for $r\ge t$.

There is no first positive support radius $R$. Otherwise all mass is at $t\ge R$. Each difference $D_t= k_d(0,t)-k_d(R,t)$ is positive. In the interior formula it is proportional to $A z^2-B z^4$ with $(A,B)=(2/5,1/35)$ or $(1/3,1/24)$ and $z=R/t$. Consequently

$$
 \frac{-R\partial_r k_d(R,t)}{D_t}
 =\frac{2A-4Bz^2}{A-Bz^2}\ \ge\
 \begin{cases}24/13 & d=5,\\12/7 & d=6.\end{cases}
$$

The formula is differentiable through $r=t$, and differentiation under the integral at $R>0$ is legitimate. Stationarity gives $-RU'(R)=\alpha V(R)$. Integrating the strict comparison with $\alpha$ now gives $U(0)-U(R)<V(R)$, contrary to the contact inequality by taking $r\downarrow0$.

Thus contacts approach zero. Both shell kernels decrease in $r$, so by monotone convergence after a lower shift, $U(0)=\lim_{r\downarrow0}U(r)=F$, including in the logarithmic case. In particular

$$
 0\le W=U+V-F\le V. \tag{2}
$$

## 3. The equation in logarithmic radius

In distributions $\Delta^3 K_s=-\kappa_d\delta_0$, by two ordinary radial Laplacians followed by the flux of the Newtonian kernel. The first two Laplacians away from zero are $-4/r,\ 8/r^3$ in dimension five and $-4/r^2,\ 16/r^4$ in dimension six, with no point terms at these stages by the vanishing small-sphere flux. Formula (1) gives the same distributional sign independently. At unit shell radius the two radial pieces match through four derivatives and the fifth derivative jumps by $-24$ or $-64$, respectively. Put

$$
 x=\log r,\quad D=\partial_x,\quad
 w(x)=e^{-\alpha x}W(e^x),\quad
 \beta=\alpha+(d-6)/2.
$$

The product of the three radial Laplacians after multiplication by $r^6$ has roots $0,2,4,2-d,4-d,6-d$ as a polynomial in $D$. Thus on the whole real line

$$
 P(D+\beta)w=c-\nu,\quad c=(\gamma/\alpha)P(\beta)>0,\qquad
 P(z)=\prod_{j=0}^2(z^2-\lambda_j^2), \tag{3}
$$

where $\lambda=(1/2,3/2,7/2)$ or $(0,2,4)$ respectively. If $\rho$ is the pushforward of $\mu$ by $\log|x_{\rm spatial}|$, then $d\nu=(\kappa_d/|\mathbb S^{d-1}|)e^{(6-d-\alpha)x}d\rho$. In particular $\nu$ is positive and supported where $w=0$. The shifts lie strictly between the first two nonnegative roots. By (2), $0\le w\le\gamma/\alpha$.

We record uniform regularity. Testing (3) by translates of a fixed nonnegative smooth bump at least one on a unit interval bounds $\nu$ there uniformly. On intervals of fixed length subtract the solution obtained by convolving the local right side from the left with the forward fundamental solution of the monic sixth-order operator. That kernel is the convolution of the six forward exponentials for its real roots, counting multiplicities. Its derivatives through order five are locally bounded, the fifth having a unit jump at zero. The residual homogeneous solutions have uniformly bounded sup norms and therefore uniformly bounded derivatives on interior intervals by finite dimensionality. Thus $w$ is $C^4$ with uniformly bounded derivatives through order four, and $w^{(5)}$ is bounded with locally bounded variation. The integrations below follow also by smooth approximation, since the sixth derivative is a locally finite measure.

## 4. Decay toward the center

Write $P(z)=z^6-Sz^4+Bz^2-C$. Test (3) against $w'$ between two endpoints without atoms. The right side contributes only $c[w]$, since $w'=0$ on the contact set. The even derivative terms on the left are boundary terms. The odd terms give

$$
 \int\left[6\beta (w''')^2+4\beta(S-5\beta^2)(w'')^2+
 P'(\beta)(w')^2\right]\,dx=O(1), \tag{4}
$$

uniformly in the endpoints by the derivative bounds. Indeed the coefficient of $D^3$ is $20\beta^3-4S\beta$, and integration against $w'$ changes its sign. In dimension five $(S,B)=(59/4,499/16)$ and $1/2<\beta\le1$. In dimension six $(S,B)=(20,64)$ and $0<\beta\le4/3$. In both cases $S-5\beta^2>0$ and $P'(\beta)/\beta=6\beta^4-4S\beta^2+2B>0$, as seen by checking the upper endpoint of the decreasing polynomial in $\beta^2$. Hence all three derivatives in (4) are square integrable.

Every limit of translates toward $-\infty$ is constant, by boundedness, compactness on bounded intervals and the vanishing tail integral of $(w')^2$. A positive limit forces $\nu=0$ on each fixed translated interval eventually, hence must be $c/P(\beta)=\gamma/\alpha$ by (3). Zero is a limit by Section 2, and intermediate limits are excluded, so continuity gives $w(x)\to0$ as $x\to-\infty$.

## 5. From smallness to an identically filled inner region

Decay alone would allow shells accumulating at zero. We give the additional localization argument. Write $L=P(D+\beta)$ and let $I_r=(t-r,t+r)$ with $1/2\le r<R\le1$ and $b=R-r$. Define

$$
 E(r)=\int_{I_r}(|w'''|^2+w).
$$

There is a center-independent constant $C_1$ with

$$
 E(r)\le C_1 b^{-6}\int_{I_R} w^2. \tag{5}
$$

Take a smooth cutoff $0\le\chi\le1$ supported in $I_R$, equal to one on $I_r$, with derivatives of orders $j\le3$ bounded by $C_j b^{-j}$. Test $Lw=c-\nu$ by $\chi^6 w$. The measure term vanishes. Integrating the leading term three times gives $-\int\chi^6(w''')^2$ plus cutoff terms. Move this negative term across to join $c\int\chi^6 w$.

Here are details of absorption. Put $M_j=\int\chi^{2j}|w^{(j)}|^2$, $0\le j\le3$, with integrals on $I_R$, and $N_j=b^{2j}M_j$. Every other term is bounded by a constant times $b^{-6}\sqrt{N_i N_j}$, $i,j\le3$, $i+j<6$. Indeed integrate a derivative of order $q>3$ by parts $q-3$ times. If $l$ derivatives land on the cutoff the remaining power is at least $6-l\ge i+j$ and $i+j=q-l$. Orders $q\le3$ require no integration. For $j=1,2$, integration by parts once in $M_j$ gives

$$
 N_j\le \sqrt{N_{j-1} N_{j+1}}+C\sqrt{N_{j-1} N_j}.
$$

Thus $N_j\le\theta N_{j+1}+C_\theta N_{j-1}$ for arbitrary $\theta>0$. Substituting first the $j=1$ estimate into that for $j=2$, absorbing, and then bounding $N_1$ again, makes $N_1+N_2\le\theta' N_3+C_{\theta'}N_0$ for any $\theta'>0$. Young's inequality absorbs the finitely many other terms, proving (5).

On $I_R$ the one-dimensional interpolation bound is

$$
 \|w\|_\infty\le C(\|w'''\|_2^{2/7}\|w\|_1^{5/7}+\|w\|_1).
$$

Indeed on a subinterval of length $h\le1$ containing the evaluation point, degree-two Taylor expansion with integral remainder and the polynomial norm inequality give $C(h^{-1}\|w\|_1+h^{5/2}\|w'''\|_2)$. Optimize with $h\le1$. Using nonnegativity and $E(R)\le1$, (5) gives

$$
 E(r)\le C_2 b^{-6} E(R)^{1+6/7}.
$$

Apply this with radii $R_j=1/2+2^{-j-1}$ decreasing to $1/2$. If $E(1)$ is sufficiently small, induction gives $E(R_j)\le A\,2^{-7j}$ for a fixed sufficiently small $A>0$, since $7(6/7)=6$. Hence $E(1/2)=0$. Sections 3–4 ensure that $E(1)$ is uniformly this small for all sufficiently negative centers. This proves $w=0$ on a left half-line. Equation (3) now yields the asserted positive bulk density there.

## 6. Outside the ball

Let $x_0$ be the right endpoint of the maximal initial half-line of zeros. It is finite because $W$ is positive for large radii by compact support and confinement. Set $a=e^{x_0}$. Any accumulation of zeros at $x_1>x_0$ gives $w=w'=w''=0$ there. On $[x_0,x_1]$ put $h=e^{\beta x}w$. Then $P(D)h=e^{\beta x}(c-\nu)$. Multiplication by $h$ and integration give

$$
 -\int\big((h''')^2+S(h'')^2+B(h')^2+C h^2\big)
 =c\int e^{\beta x}h\ge0 ,
$$

since the boundary traces through order two vanish and $h\nu=0$. Even for $C=0$ this forces $h=0$, a contradiction. All outer contacts are isolated.

At $x_0$ an atom of $\nu$ would give a strictly negative right limit of $w^{(5)}$ by (3), contradicting nonnegativity since derivatives through order four vanish there. Thus there is no atom. If some immediate interval to the right were free of mass, the solution there would be the convolution of the positive constant $c$ with the forward fundamental solution from Section 3, with zero initial data. It stays strictly positive at every positive elapsed time, so a first subsequent mass point is impossible. With no further mass the same convolution grows unboundedly because one shifted root $\lambda_1-\beta$ is positive, also impossible. Thus support radii approach $a$ from above. Positive radii outside the ball are isolated in the radius law, hence atoms there, with no other possible accumulation by compactness. This proves the description and full Hausdorff dimension in Section 1.
