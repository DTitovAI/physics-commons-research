# Polynomial growth with two constraints

This appendix proves the analytic ingredient of the solution. Write $J=[-1,1]$, $\mathbb T=\{|z|=1\}$. Fix $0<s<1$ and put
$$
 a(s)=\tfrac12\int_0^{\arcsin s}\sqrt{s/\sin t-1}\,dt
 =\frac{s}{2}\int_0^1\frac{\sqrt{(1-v)/v}}{\sqrt{1-s^2v^2}}\,dv .
$$
In particular $a$ is strictly increasing from 0, and $a(1-)\ge\pi/4$. We use $a(s)=\alpha=\log(2)/2$. The proof works for every interior parameter.

## 1. A potential with free contact arcs

There is a continuous subharmonic function $V$ on the plane, conjugation symmetric, with
$$
 V|_J=0,\quad V|_{\mathbb T}\le a(s),\quad V(z)=\log|z|+C+O(|z|^{-1})\quad(z\to\infty).
$$
It is harmonic off $K=J\cup\{e^{it}:|\sin t|\ge s\}$ and equals $a(s)$ on the arcs of $K$. On $-1<x<1$,
$$
 d(x):=V_y(x+i0)
 =\sqrt{\frac{2s^2}{(1-x^2)^2+(1-x^2)\sqrt{(1-x^2)^2+4s^2x^2}}}
 \ge s,\qquad d(0)=s. \tag{A}
$$

Here is the construction. In the open unit disk take
$$
 W(z)=\sqrt{1+2isz/(1-z^2)},\qquad
 D'(z)=\frac{1-W(z)}{2z},\qquad h=\operatorname{Re}D .
$$
The zeros and poles of the radicand are on the unit circle. Choose $W(0)=1$ and remove the singularity of $D'$ at zero. The primitive is continuous up to the circle, including at $\pm1$ where its derivative has at most an inverse square root singularity. Normalize $h(1)=0$.

On $z=e^{it}$ away from the transitions, $2\partial_t h=\operatorname{Im}W$ and $2\partial_r h=1-\operatorname{Re}W$. The boundary radicand is $1-s/\sin t$. Its imaginary part inside has the sign of $\operatorname{Re} z$ (multiply by $1-\bar z^2$). On the imaginary diameter the radicand is positive. Thus the square root is positive on the lower semicircle and on the middle contact arc above. It is positive imaginary on the first upper gap and negative imaginary on the last. Hence $h$ is zero on the lower semicircle. On the upper semicircle it increases from zero to $a(s)$, is constant there on the contact arc, and decreases to zero.

For $|z|<1$, $\operatorname{Im}z\ge0$, put $V(z)=h(z)-h(\bar z)$ and reflect evenly to the lower half. For $|z|>1$ use
$$
 V(z)=\log |z|+h(1/\bar z)+h(1/z).
$$
The traces agree. At an upper circle point, the exterior radial derivative minus the interior one equals $1-2\partial_r h(z)=\operatorname{Re} W(z)$. The reflected jump below is the same as at the reflected point. Across $J$ the derivative jump is $2d(x)$, since $d(x)=-2\operatorname{Im}D'(x)=\operatorname{Im}W(x)/x$ with the value at zero taken by continuity. Squaring gives (A). The denominator there is at most $(1-x^2)^2+(1-x^2)(1+x^2)\le 2$.

These jumps give the distributional Laplacian by integration by parts. Removing small circles about the finitely many transition points gives no extra terms, by the derivative bound $O(r^{-1/2})$ at distance $r$ and continuity. Thus $\mu=\Delta V/(2\pi)$ is a positive measure on $K$, of mass one by the flux at infinity. Its densities with respect to arclength belong to $L^{3/2}$, so its logarithmic potential is continuous (the integrals within radius $\epsilon$ are uniformly $O(\epsilon^{1/3}(1+|\log\epsilon|))$ by Hölder). Subtracting that potential leaves an entire harmonic function bounded at infinity. Consequently
$$
 V(z)=C+\int_K\log|z-t|\,d\mu(t).
$$

## 2. Both directions of polynomial comparison

For $\deg P\le N$, with $M=\max(\|P\|_J,e^{-\alpha N}\|P\|_{\mathbb T})$ in supremum norm,
$$
                   |P(z)|\le M e^{NV(z)}. \tag{B}
$$
Indeed $\log|P|-\log M-NV$ is subharmonic off $K$ for a nonzero polynomial. It is nonpositive on $K$ and extends subharmonically over infinity by the degree bound. Apply the maximum principle on the sphere cut along $K$.

Conversely, take $N$ points on $K$ whose empirical measures tend weakly to $\mu$ (partition into pieces of shrinking diameter, rounding counts for successively finer fixed partitions). Put $P_N(z)=e^{NC}\prod_{j=1}^N(z-t_j)$. Then
$$
 N^{-1}\log|P_N|\to V\quad\text{uniformly on compacta off }K,\qquad
 \|P_N\|_J\le e^{o(N)},\quad \|P_N\|_{\mathbb T}\le e^{\alpha N+o(N)}. \tag{C}
$$
For the first assertion use uniform continuity of the kernel on separated compact sets. For the one-sided assertions, take a convergent subsequence of maximizing points on either compact set, replace the logarithm by its maximum with $-M_0$, pass to the limit there, then let $M_0\to\infty$. No control on individual zero spacings is needed.

## 3. A local oscillation can be made moment-invisible

For each $b>s$ choose $0<r<1$ and $\eta>0$ small enough that
$$
 V(x+iy)\le b' |y|,\qquad |x|\le r,\quad |y|\le\eta,\quad s<b'<b .
$$
This follows from (A) and the continuous one-sided derivatives near zero. Set $\chi(x)=(1-x^2/r^2)^6$ for $|x|\le r$ and zero elsewhere. Let $f$ be real analytic near this rectangle, real on $J$, and let $P_\rho(t)=(1-\rho^2)/|1-\rho e^{it}|^2$ for fixed $0<\rho<1$. Define
$$
 h_N(x)=\chi(x)f(x)(P_\rho(bNx+\phi)-1).
$$
There is a real function $e_N$ with $\|e_N\|_\infty=O(N^{-5})$ such that the moments of $h_N+e_N$ vanish through order two and have magnitude at most $O(N^{-5})e^{-\alpha N}$ in orders $3,\ldots,N$.

To prove this, test against a real polynomial $P(x)=\sum_{j=0}^N c_jx^j$ with
$$
 \|P\|_{L^1(J)}+ e^{-\alpha N}\sum_{j=3}^N |c_j|\le1 .
$$
The Markov inequality on $J$ gives $\|P\|_J=O(N^2)$ by integrating near a point of maximum modulus. Repeated application bounds the first three coefficients polynomially in $N$. Hence $M=O(N^2)$ in (B), as $\alpha>0$. For Fourier harmonic $\ell\ge1$ of $P_\rho-1$, shift the integral of $P\chi f e^{i\ell bNx}$ over $[-r,r]$ to the top of the rectangle, using the polynomial expression for $\chi$ inside. The horizontal integral is exponentially small times $O(N^2)$. The verticals cost
$$
 O(N^2)\int_0^\eta y^6 e^{-N(b-b')y}\,dy=O(N^{-5})
$$
uniformly in $\ell$. Use the lower rectangle for negative harmonics. Their coefficients are absolutely summable. The functional $P\mapsto\int P h_N$ thus has norm $O(N^{-5})$ on the subspace
$$
 P\longmapsto (P,e^{-\alpha N}(c_3,\ldots,c_N))\in L^1(J)\oplus_1 \ell^1_{N-2}.
$$
Extend by real Hahn–Banach with the same norm. Write the extension as pairing with $(g_N,v_N)$, both bounded in supremum norm by $O(N^{-5})$. Testing the monomials after taking $e_N=-g_N$ proves the assertion. The missing three coordinates in the finite summand enforce the exact data. This compensator is a bounded density, which will preserve positivity in the application.
