# Endpoint transfer and attainment

This file adapts the methods and constructions of [X. Zhang and Z. Cui, Sections 3, 4, 6–8 and 11–14](https://github.com/DelicateNorman/wave-array-spacing/blob/8a64d7cf625616ed4334ad1ab836986d1aac8a6a/proof.md). The new input is [the unrestricted cell estimate (8)](proof.md). We retain their $L,T,F,E$ scaling and allow a general mean density and gap interval as in (1).

## A. From a logarithmic integral to the capture bound

On a subsequence with $E\le\sqrt T$ suppose the left side of (8) has limsup at most $\pi\alpha$, $\alpha>0$. Then every further subsequence where $E/\sqrt T\to e$ satisfies
$$
 \limsup |F(0)|^2/T\le 2\sqrt{2\alpha}\,e. \tag{9}
$$

Write $s_j=x_j/L$. In the lower half-plane
$$
 C(z)=\sum_j \frac{a_j/\sqrt L}{z-s_j}
   =i\int_0^\infty F(u)e^{-iuz}\,du,\qquad
 |C(x-iy)|\le C_0 T^{1/4}y^{-3/4}+C_0\sqrt L\,e^{-2Ly}/y,\quad y>0 .
$$
Indeed $E=\pi^{-1}\int_0^{2L}|F(u)|^2\,du/\sqrt{u(2-u/L)}$. Use Cauchy–Schwarz up to $2L$ and the bound $O(\sqrt L)$ for $F$ on the rest of the real line.

At real points outside $[0,1]$, even along arbitrary convergent perturbations of the points, $\log^+|C|/T$ tends to zero. In a small fixed disk missing the segment it is uniformly bounded by the sum of absolute weights and distance to the segment after taking the normalized logarithm. On a horizontal diameter a fixed distance $h>0$ below the real axis it tends uniformly to zero. Use the upper half-disk with that diameter centered just below the point, keeping radius fixed. The harmonic measure of the semicircle approaches $O(h)$ at the original point. This follows, for example, by the Poisson formula on the disk with odd boundary values across the diameter. Let $h\downarrow0$.

Poisson majorization above the line of height $1/L$ now gives, at $|z|>1$ with $y=\Im z>0$,
$$
 \limsup \frac{\log^+|C(z)|}{T}\le \frac{\alpha y}{(|z|-1)^2}.
$$
On $[0,1]$ use (8) and the maximum of the kernel, with the triangle inequality for the distance. On the complement use dominated convergence, since at height $1/L$ the normalized logarithm is bounded uniformly by separation and the kernel has an integrable tail. The estimate holds for varying points tending to $z$ and extends to the rest of each such circle with $y$ replaced by $y_+$. This gives the corresponding uniform upper estimate on compact circles by subsequence extraction.

The functions $H_L(w)=\sqrt T\,C(-T/w)$, with $H_L(0)=0$, are analytic on $|w|<T$. For $\Im w\le-1$, $|w|\le T/2$, the lower-half-plane estimate yields $|H_L(w)|\le C_1(1+|w|)^{3/2}$. In the half-disk above a diameter centered at $-i$ with radius $\delta T$, $0<\delta<1/4$, apply the log maximum principle to $H_L(w)/(w+2i)^2$. Its modulus is bounded uniformly on the diameter. On the circular arc the log is at most
$$
 \frac{\alpha}{(1-\delta)^2}\Im(w+i)+o_\delta(T).
$$
This follows by substituting $z=-T/w$ in the circle estimate. The first term is harmonic and vanishes on the diameter. On compact sets inside this half-disk the arc has harmonic measure $O(|w+i|/(\delta T))$ by the same odd extension argument. Thus the error contributes $o_\delta(1)$ there, uniformly up to the diameter on bounded sets. Together the estimates give local boundedness, and on extracting a locally uniform subsequence and taking $\delta\downarrow0$ they give an entire limit satisfying
$$
 |H(w)|\le C_2(1+|w|)^2 e^{\alpha(\Im w)_+}.
$$
The constant on the diameter is independent of $\delta$.

Cauchy's residue formula around $[0,1]$ with the inversion $z=-T/w$ gives
$$
 \frac{F(v/T)}{\sqrt T}\ \longrightarrow\
 \Phi(v)=-\frac1{2\pi i}\oint_{|w|=r} H(w)e^{-iv/w}\frac{dw}{w^2}
$$
locally uniformly, for any $r>0$. With $r=|t|/\sqrt\alpha$ at large $|t|$, the even entire function $J(t)=\Phi(t^2)$ has exponential type at most $2\sqrt\alpha$. Change variables $u=v/T$ in the energy and apply Fatou on $v>0$. This yields
$$
 \|J\|_2^2=\int_0^\infty|\Phi(v)|^2\frac{dv}{\sqrt v}\le\pi\sqrt2\,e.
$$
By the classical $L^2$ Paley–Wiener theorem the Fourier transform with angular frequency is supported on $[-2\sqrt\alpha,2\sqrt\alpha]$. Fourier inversion and Cauchy–Schwarz give $|J(0)|^2\le (2\sqrt\alpha/\pi)\|J\|_2^2$, proving (9) since we can extract from every subsequence.

Let $\kappa=2\sqrt{2\alpha}$. For $E\le\sqrt T$ this bounds the limiting normalized width from above by $2\sqrt{\kappa e}-e\le\kappa$. If $E>\sqrt T$ divide the controls by $q=\sqrt{E/\sqrt T}$ and apply the argument to the resulting $F_0$ with normalized energy one. Then
$$
 \frac W{\sqrt{LT}}=2q\Re\frac{F_0(0)}{\sqrt T}-q^2
 \le \frac{|F_0(0)|^2}{T}.
$$
For positive widths necessarily $q\le 2|F_0(0)|/\sqrt T$, bounded by (9) along the sequence. Equation (8) in the main proof permits $\alpha=(1+p)/(4\pi)$ and allows $p$ to be replaced by any smaller subsequential limit of the active fraction.

## B. Construction attaining the bound

We detail the dependence on the gap constraints. When $1/b<\rho\le 1/\pi$, choose $d_1\in(a,\pi)$, $d_2\in(\pi,b)$ with $d_2>1/\rho$ and $d_2/\pi$ nonintegral. Set $p_0/d_1+(1-p_0)/d_2=\rho$. Use a section of length $p_0 L$ with the nearest integer to $p_0 L/d_1$ gaps and a second section with the remaining gaps and length. The actual uniform steps tend to $d_1,d_2$ since $n/L\to\rho$. The shared join gives exactly $n+1$ sites, with every step allowed eventually. As $d_1\uparrow\pi,d_2\uparrow b$ the length fraction $p_0$ tends to $p$, including the case $\rho=1/\pi$. For $\rho>1/\pi$ just take one uniform section of spacing $L/n\to1/\rho<\pi$, with $p_0=1$.

Use the [Zhang–Cui jump construction](https://github.com/DelicateNorman/wave-array-spacing/blob/8a64d7cf625616ed4334ad1ab836986d1aac8a6a/proof.md). Here are the analytic and discretization details to fix all constants. Take a nonnegative smooth $\beta$ supported strictly inside the sections in the scaled variable, with maximum $b_i$ strictly below $1/2$ in the first and $1/4$ in the second. Set $A=\int\beta/\pi>0$. Take a smooth function $h$ on $[0,1]$ vanishing near 1 and define
$$
 G(z)=\frac1\pi\int\frac{\beta(s)}{z-s}\,ds,\qquad
 Q(w)=w\int_0^1 h(t)e^{itw}\,dt,\qquad
 C_*(z)=\frac{Q(TG(z))}{A\sqrt T}.
$$
The jump $b_*(s)=(C_*(s-i0)-C_*(s+i0))/(2\pi i)$ satisfies $C_*(z)=\int b_*(s)/(z-s)\,ds$ by deforming a contour about the cut and using decay at infinity. The boundary values of $G$ have imaginary parts $\mp\beta$ on the upper and lower sides respectively. Their real part is the principal value, smooth by subtracting the local value under a symmetric cutoff and differentiating the translated bump. Hence $b_*$ is smooth, vanishes off the support of $\beta$, and on section $i$ its derivatives of order $j$ are $O_j((1+T)^{j+1}L^{b_i})$.

Let $F_*(u)=\int b_*(s)e^{ius}\,ds$. As $G(z)=A/z+O(z^{-2})$, we have $\sqrt T C_*(-T/w)\to Q(-Aw)/A$. Expanding the contour formula from Section A gives
$$
 \frac{F_*(v/T)}{\sqrt T}\to
 \Phi_h(v)=\int_0^1 h(t)\sum_{m\ge0}\frac{(-Atv)^m}{(m!)^2}\,dt.
$$
Also $\int_0^\infty|F_*(u)|^2du=O(1)$. Indeed $Q$ is bounded in the closed upper half-plane by integration by parts. For $z=x-iy$, $y>0$, $G$ lies there, giving $|C_*|\le C/\sqrt T$ when $|x|\le T+2$ and $|C_*|\le C\sqrt T/|x|$ otherwise by the small argument bound. Integrate the square in $x$, apply Plancherel as in A and let $y\downarrow0$. In the normalized energy, the interval $[R/T,L]$ now costs $O(R^{-1/2})$, and on $[L,2L]$ integration by parts in $s$ gives arbitrary inverse powers of $L$. Thus the continuous limiting objective equals
$$
 2\Re\Phi_h(0)-\frac1{\pi\sqrt2}\int_0^\infty|\Phi_h(v)|^2\frac{dv}{\sqrt v}.
$$
For $h_0(t)=1/(2\sqrt{1-t})$, termwise beta integration gives $\sin(2\sqrt{Av})/(2\sqrt{Av})$ with value one at zero. Its squared norm for this measure is $\pi/(2\sqrt A)$ by the usual sinc integral. To use smooth $h$, average $r^{-1}h_0(t/r)\mathbf1_{t<r}$ against smooth probability densities supported compactly in $(1-\epsilon,1)$ with $\epsilon\downarrow0$. Substitution $r=t+y$ makes smoothness at the moving endpoint explicit. The resulting profiles are averages of dilated sinc functions bounded by $C\min(1,v^{-1/2})$ for small $\epsilon$. Their squared norms therefore converge. Multiplying these smooth averages by $2\sqrt{2A}$ approaches the objective $2\sqrt{2A}$.

On a section of actual spacing $d_{i,L}$ use $a_j=d_{i,L}b_*(s_j)/\sqrt L$. These respect the cap eventually. The join and end sites are idle. By Poisson summation on each extended grid, $F$ is $F_*$ plus copies of the separate section transforms shifted by $2\pi m L/d_{i,L}$ for nonzero integers $m$, with phase factors of unit modulus. The supports are strictly internal, so there is no grid truncation error. By integration by parts the copies centered outside the band are negligible even after summing, since their distances from it are bounded below by a constant times $L|m|$. This covers every copy from the first section. Each of the finitely many interior copies from section two is a fixed fraction of $L$ from both ends because $d_2/\pi$ is nonintegral. Near its center the energy weight is $O(L^{-1/2})$ and the squared unweighted norm is $O((1+T)^2L^{2b_2})$ by Plancherel. Its energy therefore vanishes, with negligible tails by integration by parts. The triangle inequality in the energy norm controls all interference. The value at zero has negligible sampling error as well.

First pass to large $L$ for fixed choices. The smooth profiles can then approach the sinc optimum and the taper integrals can approach $p_0/2+(1-p_0)/4$. Finally take the indicated mesh limits. Thus $A$ can approach $(1+p)/(4\pi)$, proving the lower half of (1) and completing the argument.
