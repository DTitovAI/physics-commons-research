# Explicit exclusion tests and stability to a remainder

Use the notation and normalization of [the rank theorem](proof.md). Put $E=J-1$, $V=\|\bar T'+1\|_2^2$, $G=\|\theta_y\|_2^2$, $H=\|\mathcal D\theta\|_2^2$. Thus $V+G+H=E$. Let
$$
 A=\|\psi_{yy}\|_2,\quad B=\|\mathcal D^2\psi\|_2,\quad A^2+B^2\le P^2.
$$
Take all the compressed wavenumbers in $[k_0,K]$. In particular these can be the actual lowest and highest active Fourier magnitudes, or for a single horizontal profile $w=f(x)g(y)$ one may take
$$
 k_0=K=k=\left(\|\mathcal D f\|_x^2/\|\mathcal D^{-1}f\|_x^2\right)^{1/4}.
$$
No periodicity length is implicitly set here. A pure mode of index $j$ has $k=2\pi j/L_x$.

## 1. Layer and bulk costs

The integrated current is $E=\langle w\theta\rangle$. Moving $\mathcal D$ onto $\theta$ shows $E\le(B/k_0^2)\sqrt H$. For $0<\delta\le1/2$, test the current with weight $f_0(s/\delta)/(2\delta)$ at each wall up to distance $\delta$, zero elsewhere, where $f_0(x)=3(1-x^2)/2$. Then
$$
 E\le\sqrt{D/\delta-1}\sqrt V+\sqrt C\,\delta^2 K A\sqrt G,\qquad
 D=3/5,\quad C=47/17920. \tag{1}
$$
The mean part uses the squared norm of the weight minus its mean, since $\int(\bar T'+1)=0$. For the other part on one layer, write $\psi(s)=\int_0^s(s-r)\psi''(r)\,dr$ and $\theta(s)=\int_0^s\theta'(r)\,dr$ in inward coordinates. Move $\mathcal D$ onto $\psi''$ with norm factor at most $K$. The squared Hilbert-Schmidt norm of the resulting scalar kernel, after scaling to unit width, is $\delta^4 C$. For $x\le y$ the two Gram kernels are $x^2(3y-x)/6$ and $x$, giving
$$
 C=\frac1{12}\int_{0<x<y<1} f_0(x)f_0(y)x^3(3y-x)\,dx\,dy,\qquad
 D=\frac12\int_0^1 f_0^2.
$$
Sum over the two layers by Cauchy-Schwarz. This proves (1).

For $E>1/2$, put $r=H/E\in(0,1)$. In fact if $r=0$ the integrated current vanishes and $r=1$ contradicts (1). Squaring (1) by Cauchy-Schwarz gives $E/(1-r)\le D/\delta-1+C\delta^4 K^2 A^2$. The unconstrained minimizing $\delta$ satisfies $\delta^5=D/(4CK^2 A^2)$. If it exceeded $1/2$, substitution at $1/2$ would give $E\le 5D/2-1=1/2$. Thus with $a^5=5^5(D/4)^4 C=3807/917504$,
$$
 E/(1-r)+1\le a(KA)^{2/5}.
$$
Drop the one and add the necessary lower bounds on $A^2$ and $B^2$ to obtain
$$
 \frac{E^5}{a^5 K^2(1-r)^5}+\frac{E k_0^4}{r}\ \le\ P^2. \tag{2}
$$
For fixed bandwidth ratio $R=K/k_0$ minimize the left side over $k_0>0$. Its first term is then twice the second. Minimizing over $r$ maximizes $r(1-r)^{10}$, at $1/11$. Using $k_0^2=P\sqrt{r/(3E)}$ at the joint budget boundary gives $E^{11/2}\le (2/3)a^5 R^2(1-r)^5\sqrt{r/3}\,P^3$. Consequently
$$
 E\le c R^{4/11}P^{6/11},\qquad
 c^{11}=(10/11)^{10}a^{10}(2/3)^2/33,\qquad c<0.22868. \tag{3}
$$
In particular, a single band with bounded ratio has the rank-one exponent even if its rank is arbitrarily large. To get $E$ of order $P^{2/3}/(\log P)^b$ the bandwidth ratio must be at least of order $P^{1/3}/(\log P)^{11b/4}$.

## 2. Applications to two power budgets

Apply (2) with $k_0=K=k$. The two target currents below are comparison inputs. No flow producing them is used.

| $P$ | If $J$ is at least | Necessary $k$ | $r$ for lower, upper endpoint tangent |
|---|---|---|---|
| $10^6$ | 364.292065 | $42<k<150$ | 0.01548, 0.27764 |
| $10^7$ | 1368.294503 | $121<k<313$ | 0.02526, 0.22227 |

For a single effective wavenumber, (3) also gives $J<430$ at $P=10^6$ and $J<1506$ at $P=10^7$, by raising the two bounds to the eleventh power after subtracting one. Neither estimate excludes reaching the comparison current. For a single sinusoid the period of one cell in the sense of a full oscillation must therefore be in $(2\pi/150,2\pi/42)$ or $(2\pi/313,2\pi/121)$ respectively. No sufficiency follows.

For a check divide the left side of (2) by $P^2$ at the tabulated $E=J-1$. Call the two terms $x,y$. Both are jointly convex in $(\log k,r)$ by log convexity. The derivatives of the sum are $-2x+4y$ and $5x/(1-r)-y/r$. At either endpoint the first derivative points outward. The supporting plane there therefore has minimum over the excluded half-strip bounded below by
$$
 x+y+\min(-r F_r,(1-r)F_r),\qquad F_r=5x/(1-r)-y/r.
$$
[verify.py](verify.py) checks that all four values exceed one by rational arithmetic. For larger $E$ the left side only increases. The test also excludes an entire spectrum lying on the low side of an interval whenever one uses just the first term of (2) and that term alone exceeds the budget, and likewise for the high side with the second term. The two-sided numerical intervals in the table apply specifically to a single effective frequency.

## 3. Stability of the multiscale test

The rank argument also gives a quantitative obstruction to *approximating* the vertical velocity. Let $w=w_0+e$, each with zero horizontal mean, where $w_0=\mathcal D\psi_0$ has rank at most $m$ and the two clamped traces. Define $P_0$ by the square root of the left side of (3) of the main proof for $\psi_0$. Write
$$
 M(t)=\max_i\min(k_i/(24\sqrt3\,t^2),t/k_i^2)
$$
using its compressed frequencies. Then the true field satisfies, for $t\ge1$,
$$
 J\le t+\left(P_0 M(t)+\|e\|_2/(2\sqrt2)\right)^2. \tag{4}
$$
Indeed on the union of the tested layers $\|\theta\|_{\rm layers}\le(\delta/\sqrt2)\|\theta_y\|_{\rm layers}$ by integrating once from the wall. Thus the additional tested current is bounded by $\|e\|_2\sqrt G/(2\sqrt2)$. Use Cauchy-Schwarz for the two fluctuation costs and then combine with the mean as before.

In particular, if $\|e\|_2\le\sqrt J$, on $1\le t\le J/2$ we need $P_0 M(t)\ge\sqrt{J/8}$. The same covering proof applies with $S=P_0\sqrt{8/J}$. Hence a bounded multiple of the original power in gradient norm together with this absolute RMS tolerance still forces the rank growth in Theorem 1. This does not assert that a small fixed *relative* velocity error meets the tolerance.
