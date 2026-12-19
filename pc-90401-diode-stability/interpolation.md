# Interval averages of a Gaussian on the unit lattice

Use the transform $\widehat K(t)=\int K(x)e^{-2\pi itx}dx$ and write $\operatorname{sinc} z=\sin(z)/z$ with continuous extension. Let
$$K(x)=\frac1{2b}\int_{-b}^b e^{-p(x-u)^2}\,du,\quad p>0,\quad 0\le b\le1/4,$$
including the limit at zero. Thus
$$g(t)=\widehat K(t)=\sqrt{\pi/p}\ e^{-B t^2}\operatorname{sinc}(\alpha t),\qquad B=\pi^2/p,\quad \alpha=2\pi b.$$

**Lemma.** There exists a continuous real $h=O((1+|x|)^{-2})$ minorizing $K$, agreeing at nonzero integers, strictly lower at zero, with continuous transform supported on $[-1,1]$ and strictly positive on $(-1,1)$.

### Construction

Define an even integrable function $J$ and its inverse transform $R$ by
$$J(t)=\sum_{k\ge1} k\,g''(k+|t|),\qquad
 R(x)=2\int_0^\infty J(t)\cos(2\pi xt)\,dt.$$
Set $h=K-\operatorname{sinc}^2(\pi x)R(x)$. All sums with finitely many derivatives converge rapidly on the positive half-line. Thus $R$ is bounded and continuous, and the transform of the correction is the convolution of $J$ with $(1-|t|)_+$. At $t\ge1$, integration of each second derivative against this triangle gives the centered second difference of $g$ at $k+t$. Summing with weights $k$ telescopes to $g(t)$. This proves the support assertion including the endpoints. At each nonzero integer both value and derivative agree with $K$.

At zero, integration and Poisson summation for $K+xK'$ give
$$\Delta=R(0)=-2\sum_{k\ge1} k g'(k)=\sum_{n\in\mathbb Z}(K(n)+nK'(n)),\qquad
 h(0)=-2\sum_{n\ge1}(K(n)+nK'(n)).$$

For clarity the cardinal expansion valid here is
$$h(x)=\sum_{n\in\mathbb Z}\big[h(n)+(x-n)h'(n)\big]\operatorname{sinc}^2(\pi(x-n)).$$
Indeed the series constructed from these rapidly decaying samples is in $L^2$, has transform supported on $[-1,1]$ and matches all samples and derivatives. For the difference, periodizing its transform and the transform times $t$ gives zero Fourier coefficients for both sums. On $0<t<1$ the only terms are at $t,t-1$, so they vanish individually. This also justifies the Fourier formulas below without a uniqueness assumption at critical bandwidth.

### Two pairs of formulas

For $p\ge7/2$ use [narrow.md](narrow.md). Let $a_n=-nK'(n)/K(n)$ and $A_n=(a_n-3)/2$ for $n\ge1$. For noninteger $x$, pairing samples and incorporating $h(0)$ gives
$$\frac{h(x)}{\operatorname{sinc}^2(\pi x)}
 =\sum_{n\ge1}4K(n)\frac{1-A_n z_n}{z_n^2},\qquad z_n=x^2/n^2-1. \tag{3}$$
For $0<v<1$ the transform is
$$\widehat h(1-v)=2v\sum_{n\ge1} K(n)\big[a_n(1-\operatorname{sinc}(2\pi n v))-(1-\cos(2\pi n v))\big]. \tag{4}$$
In fact the transform of $x\operatorname{sinc}^2(\pi x)$ in the open positive band is $-i/(2\pi)$. Evenness and continuity fill the remaining values.

For $p\le7/2$ use [broad.md](broad.md). The corresponding formulas are
$$\frac{(2\pi x)^2}2 R(x)=\int_0^\infty(1-\cos(2\pi xt))\sum_{k\ge1} k\,g^{(4)}(k+t)\,dt, \tag{5}$$
$$\widehat h(1-v)=\sum_{k\ge1} k\big[g(k-v)-g(k+v)+2v g'(k)\big],\qquad 0\le v\le1. \tag{6}$$
The first follows by integration by parts twice, with the constant term retaining the boundary derivative at zero. For the second, periodize $\widehat h$ and $t\widehat h$ at $s=1-v$. The value and derivative samples give the corresponding sums for $g$ minus $\Delta$ and for $tg$ unchanged. Solving yields $\widehat h(s)=\sum_{\ell\in\mathbb Z}(\ell+1)g(s+\ell)-(1-s)\Delta$, giving (6). The proofs below establish strict signs including at the limiting value $x=0$ in (5).
