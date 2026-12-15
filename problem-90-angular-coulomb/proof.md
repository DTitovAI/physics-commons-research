# A sharp first Riesz mean for Coulomb fields with an arbitrary azimuthal barrier

Denis Titov · Independent researcher

## 1. Statement

Use the scalar, spinless convention with kinetic energy $-\Delta$ on $\mathbb R^3$. Let $b,\mu>0$, let $\rho$ be distance to a fixed axis through the origin and $\phi$ the angle around it. Take **any bounded measurable nonnegative** $2\pi$-periodic $a$. Put

$$
V(x)=\mu-\frac{2b}{|x|}+\frac{a(\phi)}{\rho^2},\qquad
A=-\partial_\phi^2+a(\phi)\quad\text{on the periodic circle}.
$$

Use the Friedrichs form of $-\Delta+V$, initially off the axis. Let $s_j^2$ be the eigenvalues of $A$, including multiplicities, $s_j\ge0$, and put $T=b/\sqrt\mu$. Write $h_-=(-h)_+$, with the same notation for operators. I obtain

$$
\operatorname{Tr}(-\Delta+V)_- + \mathcal R
\ \le\ \frac{1}{15\pi^2}\int_{\mathbb R^3} V_-^{5/2}\,dx, \qquad
\mathcal R=\frac{b^2}{6400}
\sum_{1+s_j\le T}\frac{1}{(1+s_j)^4}. \tag{1}
$$

In the sum the exponent 4 can be replaced by 2 on all terms with $2(1+s_j)\le T$. The leading constant is optimal even with any one fixed profile $a$ as $T$ varies. The result includes non-axisymmetric fields. The angular barrier is independent of the distance along the axis and has a prescribed radial scaling. The proof uses the full signed potential. Dropping its positive part on the operator side would be a stronger claim.

The inequality without the remainder also holds for $V+U$ with **arbitrary** bounded measurable $U\ge0$ satisfying

$$
\int [V_-^{5/2}-(V+U)_-^{5/2}]\,dx\le15\pi^2\mathcal R. \tag{2}
$$

Indeed form ordering decreases the negative trace, and (2) bounds the loss on the right. This gives nonseparable examples without requiring control of derivatives. For example one can put any such obstacle on a measurable set whose $V_-^{5/2}$ mass is at most $15\pi^2\mathcal R$.

The unperturbed central Coulomb case is known. See [Frank, Helffer and Nicoleau](https://arxiv.org/html/2610.34181v1) for the stronger central exponent question. The contribution proposed here is the variable angular profile, the uniform angular summation estimate including zero angular energy, and the resulting remainder. This is a partial result for [OpenPhysics-Bench Problem 90](https://openrsi.foundation/openrsi-physics/#task-frontier-lieb-thirring-3d).

## 2. Exact reductions

Define the two means

$$
G_T(s)=\sum_{m\ge1} m\big(T^2/(m+s)^2-1\big)_+,\qquad
F_T(s)=\int_0^\infty u\big(T^2/(u+s)^2-1\big)_+\,du.
$$

For $0<s<T$,

$$
F_T(s)=T^2\log(T/s)-\tfrac32 T^2+2Ts-\tfrac12 s^2,
$$

and it is zero for $s\ge T$. At zero use $F_T(0)=+\infty$. The exact quantum trace is $\mu\sum_j G_T(s_j)$. The exact right side of (1) is

$$
\frac{\mu}{2\pi}\int_0^{2\pi}\int_{\mathbb R}
 F_T\big(\sqrt{p^2+a(\phi)}\big)\,dp\,d\phi . \tag{3}
$$

Here are details to fix both endpoint conventions and multiplicities.

**Quantum reduction.** The Coulomb term is infinitesimally form bounded by Hardy and Cauchy–Schwarz. The nonnegative barrier is included in the closed kinetic form. In spherical coordinates the azimuthal part diagonalizes as $A$. At angular eigenvalue $s^2$ the polar operator on $L^2((0,\pi),\sin\theta\,d\theta)$ is

$$
-\frac1{\sin\theta}\partial_\theta(\sin\theta\,\partial_\theta)+\frac{s^2}{\sin^2\theta}.
$$

Its eigenvalues are $(s+k)(s+k+1)$ for $k=0,1,\ldots$. In $x=\cos\theta$ the substitution $y=(1-x^2)^{s/2}p(x)$ leaves the polynomial operator $-(1-x^2)p''+2(s+1)xp'+s(s+1)p$. It is symmetric for weight $(1-x^2)^s$, triangular in monomials and has the displayed distinct diagonal entries. Polynomials are dense in that weighted space. The eigenfunctions belong to the form closure, using cutoff energy $O(\varepsilon^{2s})$ for $s>0$ and logarithmic cutoffs at $s=0$. Compactly supported radial and polar factors with periodic smooth angular factors form a core by approximation away from the axis. Successive orthogonal expansions diagonalize the positive terms by the spectral theorem. Conversely finite products of the resulting angular modes with compact radial factors are approximated in form by those core functions, using the cutoffs and then periodic approximation in $H^1$. This gives the Friedrichs direct sum.

Multiplication by the radius on the radial factor gives the half-line operator $-d^2/dr^2+\ell(\ell+1)/r^2-2b/r$, $\ell=s+k$. Its negative eigenvalues are $-b^2/(h+\ell+1)^2$, $h=0,1,\ldots$. Indeed at energy $-\kappa^2$ substitution of $r^{\ell+1}e^{-\kappa r}f(2\kappa r)$ gives the [Kummer equation](https://dlmf.nist.gov/13.2) with parameters $\ell+1-b/\kappa,2\ell+2$. The Friedrichs solution is regular after the substitution. [Exponential growth at infinity](https://dlmf.nist.gov/13.7) is absent exactly for the terminating series. The endpoint $\ell=0$ uses the Dirichlet radial trace. Below zero the spectrum is discrete by compactness on bounded intervals and decay of the potential on the tail. Counting $h+k=m-1$ gives exactly $m$ contributions.

**Phase space.** Integrating the negative part of $|p|^2+V$ against $dx\,dp/(2\pi)^3$ gives the coefficient in (1). Alternatively take canonical polar and radial momenta. At fixed $(\phi,p_\phi)$ set $s=\sqrt{p_\phi^2+a(\phi)}$. The polar phase volume divided by $2\pi$ below angular momentum $L$ is

$$
\frac1\pi\int_0^\pi (L^2-s^2/\sin^2\theta)_+^{1/2}\,d\theta=(L-s)_+.
$$

For $L>s$ the derivative equals one by $x=\cos\theta$ and the arcsine integral. The radial phase volume divided by $2\pi$ below energy $-E<0$ before adding $\mu$ is

$$
\frac1\pi\int_0^\infty (2b/r-L^2/r^2-E)_+^{1/2}\,dr=(b/\sqrt E-L)_+.
$$

When there are two roots $r_\pm$, use $\int_{r_-}^{r_+}\sqrt{(r_+-r)(r-r_-)}/r\,dr=\pi((r_++r_-)/2-\sqrt{r_+r_-})$, by the cosine substitution. Endpoints follow by limits. Thus one can integrate with $L=s+v$, $b/\sqrt E=L+w$ and $v,w\ge0$, using $dv\,dw$. For the energy mean, setting $u=v+w$ gives (3). The log divergence of $F_T$ is integrable in $p_\phi$, including when $a=0$.

## 3. From the phase integral to a discrete comparison

Put $\Phi(\lambda)=F_T(\sqrt{\lambda})$. It is decreasing and convex. For $0<\lambda<T^2$,

$$
\Phi''(\lambda)=\frac{T^2}{2\lambda^2}\left(1-\frac{\sqrt\lambda}{T}\right).
$$

This decreases to zero, and the function and its first derivative also vanish at $T^2$. Hence $\Phi$ is a positive mixture of $(h-\lambda)_+^2$, with measure $-\frac12 d\Phi''(h)$ on $(0,T^2)$. All comparisons of mixtures use Tonelli.

Let $\alpha$ be uniform on $[-1/2,1/2]$ with expectation denoted by $\mathbb E$. Set $A_\alpha=(-i\partial_\phi+\alpha)^2+a$. The sharp one-dimensional Lieb–Thirring inequality of order two gives

$$
\mathbb E\operatorname{Tr}\Phi(A_\alpha)
\le\frac1{2\pi}\int_0^{2\pi}\int_{\mathbb R}\Phi(p^2+a(\phi))\,dp\,d\phi. \tag{4}
$$

For clarity, apply the line inequality for each $h$ to $(a-h)$ restricted to an interval of $K$ periods and extended by zero. Dirichlet trials extended by zero give the same upper bound for the interval with Dirichlet ends. Passing to periodic ends adds at most $h^2$ by codimension-one interlacing and nonnegativity of the unshifted operator. The periodic operator splits by the one-period translation into $K$ fibers at the uniform grid of twists modulo one. Divide by $K$ and take the limit. For each $h$, continuous dependence in the common $H^1$ form domain and comparison to the free circle give continuous traces of the truncated squares with uniformly finitely many terms. This proves (4) by integration. The external input is [Laptev and Weidl, sharp Lieb–Thirring inequalities](https://arxiv.org/abs/math-ph/9903007) at exponent two, strictly above the difficult first moment.

Use a real orthonormal eigenbasis of $A$. Each basis element has zero momentum expectation, so its expectation of $A_\alpha$ is $s_j^2+\alpha^2$. Scalar Jensen in its spectral measure, followed by summation, gives

$$
\mathbb E\operatorname{Tr}\Phi(A_\alpha)\ \ge\
\sum_j\mathbb E F_T(\sqrt{s_j^2+\alpha^2}). \tag{5}
$$

One can apply Jensen first to the truncated-square kernels. No trace at the single twist zero is required. We must pay for the shift $\alpha^2$ when comparing (5) with the exact Coulomb sum.

## 4. A finite-shell comparison

Fix $s\ge0$ and write $r=\sqrt{s^2+\alpha^2}$. For $T<1+s$, $G_T(s)=0$. Otherwise let $M=\lfloor T-s\rfloor\ge1$, $t=\sqrt{M(M+1)}$ and $S_M=\sum_{m=1}^M m/(s+m)^2$. Including a final zero term is harmless. Then $G_T(s)=T^2 S_M-t^2/2$. For every $r>0$ one has

$$
\frac{F_T(r)+t^2/2}{T^2}\ge
\log(1+t/r)-\frac{t}{r+t}=\int_0^t\frac{u\,du}{(r+u)^2}.
$$

The function on the left decreases up to $T=r+t$ and then increases. For $T>r$ its derivative is $((T-r)^2-t^2)/T^3$. For $T\le r$ only $t^2/(2T^2)$ occurs.

Put $w_t(x)=1-(1+tx)e^{-tx}$ and $B(x)=(x/(2\sinh(x/2)))^2$. For $x>0$ the geometric sum yields

$$
\sum_{m=1}^M m e^{-mx}=\frac{B(x)}{x^2}
\left[1-(1+M(1-e^{-x}))e^{-Mx}\right]
\le \frac{B(x)}{x^2}w_t(x).
$$

To verify the last inequality, set $\delta=t-M\in(0,1)$. The function $(M+1)e^{\delta x}-M e^{-(1-\delta)x}$ has value 1 and slope $t$ at zero. Its second derivative is nonnegative on the positive axis because $(M+1)\delta^2=M(1-\delta)^2$. Use the tangent at zero.

Applying $y^{-2}=\int_0^\infty xe^{-yx}\,dx$ to both the integral and the sum proves

$$
\frac{\mathbb E F_T(r)-G_T(s)}{T^2}
\ge \int_0^\infty w_t(x) H_s(x)\,\frac{dx}{x},\qquad
H_s(x)=\mathbb E e^{-rx}-e^{-sx}B(x). \tag{6}
$$

The two terms in $H_s$ agree at zero with difference $O(x)$. At infinity even for $s=0$ the first term is at most $2/x$ and the second is exponentially small.

## 5. A single sign change

The function $\log\mathbb E e^{-(r-s)x}-\log B(x)$ is strictly convex on the positive axis. The first part is convex by Hölder, and the second has second derivative $2/x^2-1/(2\sinh^2(x/2))>0$. It starts at zero with negative derivative. It becomes positive because $r-s\le1/2$ and $B(x)$ decays like $x^2e^{-x}$. Thus $H_s$ changes sign exactly once, from negative to positive, at $x_*$.

In fact $x_*\ge x_0=1/[4(1+s)]$. Indeed $\mathbb E(r-s)\ge\mathbb E\alpha^2/[2(1+s)]=1/[24(1+s)]$. For $0\le x\le x_0$, the estimate $e^{-y}\le1-y/2$ for $0\le y\le1$ gives

$$
\mathbb E e^{-(r-s)x}\le 1-\frac{x}{48(1+s)}
\le 1-\frac{x^2}{12}\le B(x).
$$

The last inequality follows by comparing $1/B(x)=\sum_{k\ge0}2x^{2k}/(2k+2)!$ to the geometric series with ratio $x^2/12$.

The increasing weight in (6) can be replaced from below in the signed integral by its value at the crossing, because $(w_t(x)-w_t(x_*))H_s(x)\ge0$. Section 6 proves

$$
D(s)=\int_0^\infty H_s(x)\,\frac{dx}{x}\ \ge\ \frac1{100(1+s)^2}. \tag{7}
$$

Since $t\ge1$, $w_t(x_*)\ge\int_0^{x_0}u e^{-u}\,du\ge x_0^2/4$. If $T\ge2(1+s)$ then $M\ge1+s$ and $w_t(x_*)\ge1/64$ by using $1/4$ as upper integration limit. Inserting (7) proves exactly the two remainders of (1), since $\mu T^2=b^2$.

## 6. Uniform comparison including the zero mode

For $s\ge1$, Frullani's identity and $1/B(x)\ge1+x^2/12$ give

$$
D(s)=\int_0^\infty e^{-sx}(1-B(x))\,\frac{dx}{x}
 -\mathbb E\log(r/s)
\ge\frac1{12s^2+6}-\frac1{24s^2}
\ge\frac1{72s^2}.
$$

Indeed $1-B(x)\ge x^2/(12+x^2)$ and Jensen applied to $1/(12+y)$ with $y=x^2$ under probability density $s^2xe^{-sx}$ gives the first term. The second uses $\log(1+u)\le u$. This is sufficient for (7).

For $0\le s\le1$, set $K=64$. The exact tail formula

$$
\sum_{m>K}m e^{-mx}=e^{-Kx}\left(\frac K{e^x-1}+\frac{B(x)}{x^2}\right)
\le e^{-Kx}(K/x+1/x^2)
$$

in $B(x)=x^2\sum_{m\ge1}m e^{-mx}$ gives

$$
D(s)\ge \log(K+s)-\mathbb E\log r-\frac K{K+s}-\sum_{m=1}^K \frac m{(m+s)^2}. \tag{8}
$$

Here the difference of exponentials with rates $r,K+s$ is nonnegative and integrates against $dx/x$ to the log ratio for almost all twists. Its logarithmic singularity at zero twist is integrable.

The remaining check is rational and included in [check.py](check.py). On each interval $[a_0,b_0]=[i/128,(i+1)/128]$ take $a_0$ in all terms except the negative angular logarithm. Divide $|\alpha|\in[0,1/2]$ into eight equal bins indexed by $j=0,\ldots,7$. Their conditional means of $\alpha^2$ are $c_j=(3j^2+3j+1)/(12\cdot8^2)$. Concavity of the logarithm bounds the first two terms in (8) from below by

$$
\frac1{16}\sum_{j=0}^7\log\frac{(64+a_0)^2}{b_0^2+c_j}.
$$

For each argument $x\ge1$, write $x=2^q y$, $1\le y<2$. Bound $\log y$ and $\log 2$ from below by the first ten odd terms in $2\operatorname{arctanh}((y-1)/(y+1))$ with the respective arguments. Every omitted term is nonnegative. The minimum of the resulting 128 lower bounds is at least $14332/10^6>1/100$, as verified also by direct rational comparison with $1/100$. This proves (7). Replacing the whole twist distribution with its second moment at the outset need not give (7).

## 7. Optimality and limits

At $a=0$ the exact trace divided by $\mu$ is $\sum_{n\le T}(T^2-n^2)$, by the multiplicity identity $n+2\sum_{s=1}^{n-1}(n-s)=n^2$. The classical value divided by $\mu$ is $2T^3/3$ by (3). For any fixed bounded $a\ge0$, min–max puts $s_j$ between the corresponding free circle frequency $q_j$ and $q_j+\sqrt{\|a\|_\infty}$. The $q_j$ are $0,1,1,2,2,\ldots$. For the integer $d=\lceil\sqrt{\|a\|_\infty}\rceil$, monotonicity lower bounds the trace by the free sum with all frequencies shifted up by $d$. This loses at most $2d\,G_T(0)=O_a(T^2\log(2+T))$ in units of $\mu$ for $T\ge1$, by dropping the first frequencies and accounting for multiplicity at zero. The phase integral only decreases with $a$. Thus the trace to classical ratio tends to one. Neither the separation argument nor the perturbation budget covers an arbitrary potential on three-dimensional space.
