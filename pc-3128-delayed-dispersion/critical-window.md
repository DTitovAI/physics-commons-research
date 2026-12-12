# How small-scale variation of the mean controls conditional dispersion

PC‑3128 · A quantitative theorem for the shear model · 12 December 2026

Use the [unit-torus convention](proof.md). We work with the displacement from the initial shear, after removal of the independent longitudinal Brownian displacement and the contribution of the **known** force. These terms have vanishing centered $L^2$ effect as $\nu\to0$ at fixed time for the force in the model. We do not divide their error by the diagnostic tolerance below. The exact formulas concern only the initial shear term.

Take $s=0$, $t=T>0$, $c=Sc>0$ and $a=a_\nu$ with $\|a\|_2\le M$. The transverse dimension can be one or two. Define the random time-averaged speed and its conditional mean by
$$
 X(y)=\int_0^1 (P_{\nu T r}a)(y+\sqrt{2\nu T/c}\,W_{1-r})\,dr,
 \qquad g(y)=\mathbb E_W X(y).
$$
The Brownian motion here has been rescaled in time. Actual shear displacement is $TX$. Define
$$
 V=\int\operatorname{Var}_W X(y)\,dy,\qquad
 H=\|(I-P_{\nu T})g\|_2 .
$$
$H$ measures the part of the mean changed by a single heat smoothing on the transverse diffusion scale. Only this statistic and an initial energy budget are needed for the bound. For wrapped data access to the lifted mean is a separate hypothesis. See [the local theorem](local.md) for the distinction.

## 1. Which initial frequencies can contribute?

Put $x=4\pi^2\nu T|k|^2$, $a_c=\min(1,1/c)$, $b_c=|1-1/c|$, $C_c=c/(1+c)$. At each mode set
$$
 m(x)=\int_0^1e^{-x(r+(1-r)/c)}\,dr,\quad
 h(x)=(1-e^{-x})m(x),
$$
$$
 v(x)=\int_0^1\!\!\int_0^1 e^{-x(r+p)}
 \left(e^{-x|r-p|/c}-e^{-x(2-r-p)/c}\right)dr\,dp.
$$
For $k=0$, $v=h=0$. Parseval in the terminal position, followed by the Brownian characteristic function and its independent-increment identity, gives
$$
 g_k=m(x)a_k,\qquad V=\sum_k |a_k|^2v(x),\qquad
 H^2=\sum_k|a_k|^2h(x)^2.
$$
The formulas extend from finite sums by $L^2$ contraction, including in the joint measure of positions and Brownian paths. In particular the variance is taken **before** spatial averaging.

For $x>0$,
$$
 \frac{e^{-a_c x}}{1+b_c x}\le m(x)\le e^{-a_c x},\qquad
 0<v(x)\le\min\left(\frac{2x}{3c},\frac{C_c}{x^2}\right).
 \tag{1}
$$
The mean has the extra factor $(1-e^{-b_c x})/(b_c x)$ interpreted as one at zero. For the first variance bound take out the first exponential in the difference and use $1-e^{-2x(1-\max(r,p))/c}\le 2x(1-\max(r,p))/c$. Its remaining geometrical integral is $1/3$. For the second, keep only the first exponential of the difference and scale the integration variables by $x$, extending both to infinity. The resulting integral on the quadrant is $2\int_0^\infty e^{-2p}dp\int_0^\infty e^{-(1+1/c)r}dr=C_c$. Both bounds have the right leading constants:
$$
 \lim_{x\downarrow0}v(x)/x=2/(3c),\qquad
 \lim_{x\to\infty}x^2v(x)=C_c .
$$
Use dominated convergence at zero, and the preceding quadrant integral and exponential smallness of $m^2$ at infinity.

Consequently for any bounded-energy sequence, $V\to0$ if and only if the initial Fourier energy in **every** band $0<l\le4\pi^2\nu T|k|^2\le u<\infty$ tends to zero. This is also equivalent to $H\to0$. Indeed each of $v$ and $h^2$ is strictly positive on compact subintervals and uniformly small at both ends. This window concerns the centered lift. Vanishing of $V$ implies concentration about the conditional mean in spatial average on the torus; a positive $V$ alone does not prove the required common limit.

## 2. Sharp inverse law

For $M>0$ let $\mathcal R_\nu(\eta)$ be the supremum of $V/M^2$ over smooth real initial profiles of norm at most $M$ with $H\le\eta M$. The following limit is uniform for $0<\nu T\le B$ with any fixed $B<\infty$:
$$
 \boxed{\displaystyle
 \lim_{\eta\downarrow0}\log^2(1/\eta)\,\mathcal R_\nu(\eta)
 =\frac{c}{1+c}\,\min(1,1/c)^2.}
 \tag{2}
$$
In particular the constant at $Sc=1$ is $1/2$. There is no uniform positive-power estimate relating variance to this diagnostic on the initial energy ball.

Here is a computable version. With $R\ge1$, $L=\log(1/\eta)$, put
$$
 A_c=\frac{2e^{\max(1,1/c)}}{3c(1-e^{-1})}.
$$
For $x\le1$ one has $v(x)\le A_c h(x)$ by (1) and the elementary concavity bound on $1-e^{-x}$. Cauchy–Schwarz therefore costs $A_c\eta$. For $1<x\le R$ use $v\le1$ and the lower bound for $h$. For $x>R$ use (1). This gives
$$
 \mathcal R_\nu(\eta)
 \le A_c\eta+
 \frac{\eta^2 e^{2 a_cR}(1+b_cR)^2}{(1-e^{-1})^2}+\frac{C_c}{R^2}.
 \tag{3}
$$
Take $R=(L-3\log L)/a_c$ for large $L$. The middle term is $O_c(L^{-4})$, proving the upper limit.

For the other direction use a single real sine with amplitude $\sqrt 2 M$ and integer frequency
$$
 n=\left\lceil\sqrt{L/(4\pi^2\nu T a_c)}\right\rceil .
$$
Its $x$ lies between $L/a_c$ and $L/a_c+O_{B,c}(\sqrt L+1)$. Thus $H/M\le\eta$ and $L^2 V/M^2\to C_c a_c^2$ uniformly. The worst cases can have uniformly bounded speed but vary with $\nu$ and the tolerance. This proves (2).

## 3. Exact finite-tolerance bound

The definition in §2 admits an exact convex-hull solution. Use points $(h(x)^2,v(x))$ at the allowed lattice frequencies and $(0,0)$. This set is compact by (1) at infinity. All feasible normalized pairs lie in its convex hull, by Parseval, with the unused energy assigned to the origin. Conversely any finite convex combination is realized by orthogonal real sinusoids of the corresponding energies, discarding the mass at the origin. A maximum of the ordinate at abscissa at most $\eta^2$ is attained at a boundary point of that hull. A supporting line reduces the face to a point or segment, whose endpoints belong to the original compact set. Hence at most **two** frequencies are needed, with unused energy allowed. This conclusion is for the spatially averaged conditional variance, not the full kernel.

A practical certificate keeps $x\le R$ and the origin and computes the polygonal maximum. Replacing the missing spectral mass by unused energy preserves feasibility and loses at most $C_c/R^2$. For an alternative upper bound use any $\lambda\ge0$:
$$
 \mathcal R_\nu(\eta)\le\lambda\eta^2+
 \max\left(0,\max_{0<x\le R}\{v(x)-\lambda h(x)^2\},C_c/R^2\right).
$$
This dual bound and the two-wave realization are a transfer of the finite-moment extremization strategy from [PC‑714, issue 642](https://github.com/OpenRSI-Foundation/physics-commons/issues/642). Here the variable is actual Fourier energy, and the Brownian variance sets both the objective and its high-frequency tail.

## 4. What changes with a fixed initial condition?

For a single $a\in L^2$, dominated convergence gives $V\to0$ with no choice of subsequence. More quantitatively if $a\in H^\alpha$, $0<\alpha\le1$, then
$$
 V\le\max(2/(3c),C_c)(\nu T)^\alpha\|(-\Delta)^{\alpha/2}a\|_2^2 .
$$
For fixed $H^1$ data the leading limit $V/(\nu T)\to(2/(3c))\|\nabla a\|_2^2$ follows from (1). The first limit is for the initial shear contribution. The smooth force and direct tracer diffusion contribute their own terms at order $\nu$ for the full displacement. This does not assert that a general fixed smooth three-dimensional turbulent datum has the same behavior.
