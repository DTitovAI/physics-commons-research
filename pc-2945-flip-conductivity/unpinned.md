# An unpinned comparison with velocity flips alone

This corollary concerns the zero-pressure equilibrium coefficient in [Bernardin and Olla, (4.7), §§5, 6.1 and 6.2](https://arxiv.org/pdf/1105.0493). Section 6.2 describes a difficulty obtaining lower bounds with flips alone for generic interactions. We give one in a uniformly convex class by a **single adjacent-pair correction**. This is a separate application of the proof technique for [PC-2945](proof.md). Removing pinning changes the conserved fields. We make no assertion here about energy hydrodynamics, stationary profiles in an open system or the nonequilibrium Fourier law.

## 1. Model and estimate

Suppose $V$ is even, $C^6$, $V(0)=0$, $V''\ge c>0$, and all derivatives through order six have polynomial growth. Write $a=V''(0)$ and $b=V^{(4)}(0)/6$. With $r_i$ the stretch **to the right** of site $i$, use
$$
 \dot r_i=p_{i+1}-p_i,\qquad \dot p_i=F_i-F_{i-1},\qquad F_i=V'(r_i)
$$
between independent site flips of rate $\gamma>0$. Use a periodic chain of $N$ momenta and $N$ stretches, with product density proportional to $\prod_i\exp[-(p_i^2/2+V(r_i))/T]$. Thus total stretch is conserved and random. No constraint $\sum r_i=0$ is imposed. The vector field preserves energy and volume and the noise preserves this measure. As in the main proof write $L=A-S$, $S p_i=2\gamma p_i$, and normalize sums by $1/\sqrt N$. With the symmetric total current $J$ let
$$
 \kappa(T)=T^{-2}\lim_{\lambda\downarrow0}\lim_{N\to\infty}
 \langle J,(\lambda-L)^{-1}J\rangle .
$$

For all $T>0$ this limit exists and
$$
 0<\frac{a^2 T^2}{4W}\le\kappa(T)\le\frac{\mathbb E V''(r_i)}{4\gamma}<\infty,
 \qquad
 \kappa(T)=\frac{a+3bT/a}{4\gamma}+O_{V,\gamma}(T^2)\quad(T\downarrow0).       \tag{U1}
$$
Here $W$ is a finite sum of local product-measure expectations below. The upper bound is the one of Proposition 4 in the reference, since $\mathbb E V'^2=T\mathbb E V''$. We compute the normalization directly. For $V(r)=ar^2/2$ the symmetric total current has variance $aT^2/2$ and is an eigenfunction of $L$ with eigenvalue $-2\gamma$. Thus with a flip of rate $\gamma$ **per site**, our harmonic coefficient is $a/(4\gamma)$.

## 2. The test

In stretch coordinates write
$$
 Y_i=p_i(\partial_{r_{i-1}}-\partial_{r_i})+(F_i-F_{i-1})\partial_{p_i},\qquad
 K_i=V''(r_i).
$$
Then $A=\sum Y_i$ and each $Y_i$ is skew by product integration by parts. Let $H(w)$ denote the normalized sum of $(Y_{i+1}-Y_i)(p_i p_{i+1} w_i)$ with $w_i=w(r_i)$. In particular use $w_i=1$ and $w_i=1/K_i$. Define
$$
 J=-\frac1{2\sqrt N}\sum_i(p_i+p_{i+1})F_i,\qquad
 f=J+\frac12\{a H(1/K)-H(1)\}.
$$
Here are the identities behind the trial. Differentiating $J$ cancels the sum of $(F_{i+1}-F_{i-1})F_i$. The commutator computation (1) of the main proof is unchanged after replacing position derivatives by stretch differences. With $P$ the projection even at every site,
$$
 AJ=\frac1{2\sqrt N}\sum_i K_i(p_i^2-p_{i+1}^2),\qquad
 PAH(w)=\frac1{\sqrt N}\sum_i K_i w_i(p_i^2-p_{i+1}^2).
$$
Thus $PA f=0$, $S f=2\gamma f$, $S A f=4\gamma A f$. Direct product averaging and the skew integration of (3) give
$$
 \|J\|^2=T^2\mathbb E K_i/2,\quad
 \langle J,H(w)\rangle=T^2\mathbb E[K_iw_i],\quad
 \langle J,f\rangle=aT^2/2.                                               \tag{U2}
$$
The first identity uses $\mathbb E F_i=0$. All formulas hold already on sufficiently large rings. Put $W=2\gamma\|f\|^2+\|Af\|^2/(4\gamma)$. Products of centered local translates at disjoint supports have zero mean. Hence $W$ is finite and constant once the ring is large enough, and positive by (U2). The finite-volume variational principle (5), testing a multiple of $f$, gives (U1) after passage to the limits. In particular no additional conservative noise is used.

## 3. Order of limits and choice of current

Here are details for unbounded stiffness. Use the fixed-time proof in [limits.md, Section 2](limits.md) with the following modifications. At equilibrium the initial stretches have sub-Gaussian tails by uniform convexity. Their supremum up to a fixed time has sub-Gaussian tails by integrating $|p_i|+|p_{i+1}|$ and using stationarity. Choose $d\ge1$ with $|V''(r)|\le C(1+|r|^d)$. On an arc of radius $l$ require all those stretches to stay below $l^{1/(2d)}$ in absolute value. The probability cost is at most $C_t(l+1)e^{-c_t l^{1/d}}$. Initial and terminal momenta, if needed, obey the same estimate. Couple two rings on this arc using the **same** initial stretches, momenta and clocks. This needs no boundary adjustment because the initial law is product. Use the interior momenta and the stretches between them as comparison variables. Treat the two outer adjacent stretches as inputs. The force difference at any momentum site is bounded by $C(1+\sqrt l)$ times the two neighboring stretch differences. The Duhamel series in that appendix applies with radius reduced by a fixed constant and a polynomial prefactor. For any fixed local current one obtains an error in mean square decreasing faster than any inverse power, using polynomial growth and stationary moments on the exceptional set. This argument covers both symmetric and one-sided currents.

Equivalently one can couple all rings from the same product initialization and clocks on the integer line. For any fixed inner block the comparison gives convergence in probability on bounded time intervals, uniformly along each matched clock path on the good event for any two sufficiently large rings. Passage in the integral equations gives stationary equilibrium dynamics on that block, consistently across blocks. The same comparison gives uniqueness among such stationary realizations with the same initial data and clocks. Locality plus independence of distant initial momenta gives the summable covariance bound as in that appendix. Therefore the volume limit is the spatial sum of equilibrium current correlations at fixed time, as used in (4.5), (4.7) of the reference. Normalized current variances are bounded, which justifies the Laplace step. Monotonicity from (5) gives the Abel limit and Section 3 of the appendix gives the variance slope.

The one-sided current $-N^{-1/2}\sum_i p_i F_i$ differs from $J$ by $L$ applied to the centered normalized total potential divided by two. There are no jumps of this potential, whose normalized centered variance is bounded in $N$. Its endpoint difference is therefore bounded in $L^2$, uniformly in the integration time and volume. For both odd currents the limiting integrated variances divided by time tend to twice their respective Abel coefficients before the factor $T^{-2}$. The endpoint difference changes their square roots by a bounded amount, proving equality of the two coefficients. This also explains the convention for the spatial sum and avoids assuming an infinite-volume generator core for superquadratic forces.

## 4. Low temperature

Using $f/(2\gamma)$ in the variational principle and completing the square yields
$$
 0\le\frac{\mathbb E K_i}{4\gamma}-\kappa(T)
 \le \frac{\|f-J\|^2}{2\gamma T^2}+\frac{\|Af\|^2}{16\gamma^3 T^2}. \tag{U3}
$$
The two norms on the right before squaring are $O(T^2)$. To verify, scale $p=\sqrt T\,y$, $r=\sqrt T\,x$. All fixed moments in these variables are bounded uniformly for $0<T\le1$ by the quadratic lower bound and a lower bound on the rescaled normalizing integral on $[-1,1]$. The scaled vector fields use $V'(\sqrt T x)/\sqrt T$ in place of $F$. These coefficients and their first derivatives have uniform polynomial bounds. The multiplier $a/K-1$ and its first two derivatives in $x$ are $O(T)$ times fixed polynomials in $|x|$, by evenness, polynomial growth and $K\ge c$. The scaled $p_i p_{i+1}$ carries another factor $T$. This proves the norm bound for $f-J$ and $A(f-J)$ by finite support and centering. In $AJ$, subtract $a$ from $K_i$ by telescoping to get the same bound. Finally
$$
 \mathbb E r_i^2=T/a+O(T^2),\qquad
 \mathbb E K_i=a+3bT/a+O(T^2)
$$
by $\mathbb E[r_i V'(r_i)]=T$, Taylor expansion and the moment bounds. This proves (U1). It gives a positive first temperature correction for a positive quartic coefficient.

## 5. Nonzero tension

There is also an immediate extension of the strict lower bound to any fixed tension $\tau$ in (4.7) of the reference. Let $r_\tau$ solve $V'(r_\tau)=\tau$ and center the stretches about it. Use
$$
 \widetilde V(x)=V(r_\tau+x)-V(r_\tau)-\tau x
$$
in place of $V$. The forces in the equation of motion are unchanged because only differences occur. The product measure is precisely the tilted equilibrium measure in centered coordinates. The resulting one-sided current is the heat current $-p_i V'(r_i)+\tau p_i$. Sections 1–3 use only uniform convexity, smoothness, growth, and zero mean of the effective force, which follows by integration by parts for $\widetilde V$. Thus both bounds in (U1) hold with the new potential and $a_\tau=V''(r_\tau)$.

For a fixed nonzero tension one need not assume evenness at the displaced minimum. In the scaled variables the multiplier and its first two derivatives are now $O(\sqrt T)$ times polynomials. Hence (U3) gives an $O(T)$ gap. Also $\mathbb E x^2=O(T)$ and $\mathbb E\widetilde V'(x)=0$ imply $\mathbb E x=O(T)$ by Taylor expansion. Thus $\kappa(T,\tau)=a_\tau/(4\gamma)+O_{V,\gamma,\tau}(T)$. We use the explicit linear correction in (U1) only in the even zero-pressure setting.
