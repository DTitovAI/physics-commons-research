# Separating the hierarchical spin field from the free field by nested block averages

## Result

For the hard-spin model of [PC-14852](https://openrsi.foundation/openrsi-physics/commons/p/PC-014852/) the answer is **yes**. In fact, take *any* sequence of finite common radii for which the laws of the averages on fixed blocks have a joint limit (finite-dimensional convergence of those averages suffices). Every such limit is mutually singular with the free law, even when restricted to a single deterministic nested chain of blocks. This includes the limiting law specified in the question. Existence, tuning and nontriviality of a continuum limit are separate questions.

Here is the separating statistic. Write $Y_n$ for the average in the chosen level-$n$ block. We prove that, under the spin limit, there are deterministic numbers $r_n\ge0$ such that
$$
                 \sup_{n\ge1} E (|Y_n|-r_n)^2<\infty.                 \tag{1}
$$
In contrast, under the free law the density of $|Y_n|$ is at most $C/\sqrt n$. Even the leading asymptotics of $r_n$ will be unnecessary.

[Garban and Kupiainen, §6 item 2](https://arxiv.org/abs/2502.02554) discuss the singularity question and point to the continuum construction of Gawędzki and Kupiainen. We work directly from the finite model in the question. We use neither quantitative estimates from that construction nor an identification of an auxiliary field with a physical average.

## 1. Tree, observations and an exact regression

The branching number is $b=L^2>1$. Measure the field in units of the standard deviation of one level increment. This deterministic rescaling preserves the question. Put independent standard $N$-variate Gaussian increments on the tree edges, adding them along paths to get $X_v$. Use an independent Gaussian root of fixed component variance $a_0\ge0$, including a pinned zero root when $a_0=0$. The covariance of the level-$m$ leaves counts common edges plus $a_0$. Thus their joint density uses exactly the inverse hierarchical covariance, including the last independent increment. Restrict each leaf to the sphere of radius $R_m$ by surface measure. This gives precisely the law of the renormalized spins, with $R_m$ equal to $\sqrt{\beta(a)}$ in the original units. The constant coarea factors cancel. Equivalently keep the internal Gaussian transition densities with spherical integrations at the last level. All conditioning formulas below follow by densities, also at fixed radii.

Let $Y_{v,m}$ average the leaves below $v$ at depth $n<m$. Before restriction,
$$
 Y_{v,m}=X_v+\eta_v,\qquad \operatorname{Cov}\eta_v
       =s I,\qquad s=\sum_{j=1}^{m-n}b^{-j}\le 1/(b-1).
$$
Each leaf below $v$ has the same covariance with $\eta_v$ by symmetry. Consequently the deviations of those leaves from their average are independent of $(\eta_v,X_v)$ and of all ancestors and outside data. Write $V_v$ for the Gaussian conditional mean of $X_v$ given **all** leaves. Conditional on a parent $u$ and the leaves, the two Gaussian observations have variances $1$ and $s$, giving
$$
 V_v=(Y_{v,m}+s V_u)/(1+s),\qquad
 Y_{v,m}= V_v+s(V_v-V_u).                                      \tag{2}
$$
At the root $V_o=a_0Y_{o,m}/(a_0+s)$ with its own $s$. The residual $X_v-V_v$ is independent of the leaves and has component variance at most $s$ since $Y_{v,m}$ is itself an estimator with this error. The conditional kernel is unchanged by restricting the leaves. These identities give tightness of all internal labels at every *fixed* depth along our sequence from tightness of the averages. They do not assume any uniform moment bounds for the leaves.

## 2. Uniform shape of the descendant factors

Let $P$ be convolution with the standard Gaussian density on $\mathbb R^N$. Normalize each subtree likelihood by its supremum. The resulting radial functions $h_{n,m}$ obey
$$
 h_{m-1,m}=(P\sigma_{R_m}/\|P\sigma_{R_m}\|_\infty)^b,\qquad
 h_{n,m}=(P h_{n+1,m}/\|P h_{n+1,m}\|_\infty)^b.                 \tag{3}
$$
Here $\sigma_R$ is uniform surface probability, with the point mass convention at zero. At level $n<m$ the joint law down to that level is the Gaussian tree law multiplied by $\prod_{|v|=n}h_{n,m}(X_v)$ and normalized. All factors are positive, smooth, vanish at infinity, and have Gaussian tails at any fixed finite cutoff, with possibly cutoff-dependent constants at this point. The last assertion follows by finite induction from (3).

**Lemma.** For any such factor $h$ choose a maximizing radius $r$. With constants $C,c>0$ depending only on $N,b$,
$$
 e^{-b(t-r)^2/2}\le h(t)\le C e^{-c(t-r)^2},\quad t\ge0.
                                                               \tag{4}
$$
Maximizing radii of successive factors differ by at most a constant independent of the depth and cutoff.

*Shape in the squared radius.* For $u=|x|^2/2$ write $H(u)=-\log h(x)$. We need
$$
                       H''\ge0,\qquad H'''\le0.                 \tag{5}
$$
Here is a finite polynomial proof. Put $\alpha=N/2$ and $D=u\partial_u^2+\alpha\partial_u$. For $A>0$ and a polynomial $p$, completing the square gives
$$
 P(e^{-A u}p(u))(x)=(1+A)^{-\alpha}e^{-Au/(1+A)}
       (e^{D/(1+A)}p)(u/(1+A)^2).
$$
Indeed the radial part of half the Laplacian in this variable is $D$, and on polynomials its exponential is a finite sum.

For $s\ge0$, $e^{sD}$ preserves polynomials with positive leading coefficient and only real nonpositive roots. Start with simple negative roots $z_i$. Until first contact with zero or collision they satisfy
$$
 z_i'=-\alpha-2z_i S_i,\qquad S_i=\sum_{j\ne i}(z_i-z_j)^{-1}.
$$
The logarithmic derivative of the absolute Vandermonde is $\sum_i z_i'S_i=-2\sum_i z_i S_i^2\ge0$. No root can diverge in finite time because the coefficients are polynomial in $s$ and the leading coefficient is fixed. This excludes collision. A first crossing at zero would have derivative $-\alpha<0$, impossible. Approximation proves the closed version. Scaling the argument and raising to the integer power $b$ also preserve the root property. For such a Gaussian times a polynomial, positive at zero, the negative log is linear plus a sum of terms $-\log(u+\lambda_i)$ with $\lambda_i>0$, up to a constant. This gives (5).

To justify the spherical input, approximate surface probability at $R>0$ by normalized densities proportional to $u^k e^{-A_k u}$ on $\mathbb R^N$, $A_k=(k+\alpha)/(R^2/2)$. Their squared-radius variables $u$ have mean $R^2/2$ and variance $(R^2/2)^2/(k+\alpha)$ by elementary gamma integrals. The laws converge weakly to the sphere. At each fixed finite depth omit the scalar normalizations during approximation. The first convolutions are uniformly bounded and converge with all derivatives pointwise, by boundedness and continuity of Gaussian derivatives. This persists under powers and further convolutions by dominated convergence. Hence (5) passes to the positive limit for $u>0$, with continuity at zero by radial analyticity of Gaussian smoothing. Radius zero gives a Gaussian from the first convolution onward.


*Lower envelope.* At a maximizer $x_*$ of a Gaussian convolution, the input weighted by the Gaussian centered there has mean $x_*$ by differentiation. Shifting the kernel by $z$ and applying Jensen to its exponential linear term gives a ratio at least $\exp(-|z|^2/2)$. Raise to power $b$ and use a radial displacement. This proves the lower bound. In particular
$$
                      \|P h\|_\infty\ge c_0=(1+b)^{-N/2}.        \tag{6}
$$

*Bounded widths.* Write $I_\delta=\{t\ge0:h(t)\ge e^{-\delta}\}$ and $I_1=[l,u_+]$ of length $W$. These are intervals by (5). Fix $1/b<\delta<1$. We claim
$$
 |I_\delta|\le \rho W,\qquad \rho=1-\frac{1-\delta^{1/4}}{2+\sqrt{2}}<1. \tag{7}
$$
Put $v=r^2/2$, $a=v-l^2/2$ and $d=u_+^2/2-v$. Then $a\le d$. In fact if $r>0$, $H'(v)=0$ and by decreasing curvature $H(v+a)\le H(v-a)\le1$. If $r=0$ then $a=0$. Hence the left length is at most $(1+\sqrt2)$ times the right length. Indeed for $a>0$
$$
 \frac{r-l}{u_+-r}\le\frac{r-l}{\sqrt{r^2+2a}-r}
 =\frac{\sqrt{r^2+2a}+r}{r+l}\le1+\sqrt2.
$$
On the right, $H(v+d)=1$ and for $0\le z\le1$,
$$
 H(v+zd)=zdH'(v)+(zd)^2\int_0^1(1-s)H''(v+szd)\,ds
 \ \ge\ z^2 H(v+d)=z^2
$$
by $H'(v)\ge0$ and (5). Thus the right endpoint of $I_\delta$ has squared radius at most $r^2+\sqrt\delta(u_+^2-r^2)$. Taking square roots gives a right length at most $\delta^{1/4}(u_+-r)$ by squaring the proposed bound on the endpoint. Even if the left length did not contract at all, this proves (7), including when $l=0$.

In the opposite direction, for $0<\epsilon<1$, $I_\epsilon$ contains the image of $I_1$ under $t\mapsto\sqrt{(1-\epsilon)r^2+\epsilon t^2}$. Its length is at least $\epsilon W/2$ by subtracting the endpoint squares and dividing by at most $2u_+$. Thus for wide intervals $\|Ph\|_\infty$ is uniformly close to one. More precisely, at the midpoint radius of $I_\epsilon$ it is at least $e^{-\epsilon}\Pr(|G|\le\epsilon W/4)$ for a standard Gaussian vector $G$.

Choose $\epsilon$ small and $W_0$ large enough that for $W\ge W_0$ we have $e^{-1/b}\|Ph\|_\infty\ge e^{-\delta}+\eta$ for some fixed $\eta>0$. Outside a fixed enlargement of $I_\delta$ the convolution is at most $e^{-\delta}+\Pr(|G|>D)$, with $D$ the enlargement on each side. Taking the last probability below $\eta$ shows the next width is at most $\rho W+2D$. For $W<W_0$, take a fixed $M>1$ so $e^{-M}< c_0 e^{-1/b}/2$. The interval $I_M$ has length at most $3M W$. Indeed, convexity in squared radius gives a right extension from $r$ by at most $M(u_+-r)$ by concavity of the square root. The left distance is at most $2M(r-l)$ by subtracting squares when $l>0$, and at most $r$ if $l=0$. Use (6) and the same enlargement argument with $I_M$ to bound the next width by a constant.

For the starting factor a uniform bound follows directly. Up to a dimensional factor $P\sigma_R(t)$ is
$$
  e^{-(t-R)^2/2}\int_{S^{N-1}}e^{-tR(1-\omega_1)}\,d\sigma_1(\omega)
  \asymp_N e^{-(t-R)^2/2}(1+tR)^{-(N-1)/2}.
$$
For $tR\ge1$ integrate in polar angle, using $1-\cos\theta\asymp\theta^2$ and restricting the lower bound to angles below $(tR)^{-1/2}$. For $tR\le1$ both bounds are constant. Divide by the value at $t=R$. For $t\ge R/2$ the polynomial ratio is bounded, and otherwise $R\le2|t-R|$ allows absorption into the Gaussian. Hence the normalized starting factor is bounded above by $C e^{-c(t-R)^2}$, so its maximum is a bounded distance from $R$ and its width is bounded. Iterating the width estimates proves $\sup W<\infty$.

*Improving tails.* The bound on $I_M$ for all $M>1$ now gives a uniform bound $C e^{-c|t-r|}$. By (6), every maximizer of $Ph$ must lie within a bounded radial distance $D_0$ of $r$, since a standard Gaussian shift cannot keep a uniformly positive average arbitrarily far away. This proves the displacement assertion.

Let $T(t)$ be the supremum of the factors over all cutoffs and radii at distance at least $t$ from the chosen mode of that factor. Choose $b^{-1/2}<q<1$. By splitting the convolution at $|G|=(1-q)t-D_0$ and using (6), the displacement bound and the starting estimate, for all sufficiently large $t$ we have
$$
 T(t)\le A\max\{e^{-d t^2},T(qt)^b\}
$$
with fixed $A\ge1,d>0$. Choose $K$ with $\log A<(bq^2-1)K$. Take $t_0$ so large that $T(t)\le e^{-K}$ for $t\ge qt_0$ and $d t_0^2\ge K+\log A$. Then $T(t)\le e^{-K(t/t_0)^2}$ first on $[qt_0,t_0]$ and successively up to $t_0/q,t_0/q^2,\ldots$ by this recursion. This finishes (4).

## 3. Modes cannot escape at a fixed depth

Write $r_{n,m}$ for the chosen modes. Suppose $r_{0,m}$ tends to infinity along a subsequence. Then $r_{n,m}$ does too at every fixed depth by bounded displacement. There is a constant $\kappa>0$, independent of depth, such that for every fixed $M$ and all sufficiently large modes $r$,
$$
    \log h(t)-\log h(s)\ge\kappa(t^2-s^2),\qquad 0\le s<t\le M.
                                                               \tag{8}
$$
Indeed, by (4), the secant slope of the concave log in the squared radius between $M^2$ and $r^2$ is at least $(c(r-M)^2-\log C)/(r^2-M^2)$, which eventually exceeds $c/2$.

Fix $n\ge1$ so large that $\kappa b^n>b/2$. By tightness there is a fixed $J$ such that with probability at least $1/2$ all level-$n$ radii are at most $J$. Compare this event to the event that *every* increment to depth $n$ is within distance one of its specified target. At level one target the same vector of length $D$ for every edge. Elsewhere target zero, including the root if random. Under the original Gaussian law the latter event has probability at least $c_n\exp[-b(D+1)^2/2]$, with $c_n>0$ independent of $D$. On it all final radii are between $D-n-1$ and $D+n+1$. At fixed $D>J+n+1$ apply (8) with $M=D+n+1$. The ratio of the tilted probability of this event to that of the bounded event is at least
$$
 c_n\exp\{-b(D+1)^2/2+\kappa b^n[(D-n-1)^2-J^2]\}.
$$
First choose $D$ to make this greater than two and then take the subsequence sufficiently far. This contradicts the probability bound. Therefore the root modes are bounded, and $r_{n,m}\le C(1+n)$ by bounded displacement.

## 4. From a full level to a single observed block

Let $Z_{n,m}$ normalize the depth-$n$ tilt, $1\le n<m$. We have $Z_{n,m}\ge e^{-C b^n}$. To see this, place every nonroot label down to level $n$ within distance one of the same vector of length $r_{n,m}$, keeping the root within one of zero. The first $b$ transitions cost at most $C(1+r_{n,m}^2)$ in negative log probability. Each later edge costs at most a constant using the uniform transition lower bound between points in that unit ball. The last factors cost at most $b/2$ each by (4). Use $(1+n)^2=O(b^n)$.

For $r=r_{n,m}$ define
$$
 A=\sum_{|v|=n} (|X_v|-r)^2 +\sum_{|v|=n}|X_v-X_{\mathrm{par}(v)}|^2 .
$$
At $0<\theta<\min(c,1/2)$, (4) absorbs the first sum in the tilted exponential moment. The second sum has Gaussian moment $(1-2\theta)^{-Nb^n/2}$ under the original law. Hence $E_{\rm spin}\exp(\theta A)\le e^{C' b^n}$. Jensen's inequality and level transitivity give for every such edge $uv$
$$
        E_{\rm spin}\big[(|X_v|-r)^2+|X_v-X_u|^2\big]\le C'' .
$$
This argument uses no independence under the tilt. By (2), $E|X_v-V_v|^2\le N/(b-1)$ and $E|V_v-V_u|^2\le E|X_v-X_u|^2$ by conditional Jensen. Thus
$$
                E_{\rm spin} (|Y_{v,m}|-r_{n,m})^2\le C_1         \tag{9}
$$
uniformly. The constants may depend on the convergent sequence.

At each fixed depth the radii are bounded. Take a diagonal subsequence so $r_{n,m}\to r_n$ simultaneously at all fixed depths. The law of the block averages still has the prescribed limit. Lower semicontinuity in (9), or testing by bounded truncations, gives (1).

## 5. A separating event

Under the unconstrained Gaussian law the limiting average has component variance $a_0+n+1/(b-1)$ by the same tree sum. The norm of a standard $N$-variate Gaussian has bounded density (a constant times $t^{N-1}e^{-t^2/2}$ for $t>0$), giving the density bound above. Take depths $n=2^j$ and the measurable event
$$
       \bigl|\,|Y_n|-r_n\bigr|\le n^{1/4}
              \quad\text{for all sufficiently large }j .
$$
Under the spin law the probabilities of failures are summable by (1), bounded by $C_1 n^{-1/2}$. Under the free law the probabilities of success are summable, bounded by $C_2 n^{-1/4}$. The first Borel–Cantelli lemma gives probabilities one and zero, respectively. One may replace $r_n$ by the median of the limiting spin radius: by (1) the medians differ from $r_n$ by a uniformly bounded amount and satisfy a version of (1). No independence across scales and no unobserved variables in the event are required.
