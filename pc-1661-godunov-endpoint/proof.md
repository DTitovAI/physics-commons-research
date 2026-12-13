# A sampling obstruction to strong convergence of the upwind Godunov scheme

## 1. Statement

The proposed answer to [PC-1661](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1661) is **no for the closed speed interval in the question**. We use a linearly degenerate family at speed exactly one. The result leaves open the general problem under a strict CFL margin.

Use cells $((j-1)h,jh)$ and times $nh$. Write the cell values as $(u_j^n,v_j^n)$. Consider the fixed, real analytic flux on the entire plane

$$
 F(u,v)=(f(u),v+u),\qquad f(u)=\log((2+e^u)/3).
$$

The eigenvalues are $e^u/(2+e^u)$ and $1$. They are distinct everywhere. The first family is genuinely nonlinear since $f''>0$ and its eigenvector has nonzero first component. The second is a contact. In particular the triangular form does not make both wave families straight. There is no high-frequency input.

**Theorem.** Take Riemann values $(L,0)$ on the left and $(R,0)$ on the right, $L>R$. Put

$$
 \delta=L-R,\quad s=(f(L)-f(R))/\delta,\qquad \theta=1-s.
$$

For these data the piecewise constant Godunov reconstructions converge strongly in local spacetime $L^1$ **if and only if** $1/\theta$ is an integer. Otherwise they have no strongly convergent subsequence as the mesh goes to zero. In particular take any $\delta>0$ and

$$
 R=\log \frac{2(e^{\delta/3}-1)}{e^\delta-e^{\delta/3}},\qquad L=R+\delta.
$$

These states approach zero as $\delta\downarrow0$, and $s=1/3$ exactly. On every rectangle compactly contained in $t>0,\ t/3<x<t$ the second component has the asymptotic form

$$
 v_j^n=\tfrac32\delta+(-1)^{j-n}A(\delta)+o_{L^1}(1),\qquad
 A(\delta)=4\sum_{\substack{k>0\\ k\ {\rm odd}}}\frac1{k\sinh(3\pi^2 k/\delta)}>0.
$$

Here the error is for physical spacetime, with $L,R$ held fixed as $h$ decreases. The amplitude can be exponentially small for small jumps. Exponential smallness in the data is consistent with a strictly positive error in the mesh limit. Section 6 gives a compactly supported version with arbitrarily small variation and a uniformly separated flux.

### The PDE and the numerical update

The scalar shock travels at $s$. The other component solves $v_t+v_x=-u_x$. With the stated initial data its solution is $\delta/\theta$ in the wedge $st<x<t$ and zero elsewhere. This also follows by Rankine–Hugoniot at the shock and the contact. It is the viscosity selection, with a [direct strong error estimate](viscosity.md). Indeed for common positive viscosity $\nu$ the first equation is the scalar viscous conservation law with its usual bounded entropy limit. In the second equation the drifted heat kernel applied to $-\partial_x u^\nu$ converges distributionally to transport of the same source for the entropy limit, by moving the spatial derivative onto a smooth test function and using scalar convergence and boundedness. Equivalently, the small-BV viscosity limit is forced by triangularity and distributional uniqueness of the linear equation. The negative direction below does not require any identification of a proposed limit.

Positive speeds up to and including one allow the local fans from the left edges of cells to occupy at most those cells. Integration, also when a contact reaches a grid point at the last instant, gives

$$
 u_j^{n+1}=u_j^n+f(u_{j-1}^n)-f(u_j^n),\qquad
 v_j^{n+1}=v_{j-1}^n+u_{j-1}^n-u_j^n.
$$

These are the actual Godunov averages. We use the exact step $u_j^0=L$ for $j\le0$ and $R$ otherwise. The argument requires neither grid-dependent initial smoothing nor a uniform TV bound on the vector approximation.

## 2. From the step to a translating discrete profile

Use the discrete Cole–Hopf transformation attributed to Lax in [Baiti, Bressan and Jenssen, Lemma 3.1](https://arxiv.org/abs/math/0502125). Define

$$
 w_j^0=\max(e^{-Lj},e^{-Rj}),\qquad w_j^{n+1}=(2w_j^n+w_{j-1}^n)/3.
$$

Then $u_j^n=\log(w_{j-1}^n/w_j^n)$, by substitution. Let
$E_a^n(j)=\exp(n f(a)-aj)$, $\bar w=E_L+E_R$ and define $\bar u$ from $\bar w$ by the same log ratio. Each mode separately solves the linear update. With $m=(L+R)/2$ and $\gamma=(f(L)+f(R))/2-f(m)>0$, positivity gives

$$
 w^n\ge\max(E_L^n,E_R^n),\quad
 0\le\bar w^n-w^n\le E_m^n,\qquad
 0\le\log(\bar w^n_j/w^n_j)
 \le e^{-n\gamma-\delta|j-sn|/2}.
$$

The middle inequality follows from $\min(E_L^0,E_R^0)\le E_m^0$ at time zero. For the last, divide by the larger mode. Thus $\sum_{n\ge0}\|u^n-\bar u^n\|_{\ell^1}<\infty$ with no mesh factor. If $\bar v$ starts from zero and uses $\bar u$, the shift is an isometry, so

$$
 \sup_n\|v^n-\bar v^n\|_{\ell^1}
 \le 2\sum_{n\ge0}\|u^n-\bar u^n\|_{\ell^1}<\infty .
$$

These bounds cost $O(h)$ or less in physical spatial $L^1$ at each time. Constants throughout may depend on the fixed jump. This is the step that permits a single initial datum for all meshes.

## 3. What the fast characteristic samples

Set $P(z)=\log(e^{-Lz}+e^{-Rz})$ and $K(z)=P(z-1)-2P(z)+P(z+1)$. Direct cancellation of the common exponential gives

$$
 \bar u_j^n=P(j-sn-1)-P(j-sn),\qquad
 \bar u_{j-1}^n-\bar u_j^n=K(j-sn-1).
$$

$K$ is even, positive and exponentially decreasing in the tails. Indeed $K=\Lambda*P''$, where $\Lambda(x)=(1-|x|)_+$ and
$P''(x)=(\delta^2/4)\operatorname{sech}^2(\delta x/2)$. In particular $\int K=\delta$. The scalar profile has exponential tails relative to the step at $sn$ and differs from it by a bounded $\ell^1$ error uniform in $n$.

At step $a$ the characteristic goes from $a+d$ to $a+d+1$, so it picks up $\bar u^a_{a+d}-\bar u^a_{a+d+1}$. Along $d=j-n$ the exact formula is

$$
 \bar v_{n+d}^n=\sum_{a=0}^{n-1} K(d+\theta a).
$$

Write $H(x)=\sum_{a\in\mathbb Z}K(x+\theta a)$. In every row $n$, the difference of this finite sum from
$\mathbf1_{-\theta n<d<0} H(d)$ is bounded in $\ell^1(d)$ by a constant independent of $n$. Inside this range the two missing tails are bounded by a constant times $e^{-c|d|}+e^{-c|d+\theta n|}$ for some $c>0$. Outside it, sum the finite series from the nearer end with the same bound. The geometric series over the two ends are uniformly summable. Replacing mesh boundaries by the two physical rays incurs $O(h)$ spatial error. This proves the claimed reduction to sampling one periodic function, with a spacetime $L^1$ error of order $h$ on every fixed finite time interval.

## 4. No cancellation of the leading harmonic

Use $\widehat K(\omega)=\int e^{-i\omega x}K(x)\,dx$. The triangular kernel has transform $(\sin(\omega/2)/(\omega/2))^2$. In the transform of $P''$ put $y=e^{\delta x}$. The beta integral and Euler reflection identity give

$$
 \int P''(x)e^{-i\omega x}\,dx
 =\delta\int_0^\infty\frac{y^{-i\omega/\delta}}{(1+y)^2}\,dy
 =\delta\,\Gamma(1-i\omega/\delta)\Gamma(1+i\omega/\delta)
 =\frac{\pi\omega}{\sinh(\pi\omega/\delta)} .
$$

At zero take continuous limits. The Fourier coefficients of $H$ follow by integrating its absolutely convergent periodization over one period. Thus

$$
 H(x)=\frac{\delta}{\theta}+
 \frac2\theta\sum_{k\ge1}
 \left(\frac{\sin(\pi k/\theta)}{\pi k/\theta}\right)^2
 \frac{2\pi^2 k/\theta}{\sinh(2\pi^2 k/(\theta\delta))}
 \cos(2\pi k x/\theta).
$$

The series converges absolutely. If $1/\theta$ is integral, all its nonconstant coefficients vanish. Otherwise the first is strictly positive, all are nonnegative, and $H(0)>H(1)$. For $\theta=2/3$ only odd harmonics survive. Substitution at $x=d$ gives exactly the amplitude in Section 1.

## 5. Strong convergence or failure of local compactness

For integral $1/\theta$, Sections 2–4 give the PDE solution up to $O(h)$ in spatial $L^1$ uniformly for time in a bounded interval, including the error from time reconstruction.

In all other cases fix a closed rectangle $Q$ of positive area strictly inside the wedge, and allow a slightly larger rectangle there. Put $B(x)=|H(x+1)-H(x)|$. The mean of $B(d)$ over consecutive integers has a strictly positive limit $b_*$ uniformly in the starting integer. For rational $1/\theta$ this is a finite orbit containing zero, where $B>0$. For irrational $1/\theta$ it is the period average, positive by continuity. Uniformity in the latter case follows by uniform approximation by trigonometric polynomials and the geometric sum for each nonconstant frequency. The number of complete cells in each full row of $Q$ tends to infinity, with only bounded edge losses per row. We therefore have

$$
 \lim_{h\downarrow0}\int_Q |v_h(t,x+h)-v_h(t,x)|\,dx\,dt=|Q|b_*>0 .
$$

Any strongly convergent subsequence on the larger rectangle would make this quantity tend to zero by the triangle inequality and continuity of translations of its limit in $L^1$. For the explicit $1/3$ shock $b_*=2A$, the norm of the error relative to the viscosity limit tends to $|Q|A$, and the centered squared error integrates to $|Q|A^2$. For the last assertion the uniform row $\ell^1$ error bound also bounds the pointwise error, while $H$ is bounded. The alternating part averages to zero weakly, for example by pairing neighboring cells against a test function. Thus failure of strong convergence changes a quadratic observable even when a weak limit gives the correct first moment.

## 6. Normalizations and small data

If a uniform spectral gap on the entire plane is desired, take a smooth function $\chi$ valued in $[0,1]$, equal to one on $[-1,1]$ and zero off $[-2,2]$. Replace $f$ with the primitive vanishing at zero of
$\chi f'+(1-\chi)/3$. This is a single globally smooth flux with speeds uniformly separated, both positive, with the last one still exactly one. Near the origin the scalar Godunov update is monotone and stays in $[R,L]$, so none of the preceding computations change for sufficiently small jumps. For the analytic original flux there is already strict separation at every state.

One can take $(u,v)=0$ outside $[-4,4]$ and the same states on the two halves within it. In $0<t<1$, $0<x<t$, for all sufficiently small meshes the backward numerical stencil lies in $[-4,4]$. Thus even in this compactly supported version the contradiction on $Q$ applies. Its initial variation is $|L|+\delta+|R|=2\delta$ for the explicit states, with $R<0<L$, its $L^1$ norm is $4\delta$, and its sup norm is at most $\delta$. These can all be made smaller than any positive threshold for the **same** flux. All affected states in the central calculation are small as well: the periodization bound follows from $\int K=\delta$ and $\operatorname{TV}K=O(\delta^2)$, and a direct bound for the actual scheme is given below.

In fact, write $p_j^n=u_{j-1}^n-u_j^n\ge0$ for the step data. These differences move from $j$ to $j+1$ with fraction $a_j^n$, the scalar flux secant speed across the difference, staying put with fraction $1-a_j^n$. For $S^n_d=\sum_{j\ge n+d}p_j^n$ one has

$$
 S^n_d-S^{n+1}_d=(1-a_{n+d}^n)p_{n+d}^n .
$$

Since $1-a_j^n$ is bounded below by a positive constant $c$ on the small state interval, summation with index $d+1$ yields $0\le v_{n+d}^n\le\delta/c$. The same bound with initial TV in place of $\delta$ holds for absolute values and nonmonotone data by propagating the absolute initial differences with those same nonnegative transition coefficients. This bound makes clear that no escape from the small-state neighborhood drives the result.

The mesh convention above places the jump at an edge. If a convention fixes a cell center at the origin, place the physical jump at $x=1$ and take $h=(N+1/2)^{-1}$. More generally a fixed fractional translation of the mesh admits a sequence aligning that fixed jump. Failure along one such sequence suffices for the universal convergence question.

## 7. Scope

This is an obstruction at the upper characteristic endpoint of the **specified** normalization. The general question with every speed strictly inside the interval, or with every field genuinely nonlinear, is not resolved here. The small-BV quantifier allows a shock without interactions. It would have to converge as well. See [the companion estimate](margin.md) for the effect of a speed margin, including one that vanishes with the mesh, on this same Riemann experiment.
