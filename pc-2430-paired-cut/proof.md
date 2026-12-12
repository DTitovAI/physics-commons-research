# Pairing input and output frequencies across a movable spectral cut

Denis Titov (DTitovAI), Independent researcher · 13 December 2026 · With OpenAI Codex

Proposed proof of [PC-2430](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2430) for mathematical review.

**Claim.** For every $\beta>5/4$, every $\nu>0$ and every time-independent divergence-free mean-zero force $f\in H^{1/6}$ on the square $2\pi$-torus, the two-dimensional hyperviscous Navier–Stokes equation has a preparation with globally bounded Lipschitz order-reduced advection, agreeing with the equation on a positively invariant absorbing set of the original flow. The prepared equation has a finite-dimensional spectral Lipschitz graph in the velocity $L^2$ space. The graph is invariant onto itself and tracks all trajectories exponentially. In particular **$\beta=4/3$** suffices for the single-exponent question.

[Guo, Theorem 2.2 and Section 3.3](https://arxiv.org/pdf/2401.14642) give a prepared-equation result for $\beta>17/12$ and motivate the Fourier cutoff. The construction of a graph by weighted whole-line inversion is classical, see [Zelik, Section 2](https://arxiv.org/pdf/1303.4457). The estimate below retains the two different distances of the interacting modes from the cut. This allows averaging over the **choice of cut**, using that in two dimensions an affine line contains at most order $\sqrt X$ lattice points inside a disc of radius $2\sqrt X$. We do not require an empty annulus of power-law width.

## 1. Preparation

Use $H$ for mean-zero divergence-free real velocities in normalized $L^2$, $A=-\Delta$ on $H$, $\mathbb P$ for the solenoidal projection, and Fourier coefficients indexed by $k\in\mathbb Z^2\setminus\{0\}$. Use norms $\|u\|_s^2=\sum |k|^{2s}|u_k|^2$ on this space, with $\|\cdot\|=\|\cdot\|_0$. The unmodified equation has a bounded absorbing set in $H^p$ with $p=9/4$.

Here are details of that input. The energy estimate with Poincaré gives an absorbing $H$ ball and bounds $\int_t^{t+1}\|u\|_\beta^2$ uniformly after entry. Thus a time with bounded $H^1$ norm occurs in the next unit interval. The scalar vorticity equation has no stretching term, so for $H^1$ data
$$
 \frac{d}{dt}\|u\|_1^2+\nu\|u\|_{1+\beta}^2
 \le \nu^{-1}\|f\|_{1-\beta}^2.
$$
This yields a uniform $H^1$ bound thereafter. Both estimates hold on the spectral Galerkin systems, since the test velocities $u, Au$ are in the subspace. For clarity, the basic existence passage uses the energy bound in $L^\infty H\cap L^2 H^\beta$ on bounded times. Fixed Fourier coefficients are equicontinuous there by the equation and the $L^\infty H$ control of their quadratic terms. The time-integrated $H$ tail is uniformly small by the $H^\beta$ bound. This yields strong $L^2 H$ convergence along a subsequence, enough for the products. The energy identity and the difference test are legitimate since $u\in L^4_t L^4_x$ by two-dimensional interpolation and $u_t\in L^2_t H^{-\beta}$. In the difference equation $|((v\cdot\nabla)u,v)|\le C\|u\|_1\|v\|\|v\|_1$ suffices for uniqueness. This also justifies restarting at a bounded $H^1$ time.

For $\eta=1/8$ one has
$\|(u\cdot\nabla)u\|_{H^{-\eta}}\le C\|u\|_1^2$
by $H^1\subset L^{2/\eta}$, $H^\eta\subset L^{2/(1-\eta)}$ and duality. Apply the mild equation over the preceding unit interval using the smoothing bound $C_{\nu,\beta}t^{-(p+\eta)/(2\beta)}$ from $H^{-\eta}$ to $H^p$ for $0<t\le1$. This is integrable since $p+\eta=19/8<2\beta$. These estimates apply uniformly to any bounded set of initial conditions after its absorbing time. In particular take a closed absorbing ball $B$ in $H$ and $T_B$ large enough that $\bigcup_{t\ge T_B} S_{\rm orig}(t)B$ lies in an $H^p$ ball of radius $R$. This union is positively invariant and absorbing. Its $H$ closure has the same properties by continuity and lower semicontinuity.

Let $W(u)_k$ be Euclidean metric projection of the coefficient onto the closed ball of radius $R |k|^{-p}$, with the zero mode set to zero. It respects the real symmetry and solenoidal subspace. It is the identity on the absorbing set. Each coefficient map is nonexpansive and the uniform coefficient envelope is summable. Take
$$
 N(u)=\mathbb P\operatorname{div}(W(u)\otimes W(u)),\qquad
 F(u)=A^{-1/2}N(u).
$$
Then $F:H\to H$ is bounded and globally Lipschitz by $\ell^1*\ell^2\to\ell^2$, with $F(0)=0$. The prepared equation is
$$
 u_t+\nu A^\beta u=f-N(u). \tag{1}
$$
It is globally well posed on $H$ by mild iteration with an integrable kernel of order $t^{-1/(2\beta)}$ on the nonlinearity. On compact forward intervals the trajectories are in $L^2 H^\beta$, by the linear energy inequality with forcing in $L^2 H^{-\beta}$. For any input difference $h=u-v$ and $j\ne0$ we have
$$
 |N(u)_j-N(v)_j|\le 2R |j|\sum_{\ell\ne0,\ j-\ell\ne0} |\ell|^{-p}|h_{j-\ell}|. \tag{2}
$$
The shift $\ell=0$ is **absent**. Each difference in the tensor expansion has a second, undifferenced, mean-zero factor.

If smooth scalar cutoffs are preferred, one may instead multiply each $u_k$ by $\chi(|u_k|^2 |k|^{2p}/R^2)$ with a smooth $\chi$ equal to one on $[0,1]$ and zero from $4$ onwards. Scaling a fixed smooth compactly supported finite-dimensional map gives a uniform mode Lipschitz bound and an envelope $2\|\chi\|_\infty R|k|^{-p}$. This changes only the harmless constant in (2). In what follows we use the metric projection.

## 2. A simultaneous estimate over all shifts

Let $X\ge 2$ be an integer. Choose $L=m+1/2$ uniformly among the $X$ choices $m=X,\ldots,2X-1$. Set
$$
 \theta=\nu L^\beta,\quad D_k=|\nu |k|^{2\beta}-\theta|,\quad
 d_k=\big||k|^2-L\big|\ge 1/2.
$$
For $\beta>1$ we have $D_k\ge \nu X^{\beta-1}d_k$ by factoring out the larger of $|k|^2,L$ and using $1-t^\beta\ge1-t$ for $0\le t\le1$. Let $D$ denote the diagonal operator with entries $D_k$.

For a nonzero lattice shift $\ell$ let
$$
 B_\ell(L)=\sup_{n,\ j=n+\ell,\ n,j\ne0}
             \frac{|j|}{\sqrt{D_j D_n}} .
$$
If $|j|>2\sqrt X$, then $D_j\ge c_\beta\nu|j|^{2\beta}$ and $D_n\ge\nu X^{\beta-1}/2$, giving $C_\beta\nu^{-1} X^{1-\beta}$. If $|j|\le2\sqrt X<|n|$, use $D_n\ge c_\beta\nu X^\beta$ and the universal lower bound on $D_j$ to obtain the same estimate. For the remaining pairs the quotient is at most
$$
 2\nu^{-1}X^{3/2-\beta}(d_j d_n)^{-1/2}. \tag{3}
$$

For $a=|n|^2,b=|j|^2$ in $[0,4X]$,
$$
 \sum_{m=X}^{2X-1}\frac1{|a-L||b-L|}
 \le \frac{C\log(2X)}{1+|a-b|}. \tag{4}
$$
Indeed $|a-L|+|b-L|\ge(1+|a-b|)/2$. Multiply the sum of the two reciprocal distances by the reciprocal of their sum, then sum the two half-integer harmonic bounds. This includes equal radii. For each possible difference
$b-a=2n\cdot\ell+|\ell|^2$ there are at most $4\sqrt X+1$ choices of $n$ in the disc. Fix the other coordinate and solve for a coordinate with nonzero coefficient. The difference is an integer of magnitude at most $4X$.

Take the supremum in the remaining region to be zero when empty. Its square is bounded by the sum of squares. By (4) and a second harmonic sum in $b-a$,
$$
 \mathbb E_L\sup_{\substack{j=n+\ell\\0<|n|,|j|\le2\sqrt X}}
        (d_jd_n)^{-1}
 \le C X^{-1/2}\log^2(2X).
$$
Cauchy–Schwarz in $L$ now gives a bound $C X^{-1/4}\log(2X)$ on the expected supremum of the inverse square root. This is uniform in $\ell\ne0$. Combining with (3), summing the envelope and choosing a cut no worse than the mean gives **one** $L$ with
$$
 q:=2R\sum_{\ell\ne0}|\ell|^{-p}B_\ell(L)
 \le C_{\beta,p}R\nu^{-1}
 \left[X^{5/4-\beta}\log(2X)+X^{1-\beta}\right]. \tag{5}
$$
All sums are nonnegative, and $\sum|\ell|^{-p}<\infty$. Individual shifts need not be small at every cut. Fix $X$ large and such a cut so that $q<1/2$. Apply (2) to the weighted sequence $D_n^{1/2}|h_n|$, using the triangle inequality in $\ell^2$ separately for each shift. This proves
$$
 \|D^{-1/2}(N(u)-N(v))\|\le q\,\|D^{1/2}(u-v)\| . \tag{6}
$$
This estimate is used where $u-v\in H^\beta$. For a fixed cut $D^{1/2}$ defines an equivalent $H^\beta$ norm on its domain. No uniform equivalence in $X$ is used.

The [whole-line construction and tracking argument](graph.md) convert (6) to the stated graph including the estimate for arbitrary initial data. The proof yields no endpoint at $5/4$ and no claim at ordinary viscosity exponent one.
