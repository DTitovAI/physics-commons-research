# A single cut gives the escape speed on a regular tree

Denis Titov · [PC-91705](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91705)

**Theorem.** On the infinite $d$-regular tree, $d\ge3$, let the edges start in independent Bernoulli $(p)$ equilibrium and resample at rate $\mu$. Use a rate-one attempt clock and choose each neighbor with probability $1/d$, suppressing an attempt on a closed edge. For every $0<p<1$ the speed $v_d(p,\mu)$ is **strictly increasing and strictly concave** in $\mu>0$. For every $\mu>0$, even $v_d(p,\mu)/p$ is **strictly increasing** in $0<p<1$.

In particular the answer to the displayed inequality in [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17965) is yes. Both comparisons include the critical density $1/(d-1)$.

The key is to express the probability of an inward move through a current at a single fixed edge, using time reversal followed by a spatial symmetry. The speed is then a minimum of a Dirichlet energy with different prescribed values on the two sides of a cut. The competitor is a square-integrable perturbation of a step.

## 1. The joint kernel

Write $T=(V,E)$, $\Omega=\{0,1\}^E$, and $\pi_p$ for the product law. All inner products are real on

$$
\mathcal H_p=\ell^2(V;L^2(\pi_p)).
$$

Vertex measure is counting measure. Let $P_t$ act by conditional expectation for the pair $(X_t,\eta_t)$, with $\eta_t$ the field of open edges. Its negative generator is

$$
H=A+\mu B,\qquad
Au(x,\eta)=\frac1d\sum_{y\sim x}\eta_{xy}\big(u(x,\eta)-u(y,\eta)\big).
$$

Here $B$ is the unit-rate resampling operator with positive sign. In the orthonormal basis of products of $(\eta_e-p)/\sqrt{p(1-p)}$ over finite sets $S$ of bonds, including the empty product, $B$ multiplies the coefficient at $S$ by $|S|$. Indeed a refreshed coordinate deletes a centered factor in conditional expectation. Finite-coordinate functions are dense. Put

$$
I_p(u)=\|B^{1/2}u\|^2=\sum_{x,S}|S|\,|\widehat u_x(S)|^2 .
$$

The operator $A$ is bounded, self-adjoint and positive, with norm at most two, by edge symmetry and the degree bound. Its form is
$\langle u,Au\rangle=d^{-1}\sum_{xy\in E}\mathbb E_p[\eta_{xy}(u(x)-u(y))^2]$
where each edge occurs once. Thus $H$ is self-adjoint on the domain of $B$, with form domain $\mathcal D_p=\{u\in\mathcal H_p:I_p(u)<\infty\}$. To see $P_t=e^{-tH}$ directly, condition on the times of the finitely many attempts before $t$. Between attempts the kernel is $e^{-\mu sB}$ and at attempts it is $1-A$. Integrating the ordered products with the Poisson weights gives the bounded perturbation expansion for $e^{-tH}$. In particular the joint transition is reversible, even though the reversible measure is infinite. It also commutes with all tree automorphisms acting simultaneously on vertices and edges.

## 2. Reversing a radial step

Use $\mathbb E_o$ for the walk started at $o$ with equilibrium initial field, and $\mathbb E_p$ for integration over a single field. Choose a neighbor $z$ of $o$, set $e=\{o,z\}$, and define

$$
h(x)=\mathbf 1\{x\text{ is on the }z\text{ side of }T\setminus e\},
\quad b(x,\eta)=\eta_e(\delta_o(x)-\delta_z(x)),\quad
F(s)=\mathbb E_o[\eta_0(e)h(X_s)] .
$$

For each $x\ne o$ let $a_x$ be the first edge from $x$ toward $o$. The mean fraction of neighbors of the current particle reachable by an open edge is $p$. One way to see this, useful also for the inward term, is the identity

$$
\mathbb E_o[\mathbf1_{\{X_s=x\}} g_x(\eta_s)]
=\mathbb E_x[\mathbf1_{\{X_s=o\}} g_x(\eta_0)] .
\tag{1}
$$

It follows from self-adjointness with both test functions supported at one vertex. Apply a tree automorphism interchanging $o$ and $x$ to the right side. Such a map reverses their geodesic and matches all isomorphic branches off it. For $g_x$ equal to the open fraction at $x$, this gives the initial open fraction at $o$ times the indicator of ending at $x$, inside $\mathbb E_o$. Sum over $x$ to obtain $p$.

For $x\ne o$ take instead $g_x(\eta)=\eta(a_x)$. Under the same interchange, $a_x$ becomes the first edge from $o$ toward $x$. Grouping endpoints $x$ by that first edge, all $d$ groups contribute $F(s)$ by symmetry. Thus the probability of a successful inward attempt at time $s$, conditional on having an attempt and averaged over the process, is $d F(s)/d=F(s)$. At the root there is no inward move. The sums in these uses of (1) are nonnegative and bounded after summation.

Since every successful step changes distance by one in absolute value, compensation of the rate-one clock gives

$$
\mathbb E_o\operatorname{dist}(o,X_t)=\int_0^t\big(p-2F(s)\big)\,ds .
\tag{2}
$$

The step $h$ is bounded but outside $\mathcal H_p$. A jump changes it only on $e$, with signed instantaneous drift $b/d$. Compensating its jumps from each initial state gives

$$
P_s h-h=\frac1d\int_0^s P_r b\,dr .
$$

The right side belongs to $\mathcal H_p$, since $b$ does. Interchanging $o,z$ takes $h$ to $1-h$. The $o$ term in $\langle b,P_s h-h\rangle$ is $F(s)$ and the $z$ term is also $F(s)$. Hence

$$
2F(s)=\frac1d\int_0^s\langle b,e^{-rH}b\rangle\,dr .
\tag{3}
$$

No vector $H^{-1}h$ or Hilbert norm of $h$ is used. In particular the initial drift is $p$ and its derivative at zero is $-2p/d$, since $\|b\|^2=2p$.

## 3. The inverse and the cut energy

We give a gap argument to justify both the limit and attainment. For $u\in\mathcal D_p$ write $u=m+w$ with $m(x)=\mathbb E_p u(x,\cdot)$. Then $\|w\|^2\le I_p(u)$. Set $\kappa=1-2\sqrt{d-1}/d>0$. The bare tree inequality is

$$
\kappa\|m\|^2\le d^{-1}\sum_{xy\in E}(m(x)-m(y))^2 .
$$

Indeed, direct each vertex to its parent toward a fixed end at infinity. Each parent has $d-1$ children, so Cauchy–Schwarz bounds the absolute sum of child-parent products by $\sqrt{d-1}\|m\|^2$. This proves the inequality by expansion. Multiplying the edge differences of $m=u-w$ by the opening indicators and averaging gives

$$
p\kappa\|m\|^2\le 2\langle u,Au\rangle+2\langle w,Aw\rangle
\le 2\langle u,Au\rangle+4 I_p(u).
$$

Consequently $\|u\|^2$ is bounded by a finite constant depending on $d,p,\mu$ times $\langle u,Au\rangle+\mu I_p(u)$. In particular $H$ has a bounded inverse and the semigroup integral in (3) converges in the limit $s\to\infty$. By (2), Cesàro averaging and the deterministic speed law of Gu et al. [1, (1.2)],

$$
v_d(p,\mu)=p-\frac1d\langle b,H^{-1}b\rangle .
\tag{4}
$$

One can also pass from the almost sure speed to the expectation using uniform integrability for $t\ge1$, since the distance is bounded by the number of attempts.

For $\nabla_{xy}g=g(x)-g(y)$ define

$$
J_{p,\mu}(u)=
\sum_{xy\in E}\mathbb E_p\big[\eta_{xy}(\nabla_{xy}(h+u))^2\big]+d\mu I_p(u).
$$

Only one edge has a nonzero difference of $h$. Orienting it from $o$ to $z$ makes that difference $-1$. Expanding the square and completing it in the form domain yields

$$
J_{p,\mu}(u)=p-2\langle b,u\rangle+d\|H^{1/2}u\|^2
=v_d(p,\mu)+d\|H^{1/2}(u-u_*)\|^2,\qquad u_*=\frac1d H^{-1}b.
\tag{5}
$$

Thus the speed equals the minimum of $J_{p,\mu}$ over $\mathcal D_p$, uniquely attained at $u_*$.

## 4. Strict monotonicity

First $I_p(u_*)>0$. Otherwise $u_*$ would be independent of the field. Since $Hu_*=b/d$, at every vertex $x$ we would have

$$
\sum_{y\sim x}\eta_{xy}\nabla_{xy}(h+u_*)=0
\quad\text{almost surely}.
$$

Every incident configuration has positive probability, including each singleton opening. Thus all the differences vanish. A constant minus $h$ cannot be square-integrable on the two infinite sides of the cut. This contradiction uses $0<p<1$.

Take $0<\mu_1<\mu_2$ and the minimizer $u_2$ at the second rate. Formula (5) gives

$$
v_d(p,\mu_2)-v_d(p,\mu_1)\ge d(\mu_2-\mu_1)I_p(u_2)>0 .
$$

An infimum of affine functions of $\mu$ is concave. Equality on any nontrivial chord at an interior point would require the interior minimizer to minimize at both endpoints, since its two endpoint excesses are nonnegative. Subtracting the endpoint equations gives $Bu_*=0$, already excluded. This proves strict concavity as well.

For completeness consider $0<p<q<1$ and couple $\eta^p\le\eta^q$ by independent uniform marks on the edges. For $u\in\mathcal D_q$ let $Tu(x,\eta^p)=\mathbb E[u(x,\eta^q)\mid\eta^p]$. For each edge $a$, conditional Jensen and the conditional opening probability given the larger configuration give

$$
\mathbb E_p[\eta^p_a(\nabla_a(h+Tu))^2]
\le\mathbb E[\eta^p_a(\nabla_a(h+u(\eta^q)))^2]
=\frac pq\mathbb E_q[\eta^q_a(\nabla_a(h+u))^2].
$$

In the normalized product bases from §1 the operator $T$ sends each $q$-basis vector at $S$ to the $p$-basis vector at $S$ times $\rho^{|S|}$, where $\rho^2=p(1-q)/(q(1-p))$. This follows by computing the correlation of one centered normalized pair and using independence between edges. Hence $Tu\in\mathcal D_p$ and $I_p(Tu)\le\rho^2 I_q(u)$. Taking $u$ to be the minimizer at $q$ gives

$$
v_d(p,\mu)\le J_{p,\mu}(Tu)
\le\frac pq v_d(q,\mu)
-d\mu\left(\frac pq-\rho^2\right)I_q(u)
<\frac pq v_d(q,\mu).
$$

This proves the second comparison. It also implies strict increase of the speed in $p$, since speeds are nonnegative.

## 5. A quantitative check at fast refresh

The cut formula also determines the first correction to the limiting speed. For $c=(d-2)/d$ it gives

$$
p c\,\frac{d\mu}{d\mu+2(1-p)}
\le v_d(p,\mu)\le p c\left(1-\frac{2(1-p)}{d(\mu+2)}\right).
\tag{6}
$$

In particular $\lim_{\mu\to\infty}\mu(p c-v_d(p,\mu))=2p c(1-p)/d$.

To see this, let $E(g)=\sum_{a\in E}(\nabla_a g)^2$ denote unweighted energy. Its minimum for $g=h+m$, $m\in\ell^2(V)$, is $c$. On the $o$ side the minimizer $g_0$ equals $(d-1)^{-r}/d$ at distance $r$ from $o$. On the other side use $1-(d-1)^{-r}/d$ with distance from $z$. Its difference from $h$ is square-integrable by geometric summation. It is harmonic at every vertex, including $o,z$. Its gradient is therefore orthogonal to the gradients of all finitely supported functions and by continuity to all $\ell^2$ gradients. The cut edge contributes $c^2$ and the two side energies sum to $2(d-2)/d^2$, giving $c$.

For any such $g$, set

$$
r_g(x,\eta)=\sum_{y\sim x}(\eta_{xy}-p)(g(x)-g(y)).
$$

By independence, $\|r_g\|^2=2p(1-p)E(g)$ and $I_p(r_g)=\|r_g\|^2$ since only degree one is present. Write $u=m+w$ as in §3 and $g=h+m$. The cross product in the edge energy is
$t=\sum_a\mathbb E_p[\eta_a\nabla_a g\,\nabla_a w]=\langle r_g,w\rangle$
since $w$ is centered. The identity follows by summing over endpoints, with absolute convergence by Cauchy–Schwarz and the bounded degree. Put $D=pE(g)>0$. Cauchy–Schwarz on edges gives $\sum_a\mathbb E_p[\eta_a(\nabla_a w)^2]\ge t^2/D$. In the vertex space it gives $I_p(w)\ge\|w\|^2\ge t^2/(2(1-p)D)$. Hence

$$
J_{p,\mu}(u)\ge D+2t+\left(1+\frac{d\mu}{2(1-p)}\right)\frac{t^2}{D}
\ge D\,\frac{d\mu}{d\mu+2(1-p)}.
$$

This proves the lower estimate. For the upper one take $m=g_0-h$ and $w=-r_{g_0}/[d(\mu+2)]$. The quadratic cost of $w$ is at most $d(\mu+2)\|w\|^2$ by the bound on $A$ and the degree-one identity. Including $2t$ subtracts at least $\|r_{g_0}\|^2/[d(\mu+2)]$ from $p c$, as required.

## 6. Scope and checks

Gu et al. [1, end of §6] ask for both comparisons on transitive graphs. The step in §2 uses the exact separation of the two sides by one edge. The result here addresses regular trees. Zuo and Peres [2, Theorem 1.2 and §2] give variational and thinning comparisons for the diffusion constant on Euclidean lattices. Section 4 adapts that comparison to the radial speed using (5). Yang and Wang [3] vary a bias on lattices. Sherlock [4] discusses reversible variational comparisons. The step specific to this proof is the identification of radial speed with the cut minimum in (1)–(5).

The accompanying [exact checks](check.py) evaluate powers of the generator directly on distance and separately on the cut flux. They also minimize a restriction of (5) with a correction supported on the endpoints of $e$, depending only on $\eta_e$. This gives an upper bound on the true minimum. Finally they check the side conductance recursion, centered flux variance and candidate bounds at fast refresh. All infinite-volume claims above follow analytically.

1. C. Gu, J. Jiang, Y. Peres, Z. Shi, H. Wu and F. Yang, [Speed of random walk on dynamical percolation in nonamenable transitive graphs](https://arxiv.org/abs/2407.15079).
2. J. Zuo and Y. Peres, [Sharp diffusivity bounds for dynamical percolation](https://arxiv.org/abs/2612.47879).
3. J. Yang and X. Wang, [Eventual monotonicity of the speed of random walks with nonaxial bias on dynamical percolation](https://arxiv.org/abs/2612.44321).
4. C. Sherlock, [Reversible Markov chains. Variational representations and ordering](https://arxiv.org/abs/1809.01903).
