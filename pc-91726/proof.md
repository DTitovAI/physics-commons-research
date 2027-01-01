# Cutoff from point starts with interacting block radii and sign symmetries

Denis Titov · PC-91726 · partial result

## 1. Result

Use the assumptions of [PC-91726](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91726). Translate the minimizer to zero, multiply positions by $\sqrt\alpha$, and use $\eta=\alpha h$, $k=\beta/\alpha$, $q=1-k\eta$. Thus the update, in rescaled units, is
$$
X_{j+1}=F(X_j)+\sqrt{2\eta}\,Z_{j+1},\qquad
F=I-\eta\nabla V,\quad I\preceq\nabla^2 V\preceq kI,\quad
1/2\le q\le 1-\eta.
$$
Here $V$ denotes the rescaled potential, the noises are independent standard Gaussians and $\pi$ is the **discrete** stationary law. Write $D_n(x)=W_2(P^n(x,\cdot),\pi)$, with the square root in the definition of $W_2$.

**Theorem.** For every deterministic start, every allowed step and all $n\ge0$, the following lower bounds hold.

1. If $V$ is a sum of arbitrary one-dimensional potentials in an orthonormal coordinate system, then
$$
D_n(x)\ \ge\ \frac{\sqrt d\,q^{3n}}{7 k(1-\eta)^n}. \tag{1}
$$
2. Split the space into $b$ orthogonal blocks of dimensions $m_i$, and assume $V$ is invariant under independent orthogonal transformations in those blocks. The radii may interact arbitrarily subject to the Hessian bounds. Then
$$
D_n(x)\ \ge\ \frac14 q^{2n}\sqrt{d/k} - 8\sqrt b . \tag{2}
$$
For a single radial block one also has (3) below.
3. If $V$ is invariant under all individual coordinate sign changes and $F$ preserves coordinate order on the nonnegative orthant, then
$$
D_n(x)\ \ge\ \frac14 q^{3n}\sqrt{d/k} . \tag{3}
$$

Consequently the answer is yes for (1), (3) and radial potentials under $k=o(\log d)$. For (2) it suffices that $\log(d/b)/k\to\infty$, allowing for instance $b\le d^{1-c}$ with any fixed $c>0$ under the original conditioning. Part 1 includes asymmetric, non-identical scalar potentials. Part 2 allows both signs of interaction. Part 3 allows an extensive number of interacting scalar radii. Section 6 gives a perturbation extension without any exact symmetry.

To deduce this, fix $T>0$ and take $n=\lfloor T/\eta\rfloor$. Then $q^n\ge e^{-2kT}$. The bounds diverge, including (2) since $q^{2n}\sqrt{d/(kb)}\to\infty$ there. A point-start law and the stationary law have Poincaré constants at most
$$
2\eta\sum_{\ell\ge0}(1-\eta)^{2\ell}\le 2
$$
by Gaussian Poincaré applied to the map of all past noises and contraction. For stationarity take the limit from a deterministic start, first for smooth compactly supported tests. Contraction also gives existence, uniqueness and finite second moments. Theorem 1.6 of [Pedrotti and Salez](https://arxiv.org/abs/2509.08560) bounds $D_n^2$ by $16\,\mathrm{TV}/(1-\mathrm{TV})$. Hence total variation tends to one at each such time. This implies $\eta\,t_d(1-\epsilon)\to\infty$. Theorem 3.3 of [Papagiannouli, Romito and Settecasi](https://arxiv.org/abs/2612.45645v1) bounds the window by $\lceil3\eta^{-1}\log(1/\epsilon)\rceil$, giving the ratio in the question. Their quadratic argument uses fixed eigendirections. The lower bounds here address nonlinear cases of their Conjecture 5.1.

### Related submission and scope of the advance

During the final comparison I found [Feng-Yuan Kuang, #18612](https://github.com/OpenRSI-Foundation/physics-commons/issues/18612). The [pinned proof](https://github.com/fykuang02/open-problem/blob/a2b57f158bf72d628f982c724bd1670ef3d10e1c/problems/PC-91726/README.md) establishes the cutoff conclusion for many independent asymmetric nonlinear scalar factors and an arbitrary independent remainder. I credit that coverage to #18612. The main results here are (2) and (3), including coupled examples with **no** scalar factor in any orthonormal frame, the tangent obstruction in Section 5 and the perturbation result. In the overlapping scalar case, keeping the determinant unnormalized also improves the long-time factor in the displayed separation bound of #18612. The comparison below concerns the written bounds. No optimality of the time constants is claimed.

## 2. Scalar coordinates and quantitative comparison

In one dimension put $m(z)=P^n\mathrm{id}(z)$, $s(z)=P^n(\mathrm{id}^2)(z)$ and $a=q^n$. Synchronous noise gives $a\le m'\le1$ by differentiating the composition. The derivatives of both moments exist by bounded path derivatives and finite second moments.

For $u<v<w$ let $\Delta(u,v,w)=(v-u)(w-u)(w-v)$. We claim
$$
\det\begin{pmatrix}1&m(u)&s(u)\\1&m(v)&s(v)\\1&m(w)&s(w)\end{pmatrix}
\ge a^3\Delta(u,v,w). \tag{4}
$$
Indeed the one-step density $K(x,y)$ has positive three-row determinants on ordered triples of starts and endpoints. After positive row and column factors one gets $\exp(F(x_i)y_j/(2\eta))$. Removing the first exponential from each column leaves rows $1,t_j,t_j^\lambda$ with $t_1<t_2<t_3$ positive and $\lambda>1$, so this follows from strict convexity. For the induction step expand the determinant at $n+1$ by multilinearity and partition the three output variables into their six orderings. The result integrates the determinant at $n$ against $\det[K(x_i,y_j)]$ over $y_1<y_2<y_3$. All integrals are absolutely convergent. Applying induction, the integral with $\Delta$ in place of that determinant is exactly $\Delta(F(u),F(v),F(w))$ by the same identity at one step, since the second moments acquire a common additive $2\eta$. All three factors gain at least $q$. This proves (4) from equality at time zero.

Fix the start $x$ and put $b_n=(1-\eta)^n$. The synchronous estimate gives $a\le m'(x)\le b_n$. Coalescing a pair of rows at $x$ in (4), without dividing by the mean derivative, gives
$$
m'(x)(s(z)-s(x))-s'(x)(m(z)-m(x))\ \ge\ a^3(z-x)^2. \tag{5}
$$
Indeed for $z>x$ take rows at $x,x+t,z$ and divide by $t\downarrow0$. For $z<x$ use the same rows in cyclic order. This tangent correction allows for an asymmetric stationary distribution.

Write $Y\sim\pi$ and $X\sim P^n(x,\cdot)$. Stationarity and the two-copy variance identity give $\mathrm{Var}(Y)\ge q^2\mathrm{Var}(Y)+2\eta$, hence $\mathrm{Var}(Y)\ge1/k$. Integrate (5) at $z=Y$. Its left side is the difference of the expectations of $m'(x)y^2-s'(x)y$ under the two laws. If $J$ is the path derivative at $x$, then $a\le J\le b_n$ and
$$
|s'(x)-2m(x)m'(x)|=2|\mathbb E[(X-m(x))J]|\le 2\sqrt2\,b_n .
$$
For an optimal coupling, factoring the difference of squares and using $\|X-m(x)\|_2\le\sqrt2$ shows that $D=\|Y-X\|_2$ satisfies
$$
a^3/k\le b_n D\,(D+4\sqrt2).
$$
For $D<1$ the parenthesis is at most $7$, and $D\ge1$ suffices directly since $a\le b_n\le1$. Thus $D\ge a^3/(7kb_n)$. Summing squared marginal costs gives (1).

For $m_0$ independent scalar factors and an arbitrary independent remainder, projection and Section 1 give
$$
1-\mathrm{TV}\le\frac{784 k^2 b_n^2}{m_0 q^{6n}}.
$$
At the same parameters, the bound at the end of Section 2 of #18612 is $16[12(1+b_n/q^n)k^2+4k]b_n^2/(m_0q^{6n})$. The ratio of our upper bound to that one tends to zero when $b_n/q^n\to\infty$. Our constants can be worse for small ratios. In particular for $k=o(\log m_0)$, separation holds at $n=\lfloor\log m_0/(9h\beta)\rfloor$ in place of the explicit time with denominator $28h\beta$ in #18612: concavity gives $\log(1-u)\ge-2u\log 2$ for $0\le u\le1/2$, and $12\log 2/9<1$.

## 3. Two ways to distinguish a start with reflection symmetry

Assume independent coordinate sign symmetry, in axes centered at the minimizer. Each $F_i$ is odd in $x_i$ and $F_i(x)\ge qx_i$ for $x_i\ge0$ by the diagonal derivative bound. The following estimate does not require order between coordinates:
$$
|\mathbb E_x X_n|\ge q^n |x|,\qquad D_n(x)\ge q^n |x|. \tag{6}
$$
Indeed $P^n\mathrm{id}_i-q^n x_i$ is odd in coordinate $i$ and nonnegative on $x_i\ge0$. This holds at zero steps. Gaussian averaging preserves this cone since the density at $t>0$ dominates that at $-t$ for a nonnegative center, with the other coordinates held fixed. Composing with $F$ and adding $q^n(F_i-qx_i)$ proves the induction. The stationary mean vanishes.

For (3), start one chain at zero, another at stationarity, and couple their absolute coordinates in order. The absolute coordinates form a Markov chain by sign symmetry. Conditional on their current values the new magnitudes are independent folded normals. Each is stochastically increasing in its nonnegative center, by differentiating the probability of a symmetric interval. Use common uniforms for each pair of quantiles. If $u\ge v\ge0$ coordinatewise, order preservation and the diagonal derivative bound give
$$
F_i(u)-F_i(v)\ge q(u_i-v_i),\qquad
F_i(u)+F_i(v)\ge q(u_i+v_i).
$$
The common noise contribution cancels from the difference of conditional second moments. Thus with $S^2=\pi(|\cdot|^2)\ge d/k$,
$$
S^2-\mathbb E_0 |X_n|^2\ge q^{2n} S^2,\quad D_n(0)\ge q^{2n} S/2.
$$
The stationary bound follows from $|F(x)|\ge q|x|$. For one radial block the same argument uses the radius alone. The update center has length $f(r)$ with $f(0)=0$ and $f'\ge q$. Monotonicity of the noisy radius follows by aligning the center with the first axis and conditioning on the other noise coordinates. Finally $D_n(x)\ge D_n(0)-|x|$ by synchronous contraction. Combining with (6) gives (3).

## 4. Interactions between large blocks, of either sign

Write $R_i(X)=|X^{(i)}|$ and use vectors of radii. By orthogonal invariance each block center is parallel to the block and has length $f_i(R)$, with
$$
q r_i\le f_i(r)\le (1-\eta)r_i.
$$
The center at a zero block is zero by symmetry. Restrict $F$ to one fixed axis in each block. It follows that $f$ is lower Lipschitz with constant $q$ (by strong monotonicity) and $f-I$ is Lipschitz with constant $\eta k$. No coordinate order assumption is made.

For a point-start law at any time or the stationary law let $r_i=(\mathbb E R_i^2)^{1/2}$ and $u_i=(\mathbb E f_i(R)^2)^{1/2}$. Then
$$
r_i^{\rm next}=g_i(u_i),\qquad g_i(t)=\sqrt{t^2+2\eta m_i},\qquad
|u-f(r)|\le4\eta k\sqrt b . \tag{7}
$$
The first equality is exact. For the second take $A$ diagonal with entries $f_i(r)/r_i$, using $q$ at zero radii. Reverse triangle inequalities componentwise in $L^2$ give
$$
|u-f(r)|^2\le \mathbb E|f(R)-A R|^2
\le4(\eta k)^2\mathbb E|R-r|^2\le16(\eta k)^2 b .
$$
Indeed $f-A$ vanishes at $r$ and has Lipschitz constant at most $2\eta k$, while $\mathbb E(R_i-r_i)^2\le2\mathrm{Var}(R_i)\le4$ by Poincaré. The step factor in this error prevents a loss at very small $\eta$.

Use a star for stationary quantities and a subscript $j$ for time. Put $s_j=\sqrt{1-q^{2j}}$ and $l_i=\sqrt{2\eta m_i/(1-q^2)}\ge\sqrt{m_i/k}$. The recursion $r_{i,j+1}^2\ge q^2 r_{i,j}^2+2\eta m_i$ gives $r_{i,j}\ge l_i s_j$ and $r_{i,*}\ge l_i$. Hence $u_{i,j}\ge q l_i s_j$ and $u_{i,*}\ge q l_i$. The secant slope of convex $g_i$ increases in either endpoint. Between the two actual inputs it is at least
$$
\frac{g_i(q l_i)-g_i(q l_i s_j)}{q l_i(1-s_j)}
=\frac{1-s_{j+1}}{q(1-s_j)}=\frac{q(1+s_j)}{1+s_{j+1}} .
$$
Here $g_i(ql_i)=l_i$ exactly. The derivative convention handles coincident endpoints. For $e_j=|r_j-r_*|$, (7) and the lower Lipschitz bound give
$$
e_{j+1}\ge q^2\frac{1+s_j}{1+s_{j+1}} e_j-8\eta k\sqrt b .
$$
Iterating telescopes the leading coefficient. The accumulated error is at most $8\eta k\sqrt b/(1-q^2)\le8\sqrt b$. Every coupling pays at least $e_n$ in root mean square by blockwise reverse triangle inequalities. If $|x|\le\frac12\sqrt{d/k}$ then $e_0\ge\frac12\sqrt{d/k}$. Otherwise use (6). This proves (2).

For example add to a fixed positive quadratic well a small multiple of
$$
\frac{1}{b}\sum_{i<j}\epsilon_{ij}(1-e^{-R_i^2})(1-e^{-R_j^2}),\qquad |\epsilon_{ij}|\le1 .
$$
The radial functions have gradient norm at most one and Hessian norm at most two, giving Hessian block row sums in operator norm at most three for the displayed perturbation. The same bound holds for columns. Thus the curvature can remain bounded above and away from zero for arbitrary signs. With scalar blocks and all coefficients nonpositive, the mixed second derivatives on the orthant are nonpositive, as needed in (3).

To check strict enlargement of the class, take $b\ge2$ with every coefficient $-1$ and nonzero positive perturbation strength. There is no scalar factor after any orthogonal change of coordinates. Such a factor would give a common eigenvector of all Hessians. At a nonzero point in just one block $i$, the perturbation Hessian vanishes on block $i$ and is a nonzero scalar times the identity on its orthogonal complement. Varying $i$ forces the vector into a single block. Taking two nonzero blocks, one aligned with that vector in its block, now gives a nonzero component in the other block via the mixed derivative. This contradicts the eigenvector property. The argument works both for scalar blocks in (3) and for growing blocks in (2).

## 5. Why the scalar tangent test needs care in higher dimensions

The supporting tangent for the total second moment can fail under bounded Hessians even for two steps. Here are unscaled coordinates so the noise has variance one. Use $h=1/2$, $\beta=1$, $\alpha=1/4$, and in dimension $D+1$ take
$$
F(u,v)=c(u,v)+\epsilon\nabla H(u,v),\quad c=3/4,\quad\epsilon=1/32,\qquad
H=\cos u\,\sin(\sqrt{1+|v|^2}-\sqrt D).
$$
Here $c(u,v)$ means scalar multiplication. The Hessian of $H$ has norm at most three by the block row bound, since the inner square root has gradient and Hessian norms at most one. Thus $F=I-h\nabla V$ for an admissible potential and is odd under global inversion. Its derivative at zero is positive definite.

Let $m_2=\mathbb E_x X_2$ and $s_2=\mathbb E_x|X_2|^2$. The derivative of $m_2$ at zero is invertible, being $(\mathbb E DF(Z))DF(0)$ for standard Gaussian $Z$. Evenness forces $\nabla s_2(0)=0$. Consequently the only possible supporting linear correction in $s_2(z)-s_2(0)-B\cdot(m_2(z)-m_2(0))$ is $B=0$. But the second derivative at zero along the first axis is negative for all sufficiently large $D$.

Indeed $s_2$ is a constant plus the Gaussian convolution of $|F|^2$ composed with $F$. The convolution is even, so the derivative in question is a positive factor $(\partial_u F_1(0))^2$ times
$$
\mathbb E[(U^2-1)|F(U,Y)|^2]
$$
for independent standard Gaussian $U,Y$ in dimensions one and $D$. Divide by $\sqrt D$. The quadratic term contributes $2c^2/\sqrt D$ and the bounded squared gradient term tends to zero. In the cross term the first coordinate also gives a vanishing contribution. With $A=\sqrt{1+|Y|^2}$ the remaining term is
$$
2c\epsilon\,\mathbb E[(U^2-1)\cos U]\,
\mathbb E\left[\frac{|Y|^2}{A\sqrt D}\cos(A-\sqrt D)\right]
\ \longrightarrow\ -2c\epsilon e^{-1/2}e^{-1/4}<0 .
$$
The first expectation follows by differentiating the Gaussian characteristic function. For the second, the prefactor tends to one in $L^1$ and $A-\sqrt D$ converges in law to a centered normal of variance $1/2$ by the chi-square central limit theorem. This is a failure of the tangent method only. In fact the two-block theorem applies to this example.

## 6. Stability and scope

Let the actual rescaled chain have the stated curvature bounds. Fix an orthogonal projection onto $m$ coordinates, identified by an isometry with $\mathbb R^m$, and denote the resulting map by $L$. Compare to a reference drift $F_0=I-\eta\nabla V_0$ in those coordinates with the same bounds; allow a translation of its center. If
$$
\sup_z |LF(z)-F_0(Lz)|\le\eta H,
$$
synchronous noise gives $D_n(x)\ge D_n^{(0)}(Lx)-2H$. Indeed the tracking error from matching projected starts is at most $\eta H\sum_{j\ge0}(1-\eta)^j=H$, and passage to stationarity gives the other $H$. Projection can only reduce the distance. The same argument allows the residual bound in root mean square along the actual point-start and stationary trajectories, using the triangle inequality in $L^2$ and taking the stationary comparison limit with reference initialized at the projected stationary start.

In particular $m\ge d^\delta$ and $H\le m^{1/2-\delta'}$ for fixed positive $\delta,\delta'$ suffice with (1) or (3), or with (2) if $b\le m^{1-\delta''}$ for fixed $\delta''>0$. This permits genuinely coupled nonlinear perturbations. The arbitrary-potential question remains open here. General dense interactions need not have a controlled projection or a small number of invariant radii, and the signed determinant argument in (4) relies on scalar order.

The accompanying [checks](check.py) illustrate identities and stress cases. All dimension and time limits above are analytic.
