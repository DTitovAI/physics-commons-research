# Overlapping symmetric hidden-ray models require infinitely many independent responses

Denis Titov · Independent researcher · PC-392

## 1. What is ruled out

Let $X=\mathbb{CP}^{d-1}$, $d\ge3$, with invariant probability $m$. Write $t_x(z)=|\langle x,z\rangle|^2$ using unit representatives. Let $\sigma_{x,s}$ be the invariant law at $t_x=s$, $0\le s\le1$. Explicitly, sample the ray of $\sqrt{s}\,x+\sqrt{1-s}\,v$ with $v$ a uniform complex unit vector perpendicular to $x$. Each stabilizer-invariant preparation is a mixture $\mu_x=\int\sigma_{x,s}\,d\nu_x(s)$ by averaging the stabilizer. The mixing law is allowed to depend on the prepared ray.

For each ray $e$ choose just one context containing it and its measurable outcome response $0\le f_e\le1$. The only equations needed are
$$
 \int f_e\,d\mu_x=t_e(x) \quad\text{for every }x,e. \tag{1}
$$
We do not impose measurement noncontextuality, nor joint measurability in $e$ or $x$ of these choices.

**Theorem.** Either of the following hypotheses rules out even one overlapping pair of distinct nonorthogonal preparations.

1. The real span of the chosen responses modulo volume-null functions is finite dimensional. The laws may be completely different at different inputs, including singular laws and laws with no central atom.
2. For almost all $x$ there are **uniform** constants $p>0,\ \alpha>0$ such that $\nu_x(\{1\})\ge p$ and $\nu_x((1-\alpha,1))=0$. The responses are unrestricted. In particular, any fixed angular separation from zero for the displaced part suffices for arbitrarily small positive central mass bounded below. Displaced shells may vary with the input, with atoms even at $s=0$.

In either case $\mu_x=\delta_x$ for volume-almost every $x$. Even the exceptional preparations cannot overlap a distinct nonorthogonal one. In part 2, the gap can also be replaced by the integrable ratio condition in §6.

This extends the state-dependent criterion of [#636](https://github.com/OpenRSI-Foundation/physics-commons/issues/636) in the separated case from central mass uniformly above $1/2$ to any positive uniform lower bound. Its common-law result needs no central mass. The new obstruction uses orthogonal slices and finite-dimensional response spaces. Neither hypothesis here is part of the general question of [Aaronson, Bouland, Chua and Lowther, §4](https://arxiv.org/abs/1303.2834). This is a partial result for [PC-392](https://openrsi.foundation/openrsi-physics/#commons/p/PC-392).

## 2. Shells and null sets, including on an outcome hyperplane

We need the following simultaneous statement for a **fixed** volume-null Borel set $H$. For almost every centre $x$, every shell with $0\le s<1$ gives zero mass to $H$. The statement holds with either of two laws for the centre, full volume $m$ or uniform probability $m_e$ on a prescribed $e^\perp\simeq\mathbb{CP}^{d-2}$. The latter does not follow merely from the former.

Here are details. For $z$ uniform, $t_x(z)$ has density $w(s)=(d-1)(1-s)^{d-2}$. For different centres $x,y$ put $b=|\langle x,y\rangle|$, $h=\sqrt{1-b^2}$. The joint density $J_{xy}(s,t)$ of $t_x,t_y$ is
$$
 \frac{(d-1)(d-2)}{h^2}
 \int_0^{2\pi}
 \left(1-s-\frac{|\sqrt t\,e^{i\phi}-b\sqrt{s}|^2}{h^2}\right)_+^{d-3}
 \frac{d\phi}{2\pi}. \tag{2}
$$
For exponent zero take the indicator of strict positivity. Indeed the first two complex coordinates $z_1,z_2$ on the uniform sphere have density $(d-1)(d-2)(1-|z_1|^2-|z_2|^2)_+^{d-3}/\pi^2$ by normalizing independent complex Gaussians. Change the second coordinate to $bz_1+hz_2$ and integrate the phases. Thus $J\le C_d/h^2$. If $s,t$ are bounded below by $a>0$ then $J\le C_{d,a}/h$. For small $h$ the allowed arc satisfies $|\sqrt t\,e^{i\phi}-b\sqrt s|<h$, of angular length at most $C_a h$. For larger $h$ enlarge the constant.

Let $\rho$ denote either centre law. For $s$ in a compact subinterval $I$ of $(0,1)$ thicken each shell to $|t_x(z)-s|\le\eta$ and normalize by its volume. For any Borel choice $s(x)\in I$ the density of the average of the thickened shells has squared $L^2(m)$ norm at most
$$
 C_{d,I}\iint h^{-1}\,d\rho(x)d\rho(y)<\infty \tag{3}
$$
uniformly for small $\eta$, by (2) and a positive lower bound for $w$. In complex ambient dimension $D=d$ or $d-1$, $h$ has density $2(D-1)h^{2D-3}$, so even $D=2$ suffices. Weak convergence on continuous functions as $\eta\downarrow0$ follows by the shell parametrization. The same bound therefore holds for the average of the exact shells, by $L^2$ duality.

For an open set $O$, the mass $\sigma_{x,s}(O)$ is lower semicontinuous in $(x,s)$ by the parametrization in local unitary frames. The supremum over $I$ is the supremum over a countable dense subset. Choose measurably the first radius in an enumeration within any given positive tolerance of that supremum. Cauchy–Schwarz and (3) then give
$$
 \int \sup_{s\in I}\sigma_{x,s}(O)\,d\rho(x)\le C'_{d,I}\sqrt{m(O)}. \tag{4}
$$
Open covers of arbitrarily small volume and countably many intervals prove the claim in the interior. At $s=0$ the full-centre average is $m$. For hyperplane centres the average is invariant under the stabilizer of $e$, and $t_e(z)$ has density $(d-2)(1-t)^{d-3}$ because $e\in x^\perp$. This is absolutely continuous relative to $w(t)dt$, which proves the endpoint assertion by the same orbit disintegration. We do **not** use the sliced assertion at $s=1$.

One more consequence for full centres will be useful. For each bounded Borel $g$, $s\mapsto\sigma_{x,s}g$ is continuous on $[0,1)$ for almost all $x$. Indeed (3)–(4) work on $[0,1-\alpha]$ for full centres by using $h^{-2}$, integrable for $d\ge3$, and one-sided bands where necessary. Approximate $g$ by bounded continuous functions agreeing with it off open sets of volumes at most $2^{-4j}$, by Lusin's theorem and continuous extension. Formula (4) makes the shell averages converge uniformly on each such interval for almost all centres, by summability. We always treat $s=1$ as a separate point.

## 3. A measurable substitute, without joint regularity of the model

First assume part 1. Choose a basis $g_1,\ldots,g_k$ of actual responses modulo volume-null functions with respective outcomes $e_1,\ldots,e_k$. Set $v(z)=(g_i(z))_i$ and $P(x)=(t_{e_i}(x))_i$. For each $e$ let $c_e$ be the coefficient vector of $f_e$ modulo null functions. Then
$$
 c_e\cdot P(x)=t_e(x)\qquad\text{for all }x. \tag{5}
$$
For each fixed $e$, §2 applied to the error set $\{f_e\ne c_e\cdot v\}$ gives this for almost all $x$ using (1), also excluding the error set itself to account for the central atom. Both sides in (5) are continuous. This step does not take an uncountable intersection of full-measure sets.

We will work with a Borel kernel $\tilde\mu_x$ of the same radial form satisfying
$\int v\,d\tilde\mu_x=P(x)$ on one full-volume Borel set. If the original kernel is Borel, take it. Here are details ensuring that no such assumption is needed. For almost all $x$ each component of the shell average of $v$ is continuous on $[0,1)$ by §2. Its value at $1$ is treated separately. For each $x$ the barycentre lies in the convex hull of the range, not just its closure. In finite dimensions the relative interior of the closed hull belongs to the convex hull (approximate the vertices of a surrounding simplex). A barycentre on the relative boundary forces almost sure equality on a supporting plane, and induction lowers the dimension. By affine dependence elimination at most $k+1$ radii suffice. All of them lie in some $K_j=[0,1-1/j]\cup\{1\}$.

On the common full-measure Borel set of continuity, the unknowns for fixed $j$ are in a compact metric space, the simplex times $K_j^{k+1}$. The norm of the equation residual is Borel in $x$ and continuous in these unknowns. Its minimum over any fixed nonempty compact subset is Borel by a countable dense subset. Take the first $j$ with minimum zero, then a nested sequence of compact cells with zero minimum and diameters tending to zero. Such cells are obtained by fixed finite closed covers at each level, always choosing the first successful child. The limit is Borel. Use the central law on the exceptional set. This proves the assertion. The same compact selection works for countably many bounded equations on a fixed compact parameter space, by summing their absolute residuals with summable positive weights after bounding each by one.

## 4. Countable strata and a contradiction from two slices

Partition a full-measure subset of $X$ into countably many Borel strata $Y_j$ of positive volume, with associated linear subspaces $V_j\subset\mathbb R^k$, so that $v(z)\in V_j$ on $Y_j$ and no proper linear subspace of $V_j$ carries positive volume there. To construct them, start with dimension zero, remove the preimages of all subspaces of that dimension having positive remaining mass, and continue in increasing dimension. At each step distinct subspaces of the prescribed dimension intersect in a lower-dimensional subspace of remaining mass zero. There are at most countably many positive-mass sets disjoint modulo null sets. Resolve ties in enumeration order, and discard the final null remainder.

Write $\tilde\mu_x=p_x\delta_x+L_x$, where $L_x$ has only shells $s<1$. Define
$$
 U(x)=\operatorname{span}\{ V_j:L_x(Y_j)>0\}.
$$
This is a countably valued Borel assignment. Each sum is spanned by finitely many of the subspaces, and membership in a given sum is tested by countably many Borel tests on the active indices. For a fixed $e$, outside a volume-null Borel set $H_e$ the following hold simultaneously.
* The ray belongs to a stratum and $f_e=c_e\cdot v\ge0$.
* On a stratum whose space is not annihilated by $c_e$, this value is strictly positive, by the proper-subspace property.

Let $D$ be the full-volume set of validity of the substitute equations. For almost every $e$, $m_e(D)=1$ by unitary invariance. Fix any such $e$. For $m_e$-almost every $x$, all the displaced shells avoid $H_e$ by §2. We must also justify the sign of $c_e\cdot v(x)$ at the **central** point, since the slice itself is null. In fact on one full-volume Borel set $D'$ we have $c\cdot v(x)\ge0$ for every $c$ among the $c_e$. Take a countable dense subset of those vectors, intersect the corresponding full-measure sets and use continuity in $c$. Restrict $e$ also to $m_e(D')=1$.

For these $e$, (5) and the substitute equations on the slice give
$$
 0=p_x\,c_e\cdot v(x)+\int c_e\cdot v\,dL_x .
$$
Both terms are nonnegative almost everywhere on the slice. In particular
$$
 c_e\perp U(x)\qquad(m_e\text{-almost every }x). \tag{6}
$$
The exceptional set for this last conclusion can depend on $e$. No measurability in the outcome of the original response is used.

Suppose $L_x$ has positive mass on a positive-volume set of centres. For almost all full centres every displaced shell avoids the union of the discarded null sets, by §2. By countability there is a positive-volume set $A$ of centres with the same $U_A$ and a fixed active $j$, so $V_j\subset U_A$. There is a positive-volume subset $B$ of $Y_j$ on which $U(x)$ is constant, say $U_B$, possibly zero.

A positive-volume set of outcomes $e$ has both $m_e(A)>0$ and $m_e(B)>0$. Indeed, for uniform $e$ draw $x,y$ independently from $m_e$. Their joint law is equivalent to $m\otimes m$. It is unitarily invariant, with overlap density $(d-2)(1-t)^{d-3}$ instead of $(d-1)(1-t)^{d-2}$, both positive on $(0,1)$ and with identical conditional orbit laws. Thus the integral of the product of the two slice masses is positive.

Choose such an $e$ to which (6) applies. It follows that $c_e$ annihilates both $U_A$ and $U_B$. At volume-almost every $z\in B$ the central vector is in $V_j\subset U_A$ and $L_z$ is supported up to measure zero on strata with spaces inside $U_B$. Hence $t_e(z)=0$ by (5) and the substitute equations. This is impossible on a positive-volume set. Thus $\tilde\mu_x=\delta_x$ almost everywhere.

It follows that $v=P$ almost everywhere, and so $f_e=t_e$ in volume for each $e$. In the original model, take a finite set of outcomes whose rank-one projectors span the Hermitian matrices (coordinate vectors and normalized real and imaginary two-coordinate sums suffice). Apply §2 for full centres to their finitely many error sets, excluding also these sets themselves. Thus at almost every $x$ the original average projector equals $xx^*$. Pairing with $I-xx^*$ forces $\mu_x=\delta_x$.

Finally at **any** $x$, including exceptional points, (1) gives $f_x=1$ almost surely under $\mu_x$, so $\mu_x$ is singular in volume because $t_x=1$ only at $x$. Its radial law is singular relative to Lebesgue measure. Otherwise an absolutely continuous part on $(0,1)$ mixed with the uniform orbits would give a volume-absolutely continuous part. For distinct nonorthogonal $x,y$, every displaced shell about $y$ has absolutely continuous $t_x$ distribution. Indeed the coordinate along $x$ is a constant plus a nonzero multiple of a coordinate of a uniform complex unit vector in dimension $d-1\ge2$, having a disk density. Taking its squared modulus preserves absolute continuity. Remove the singleton $y$ from the inverse image under $t_x$ of a null support for $\nu_x$. This still has full $\mu_x$ mass, by invariance on the nonsingleton orbit of $y$, and zero $\mu_y$ mass. This proves part 1.

## 5. A compactness estimate for variable shells

Suppose $\kappa_x$ is a Borel kernel of finite positive measures on $[0,1)$ with
$$
 R(x)=\int_{[0,1)}(1-s)^{-(d-2)}\,d\kappa_x(s)\in L^q(m),
 \qquad q>\frac{2(d-1)}{d-2}. \tag{7}
$$
We can take $q$ finite. Then the operator on bounded Borel functions
$$
 Lg(x)=\int\sigma_{x,s}g\,d\kappa_x(s)
$$
induces a compact operator on $L^2(m)$. The dependence on the centre in (7) precludes a direct fixed-law convolution argument.

For $0<\eta<1/4$, replace each shell by its normalized band with overlap in $I_\eta(s)=[s-\eta,s+\eta]\cap[0,1]$, obtaining $L_\eta$. The band volume is bounded below by a positive constant depending on $\eta,d$ alone. Thus the kernels of $L_\eta$ are square integrable on the product, and these operators are compact by approximation by finite sums of product functions.

The kernel of $L_\eta L_\xi^*$ at $x,y$ is the mixture against $\kappa_x\otimes\kappa_y$ of the joint mass of the two bands divided by the product of their marginal masses. The average of $w$ on $I_\eta(s)$ is at least $c_d(1-s)^{d-2}$ uniformly. For example, on the left half of any truncated interval, $1-u\ge(1-s)/2$. Hence by (2) the kernel is bounded by
$$
 C_d R(x)R(y)h^{-2}. \tag{8}
$$
As $\eta,\xi$ tend to zero the kernel has a common almost everywhere limit, independently of their relative rates. For $d>3$ this follows from continuity in (2) and dominated convergence at fixed $x,y$. For $d=3$ the angular integral of the indicator is continuous whenever $b>0$ and $st>0$, since the boundary has zero angular length. At $s=0$ or $t=0$, possible discontinuities require $s+t=h^2$. When $s=0$, for each fixed $y,t$ the $x$ satisfying $t=h^2$ form a volume-null set. Weighting by $\kappa_x(\{0\})$ preserves this fact. The case $t=0$ is symmetric. Parallel and orthogonal centres are product-null. This verifies the assertion even with atoms moving with the centre.

The bound (8) gives operator-norm control, including in dimension three where $h^{-2}$ by itself is not square integrable. Off $h<\delta$ the dominated convergence is in squared kernel norm. On $h<\delta$ use the weighted Schur estimate with weight $1+R$. After dividing by that weight in the first variable the row bound is at most a constant times
$$
 \|R(1+R)\|_{q/2}
 \left(\int_0^\delta 2(d-1)h^{2d-3-2q/(q-2)}\,dh\right)^{(q-2)/q}
 \longrightarrow0
$$
uniformly in $x$, and likewise for columns. The Schur estimate follows by applying Cauchy–Schwarz under the integral with the ratio of the two weights. Thus $(L_\eta-L_\xi)(L_\eta-L_\xi)^*$ tends to zero in norm by cancellation of its four common limits. The compact operators $L_\eta$ are norm Cauchy.

The norm limit equals $L$ on continuous functions by the shell formula and domination by $R$. For any bounded tests in the centre variable the two resulting integrals against continuous functions identify finite Borel measures in the sampled variable. More explicitly, the adjoint of the limit applied to a bounded test provides the density of the sampled measure after integrating against that test. Equality thus extends to all bounded Borel functions, giving the claimed operator on the volume quotient.

## 6. An integrable ratio suffices

In fact part 2 holds under the following hypothesis. For almost every $x$ let $p_x=\nu_x(\{1\})>0$ and assume there is a nonnegative measurable envelope $M\in L^q(m)$ with $q$ as in (7), such that
$$
 \frac{1}{p_x}\int_{[0,1)} (1-s)^{-(d-2)}\,d\nu_x(s)\le M(x). \tag{9}
$$
This includes the separated case with $M=(1-p)/(p\alpha^{d-2})$. It also allows displaced measures with uniformly bounded densities relative to the volume radial law and a positive uniform central bound, with no gap, since the weight cancels the power in $w$. A positive uniform central bound is not required in (9). For example fix a ray $u$ and let $p_x=t_u(x)^{1/10}$ with the displaced part $(1-p_x)m$. Then the left side of (9) is $(d-1)(1-p_x)/p_x$, in $L^5$ since $t^{-1/2}$ is integrable against $w(t)dt$. This is an excluded family of preparations, without any assertion that it satisfies (1).

Choose a countable subfamily $f_{e_n}$ dense among the selected responses in $L^2(m)$, by separability. If the given law is Borel use it. Otherwise choose a Borel kernel matching these countably many equations almost everywhere and satisfying (9) with $M$ replaced by a larger integer envelope in the same $L^q$. To verify this, take a Borel version of $M$ and work on its countably many level sets with integer upper bounds $j\ge1$. On each, use the compact space of probability measures on $[0,1]$ satisfying
$$
 \int a\,d\nu\le j\nu(\{1\}),\qquad
 a(s)=(1-s)^{-(d-2)}\ (s<1),\quad a(1)=0 .
$$
It is closed for weak convergence by lower semicontinuity of the integral and upper semicontinuity of the atom. These laws have atom at least $1/(1+j)$ and mass on $(1-\delta,1)$ at most $j\delta^{d-2}$. On this compact space integration of any bounded function continuous on $[0,1)$ with a separate value at 1 is continuous, by modifying it continuously on the shrinking intervening interval. Thus §2 applied to all the $f_{e_n}$ and the compact selection in §3 apply simultaneously. The required residuals are Borel by integration of bounded Borel functions. On a common exceptional null set use the central law.

For the selected kernel divide the equations by its central atom $\tilde p_x$. The displaced measures divided by $\tilde p_x$ satisfy (7), and
$$
 (I+L) f_{e_n}=t_{e_n}/\tilde p .
$$
The right sides lie in a space of real dimension at most $d^2$ in $L^2$, since $1/\tilde p\le1+j$ on each level. The kernel of $I+L$ is finite dimensional, for otherwise $L$ would act as minus the identity on an orthonormal sequence, contradicting compactness. The inverse image of that finite-dimensional space is therefore finite dimensional, and closed. It contains every $f_e$ by density. Part 1 proves the claim for the original model.

## 7. Limit of the result

A counterexample would have to escape both obstructions. In particular it would require infinitely many linearly independent responses in volume even after choosing just one context per outcome. When the central mass vanishes on a positive-volume set, division by it in §6 fails. Compactness alone would then allow an infinite-dimensional kernel. Nor do the estimates control arbitrarily concentrated small displacements violating (9). No classification of such models, construction of an overlapping pair, or formal proof of the existence-direction checker is asserted.
