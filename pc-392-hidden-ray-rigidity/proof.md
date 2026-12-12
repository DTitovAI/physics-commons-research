# Rigidity for a common radial law in hidden-ray models

**Local research draft · 12 December 2026 · PC-392 · Partial result**

[Physics Commons PC-392](https://openrsi.foundation/openrsi-physics/#commons/p/PC-392) allows each prepared ray to have its own law of the angular displacement. Aaronson, Bouland, Chua and Lowther distinguish this symmetry from *strong* symmetry and ask about nontrivial overlap without requiring maximal nontriviality ([paper](https://arxiv.org/abs/1303.2834), introduction and §4). The theorem here deals with the common-law case, allowing arbitrary Borel probability measures including atoms. It places no noncontextuality condition on the measurement. Section 5 gives additional restrictions when the law varies. No general classification of the latter models is claimed.

## 1. Theorem

Let $X=\mathbb{CP}^{d-1}$ with normalized invariant volume $m$, $d\ge3$. For unit representatives use $r(x,y)=\arccos|\langle x,y\rangle|$. For a probability law $\nu$ on $[0,\pi/2]$, the kernel $T=T_\nu$ selects $\theta$ from $\nu$ and sends $x$ to the ray of
$$
 y=\cos\theta\,x+\sin\theta\,v,\qquad v\text{ uniform on the complex unit sphere of }x^\perp .
$$
The stabilizer of $x$ is transitive at each fixed distance, so this covers every invariant law about $x$ with this radial distribution. The joint law of a uniform $x$ and this $y$ is symmetric. Indeed at fixed distance it is the unique invariant probability on the ordered-pair orbit, which is preserved by interchange. Thus $T$ preserves $m$ and is self-adjoint for bounded versus integrable test functions, even when $\nu$ is singular.

**Theorem.** Fix just one orthonormal basis $e_1,\dots,e_d$, and put $t_i(x)=|\langle e_i,x\rangle|^2$. If measurable probabilities $f_i\ge0$, $\sum f_i=1$, satisfy
$$
 T f_i=t_i\quad m\text{-almost everywhere for all }i,
$$
then $\nu=\delta_0$. This law works, with $f_i=t_i$. Consequently a common radial law cannot give even one distinct pair a nonzero common part.

The almost-everywhere formulation matters for stability and for exceptional preparations. We first show that each response vanishes on a whole band. We then prove that an average over coordinate phases must give a function of just one coordinate. The second step must allow zero multipliers of the spherical averaging operator.

## 2. A band of exact zeros

Write $R=\max\operatorname{supp}\nu$, $a=\sin^2R$. Suppose $a>0$. Fix an outcome and suppress its subscript. For $B_\epsilon=\{x:t(x)<\epsilon\}$ self-adjointness gives
$$
 \int f\, T{\bf 1}_{B_\epsilon}\,dm
 =\int_{B_\epsilon} t\,dm\le (d-1)\epsilon^2/2,
$$
because $t$ has density $(d-1)(1-t)^{d-2}$ (normalize independent complex Gaussians).

For fixed $x$ with $0<t(x)<a$ and fixed $\theta$ with $\sin^2\theta>t(x)$, the $e_i$ component of $y$ in a suitable phase is
$$
 \sqrt t\cos\theta + \sqrt{1-t}\sin\theta\, Z ,
$$
where the first complex coordinate $Z$ of a uniform unit vector in $\mathbb C^{d-1}$ has disk density $(d-2)(1-|z|^2)^{d-3}/\pi$. This follows from the same Gaussian normalization. The point cancelling the constant is strictly inside the disk, so the probability of $B_\epsilon$ divided by $\epsilon$ has a strictly positive limit. This applies on a set of angles of positive $\nu$-measure. Fatou's lemma first over angles, then over $x$, implies
$$
 f_i=0\quad m\text{-a.e. on }\{t_i<a\}.\tag{1}
$$
Boundaries of these bands are null. If $a>1/d$, the region with every $t_i<a$ contains an open neighborhood of a balanced ray, contradicting normalization. Hence $0<a\le1/d<1$.

Average all $f_i$ simultaneously over independent phase rotations of the coordinates of this basis. This preserves (1), the sum, and the Born equations because $T$ is unitarily invariant. Use $f_i$ for the averaged functions henceforth.

## 3. Local test functions away from the hyperplane

For the chosen outcome write $x=[z_0,z']$, $|z_0|^2=t$, $u=1-t=\|z'\|^2$ on the unit sphere, with $z_0$ the chosen coordinate. Let $H$ be any harmonic polynomial in $z',\bar z'$ homogeneous of degrees $(k,k)$ with $k\ge1$. For complex $s$ set
$$
 V_s(x)=H(z',\bar z')\sum_{j=0}^\infty c_j(s)u^j,\quad c_0=1,\qquad
 c_{j+1}=\frac{(j+k-s)(j+k+s+d-1)}{(j+1)(j+2k+d-1)}c_j .\tag{2}
$$
On compact sets of $s$, $|c_j|\le C/(j+1)$ since the ratio is $1-1/j+O(j^{-2})$ for large $j$. Thus the functions are analytic in the space variables for $t>0$ and bounded in modulus by $C'(1+|\log t|)$ there. Extend arbitrarily at $t=0$. They are integrable and pair continuously with bounded functions as $s$ varies.

On the unit sphere in $\mathbb C^d$ these phase-invariant functions satisfy $\Delta V_s=-4s(s+d-1)V_s$ wherever $t>0$. To check, put $z_0=e^{i\phi}\cos\alpha$, $z'=w\sin\alpha$. The sphere metric is $d\alpha^2+\cos^2\alpha\,d\phi^2+\sin^2\alpha\,ds_w^2$. Restricting $H$ to the sphere in $\mathbb C^{d-1}$ gives eigenvalue $-4k(k+d-2)$ by homogeneity and harmonicity. The Laplacian divided by four on $h(u)H(w)$ acts on $h$ by
$$
 u(1-u)h''+(d-1-du)h'-\frac{k(k+d-2)}{u}h .
$$
Substituting $h=u^k\sum c_j u^j$ gives (2), with regularity at $u=0$ clear in the original coordinates.

For $t(x)>a$ the ball about $x$ of radius $R$ misses $t=0$, since the distance to this hyperplane is $\arcsin\sqrt{t(x)}$. Average $V_s$ over the stabilizer of $x$ on a slightly larger such ball. This commutes with the Laplacian and gives a radial analytic eigenfunction with value $V_s(x)$ at its center. In the variable $v=\sin^2 r(x,y)$ the radial equation is the displayed equation with $k=0$. Its analytic solution is unique given the value at zero, by (2) with $k=0$. Analyticity in $v$ at zero follows by angular averaging of the Taylor expansion in the transverse real coordinates, which removes odd powers. Write $Z_s(v)$ for the series with $k=0$ and constant term 1. Thus
$$
 T V_s(x)=M(s)V_s(x)\quad (t(x)>a),\qquad
 M(s)=\int Z_s(\sin^2\theta)\,d\nu(\theta).
$$
This is a **local** mean identity. No eigenfunction claim across the singular hyperplane is necessary. As $a<1$, the series for $M$ converges uniformly on compact sets of $s$, so $M$ is entire and $M(0)=1$.

Using (1), self-adjointness, and the zero spherical mean of $H(w)$ gives
$$
 M(s)\int f_i V_s\,dm=\int f_i T V_s\,dm
 =\int t_i V_s\,dm=0.
$$
The zeros of $M$ are isolated. By continuity $\int f_i V_s\,dm=0$ also at them. For each integer $n\ge k$ the series in (2) with $s=n$ is a polynomial of degree exactly $n-k$. Triangular elimination therefore gives
$$
 \int f_i\,H(z',\bar z')\,P(u)\,dm=0
 \quad\text{for every polynomial }P\text{ and every such }H.\tag{3}
$$

## 4. Normalization is impossible

Let $g_i(t_i)$ be the conditional mean of $f_i$ given $t_i$. For $k>0$ it satisfies (3) by direct angular averaging. For $k=0$, $f_i-g_i$ has zero pairing with every radial polynomial by definition. These tests exhaust all functions needed here. Indeed, polynomials in the coordinates and conjugates are uniformly dense in continuous functions on the sphere. In pairings with $f_i-g_i$ one can average the polynomials over the global phase and the phase of $z_0$ separately. Only products $t^j Q(z',\bar z')$ of balanced bidegree in $z'$ survive. Each $Q$ is a sum of powers of $u$ times harmonic polynomials of balanced bidegree. To see the decomposition, give monomials in the formal variables $z',\bar z'$ squared norms equal to the product of their factorials and declare them orthogonal. Multiplication by $u$ is adjoint to $\sum_\ell\partial_{z'_\ell}\partial_{\bar z'_\ell}$, so the orthogonal complement to its range is the harmonic part. Iterate on the lower degree. This proves $f_i=g_i(t_i)$ almost everywhere.

The vector $(t_1,\ldots,t_d)$ is uniform on the simplex, so $\sum_i g_i(t_i)=1$ almost everywhere there. Eliminate $t_d=1-\sum_{j<d}t_j$ and take the mixed distributional derivative in $t_1,t_2$ on the interior. Only $g_d''(t_d)$ remains. This vanishes on $(0,1)$, as can also be seen by changing one variable to $t_d$ and integrating test functions in the other coordinates locally. The same holds for each index, so each $g_i$ is affine almost everywhere. The two independent coordinates used here require $d\ge3$. By (1) each affine function vanishes on $(0,a)$ and hence everywhere up to null sets. This contradicts the sum. The theorem follows.

## 5. Limits on state-dependent laws

**Exceptional set.** Even if the radial law is common only for $m$-almost all preparations, the full model cannot have a pair with overlap. Indeed the theorem forces the common law to be $\delta_0$. For each exceptional ray $x$, take a basis containing it. The response to $x$ equals $t_x$ almost everywhere in volume, but equals 1 almost surely under $\mu_x$. Therefore $\mu_x$ is singular with respect to volume, since $t_x=1$ only at $x$.

For a radial measure singular to volume its one-dimensional distribution of $t_x$ is singular as well. This follows by disintegration over the unique uniform conditional measures on each orbit and the positive volume density on $(0,1)$. For a different nonorthogonal center $y$, at every nonzero radius about $y$ the distribution of $t_x$ is absolutely continuous by the disk calculation in §2, now taking $0<t_x(y)<1$. At radius zero there may be an atom at $y$, but $\mu_x(\{y\})=0$ by invariance. Removing $y$ from the inverse image of the null set supporting the $t_x$ distribution separates the two measures. This covers even pairs of exceptional centers.

**Stability.** For every $0<q\le1$ there is a constant $\eta_d(q)>0$ such that
$$
 \int_X \tfrac12\sum_i |T_\nu f_i-t_i|\,dm\ \ge\ \eta_d(q)
 \quad\text{if }\int \sin^2\theta\,d\nu(\theta)\ge q.
$$
Otherwise take a sequence of laws converging weakly along a subsequence and responses converging weak-star in $L^\infty(m)$ along a further subsequence (the predual is separable). Positivity, normalization and the moment constraint pass to the limit. For every continuous test function $b$, the spherical average of $b$ is jointly continuous in the center and angle by local unitary coordinates, including the endpoints. Weak convergence of laws gives uniform convergence of $T_\nu b$ by compactness. Move the operator onto $b$ to conclude the limiting Born equations almost everywhere. This contradicts the theorem. In particular, for measurable state-dependent profiles $\nu_x$ giving exact predictions, the average total variation distance from *any* such reference law $\nu$ is at least $\eta_d(q)$, by contraction under the response channel. No explicit numerical modulus is asserted.

**An independent sufficient condition with arbitrary variation.** Suppose $\inf_x\mu_x(\{x\})=p_*>1/2$ and the Born equations hold for every preparation and every basis. Here even rotational symmetry is unnecessary. The map $Kf(x)=\int f\,d\mu_x$ is injective on bounded measurable functions. Indeed $Kf=0$ implies $|f(x)|\le (1-p_*)\|f\|_\infty/p_*$, using the pointwise supremum. Choose $d^2$ rank-one projectors forming a real basis of Hermitian matrices, and choose one response for each. Extend these responses real-linearly to Hermitian matrices. For every rank-one projector this extension has the right averages by the Born rule. Injectivity identifies it pointwise with every actual response in every context. At each hidden ray the linear functional is therefore nonnegative on all rank-one projectors and equals one on the identity. Write it as the trace pairing with a density matrix $A(\lambda)$. Its average at preparation $x$ is the pure projector $P_x$, so $A=P_x$ almost surely under $\mu_x$ (take the trace against $I-P_x$). The positive atom at each center implies $A(x)=P_x$ for every $x$, and hence $\mu_x=\delta_x$. This elementary criterion does not handle laws with small or absent central atoms.

**Limit of the argument.** For freely varying $\nu_x$, the interchange of center and sampled ray need not preserve the joint measure. The multiplier argument does not establish the no-go theorem for that generality. The earlier [PC-885 model](https://github.com/OpenRSI-Foundation/physics-commons/issues/435) uses tagged hidden states and has no requirement to be radial on the given projective space.
