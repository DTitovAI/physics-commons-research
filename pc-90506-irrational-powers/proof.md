# Finite positive restrictions of irrational powers by descent to a hyperplane

Denis Titov · Independent researcher · [Physics Commons PC-90506](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90506)

## 1. Result

Let $p>0$ be irrational. In any fixed real dimension $d$, there is a finite $N(d,p)$ such that every set $S$ of unit vectors on which

$$
 K_p(x,y)=|\langle x,y\rangle|^p
$$

is positive semidefinite (PSD) has at most $N(d,p)$ points. Here positivity is required on all finite subsets. In particular **every** minimizing probability measure for the $p$-frame energy in the irrational case of PC-90506 has finite support. No finite-rank, rectifiability, or real algebraicity assumption is made. The proof gives no numerical value of $N$. The rational cases with small denominator in the question are left open.

For the last implication, let $e$ be the minimum, $\mu$ any minimizer and $U$ its potential. Mixing $\mu$ with a point mass gives $U\ge e$ everywhere, hence $U=e$ on $S=\operatorname{supp}\mu$ by continuity. For a bounded real density $h$ of mean zero, varying $\mu$ by $\pm t h\mu$ gives nonnegative quadratic energy on $h\mu$. Subtracting the mean shows the same for any bounded real $h$, since the cross term vanishes and $e\ge0$. Approximate each point mass in a finite signed combination on $S$ by normalized restrictions of $\mu$ to small balls. Continuity proves PSD, also for complex coefficients. This reduction is standard. See [Park, Lemma 2.1](https://arxiv.org/abs/2610.40475).

## 2. Complex charts and continuation of positive patches

Use the complex inner product linear in its first entry. In $\mathbb{CP}^m$ choose coordinates given by a unitary $U$ and the unnormalized lift $v(z)=U(1,z)$, $z\in\mathbb C^m$. Work on $\|z\|<1$. Use the analytic branch at 1 for

$$
 H(z,w)=(1+\langle z,w\rangle)^p.
$$

A set in this chart is positive if $H$ is PSD on it. At a new center one can always shrink a positive patch and recenter by another unitary. Indeed, writing $v_{\rm new}=a\,v_{\rm old}$ with $a$ holomorphic and nonvanishing locally, the new kernel equals the old one multiplied by $a(z)^p\overline{a(w)^p}$, with any single local determination of $a^p$. This holds on a sufficiently small connected neighborhood by the diagonal normalization and continuity of the logarithms. Positivity is thus a local, projectively invariant condition on germs.

An infinite real positive set produces an infinite positive set in a chart with accumulation inside it. Take an accumulation line, orient nearby representatives toward it, use real coordinates and shrink so all pairwise products are positive. Multiplying rows and columns by the positive normalization factors gives exactly $H$. At most two sphere points represent one line. The complex chart kernel away from the real patch is a polarized power, with no absolute value. Only its agreement on the initial real patch after the diagonal rescaling is needed.

Here is the extension mechanism. Put $c_j=\binom pj$. Take the direct sums of $\sqrt{|c_j|}\,z^{\otimes j}$ for $c_j>0$ and for $c_j<0$ separately, calling the two feature maps $P(z),Q(z)$. The zeroth power is 1. These maps are Hilbert-valued holomorphic on the unit ball, with locally uniformly convergent tails by the scalar series at $\|z\|^2<1$. Then

$$
 H(z,w)=\langle P(z),P(w)\rangle-\langle Q(z),Q(w)\rangle .
$$

On a positive subset, the map $P(z)\mapsto Q(z)$ extends linearly to a contraction on its closed linear span, by the finite Gram inequalities. Extend by zero on the orthogonal complement to obtain a contraction $T$. Throughout the **whole** unit ball let

$$
 Z_T=\{z: Q(z)=TP(z)\},\qquad
 F_T(z)=(I-T^*T)^{1/2}P(z).
$$

This is a relatively closed complex analytic set, positive everywhere on it, with Gram vectors $F_T$ there. In particular an interior accumulation of positive points produces a positive-dimensional complex analytic germ, even if the starting set contains no arc.

We specify the analytic facts used here and below. For standard background see [Lebl, Chapter 6, especially Proposition 6.7.3 and Theorem 6.7.4](https://www.jirka.org/scv/scv.pdf). The scalar component equations define an analytic set even when infinite in number. At a point choose finitely many that generate their ideal of germs by Noetherianity. On a common small neighborhood the finite zero set has finitely many local irreducible representatives through the point. Each remaining equation vanishes as a germ on all of them, hence on the same representatives by the identity theorem. We use the locally finite irreducible decomposition of a closed analytic set in a domain, purity of dimension on an irreducible component, and connectedness and density of its regular locus. A positive-dimensional component admits a nonconstant holomorphic disc through any of its points, escaping any prescribed proper analytic subset there if it contains no local branch. This follows by local finite projection, taking a generic line avoiding the projected exceptional subset away from the center, then parametrizing a curve branch through the point. In particular the statement applies to singular points.

## 3. A single marked functional

Suppose some positive-dimensional positive complex submanifold patch exists. Choose the **least** projective dimension $m$ admitting one, then the **greatest** possible dimension $k\ge1$ of such a patch in that space. By Section 2 a nonisolated local positive set produces such a patch by taking regular points. The following construction uses only $k$-dimensional patches.

Choose an initial patch centered at zero with Gram vectors $F$, and fix the unit vector $u=v(0)$ in the ambient vector space for the rest of the proof. Set $\ell(z)=\langle v(z),u\rangle$. Mark the patch with the function $g(z)=\langle F(z),F(0)\rangle=1$. It is a norm-at-most-one linear functional of its Gram vectors and obeys

$$
 |g|=|\ell|^p,\qquad \ell\ne0. \tag{1}
$$

Call a germ marked if it has such a functional, with this same fixed $u$. On recentering, the Gram vectors can be multiplied by the factor $a^p$ of Section 2. The linear form $\ell$ changes by $a$, so (1) persists. For a different realization of the same Gram matrix the functional transfers isometrically on the closed span and extends with unchanged norm. Explicitly, if the old vectors on the overlap are $F(z)$, the new ones $a(z)^pF(z)$ have a Gram-preserving identification with any new realization on that overlap. The marked functional therefore has values $a(z)^p g(z)$ on the identified vectors. This proves the claim even when the vectors have linear dependencies. No global choice of any power is required.

**Extension lemma.** A marked $k$-patch centered at zero extends, with its mark, to a relatively closed irreducible analytic component $Y$ of dimension $k$ through zero in the unit chart ball.

Apply Section 2 to a small connected representative. An irreducible component $Y$ of $Z_T$ contains its germ, by local finiteness and irreducibility of the smooth germ. Its dimension is at least $k$ and at most $k$ by maximality, since its regular points give positive patches. Thus the patch contains a relatively open piece of $Y_{\rm reg}$. This dimension step is essential. A functional defined on the span of the patch vectors transfers to the corresponding $F_T$ vectors and extends linearly and continuously to their ambient space. Applying it to $F_T(z)$ gives a scalar holomorphic $g$ throughout the chart agreeing with the mark on that piece.

The holomorphic differential $\ell\,dg-pg\,d\ell$ restricted to $Y_{\rm reg}$ vanishes on the piece by (1), using a local power of $\ell$ and constancy of a holomorphic function of unit modulus. It therefore vanishes throughout $Y_{\rm reg}$. Where $\ell\ne0$, the ratio $g/\ell^p$ is locally constant for each local choice. The complement of a proper complex analytic subset in a connected complex manifold is connected (locally one can detour along complex lines around isolated zeros). Hence the modulus identity holds throughout that complement and on $Y$ by continuity.

If $\ell$ vanished at any point of $Y$, a holomorphic disc through it escaping $\{\ell=0\}$ would give positive integer orders $a,b$ for $g,\ell$ along the disc. Their moduli would force $a=pb$, impossible for irrational $p$. The hyperplane contains no local branch, since that would put a regular open piece, and then all of $Y$, inside it. This proves the extension lemma.

## 4. Descent

For every $0<r<1$ the component just obtained has a point $z$ with

$$
 \|z\|=r,\qquad |\ell(z)|\le|\ell(0)|. \tag{2}
$$

Indeed minimize $\log|\ell(z)|-\lambda\|z\|^2$ on $Y\cap\{\|z\|\le r\}$ for $\lambda>0$. A minimum at an interior point contradicts the disc mean inequality, since the logarithm along the disc is harmonic and the squared norm has strictly larger circle average on a nonconstant holomorphic disc than its center value. The minimum is therefore on the sphere. Let $\lambda\downarrow0$ by compactness. This proof includes the case of singular centers.

Write $h([v])=|\langle v,u\rangle|/\|v\|$. For $r=1/2$, (2) decreases $h$ by a factor at most $1/\sqrt{1+r^2}<1$. Approximate the point by a regular point, allowing any fixed factor strictly between this one and 1. Recenter a marked patch there and repeat. This yields unitary charts $U_j$ and positive components $Y_j$ through their origins with $|\ell_j(0)|\to0$.

Choose countably many distinct radii $r_i$ in $[1/4,1/2]$. In each $Y_j$ take one point $z_{ji}$ satisfying (2) at each radius. By compactness and diagonal extraction, $U_j\to U_*$ and $z_{ji}\to z_i$ for every $i$ along a common subsequence. For every finite subfamily the matrix of $H$ stays PSD in the limit. The infinitely many distinct projective points with lifts $U_*(1,z_i)$ all lie in the single hyperplane $u^\perp$. This is a limit of finite Gram inequalities, with no compactness assumption on analytic varieties.

For $m=1$ a projective hyperplane is a single point, a contradiction. Otherwise take an accumulation point, recenter in $u^\perp$, and use Section 2 there. Restriction in these coordinates gives the same kernel in one fewer complex dimension, since one can use a unitary basis whose first $m$ vectors span $u^\perp$. This contradicts minimality of $m$. No positive-dimensional patch exists. In particular all the sets $Z_T$ in Section 2 are discrete.

## 5. Uniformity for fixed dimension and exponent

This step strengthens pointwise finiteness. On a fixed closed chart ball of radius $1/2$ assume positive finite sets of unbounded cardinality. Extract contractions $T_j$ as in Section 2. By weak operator sequential compactness on the unit ball between separable Hilbert spaces, pass to a contraction $T$ (equivalently diagonalize the matrix elements on countable dense sets). Every scalar coordinate of $Q-T_jP$ converges uniformly on compacta to the corresponding coordinate of $Q-TP$, by a finite net in the compact image of $P$.

All cluster points of the moving zeros belong to the discrete set $Z_T$. There are finitely many such points in the closed ball. Around each one choose $m$ linear combinations of finitely many scalar equations of the limit with an isolated common zero there. Indeed take a finite defining list as in Section 2, and at each step avoid the finite union of proper coefficient subspaces that would annihilate a positive-dimensional local component identically. Every such component drops dimension, so $m$ steps suffice.

For clarity, the resulting square holomorphic map has a fixed finite Brouwer degree at zero on a small ball with no boundary zero. Uniform convergence on the boundary keeps this degree fixed for the corresponding combinations of the approximating equations by straight-line homotopy. The approximating maps have finitely many zeros inside the ball, since a compact analytic subset of a Euclidean domain is finite by the disc maximum principle for the squared norm. Each isolated holomorphic zero contributes at least one to the degree. To see positivity, perturb locally by a sufficiently small complex-linear term centered at that zero with invertible resulting derivative, then take a nearby regular value. At least one preimage persists by local inversion and all regular preimages contribute $+1$ by complex orientation. Boundary homotopy preserves degree. This bounds the number of common zeros of the approximating lists in each small ball. None remain in the compact complement for large $j$, by the cluster-point argument.

Finitely many rotated smaller charts cover real projective space, and lifting back multiplies the bound by at most two. This proves the theorem.

The failed step at rational $p$ is exactly the exclusion of a zero by its vanishing order. Tensor-power arcs in [Park, Section 7.1](https://arxiv.org/abs/2610.40475) show why local positivity alone cannot settle those remaining exponents.
