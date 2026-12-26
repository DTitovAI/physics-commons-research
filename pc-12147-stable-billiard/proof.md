# A stable surface for the geometric generic complex billiard

**Claim (PC-12147).** For every $d\ge3$ the answer is yes. The surface is the one proposed by Max Weinreich. The new step is avoidance at *all* depths of the residual tangency locus. The proof also gives a sequence of finite algebraic tests, one per depth.

## 1. The geometric input

References below use [W1](https://arxiv.org/abs/2305.14287), M. Weinreich, *The dynamical degree of billiards in an algebraic curve*, and [W2](https://arxiv.org/abs/2406.16172), M. Weinreich, *Algebraic billiards in the Fermat hyperbola*. In particular see W1, Conjecture 1.6 and Remark 7.10, and W2, Conjecture 1.3. We use the published one-step geometry and the general stability criterion, not an assumption of generic stability.

Use $x=X+iY,\ y=X-iY$ so that the metric has quadratic form $xy$. The two isotropic directions are horizontal and vertical. They are single points on the direction conic over the respective slopes. Write $F(x,y)=0$ in the affine plane. Both pure terms of degree $d$ have nonzero coefficients. Thus all axial lines meet the curve entirely in the affine plane.

Use W1, §7, (G1)–(G4). The curve is smooth, meets infinity transversely at $d$ nonisotropic directions, and an axial tangent line has one double intersection and only simple intersections elsewhere. These are generic conditions. For instance, the restriction to a fixed horizontal line is a free polynomial of degree $d$. A triple root or two different double roots has codimension at least two by factoring off the indicated powers and varying the roots. Varying the line costs one parameter. The vertical argument is identical. Smoothness and the conditions at infinity already hold on a nonempty open set, as the Fermat equation in these coordinates illustrates.

Let $\pi:P\to C\times D$ be the blowup in W1, Definition 7.2. Over each of the $d$ points at infinity blow up the two directions projecting to its tangent slope. At each of the $2d(d-1)$ finite axial tangencies blow up the pair consisting of the point and its tangent direction. These are distinct points of the smooth product. In particular $P$ is smooth, projective and birational to that product.

Here are the precise facts about strict transforms we need (W1, Lemmas 6.2–6.5, Proposition 7.5 and the proof of Proposition 7.6). Reflection $\widehat r$ is an automorphism and the transformed billiard is $\widehat b=\widehat r\circ\widehat s$, with $\widehat s$ the secant correspondence. The contractions of $\widehat s$ have source the exceptional curve at an axial tangency $p$ and image $(q,L)$ where $q$ is any other intersection on its tangent line, with direction $L$ of that line. In particular there are no further contractions over infinity. The secant graph is symmetric, also after strict transform, so the same residual pairs $(q,L)$ are its indeterminacy points. Postcomposition by the automorphism leaves that indeterminacy set unchanged.

At a point with $F_xF_y\ne0$, reflection swaps the two axial directions. Indeed reflection preserves the unordered null pair, and a nonisotropic mirror interchanges its two members. Start at a horizontal tangency $p$. A contraction image for $\widehat b$ is therefore a residual $q$ pointing vertically, provided $q$ is regular for both projections. Subsequent secants alternate vertical and horizontal lines. At each step remove just the incoming root, retaining multiplicities. The initial step out of $p$ instead removes its double root.

**Sufficient test.** On every such finite chain from either type of tangency, all points after $p$ must satisfy $F_xF_y\ne0$. This also tests whether the *next* line contains a tangency elsewhere. Indeed, if a visited point with outgoing direction were indeterminate, the next residual list would include the point of tangency, contradicting the test at one further step. Until such a failure all lifts are ordinary affine points. Thus every forward branch of every contraction image avoids indeterminacy. By W2, Lemma 2.15 and Theorem 2.20(3), this implies algebraic stability on numerical divisor classes.

## 2. A closed test at each depth

Work first in the coefficient space $U$ of affine polynomials of total degree at most $d$ with both pure leading coefficients nonzero. Do not impose smoothness yet. For a marked horizontal tangency use
$$
B=\{(F,a,b):F(a,b)=F_x(a,b)=0\}\subset U\times\mathbb A^2 .
$$
Solving for the constant and linear $x$ coefficients shows that $B$ is irreducible and $\dim B=\dim U$. In its coordinate ring choose the first new coordinate as a root of
$$
F(X,b)/(X-a)^2 .
$$
This polynomial division is exact. Then, with one coordinate held fixed, use the polynomial in the other variable divided by its linear incoming factor, switching variables at every step. All these operations are defined in the successive quotient rings, even at collisions. Normalize leading coefficients to one using the units on $U$.

After the first choice and $j$ further choices the algebra is finite free over $B$ of rank $(d-2)(d-1)^j$. The zero set of the determinant of multiplication by $F_xF_y$ at the last point is precisely the locus where some geometric endpoint is critical. Indeed in a finite algebra over a field the multiplication is invertible exactly when the element belongs to no maximal ideal. Thus we have closed tests, without needing simple roots in the test family. Earlier failures are caught by the earlier tests.

It suffices to give one valued-field point of $B$ at which all these determinants are nonzero. Each zero locus then has dimension less than $\dim U$, so even the closure of its image in $U$ misses the generic point. The argument is unchanged on identifying scalar multiples of $F$ since all failures are invariant under this scaling. Repeating for the other axis and taking the geometric generic point works simultaneously for all finite depths. No assertion that a countable intersection is Zariski open is needed.

## 3. One marked specialization for every depth

Use an algebraic closure of $\mathbb C((t))$, with valuation $v(t)=1$, $v(0)=+\infty$. Take distinct nonzero complex numbers $c_i$ and set
$$
P_0(x)=x^2\prod_{i=1}^{d-2}(x-tc_i),\qquad
F=P_0(x)+y^d-xy-t^2 y .
$$
Mark the origin. The horizontal root is exactly double and $F_y(0,0)=-t^2$. Every residual point $(tc_i,0)$ has both derivatives nonzero, by simplicity and $F_y=-tc_i-t^2$. This test polynomial need not satisfy all the generality conditions of §1. Only the algebra of §2 is being specialized.

Write $m=d-1$. At the first vertical step the held coordinate $w$ has valuation $r=1$ and the coordinate being discarded is zero. Inductively let $0<r\le1$ and let the discarded coordinate $u$ have valuation at least $mr$. The residual polynomial in the new coordinate $U$ is
$$
\frac{H(U)-H(u)}{U-u}-w-\delta,\qquad
(H,\delta)=(Y^d,t^2)\ \text{or}\ (P_0,0)
$$
where the first choice means $H(Y)=Y^d$. Its constant coefficient has valuation $r$ from $-w$. For $1\le j<m$ the coefficient of $U^j$ has valuation strictly greater than $(m-j)r/m$. In fact the leading power contributes $u^{m-j}$, and a power of degree $k<d$ contributes a coefficient of valuation at least $d-k$ times $u^{k-1-j}$ for $j<k$. The latter valuation is at least one. At $j=0$ the lower powers all have $k\ge2$ and hence valuation strictly above $r$ too.

Every root has valuation $s=r/m$. Below that value the leading monomial alone would have least valuation, and above it the constant alone would. This proves the induction since $r=ms$.

The derivative in the held coordinate has unique lowest term minus the new coordinate, of valuation $s$. For the other derivative use the exact identities on $F=0$
$$
yF_y=m y^d-P_0(x),\qquad
xF_x=xP_0'(x)-P_0(x)-y^d+t^2y .
$$
When $y$ is new, $v(P_0(x))\ge dms>ds$. When $x$ is new, the leading $m x^d$ in $xP_0'-P_0$ has valuation $ds$, strictly below the lower powers since $s<1$, below $dms$ and below $2+ms$. In either case the leading coefficient $m$ is nonzero in characteristic zero. Both tests pass on every branch. Swapping variables gives the vertical marking.

The test of §1 now proves $(\widehat b^n)_*=(\widehat b_*)^n$ on $\mathrm{Num}^1(P)$ for every $n\ge1$. This proves the claim. It does not assert stability for every smooth specialization.

**Related work in this submission series.** The same marked-chain argument underlies the companion on PC-2305. That question concerns a growth rate and admits positive characteristic, where the last leading coefficient here can vanish. This proof is independent of that companion.
