# The cubic is exact for the generic algebraic billiard

For PC-2305 let $d\ge3$ and let $k$ be algebraically closed of characteristic zero or of characteristic prime to $2d$. Use the geometric generic degree-$d$ plane curve. Write $m=d-1$ and
$$
\Phi(z)=z^3-(2d^2-d-3)z^2+(2d^2-4d+3)z-(d-1).
$$
**Theorem.** The first dynamical degree is $\max_{\Phi(z)=0}|z|$. In fact the intersection sequence in the question satisfies the recurrence with polynomial $(z-m)\Phi(z)$ starting at index zero.

## 1. What needs to be proved

Write W1 for M. Weinreich, [The dynamical degree of billiards in an algebraic curve](https://arxiv.org/abs/2305.14287), and W2 for the same author's [Algebraic billiards in the Fermat hyperbola](https://arxiv.org/abs/2406.16172). See W1, Conjecture 1.6, §7, and W2, Theorem 1.2 and Conjecture 1.3. We use W1's model and matrix. The additional ingredient making the upper estimate exact is a marked specialization excluding returns at *every* finite time. The characteristic-zero part of this argument is shared with the submission on PC-12147. We give the proof here including primes dividing $m$, then derive the growth formula.

A fixed invertible linear change of affine coordinates puts the quadratic form in the form $xy$ and preserves genericity. The isotropic lines are the horizontal and vertical lines. Each slope lifts to a single point at infinity of the direction conic in these two cases. Use W1's (G1)–(G4). Smoothness and distinct points at infinity off the two axial directions hold generically, for instance by the Fermat example since $d$ is invertible. On a fixed affine axial line the restriction is an arbitrary polynomial of degree $d$ with nonzero leading coefficient. A triple root or two distinct multiple roots imposes codimension at least two even allowing the roots to vary, by factoring. The family of lines in either direction is one-dimensional. Thus generically each axial tangency is simple and alone on its line.

On $P$ of W1, Definition 7.2, one blows up the two lifts of the tangent direction over each point of the curve at infinity and the tangent-direction pair at every finite isotropic tangency. These are $2d$ and $2dm$ points respectively. By W1, Lemmas 6.2–6.5 and Propositions 7.5–7.6 (including their proofs), reflection lifts to an automorphism, and the lifted billiard is lifted secant followed by that automorphism. The only contractions of the lifted secant are from the exceptional curve at an isotropic tangency $p$ to the residual intersections $q$ on the tangent line, keeping its direction. By symmetry of the secant graph these residual pairs are precisely its indeterminacy set, which is unchanged under the postcomposition.

At any point with $F_x F_y\ne0$ for the affine equation $F$, the mirror is nonisotropic and reflection interchanges the two null directions. Start with a horizontal tangency, delete its double root and choose any remaining intersection. Then alternately change the $y$ and $x$ coordinates, each time retaining all roots after deleting one copy of the current root. The chain starting vertically is defined by interchange. All intersections are affine since the pure degree-$d$ coefficients are nonzero.

It suffices that every point after the marked tangency on every finite chain has $F_xF_y\ne0$. Indeed this allows the reflected direction to switch at each point. An indeterminate outgoing pair would put a tangency among the *next* choices, violating the test. Hence all forward images of contraction points avoid indeterminacy, which gives algebraic stability by W2, Theorem 2.20(3).

## 2. Why a single marked example suffices

Let $U$ consist of all polynomials of total degree at most $d$ with both pure leading coefficients nonzero. The incidence $B$ marking $(a,b)$ with $F(a,b)=F_x(a,b)=0$ is irreducible of dimension $\dim U$ by solving for the constant and linear $x$ terms. Over $B$ successively adjoin roots of $F(X,b)/(X-a)^2$ and then of the polynomials on the alternating lines divided by the incoming linear factor. Each division is exact in the current coordinate ring. Leading coefficients are units. Each map is finite free, of degree $d-2$ initially and $m$ subsequently. Repeated roots cause no loss of closedness.

For a fixed positive length the vanishing of $F_xF_y$ at the last point therefore has closed image in $B$. If this image misses even one field-valued point of $B$, it has dimension below $\dim U$. Its projection cannot contain the generic polynomial, even after extending the function field to its algebraic closure. This applies at each finite length and to the other marking by symmetry. The tests are invariant under scaling the equation, so the same conclusion holds in projective coefficient space. We only specialize the incidence. The example need not itself have a smooth projective closure.

## 3. A witness, including the case of vanishing leading derivative

Work over an algebraic closure of $k((t))$ with $v(t)=1$ and $v(0)=+\infty$. Choose distinct nonzero $c_1,\ldots,c_{d-2}$ in $k$, with sum zero if $d\ge4$. For two constants take an opposite pair. For more, take the last to be minus the sum of the others, avoiding finitely many proper linear conditions over the infinite field. Set
$$
P_0(x)=x^2\prod_i(x-tc_i),\qquad
F=P_0(x)+y^d-xy-t^2 y+t^{2d}y^2 .
$$
Mark $(0,0)$. Its horizontal multiplicity is two, $F_y=-t^2$ there, and every first choice $(tc_i,0)$ has $F_xF_y\ne0$.

Suppose the held coordinate $w$ has valuation $0<r\le1$ and the coordinate $u$ to be replaced has valuation at least $mr$. Initially $r=1$ and $u=0$. The residual equation in $U'$ is
$$
\frac{H(U')-H(u)}{U'-u}-w-\delta=0
$$
with $H(Y)=Y^d+t^{2d}Y^2,\ \delta=t^2$ or $H(X)=P_0(X),\ \delta=0$. This is monic of degree $m$. Its constant term has valuation $r$ from $-w$. For $1\le j<m$ the coefficient of $(U')^j$ has valuation greater than $(m-j)r/m$. Indeed the top power contributes $u^{m-j}$, while each lower power $k'$ has coefficient of valuation at least $d-k'$ and contributes that coefficient times $u^{k'-1-j}$ if $j<k'$. For the constant term all lower powers have $k'\ge2$, so their contributions have valuation greater than $r$.

Thus *every* new root has valuation $s=r/m$. Otherwise the leading or constant term would be the unique term of least valuation. This proves the induction, with the retained coordinate now of valuation $ms$. The derivative with respect to the retained coordinate has its unique lowest term from minus the new coordinate of valuation $s$ (all terms from the single-variable powers have valuation at least $ms$, and $2>s$).

For the new coordinate use the identities on $F=0$
$$
yF_y=m y^d-P_0(x)+t^{2d}y^2,\qquad
xF_x=xP_0'(x)-P_0(x)-y^d+t^2y-t^{2d}y^2 .
$$
If $m$ is nonzero in $k$, the new variable's $m$ times its $d$th power is the unique lowest term of valuation $ds$. Indeed lower powers of the new $x$ have valuations at least $d-k'+k's>ds$, powers of degree $d$ on the held side have valuation at least $dms$, and $2+ms>ds$.

Now suppose the characteristic divides $m$, so $d\ge4$.

* On the first $y$ step $P_0(x)=0$ and $yF_y=t^{2d}y^2\ne0$. Omitting the perturbation would fail exactly here.
* On every subsequent $y$ step $v(x)=ms<1$, hence $v(P_0(x))=dms<2d+2s$. This term alone has minimum valuation.
* On each $x$ step $s\le1/m^2$. The degree-$d$ term of $xP_0'-P_0$ vanishes, and the degree-$(d-1)$ term vanishes by the zero sum of the $c_i$. Thus
$$
v(xP_0'-P_0)\ \ge\ 2+(d-2)s\ >\ dms ,
$$
since $(m^2+1)s<2$. Also $2+ms>dms$ and $2d+2ms>dms$. Consequently $-y^d$ is uniquely lowest.

This proves the required nonvanishing on all branches. The marked argument and the criterion in §1 prove stability.

## 4. Exact growth

Use real numerical classes, irrespective of the field characteristic. In the basis (32) of W1, keep the coefficients of $C\times\{q_0\}$ and $\{c_0\}\times D$ and sum the coefficients within each of the two exceptional groups (infinity and isotropic). Formula (38) of W1 induces on these four coordinates the matrix
$$
B_d=\begin{pmatrix}
m&2&1&0\\
dm^2&(2d+1)m&dm&1\\
0&-2d&-1&0\\
-2dm^2&-4dm&-2dm&-1
\end{pmatrix}.
$$
The kernel of this quotient has action $-I$. Expanding gives
$$
\det(zI-B_d)=(z-m)\big[z^3-(2d^2-d-3)z^2+(2d^2-4d+3)z-m\big].
$$
The mean of the three cubic roots is $(2d^2-d-3)/3>m$ for $d\ge3$, so their largest modulus exceeds both $m$ and 1. By stability, W2, Lemma 2.21, and birational invariance (W2, Theorem 2.20(1)), the first dynamical degree on the original product is exactly this largest modulus.

For clarity, if $A$ has product coordinates $(u,v)$, these are all its coordinates since $D$ is rational. Its pullback has zero exceptional coordinates. The iterate graph downstairs is the pushforward of the strict iterate graph upstairs, as the graphs agree on the generic branches with their multiplicities. Applying the projection formula to the two pulled-back divisor classes and using stability gives
$$
((b^n)_*A\cdot A)=(v,u,0,0) B_d^n (u,v,0,0)^{\mathsf T}.
$$
Cayley–Hamilton gives the stated recurrence. The claim concerns the generic curve. Individual specializations may have critical returns.
