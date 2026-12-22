# Counting boundary bands by finite walks and resolving a three-ray surface spectrum

Denis Titov · Independent researcher

[PC-2621](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2621) asks for an analytical or controlled numerical extension to models without reversal of a physical surface momentum. I give two tools with different hypotheses.

* In open boxes with a uniformly controlled contour, finitely many local walks recover an **exact eventual integer polynomial** in all side lengths. This detects every order of growth of an isolated group, including extensive surface and hinge ranks. There is no separation-of-variables assumption. A test of tangents distinguishes this count from bulk skin localization.
* [A spectral construction](bands.md) gives the actual loci, profiles and gap closing beyond a two-root reflection rule. A gap can close even though a positive fraction of the surface family persists. The construction needs no uniform bound on the conditioning of an eigenbasis. [A rational change of propagation factors](gauge.md) gives energy-dependent phase centres in a larger finite-range lattice and accounts for every additional eigenvalue.

The two tools can be used separately. Counting inside a contour does not locate each eigenvalue. The scope and comparisons are in [review.md](review.md).

## 1. A count and moment theorem for open boxes

Let $D_L=\prod_{i=1}^d\{1,\ldots,L_i\}$, $d\ge2$, with $b$ orbitals per cell. Form $H_L$ by a fixed matrix polynomial in the coordinate forward shifts on this box, their adjoints and internal matrices. The order of the shifts matters. This includes the ordinary open cut of a bulk Laurent polynomial, as well as local terminations such as $1-SS^*$ at the initial face of a unilateral shift $S$. Fixed real Bloch parameters for any additional periodic directions are allowed. Take a positively oriented circle $\Gamma$ with centre $z_0$, radius $r$, interior $U$. The results extend by addition to disjoint circles.

One may first conjugate by a diagonal with entries $\prod_i a_i^{x_i}$, $a_i\ne0$ fixed. Perform **all** norm tests in this one representation, undoing the similarity for physical profiles. Its condition number may grow exponentially. For some $L_0$, suppose for all $L_i\ge L_0$, $z\in\Gamma$,
$$
 0<\sigma\le s_{\min}(B_L),\qquad \|B_L\|\le M,\qquad B_L=z-H_L. \tag{1}
$$
Increase $M$ if needed so $\rho=1-\sigma^2/M^2$ lies in $(0,1)$. Section 3 gives a local certificate for (1).

**Theorem.** For comparable sides $N\le L_i\le K N$ and all sufficiently large $N$, the number with algebraic multiplicity in $U$ equals
$$
             P(L)=\sum_{S\subseteq[d]} a_S\prod_{i\in S}L_i,\qquad a_S\in\mathbb Z. \tag{2}
$$
The coefficients are independent of $K$. They can be recovered by finite rounding with an explicit tail bound. For each nonnegative integer $p$ the sum of the enclosed eigenvalues raised to $p$ is a multi-affine polynomial plus an error exponentially small in $N$. Its coefficients have the same effective approximation, without integer rounding in general. On rays $L_i=c_i N$ with integral $c_i>0$ the leading nonzero degree of the substituted count gives the scaling. For rounded sides use (2) at the actual integers. In particular the uniform gap may protect a rank growing like $N^n$, $0<n<d$. Such a rank need not be topological in the absence of the specified termination and contour.

### Proof and finite procedure

Use the uniformly convergent finite-volume identity
$$
 B_L^{-1}=\sum_{j\ge0} (1-B_L^*B_L/M^2)^j B_L^*/M^2.
$$
Write $Q_{jp}(L)$ for the trace of term $j$ integrated against $z^p\,dz/(2\pi i)$ on the circle. For $Z=\max(1,|z_0|+r)$,
$$
 |Q_{jp}(L)|\le b\,r Z^p M^{-1} \rho^j\prod_i L_i.             \tag{3}
$$
Choose $R\ge1$ at least the maximal number of elementary shifts in a monomial of $H$. Each term is a sum of walks of length at most $w_j=(2j+1)R$. Only closed walks have nonzero trace. If a walk has coordinate spans $h_i$ (maximum minus minimum among its partial positions, including both endpoints), its translation count is $\prod_i(L_i-h_i)_+$. The internal trace and the circle integral are scalar weights. On the circle substitute $\bar z=\bar z_0+r^2/(z-z_0)$ and take a Laurent coefficient. Thus for $L_i>w_j$ the term is exactly a multi-affine polynomial $q_{jp}$. This proof uses adjoints as walks too. Replacing $B^*B$ by $B^2$ need not work.

To control cancellations, evaluate $q_{jp}$ at the vertices $L_i\in\{D,2D\}$ with $D=w_j+1$. Interpolating in $L_i/D$, an intercept uses coefficients $2,-1$ and a slope uses $-1,1$. Thus each coefficient of $L_S=\prod_{i\in S}L_i$ has modulus at most
$$
        C_p D^{d-|S|}\rho^j,\qquad C_p=6^d b\,r Z^p/M. \tag{4}
$$
The sum $P_p=\sum_j q_{jp}$ therefore converges coefficientwise. For $L_{\min}>w_J$ the difference between the exact moment and $P_p(L)$ is bounded by
$$
 {br Z^p\over M}\prod_i L_i\,{\rho^{J+1}\over1-\rho}
   + C_p \sum_{j>J}\rho^j\prod_i(L_i+w_j+1).                 \tag{5}
$$
These are polynomially weighted geometric tails, obtainable by differentiating the geometric sum or by a geometric majorant. Taking $J$ proportional to $L_{\min}$ proves the error assertion. Jordan blocks are harmless by triangularization of the trace integral.

For $p=0$ the exact trace is an integer. For every $S$ apply unit forward differences in the coordinates of $S$ at $(N,\ldots,N)$. Begin with $S=[d]$. The difference of $P_0$ is then its top coefficient, approached by integers by (5). Descend by size of $S$, subtracting the already integral higher terms before taking differences. Every coefficient is an integer. Round the coefficient sums using (4) with error strictly below $1/2$ including any arithmetic error. Finally, once (5) is below $1/2$ the integer discrepancy vanishes. This proves (2). One may compute coefficients by the $2^d$ box evaluations per term instead of enumerating words.

The integers are constant along a compact continuous parameter path with a common contour bound, fixed finite word list and bounded coefficients. Indeed the convergent sums are continuous. A change in the polynomial forces failure of that bound somewhere. In a nonnormal model a loss of the bound alone does not prove contact of eigenvalues. Section 4 and the explicit construction distinguish these tests.

## 2. What the count measures

The coefficient of $\prod_i L_i$ is the integral of the full-space Bloch Riesz rank against normalized Haar measure. For fixed walk length the top coefficient counts the closed walks per cell without a wall. Fourier transformation and the same norm series give the claim. A connected torus makes this rank constant. If it vanishes then the winding of a determinant alone is unnecessary for distinguishing a subleading count from the leading band.

For each coordinate take either the full line or one of the two half-lines, using the same ordered shifts. This defines $3^d$ tangent operators, including the full space. Suppose their Riesz projectors on $U$ vanish for every tangent with fewer than $c$ cuts, $1\le c\le d$. Then in the tested representation the Riesz space and its adjoint space are exponentially confined to the union of codimension-$c$ faces, uniformly in large boxes. In particular their dimensions are $O_K(N^{d-c})$.

Indeed for a site let $l$ be the $c$-th smallest of the distances to a nearest wall in each coordinate. For walk length $w_j<l$ its entire row agrees, with the appropriate zero extension, with a tangent row retaining only walls at distance $<l$ (break ties at the length threshold). To treat all rows in operator norm, fix $t\le (L_{\min}-1)/2$, restrict to $l\ge t$, and group sites by which walls are closer than $t$. In each group all terms of length $<t$ agree with one tangent. Its integrated full sum is zero. The norms of the finite and tangent tails are each at most $r\rho^{J+1}/(M(1-\rho))$ for $w_J<t$. Sum over at most $3^d$ groups, increasing constants for small $t$. This proves a bound $C e^{-\mu t}$, also for the adjoint by reversing walks. Choose a fixed $t$ with bound below one. Restriction of the range to the layer $l<t$ is injective, giving the rank bound. The grouping argument also gives a controlled approximation to individual projector rows, including their full output halo. Original right and left profiles acquire reciprocal conjugate weights upon undoing the similarity.

## 3. Certifying the contour

Condition (1) at all sufficiently large sizes is equivalent to invertibility of all the tangents on $\Gamma$. Necessity follows by translating finitely supported vectors of each tangent into large samples, testing both $B$ and $B^*$ and using density. For sufficiency, compactness of the circle gives common lower bounds for both on every tangent.

Here are finite tests with constants. For the tested representation take a uniform bound $M$ from the sum of word norms including $|z|$. For a positive integer $l>2R$, test the minimum ratio $\|Bv\|/\|v\|$ on vectors supported on any translated cube of side $l$ intersected with each tangent. Retain all outputs, including the halo. Test $B^*$ too. There are finitely many local patterns since a face farther than $R$ from the cube is invisible. Call the smallest result $\eta_l(z)$. The same patches describe any box with sides $>l+2R$. Partial cubes at a boundary are included.

Write $P_a$ for restrictions by all such translated cubes, acting by zeroing outside. Then $\sum_a\|P_a v\|^2=l^d\|v\|^2$. Each commutator $[B,P_a]v$ is supported at the cube boundary and only uses inputs within $R$ of it. Its norm is bounded by $2M$ times that input norm. Any input occurs in at most $(l+2R)^d-(l-2R)^d$ such boundary shells, taking the difference of expanded and eroded lattice cubes. The direct-sum triangle inequality gives a global lower bound
$$
 \eta_l(z)-2M\sqrt{(1+2R/l)^d-(1-2R/l)^d}.                 \tag{6}
$$
Equivalently decompose the commutator into one inside-to-outside and one outside-to-inside term before applying this estimate. A mesh of covering radius $\epsilon$ costs at most another $\epsilon$ since $B$ changes by a scalar. Under the promise of tangent invertibility, refinement eventually certifies (1). The two-sided tests prove invertibility in infinite volume as well. For algebraic data rational strict lower bounds can be certified using Gram matrices. The same procedure can certify absence from a closed disk by covering the disk. It need not terminate at a gap closing.

## 4. Information inside a band

Contour moments alone can miss the actual support. For example a point mass at zero and uniform mass on a circle centred there have identical holomorphic moments. A useful extra test is the following. Fix integral side ratios, count $aN^n+O(N^{n-1})$, $a>0$, and a proposed compact locus $K_0\subset U$ of empty interior with connected complement. Suppose every point of $\bar U\setminus K_0$ has a neighborhood eventually free of spectrum. Section 3 allows a different similarity for each exclusion neighborhood. Compactness gives convergence of the maximal distance to $K_0$ to zero. Normalize each trace by the count. By boundedness the moment polynomials have no higher powers along this ray than $N^n$. The leading coefficients divided by $a$ are the limiting moments (zero for a lower degree). They determine a unique probability measure on $K_0$ by polynomial approximation on such a compact set (Mergelyan's theorem), hence all normalized measures converge to it. If a candidate measure of full support has these moments, convergence of the spectra in Hausdorff distance follows by a finite cover with positive-mass balls. This last support condition rules out invisible exceptional arcs. The explicit model below obtains actual support independently by root brackets.
