# A visibility estimate uniform in dimension

Denis Titov · PC-1741 · Companion to the [finite qutrit construction](proof.md)

Use the definitions in §1 of the main proof. Write $s=d(d-1)/2$. For all $d\ge3$ and $m\ge1$,
$$
 (6\mathrm e)^{-1}m^{-1/s}\ \le\ 1-\eta_d(m)\ \le\ 2^{23}m^{-1/s}. \tag{U}
$$
For each fixed $0<\eta<1$,
$$
 \log M_d(\eta)=\Theta_\eta(d^2)\quad(d\to\infty).
$$
The constants in (U) are absolute and deliberately loose. The upper bound is existential. The main proof gives much smaller constructive budgets for $d=3$.

## 1. A necessary covering

Consider any one basis and any function $f$ in (4) of the main proof. With a Haar target, arrange the relative unitary so its columns correspond to menu labels $j$, and rows correspond to target labels. Set $E_j=1-|U_{f(j),j}|^2$. Reveal columns in order. Conditional on earlier columns, column $j$ is uniform on the complex unit sphere in dimension $d-j+1$. The coordinate tested has a projection of norm at most one onto this space, even when a row is repeated. Since the squared coordinates of a uniform vector are uniform on a simplex, for $j<d$,
$$
 \Pr(E_j\le t\mid\text{previous columns})\le t^{d-j}\qquad(0\le t\le1).
$$
Hence the first $d-1$ losses dominate independent random variables with these respective distribution functions for the purpose of bounding the lower tail of their sum. To see it directly, integrate the indicator of the sum constraint over the last conditional variable, replacing it by its independent lower comparison. The resulting function of the preceding partial sum is nonincreasing, so the same bound applies at the preceding step. Iterate.

Drop the last loss and extend the resulting simplex integral beyond the unit cube. For $z\ge0$ this gives
$$
 \Pr\left(\sum_j E_j\le z\right)
 \le \frac{\prod_{j=1}^{d-1}j!}{s!}z^s
 \le (2\mathrm e z/d)^s . \tag{6}
$$
The first expression integrates the product of densities $j t^{j-1}$ for $1\le j<d$ by successive beta integrals. The second uses $\prod j!\le(d-1)^s$ and $s!\ge(s/\mathrm e)^s$.

Take $z=(d-1)(1-\eta)$ and sum over $md^d$ choices. The probability must reach one by (4). Since $d^d\le3^s$ for $d\ge3$ (equivalently $d\le 3^{(d-1)/2}$, by induction), we obtain the left side of (U).

For fixed $\eta>0$, some assignment must score at least $1+(d-1)\eta\ge d\eta$. At least $k=\lceil d\eta/2\rceil$ columns must then have matched squared modulus at least $\eta/2$, as fewer would give a sum below $d\eta$. Reveal those columns first, with their rows fixed. Summing over possible subsets, rows and menu entries,
$$
 1\le m {d\choose k}d^k (1-\eta/2)^{k(d-(k+1)/2)} .
$$
The last exponent grows quadratically, and the logarithm of the combinatorial factor is $O(d\log d)$. This proves the claimed fixed-visibility lower order even for small positive $\eta$.

## 2. Haar volume of a ball

Consider ordered bases modulo the phase of each column. Use the metric
$$
 D(P,Q)^2=\frac1d\sum_j (1-\operatorname{tr}(P_j Q_j)).
$$
It is squared ambient Hilbert-Schmidt tuple distance divided by $2d$. Let $v(r)$ be Haar mass of a ball of radius $r$. For $0<r\le1$,
$$
 \tfrac12(r^2/8)^s\le v(r)\le (2\mathrm e r^2)^s. \tag{7}
$$
The upper bound follows from (6) with the identity assignment and $z=dr^2$.

For the lower bound use the coordinate basis as center. For each $1\le j<d$, independently draw a uniform ray in the coordinate tail starting at $j$. Use its representative
$c_j e_j+\sqrt{1-c_j^2}\,w_j$, with $c_j\ge0$ and $w_j$ an independent uniform unit vector in the remaining tail, independent of $c_j$. Let $U_j$ act in the orthonormal pair $e_j,w_j$ as the real rotation with this first column and as identity on the orthogonal complement. The ordered rays of $U=U_1\cdots U_{d-1}$ have Haar law. Indeed, each new ray is drawn uniformly in the orthogonal complement of earlier columns before subsequent factors, which leave it fixed.

For $a=r^2/8$, the event $1-c_j^2\le a$ for all $j$ has probability $a^s$. Conditional on it, the rotations remain independent. Their mean matrices are diagonal by the symmetry of the $w_j$. All diagonal entries lie in $[0,1]$ and each trace deficit is at most $2a$ since $1-c_j\le1-c_j^2$. Thus, with conditional expectations, $d-\operatorname{Re}\operatorname{tr}\mathbb E U\le 2(d-1)a$, by $1-\prod b_j\le\sum (1-b_j)$ on the unit interval. Since $D^2\le\|U-I\|_F^2/d$, the conditional expected squared distance is at most $4a=r^2/2$. Markov's inequality proves (7). The same lower bound on open balls follows by taking radii from below.

## 3. One finite menu works for all separating tests

Fix $0<\delta<1$ and let $r^2=\delta/4$. A maximal $r$-separated family of centers covers by closed radius-$r$ balls. Disjoint open balls of radius $r/2$ and (7) bound the number of centers by $2(128/\delta)^s$. At each center we shall draw bases from Haar measure restricted to the radius-$2r$ ball.

We seek a menu whose convex hull as **ordered** tuples contains every target at visibility $1-\delta$. Identity output maps suffice in this proof. By separation it is enough to dominate the support over noisy targets for every Hermitian tuple $W$ acting by
$$
 g_W(Q)=\sum_j\operatorname{tr}(W_j Q_j).
$$
Subtract the scalar part of each $W_j$, then the average of the resulting matrices from each one. The changes of support are identical on both sides since all effects have trace one and each tuple sums to $I$. We now have $\operatorname{tr} W_j=0$ and $\sum_j W_j=0$. The Haar mean of $g_W$ is zero. If its maximum is zero it vanishes everywhere by continuity and full support. Otherwise scale to maximum one. The desired support is then $1-\delta$.

At one center consider all such tests having **some** maximum $P$ within distance $r$ of the center. No uniqueness is assumed. In the radius-$r$ ball about $P$, phase invariance and simultaneous permutations of the frame and the labels give
$$
 \mathbb E Q_j=\lambda P_j+(1-\lambda)I/d,\qquad
 1-\lambda=\frac d{d-1}\mathbb E D(P,Q)^2\le3\delta/8 .
$$
Indeed the diagonal entries in the target frame are constant off the distinguished index and common across labels, with no off-diagonal entries. Thus $\mathbb E(1-g_W)\le3\delta/8$. The loss is nonnegative, so at least half of that ball has loss at most $3\delta/4$. This ball is contained in the sampling ball. A single sample succeeds for this test with probability at least
$$
 \frac{v(r)}{2v(2r)}\ge p=\tfrac14\,192^{-s},
$$
using (7) and $\mathrm e<3$.

## 4. Uniform control inside the sampling ball

The normalized losses $(1-g_W)/\delta$ of these tests are bounded by $24d^3$ on the entire sampling ball. Here are the details.

* The $d$ cyclic label shifts of $g_W$ at a fixed basis sum to zero. Hence $-(d-1)\le g_W\le1$. Taking eigenvectors of $W_i-W_j$ for the extreme eigenvalues as two columns, completing the basis, and swapping those columns shows that the spectral diameter of $W_i-W_j$ is at most $d$. Its trace is zero, hence its operator norm is at most $d$. Averaging these differences gives $\|W_i\|\le d$.
* For $Q$ in this ball, $D(P,Q)\le3r$. Align phases so matched column inner products are nonnegative. Let $e^{iH}$ carry this chosen frame at $P$ to that at $Q$ with principal angles of the unitary in $[-\pi,\pi]$. Then
$$
 \|H\|^2\le (\pi/2)^2\|e^{iH}-I\|_F^2
 \le (9\pi^2/2) d r^2,
$$
by the scalar chord inequality and $1-|z|\le1-|z|^2$ for $|z|\le1$.
* Along this unitary path from the maximum, the first derivative vanishes at zero and the absolute second derivative is at most $4d^2\|H\|^2$. This follows by moving both commutators onto $W_i$ in each trace and using that the projectors have trace one. The loss is at most $2d^2\|H\|^2$, giving the bound since $9\pi^2/4<24$.

With the uniform norm on the sampling ball these functions lie in a space of dimension at most $d^3+1$. A maximal $1/4$-separated subset has size at most $(1+192d^3)^{d^3+1}$ by comparing volumes of disjoint balls of radius $1/8$ with their containing ball. Its members are actual normalized losses. Choose
$$
 N=4\cdot192^s\left((d^3+1)(1+192d^3)+1\right)
$$
independent draws in the sampling ball. By the union bound, the chance some representative has no draw of normalized loss at most $3/4$ is bounded by $(1+192d^3)^{d^3+1}\exp(-Np)<1$. Thus one list suffices, including for all the tests within $1/4$ of representatives. Empty test classes need no draws.

Choose such a list separately at each center and take the union. Every test has a maximizing basis covered by at least one center. Hence every noisy target is in the convex hull, giving common weights across all its effects. We conclude
$$
 M_d(1-\delta)\le2(128/\delta)^s N\le(2^{23}/\delta)^s .
$$
Indeed $8((d^3+1)(1+192d^3)+1)\le2^{12}d^6\le2^{8s}$ using $d^3\le2^{2s}$ and $s\ge3$, and $128\cdot192<2^{15}$. This proves the right side of (U) by inversion when nontrivial, and gives the fixed-visibility upper order.
