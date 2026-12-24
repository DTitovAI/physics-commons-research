# 3. Weak-coupling rectangle estimate in every Gibbs state

Use the positive unscaled nearest-neighbor graph Laplacian on $\mathbb Z^3$. Let G be its Green function, $c_F=8/3$ and $a_D=c_F(G(0)-G(D e_1))$. Normalize the real trace of the rectangular holonomy by 3. We claim that uniformly for $T\ge R\ge1$, $b\ge1$,
$$
 |\mu W(R,T)|\le \exp\left\{-\frac{T a_R+R a_T}{b}
 +\frac{C(T+R)}b(T^{-1/8}+b^{-1/32})\right\}.                   \tag{5}
$$
Only the local Gibbs law is required, so this includes every free-box subsequential limit. For such limits the law follows by conditioning in a fixed finite region, since the specification on continuous local functions is continuous in finitely many exterior links.

We use the two-source mechanism of [Hyungyu Kim, technical note, sections 3 and 4](https://github.com/hyungyu-kim-physics/pc-141-wilson-static-pair-release/blob/225049dd5cc8cae71137966579e85f4eae07703d/submission/PC-141-Final-Technical-Note.tex), [submission 6377](https://github.com/OpenRSI-Foundation/physics-commons/issues/6377). The changes here concern rectangular Wilson loops, including both close and widely separated sides, and the control of errors with arbitrary exterior data via (2).

## Network estimates used below

On the transverse cube of radius k in sup norm, let D denote the inverse on the strict interior with zero boundary and F the free inverse extended by zero on constants. At points within radius $k/2$ both kernels are $G(x-y)+O(1/k)$. D has nonnegative entries and each such column has squared norm at most $Ck^2$, by its bounded diagonal and the Dirichlet spectral gap. Also $G(x)\le C/(1+|x|)$. For $d=\delta_0-\delta_r$, $|r|_\infty\le k/2$, let $h=\nabla Fd$ with $\nabla u(ij)=u_i-u_j$ on positive edges. Then
$$
 \nabla^*h=d,\qquad \|h\|_2^2=d^t Fd,\qquad \|h\|_1\le Ck.
$$
Here are details for these estimates (compare Kim (5) and (6)). Integrate the rate-one-per-edge heat kernels, removing the constant for F. Up to time $k^2$ each kernel is bounded by $C(1+t)^{-3/2}$ by separation and the interval sine or cosine modes with eigenvalues $4\sin^2(\pi j/(2m))$, $m=2k$ or $2k+1$, or by the infinite Fourier integral. A path distinguishing the walks hits the boundary. Split at half time, reverse the later half and use the probability $Ct/k^2$ of a hit in the first half from either point by stopping squared displacement. The integrated error is $O(1/k)$ including removal of the constant. The finite nonconstant tails are bounded by $Ck^{-3}\exp(-ct/k^2)$ by the same modes and the infinite tail by $Ct^{-3/2}$. The bound on G away from zero follows by the same half-time argument for displacement at least $|x|/2$ with time split at $|x|^2$.

For the free gradient sum, the two uninvolved factors sum to one. In one dimension the reflecting path kernel is the folding of the line walk by reflection at the two half-integer walls, by the generator on folded functions. The absolute gradient sum is bounded by twice that on the line, which is twice the central mass by symmetry and monotonicity. Monotonicity follows by the heat equation for successive differences on the nonnegative half-line with nonnegative off-diagonal rates and nonnegative initial differences. Thus the integrand up to $k^2$ is at most $C/\sqrt{1+t}$. Beyond that time each j-th cosine mode contributes at most $C(j/k)e^{-c j^2 t/k^2}$ to the gradient sum. Integration proves the last estimate.

## A conditional step

In one layer leave the forward links $V_i$ at strict interior transverse sites free, pinning the rest. Write $A_{ij},B_{ij}$ for the frozen bottom and top edges. Center the cube at a tested link. In bottom coordinate-tree frames all $A_{ij}$ differ from 1 by at most $Ck\delta$, where $\delta$ is the largest chord of any bottom square or any square joining the layers inside this cube. Indeed appending the edge and restoring coordinate order uses $O(k)$ plaquette swaps. These frame choices preserve operator norms.

Write $\mathbb E_*$ for conditional expectation and S for the real score, the left derivatives of the log density along $iT_a$ at all free sites, using a trace-orthonormal basis of traceless Hermitian generators. Then
$$
 \mathbb E_*SS^t\preceq b(D^{-1}+m I)\otimes I_8,\qquad
 m=C k\mathbb E_*\delta.
$$
To check, take a Hermitian traceless test field X vanishing at the rim and differentiate twice along the corresponding one-parameter left action. Haar integration by parts identifies the mean square score with the expected negative second derivative. With $Q=V_i B_{ij}V_j^* A_{ij}^*$, $Y_j=A_{ij} X_j A_{ij}^*$, the contribution divided by b is
$\operatorname{ReTr}[(X_i^2+Y_j^2-2Y_j X_i)Q]$.
The Hermitian part costs at most $\|X_i-Y_j\|^2$ since the Hermitian part of Q is bounded above by 1. The commutator is traceless and costs at most $C\delta(\|X_i\|^2+\|X_j\|^2)$. Replacing $Y_j$ by $X_j$ in the square costs at most $Ck\delta$ times the same sum. Each site has bounded degree.

Test $U=V_0\otimes\overline{V_r}$, or just $U=V_0$ in the single case. For a unit input v set $w=\mathbb E_*Uv$. Let J consist of the mean derivative columns of $Uv$, equal to the source generators acting on w and zero elsewhere. With $P=D\otimes I_8$, expansion of the mean squared norm of $Uv-w+b^{-1}JPS$ and $\mathbb E_*[(Uv-w)S^t]=-J$ gives
$$
 1-\|w\|^2\ge b^{-1}\{\operatorname{Tr}(JPJ^*)-m\operatorname{Tr}(JP^2J^*)\}.
$$
Put $\mathcal R=d^tDd$ for the pair or $D_{00}$ for a single link. The first trace is at least $c_F\mathcal R\|w\|^2$. Indeed $\sum T_a^2=c_F I$ by unitary invariance and trace, and $\sum T_a\otimes\overline{T_a}\preceq c_F I$ by summing the squares of generator differences. The cross coefficient is $-2D_{0r}\le0$. The second trace is at most $Ck^2\|w\|^2$ by the column bound. Using also unitarity, and expanding $\log(1+x)$ from below for the positive part of the net gain, gives
$$
 \|\mathbb E_* U\|_{\rm op}
 \le \exp\{-c_F\mathcal R/(2b)+C/b^2+Ck^3\mathbb E_*\delta/b\}.   \tag{6}
$$

## Collecting the edges

Set $L=\lfloor\min(T,b^{1/4})\rfloor$, $k=\lfloor L^{1/8}\rfloor$. Bounded k is covered by increasing C in (5), so take $k\ge 20$ and b sufficiently large.

* If $R\le k/2$, leave a pair of tested links at every long step, with the same radius k cube about the first. Spatial connectors stay fixed. The loop is the real matrix element of the product of the paired operators between the two normalized vectorized connectors, each of Hilbert–Schmidt norm one after division by $\sqrt3$. This follows by vectorizing $X\mapsto V_0 X V_r^*$. Each main exponent is $-a_R/b+O(1/(bk))$.
* Otherwise on each of the four sides drop the first and last $2k$ steps from the test, dropping the whole side if it is too short. Leave a separate single-link test of radius $\lfloor k/10\rfloor$ at each remaining step. Parallel facing cubes are separated since each separation exceeds $k/2$. Orthogonal tests near a corner cannot occur together in any plaquette because of the margins. No untested loop link is freed by a test. The normalized trace is bounded by the product of operator norms, with adjoints on reversed steps. The per-step main exponent is $-c_F G(0)/(2b)+O(1/(bk))$.

In either case, conditioned on the other links, the tested arrays are independent, since no plaquette joins distinct arrays. The two parallel links within a paired test are integrated jointly. Since $k^2\le T$ the missing ends in the second case, or the missing short sides in the first case, cost at most $CT/(bk)$. The decay bound on G handles the difference between $a_R,a_T$ and $c_F G(0)$ in the second case. Thus the deterministic terms of (6) have the required sum. For the error, Jensen for the common conditioning bounds the remaining expected exponential by
$$
 \mathbb E\exp\{(Ck^3/b)\sum_{\rm tests}\delta\}.
$$

Group consecutive tests on each side into chunks of length L, allowing a shorter last chunk. There are at most $C(T+R)/L$ chunks. All plaquettes used in one chunk lie in a radius $3L$ box B about its initial point, and each plaquette can occur only a bounded number of times in that chunk since the layer index advances by one. Thus the sum of the maxima there is at most $C\sqrt{L E(B)}\le C\sqrt L(1+E(B))$. Color by side and chunk index modulo $100L$. For a fixed color the radius $18L^2$ buffers are disjoint. Hölder over $N\le400L$ colors multiplies the exponent within each by N. The resulting coefficient $\lambda=CN k^3\sqrt L/b$ is at most $cb$ for sufficiently large b. Apply (2) successively within each color, since the other boxes of that color lie outside the current buffer. As $L^4\le b$, the total log cost after taking the Hölder roots is at most
$$
 C(T+R)k^3/(b\sqrt L)\le C(T+R)/(bk).
$$
This proves (5). In particular the exponent is strictly negative of order $T/b$ for sufficiently large T and b, uniformly in R, because $G(0)-G(e_1)=1/6$ and $G(D e_1)$ decreases with D by the integral in part 4.
