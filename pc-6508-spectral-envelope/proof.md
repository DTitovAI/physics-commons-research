# A sharp spectral envelope test for planar count rigidity

Denis Titov · Independent researcher · [PC-6508](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6508)

## 1. The question beyond existence

The existence question was answered affirmatively in [Han, #460](https://github.com/OpenRSI-Foundation/physics-commons/issues/460). [My #2319](https://github.com/OpenRSI-Foundation/physics-commons/issues/2319) gives bounded transport and multiscale prediction bounds. Here we ask how little low-frequency power the **displacements** can have while still allowing a count invisible from the exterior. The spectrum below is indexed by the source lattice. It is not the structure factor of the point process.

Write the points of a simple stationary unit-intensity process bijectively as $z+U+D_z$, $z\in\mathbb Z^2$, with bounded common shift $U$ and stationary square-integrable displacements. Let $\Sigma$ be their matrix covariance measure on $[-\pi,\pi)^2$, with Fourier coefficients $\mathbb E[(D_z-\mathbb E D_z)(D_0-\mathbb E D_0)^T]$, using $e^{iz\cdot\xi}$. This is the spectral theorem for commuting shifts, or matrix Herglotz. For $k\ge0$ put
$$
 A_k=\{2^{-k-1}<|\xi|\le2^{-k}\},\qquad
 m_k=\int_{A_k}\hat\xi^T\Sigma(d\xi)\hat\xi,\quad\hat\xi=\xi/|\xi|.
$$

**Theorem.** If $\sum_k(1+4^k m_k)^{-1}=\infty$, the process is number rigid. No ergodicity, density of the spectral measure, displacement cap or second moment of local counts is required.

Conversely, let $a_k\ge1$ be finite with $1/c\le a_{k+1}/a_k\le c$ eventually for some $1\le c<4$. Among processes admitting a stationary matching with
$$
             (\operatorname{tr}\Sigma)(A_k)=O(4^{-k}a_k),                 \tag{1}
$$
**all** are number rigid if and only if $\sum_k 1/a_k=\infty$. In the convergent case there is a nonrigid example even with bounded displacements, positive minimum separation and finite covering radius. Thus the class threshold for $a_k=(k+1)^\beta,\ \beta\ge0$ is $\beta=1$, with rigidity at equality. The statement is about guarantees for a class. Convergence alone does not decide a given process.

## 2. Exterior prediction from separated frequency bands

Choose a real even Schwartz function $f$ on the plane with $f(0)=1$ and smooth Fourier transform supported strictly inside $1/2<|\xi|<1$. Use the transform with phase $-ix\cdot\xi$. For $R=2^k$ let $f_R(x)=f(x/R)$. We first show in $L^1$
$$
 \sum_{x\in P} f_R(x)-\sum_z f_R(z)
 = L_k+o(1),\qquad L_k=\sum_z\nabla f_R(z)\cdot(D_z-\mathbb E D_z).             \tag{2}
$$
The random point sum converges absolutely almost surely by intensity. The common shift and the mean cancel from the linear term by oddness.

Indeed, use the integral second-order remainder of Taylor expansion. On $|D_z|>B$ its total expected absolute value is at most
$C\mathbb E[(1+|D_0|^2)1_{|D_0|>B}]$
uniformly for $R\ge1$. To see this, absorb bounded $U$ into the constant in the Schwartz bound for the Hessian. At interpolation fraction $s$ use the common law of $D_z$ and
$\sup_y\sum_z R^{-2}(1+|z+y|/R)^{-5}<\infty$
with $y=sD_0$ inside the integral. On $|D_z|\le B$, replacing the Hessian by its value at $z$ costs $O_B(R^{-1})$ after summing by the same bound for the third derivatives. The remaining terms are bounded factors depending on $U$ times sums
$$
 R^{-2}\sum_z(\partial_{ij} f)(z/R)\,G(D_z),
$$
with bounded truncated $G$. These tend to zero in $L^2$. In the spectral representation the multiplier is uniformly bounded, tends to zero off the origin by differencing along a nonconstant character, and tends to $\int\partial_{ij}f=0$ at zero. Dominated convergence applies including invariant components. First let $R$ grow, then $B$ grow. This proves (2).

By Poisson summation the sampled gradient has transform $i R^2 \xi\,\widehat f(R\xi)$ on the torus (up to the immaterial overall sign for the opposite character). No alias meets the support. The $L_k$ are therefore orthogonal in $L^2$ and
$$
 \mathbb E L_k^2\le C 4^k m_k .
$$
Take a finite block starting at $K$, ending when the sum of $w_k=(1+4^k m_k)^{-1}$ reaches at least $K$. Average (2) with weights proportional to $w_k$. The linear part has variance at most $C/K$, and the remainders vanish in $L^1$. Denote the averaged function by $F_K$. On any fixed bounded Borel set $B$ it tends uniformly to one. Therefore
$$
 \sum_z F_K(z)-\sum_{x\in P\cap B^c}F_K(x)\longrightarrow N(B)
 \quad\text{in }L^1,
$$
using intensity for the error on $B$. The limit admits an exterior-measurable version. This proves the first assertion and the divergent implication in (1).

A covariance-only corollary is rigidity for $\|\operatorname{Cov}(D_h,D_0)\|\lesssim(1+|h|)^{-2}$. Indeed the absolute covariance sum for $L_k$ is at most $C\sum_h(1+|h|/R)^{-4}/(1+|h|^2)=O(1+k)$ by Schwartz decay and the lattice convolution bound. Use the same averaging with weights $1/(1+k)$. An invariant random translation can be subtracted before this covariance test since it contributes nothing to $L_k$.

## 3. The converse needs transport with vanishing spatial sum

Suppose $\sum 1/a_k<\infty$. We first work on an auxiliary unit grid, later replaced by large cells. Write $\partial_j F(z)=F(z)-F(z-e_j)$ and $\operatorname{div}F=\sum_j\partial_j F_j$. Choose nested grids $G_k$ of mesh $s=2^k$ on $\mathbb Z^2$ by coherent uniform offsets modulo $s$ (independent binary digits in each coordinate). Set
$$
 u_s(i)=s^{-1}(1-|i|/s)_+,\qquad
 \nu_{k,z}(x)=u_s(x_1-z_1)u_s(x_2-z_2),\quad z\in G_k .
$$
These are probability masses of barycenter $z$, with $\nu_{0,z}=\delta_z$.

From $z$ choose its parents $z'\in G_{k+1}$ by linear interpolation in each coordinate independently. An aligned coordinate stays, a midpoint moves to the two neighbors with equal probabilities. Denote the weights by $P_k(z,z')$. For coordinate $j$, let $u_j$ denote the child marginal and $v_j$ the weighted average of the parent marginals. Their masses and first moments agree. Let $h_j(i)=\sum_{l\le i}(u_j(l)-v_j(l))$ and set
$$
 Q_{k,z}(i,j)=(h_1(i)u_2(j),\,v_1(i)h_2(j)).
$$
Then
$$
 \operatorname{div}Q_{k,z}=\nu_{k,z}-\sum_{z'}P_k(z,z')\nu_{k+1,z'},
 \qquad \sum_x Q_{k,z}(x)=0 .
$$
The latter follows by summation by parts from equal first moments. The supports have radius $O(s)$, $\|Q\|_\infty\le C/s$, $\|Q\|_1\le Cs$ and $\|\partial_j Q\|_1\le C$ for either direction, since $\|h\|_\infty\le1$, $\|\partial h\|_1\le2$ and the tent variation is $2/s$.

Independently conditional on the grids use independent scalar marks $Z_{k,z}$ with density $\cos^2(\pi x/2)1_{[-1,1]}(x)$. The stationary vector field
$$
                  V=\sum_k\sqrt{a_k}\sum_{z\in G_k}Z_{k,z}Q_{k,z}
$$
is uniformly bounded by finite overlap and $\sum_k\sqrt{a_k}/2^k<\infty$. Its trace spectral measure satisfies (1) on the auxiliary grid. Indeed the $k$th level has spectral density with respect to normalized torus measure
$$
 \operatorname{Var}(Z)\,a_k s^{-2}\,\mathbb E_{\rm type}|\widehat Q_{k,0}(\xi)|^2.
$$
Here the kernel is recentered at a grid point and the type averages the four possible alignments with its parent grid. This follows by expanding the covariance, retaining identical marks only, and averaging the grid offset. Different levels are orthogonal even though the grids are nested. The zero spatial sum and support bound give $|\widehat Q|\le Cs^2|\xi|$. A first difference along the largest coordinate gives $|\widehat Q|\le C/|\xi|$. Thus on $A_l$ the summed density is at most $C\sum_k a_k4^{-|l-k|}\le C'a_l$ by the ratio hypothesis, proving (1) for $V$.

## 4. A charge with positive overlap

Propagate the probability mass at the auxiliary origin up the grids, starting with $b_{0,z}=1_{\{z=0\}}$ and $b_{k+1}=b_k P_k$. Translate the marks by $\delta_{k,z}=b_{k,z}/\sqrt{a_k}$ without wrapping. Then
$$
 \sum_{k,z}\delta_{k,z}^2\le\sum_k1/a_k<\infty,\quad 0\le\delta_{k,z}\le1 .
$$
The original and translated product laws have positive common mass. Indeed the affinity of a one-coordinate translate is the inner product of two translates of the square root of the density. It is positive for shifts through one and at least $1-C\delta^2$ by the $L^2$ translation bound for a function with square-integrable derivative (the cosine extended by zero is continuous). Thus finite products of the affinities are bounded away from zero for each grid. For finite coordinates, total variation distance is at most $\sqrt{1-\text{affinity}^2}$ by Cauchy–Schwarz on the square roots. The same strict bound holds for the infinite laws by approximation of events by cylinders under their sum. Equivalently, the minimum of the two densities with respect to their sum has positive integral. Consequently two samples with the **original** law can be coupled to differ by exactly this translation with positive probability. Use the common part of the translated and original law and translate the first component back. This can be done conditionally on the grid, for instance taking densities as limits of finite-coordinate density martingales relative to the sum law.

On this event the flow difference has divergence $\delta_0$ by telescoping, since $\sum_z b_{k,z}\nu_{k,z}$ has supremum at most $4^{-k}$. Uniform convergence justifies taking differences.

## 5. Integer realization preserving the spectrum

We give the details because an arbitrary integer realization could add low-frequency power. Start with the circle rounding used in [the earlier bounded construction, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/20cd4d00cf2f8754ef1e522dc742c3a17e874be2/pc-6508-planar-counts/construction.md).

Choose circle edge values $\eta$ with $\operatorname{div}\eta=-\operatorname{div}V\bmod1$. Conditional on $V$, use independent Haar vertical values and an independent Haar horizontal seed at column zero on each row, then solve the horizontal difference equation in both directions. Conditional on all vertical values, changing the initial column only translates independent row seeds. Thus this conditional law is translation covariant. In representatives in $[0,1)$ the horizontal entries on distinct rows are independent in pairs conditional on $V$. For distinct columns of one row their difference modulo one contains a fresh uniform vertical value, and one horizontal value is uniform independently of the vertical array. They too are independent in pairs. Each horizontal value is independent of any vertical value. Thus the centered trace spectrum of $\eta$ is flat. In the coupling of §4 take identical seeds and vertical values, so the two $\eta$ coincide on the translation event.

Put $F=V+\eta$. Since $\operatorname{div} F$ is integral, a circle potential $b$ exists with $(\partial_2 b,-\partial_1 b)=F\bmod1$. Integrate along lattice paths from a uniform starting value. Equality of mixed differences gives path independence around every unit square and hence every finite closed walk. The uniform seed ensures translation covariance. Take representatives in $[0,1)$ and define
$$
 G=F-(\partial_2 b,-\partial_1 b).
$$
Then $G$ is bounded, integral and has the same divergence as $F$. It satisfies (1) since a first difference of any stationary $L^2$ field has trace mass $O(4^{-k})$ on $A_k$ by its Fourier multiplier. Throughout, sums of finitely many fields preserve an upper envelope by the $L^2$ triangle inequality for their spectral projections. No independence of the summands is needed.

Take a power of two $M$ so large that $M^2>8\|G\|_\infty+8$, with a deterministic bound used on the right. At every coarse site $z$ use a square cell of side $M$ centered at $Mz$ with $M^2$ unit lattice sources at offsets $r-\frac{M-1}{2}(1,1)$, $r\in\{0,\ldots,M-1\}^2$. Across the edge from $z$ to $z+e_j$ move $G_j(z)$ labels **towards** $z$ (reverse for negative signs). Only the original sources of each cell are used, in a fixed order for each outgoing direction. Keep the others. This is feasible because at most $4\|G\|_\infty$ labels leave any cell. The target count is $M^2+\operatorname{div}F(z)$.

For each allowable count place a deterministic pattern of exactly that many distinct slots in the open central half-square with sum of offsets zero. Use opposite pairs and the center for odd counts. Assign incoming and retained labels in a deterministic translation-covariant order. There are finitely many patterns and all cells are occupied, giving separation, covering and bounded displacement. The unlabeled configuration depends only on the counts. Thus in the coupling it agrees outside cell zero and differs in count there by one with positive probability. A final common independent uniform translation in $[0,M)^2$ gives joint stationarity under planar translations, unit intensity by expected cell count, and a uniform unit-lattice shift. A deterministic disk containing all translates of cell zero witnesses nonrigidity.

## 6. The spectrum of the actual matched labels

Let $D_{z,r}$ be the displacement of a source in coarse cell $z$ at label $r$ before the final translation. Let $B_j(z)$ be the signed sum of destination offsets of the labels crossing the edge $(z,z+e_j)$, with sign positive for travel towards $z$. For $S_z=\sum_r D_{z,r}$,
$$
 S_z=\sum_{j=1,2}\left[-M e_j\big(G_j(z)^-+G_j(z-e_j)^+\big)
                 -\partial_j B_j(z)\right],                              \tag{6}
$$
where $x^-=\min(x,0)$ and $x^+=\max(x,0)$. Indeed all source offsets sum to zero, all destination offsets in a cell sum to zero, and outgoing offsets minus incoming offsets give the last term. The first term counts the outgoing center shifts with their actual signs. Since $G_j(z)^-+G_j(z-e_j)^+=G_j(z)-\partial_j(G_j^+)(z)$, this differs from $-MG(z)$ by first differences of bounded stationary fields. Thus (1) holds for $S$.

To pass to fine indices, use the uncentered matrix spectrum $\Gamma_{rr'}$ of the array of cell displacements under cell shifts, with physical coordinates traced, so its Fourier coefficients are $\mathbb E[D_{z,r}\cdot D_{0,r'}]$. Centering changes only a zero atom. The integer part of the final shift of the source lattice is uniform modulo $M$ after subtracting the common half-cell offset, independently of the cell data. The fine trace spectrum off zero is therefore given on a set $A$ by
$$
 \frac1{M^4}\int\sum_{\xi\in A:\ M\xi=\eta\bmod 2\pi}
 \sum_{r,r'} e^{-i\xi\cdot(r-r')}\,\Gamma_{rr'}(d\eta).                  \tag{7}
$$
For verification integrate against $e^{i h\cdot\xi}$. The root sum vanishes unless $h-r+r'$ is a multiple of $M$ in both coordinates. The surviving average is exactly the correlation at displacement $h$ averaged over the $M^2$ origin residues.

For $A=A_k$ with $k$ large the root there is unique if present and $\eta$ belongs to $A_{k-\log_2 M}$. Write the phase vector as the all-ones vector plus a vector of norm $O_M(2^{-k})$. Positivity of the matrix measure bounds (7) by a constant times the spectral mass of $S$ on the coarser shell plus $O_M(4^{-k})$ times the total finite trace mass of $\Gamma$. The fixed index shift is harmless by the ratio bound. This proves (1) for the displacement of the actual stationary bijection and completes the converse.
