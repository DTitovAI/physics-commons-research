# A scale-dependent contact law for the three-dimensional Wilson energy

**Denis Titov · Independent researcher**  
**PC-141, YM-D4 · Partial result**

## 1. Statement

Work on the isotropic three-dimensional cubic lattice of spacing $a=L^{-K}$, for a fixed integer $L\ge 13$ odd. Write $B=a\beta$, with $B$ in a fixed compact subinterval of $(0,\infty)$. All limits below have $K\to\infty$. The measure is the pure $SU(2)$ Wilson measure with normalized Haar reference and weight
$$
 e^{-\beta S},\qquad S=\sum_p A_p,\qquad
 A_p=1-\tfrac12\operatorname{tr}(U_{\partial p}).
$$
Count every elementary square once. On the infinite lattice the weight specifies the finite conditional distributions with exterior bonds fixed. Use the scalar and the centering of [YM3 I](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_I.tex),
$$
 X(f)=a^{-1}\sum_p f(x_p)(A_p-\mathbb E A_p),
$$
with $x_p$ the face centre. We work directly with the lattice measure. In particular they apply when $(K,\beta)$ are first-passage data with the indicated bounds on $B$. We do not use the tentative reconstruction or short-distance asymptotics.

For an integer $r\ge1$ place coordinate planes at multiples of $r$ in lattice units. Call the bonds **lying in** these planes the walls, and write $\mathcal F_r$ for the information in their holonomies. Put
$$
 X_r(f)=\mathbb E[X(f)\mid\mathcal F_r],\quad
 \rho_r=\frac{9}{2r}-\frac{3}{2r^3},\quad
 Y_r(f)=\frac{B a^{3/2}}{\sqrt{\rho_r}} X_r(f).
 \tag{1}
$$
Thus $X_1=X$ and $\rho_1=3$. These are explicit, local, gauge-invariant insertions. In each cell, hold its wall bonds fixed, include only the plaquettes not on its faces, and differentiate at $t=0$ the log of its Haar integral with exponent
$-\beta\sum A_p+t\sum f(x_p) A_p$. Add the face terms once, centre under the original law and divide by $a$. This prescription also defines the operator on the infinite lattice for compact tests. Its range beyond the support of $f$ is at most $\sqrt3\,ar$.

Set $R=L^{\lfloor\sqrt K\rfloor}$. Use a fixed finite number of levels
$$
 1\le r_1\mid r_2\mid\cdots\mid r_m\mid R,\qquad r_m\le R^{1/4}
 \tag{2}
$$
(the levels may depend on $K$). Use real smooth compact tests on $\mathbb R^3$ or smooth tests on a fixed physical torus. A torus has an even number $N$ of sites on each side, $R\mid N$ and $aN\ge c>0$. For a growing physical torus use compact tests in an embedded patch. In particular $N=2L^{K+j}$ with $j\ge0$ is allowed.

**Theorem 1 (exact separated moments, universal fluctuating part).**

For disjoint compact test supports at distances greater than $2\sqrt3\,aR$,
$$
 \mathbb E\prod_i X_{r_i}(f_i)=\mathbb E\prod_i X(f_i). \tag{3}
$$
This includes mixed levels, repetitions of a level and the insertion of an additional bounded exterior observable as specified below. This is an unscaled identity, also true for $C_c^1$ tests.

For any Gibbs law described above, finite or infinite, there is a common conditioning $\mathcal H$ containing $\mathcal F_R$. Write $Z_i=Y_{r_i}(f_i)-\mathbb E[Y_{r_i}(f_i)\mid\mathcal H]$. For any fixed real vector $t$,
$$
 \mathbb E\left|\mathbb E[e^{i t\cdot Z}\mid\mathcal H]
      -e^{-t^\top M_Kt/2}\right|\longrightarrow0,\qquad
 (M_K)_{ij}=
 \frac{\rho_{\max(r_i,r_j)}}{\sqrt{\rho_{r_i}\rho_{r_j}}}\int f_i f_j .\tag{4}
$$
The conditional covariances differ from $M_K$ by $o(1)$ in $L^1$. No separation is needed in (4). For (4) and the next assertion compact Lipschitz tests suffice.

In particular
$$
 \operatorname{Var} X_r(f)\ \ge\ \frac{\rho_r}{B^2a^3}\left(\int f^2-o(1)\right). \tag{5}
$$
For $f\ne0$, the probability that $X_r(f)$ lies in **any** interval of length $o(\sqrt{\rho_r}\,a^{-3/2})$ goes to zero uniformly in the centre. No deterministic additive renormalization makes these smeared variables tight. This last assertion does not follow from variance divergence alone.

**Theorem 2 (sharpness for almost every fixed label).** Prescribe a sequence of the above periodic tori independently of $b$, of fixed or diverging physical side, and put $\beta=b/a$. Also allow **any** sequence of infinite Gibbs states invariant at each mesh under some finite-index translation subgroup (periods may vary). For Lebesgue-almost every fixed $b>0$, along the whole sequence,
$$
 \mathbb E\left|\mathbb E[Y_{r_i}(f_i)\mid\mathcal H]\right|^2=o(1).
 \tag{6}
$$
Consequently the full vector $Y$ has characteristic function $e^{-t^\top M_Kt/2}+o(1)$. Every fixed joint moment differs by $o(1)$ from the Gaussian moment with covariance $M_K$. The exceptional set can be taken independent of the tests, levels and the choice of periodic Gibbs states. The assertions hold for $C^2$ tests. We do not assert (6) at every label, for an arbitrary moving label $B$ or for arbitrary nonperiodic Gibbs laws.

For example the unprojected covariance in this regime, multiplied by $a^3$, tends to $3b^{-2}\int fh$. For every allowed $r\to\infty$, the corresponding multiplier $ra^3$ gives $(9/2)b^{-2}\int fh$ for the wall insertion. Distinct nested levels share exactly the coarser covariance to leading order. A fixed level followed by one going to infinity gives independent Gaussian limits in (1). The Gaussian laws here concern finite sets of probes. These contact limits vanish between disjoint probes. They do not supply the nonzero separated Schwinger functions requested in D4.

**Theorem 3 (relation to a local Wilson-loop hierarchy).** On the infinite lattice the unscaled $n$-point arrays paired with any Schwartz test flat on the coincidence diagonals change by $O(a^P)$ for every fixed $P$ when the insertions are projected to the walls. This holds even for a common integer step $r$ up to $a^{-1+\epsilon}$ for any fixed $0<\epsilon<1$. One can further replace each projected plaquette by a specified polynomial in normalized Wilson traces on the boundary of its cell with the same all-powers accuracy. Each individual contour has at most $18r+3$ steps. The degree and number of terms are allowed to grow. See Section 8. The quantitative contact law in Theorems 1–2 uses only the smaller range (2).

**First-passage check.** If the scale recursion of YM3 I is $x_0=\beta$, $x_i=L^{-1}x_{i-1}-b_i$, $|b_i|\le B_\sharp$, put $\bar B=LB_\sharp/(L-1)$ and $X_g=L(g^{-2}+B_\sharp)$. Then $|x_i-L^{-i}\beta|\le\bar B(1-L^{-i})$. For every $b\in(g^{-2}+\bar B,X_g-\bar B]$ the label $\beta=b/a$ has $x_i>X_g$ for $i<K$ and $x_K\le X_g$, since $(L-1)\bar B=LB_\sharp$. This simply locates the statements within the reference scaling whenever that recursion is in force. The Wilson estimates need no recursion. 

## 2. Conditional geometry

A plaquette is either on a wall or belongs to one open cell in the sense of having its relative interior inside it. Every non-wall bond belongs to just one such cell and only occurs in its plaquettes. Conditional on the walls the interiors are independent with the specified finite Wilson laws. For infinite volume this follows by using the Gibbs specification on any finite union of interiors, then conditioning down to the walls. Because the grids are nested, conditioning a fine wall insertion on the coarse walls gives its coarse counterpart. The same argument works when the coarse cells are considered individually.

No $R$-cell has a contribution from two separated probes in (3), even after the smaller cell integrations. Conditional independence thus factors their products given $\mathcal F_R$. The individual conditional means are the same for the original and the projected observables, proving (3). One can multiply both products by any bounded function of the coarse walls and the interiors of cells untouched by the probes. The same proof gives the analogous identity for other local observables projected inside disjoint groups of cells. In particular separated cumulants agree by the moment formula. The construction is gauge invariant by change of interior variables, including when vertex gauges on the walls change.

In a cube of $s$ steps per side, $1\le s\le R$, the non-wall bonds number $3s(s-1)^2$. Gauge-fix, for each interior column, its vertical bonds from height zero up to height $s-1$, leaving the top bond free. The boundary data include every edge tangent to any face. There are $(s-1)^3$ fixed bonds. The number of surviving group variables is
$$
 q_s=3s(s-1)^2-(s-1)^3=2s^3-3s^2+1,\quad
 \frac{3q_s}{2s^3}=3-\rho_s. \tag{7}
$$
The gauge fixing costs no factor. Starting at the roots on the boundary, use the successive tree products as the interior vertex gauges. Haar invariance leaves product Haar on the other transformed edges, and the gauges integrate to one. On a free cube, adjoin a spanning tree of the boundary graph to this forest. This is a spanning tree of the whole cube. Now $q_s^{\,F}=3s(s+1)^2-(s+1)^3+1=2s^3+3s^2$ variables survive.

For later use, in the full tree gauge every remaining group element is within $C s^C\sqrt{S_{\rm all}}$ of the identity, with $S_{\rm all}$ the sum over the cube including its faces. Indeed the fundamental cycle of an edge has length at most the number of vertices plus one. Write it as a coordinate word. Sorting the steps by coordinate and cancelling backtracks fills the loop with at most the squared length in elementary squares. Each interchange stays in the cube since the coordinates being interchanged differ. In the unit quaternion metric $|1-U_{\partial p}|^2=2 A_p$, and products satisfy the triangle bound, including conjugates. On the boundary alone every fundamental cycle is simple and bounds a disk on the cubical sphere with at most $6s^2$ faces. Peeling a disk, or cancelling internal edges along a dual tree, writes its boundary holonomy as a product of conjugates of its face holonomies. Thus the boundary gauge can be chosen using only boundary data, with the analogous bound in terms of the face action alone.

For the linearized problem the tree-gauge curl $D$ sums the signed edge coordinates around each square. The same filling bound with sums gives
$$
 c s^{-C} I\ \le\ D^*D\ \le\ C s^C I.\tag{8}
$$
The lower bound follows by controlling each free coordinate and summing squares. In the fixed-boundary case take variations zero on boundary edges. The resulting Gram matrix is a principal submatrix of the free one, since face rows are zero on the varied coordinates. These facts also cover empty interiors by the empty determinant convention.

## 3. A uniform finite-cell estimate

Here $O(\beta^{-c})$ denotes a power saving with some fixed $c>0$ which can decrease from line to line. Every fixed polynomial in $R$ and $K$ is $\beta^{o(1)}$. Bounds are uniform on compact positive label intervals.

Let $S_s$ be the non-face action conditional on face bonds. Suppose the face action is at most $\beta^{-73/100}$. Then
$$
 \operatorname{Var}(\beta S_s\mid\text{boundary})=\frac32 q_s+O(\beta^{-c}).\tag{9}
$$
The first four absolute moments after conditional centering of $\beta S_s$ are bounded by a polynomial in $R$. For a coarse cell with face action at most $\beta^{-4/5}$, the probability that its non-face action exceeds $\beta^{-3/4}$ is smaller than every inverse power of $\beta$.

Here are details of the uniformity. With the boundary tree fixed, its surviving coordinates $z$ in unit quaternion exponential coordinates have norm at most $R^C\beta^{-73/200}$ up to a constant. All interior coordinates $x$ zero give action at most $C R^C\beta^{-73/100}$. Integrating over an interior product of balls of radius $\beta^{-1}$ gives a conditional partition function at least
$$
 \exp[-C R^C(\beta^{27/100}+\log\beta)] .
$$
For the stronger coarse boundary hypothesis replace $27/100$ by $1/5$. Since Haar mass is one, this proves the coarse tail just asserted and, in the general case, a superpolynomial tail at $S_s>\beta^{-7/10}$. On the retained set the tree bound gives $|x|\le C R^C\beta^{-7/20}$. There
$$
 S_s=Q_z(x)+O(R^C\beta^{-21/20}),\quad
 Q_z(x)=\tfrac12\|D_{\rm int} x+D_{\partial}z\|^2 .
$$
These are the curl rows on the non-face plaquettes only, acting on three real components. Indeed $\exp(x)=1+x+O(|x|^2)$ in quaternions, and one takes half the squared distance of each product from $1$. In these coordinates Haar density relative to its value at zero on each edge is $(\sin |x_e|/|x_e|)^2$, with product $1+O(R^C\beta^{-7/10})$.

For precision, integrate on the coordinate ball of the indicated radius enlarged by a sufficiently large polynomial in $R$ to contain the retained set. The same Taylor bounds, with changed polynomial, apply on the whole ball. By (8) the affine Gaussian with weight $\exp(-\beta Q_z)$ has centre bounded by $C R^C\beta^{-73/200}$ and covariance norm at most $C R^C/\beta$. Its tail outside the ball, including any fixed polynomial moment, is superpolynomially small by the one-dimensional Gaussian tail and a union bound. Thus after normalization on the ball the two densities differ by a relative $O(\beta^{-c})$. Under the Gaussian, $\beta(Q_z-\min Q_z)$ has the law of half a chi-square with $3q_s$ degrees of freedom. Compare moments **after** subtracting the same constant $\beta\min Q_z$ from the two energies. Their pointwise discrepancy on the ball is $O(\beta^{-c})$, the shifted Gaussian moments are polynomial in $R$, and both omitted tails are negligible even with the shift. This proves (9) and polynomial bounds for moments of the shifted energy.

The unshifted minimum can be as large as $C R^C\beta^{27/100}$. Accordingly the polynomial moment bound used below is for the **centred** energy. For uncentred quantities one may always use $S_s\le\beta^{-7/10}$ outside the negligible tail. If the weights of the plaquettes of a cell are samples of a bounded Lipschitz test $f$ and $f_0$ is its value anywhere in the cell, the error in replacing $\beta\sum f A_p$ by $f_0\beta S_s$ on the retained set is at most $C_f a R\beta^{3/10}$. It is $O(\beta^{-c})$ in every fixed conditional $L^p$ by the tail estimate. The same holds after centering.

## 4. Which cells matter and what they remove

Call an $R$-cell good when its face action is at most $\beta^{-4/5}$. This is determined by the walls. For each bounded observation window, the expected physical volume of intersecting bad cells is $O(\beta^{-c})$. To see this on a torus of bounded physical size, a cap of radius $\beta^{-1/2}$ on each bond costs at most $C N^3\log\beta$ in negative log probability under product Haar and has Wilson exponent bounded in magnitude by $C N^3$. Thus $\mathbb E S\le C N^3\log\beta/\beta$ by Jensen under the Wilson law applied to $e^{\beta S}$. For a fixed physical window in a larger or infinite system apply the same argument conditionally on the exterior of a slightly larger cube of $n\asymp 1/a$ steps. The $O(n^2)$ plaquettes crossing the boundary cost at most $2$ each in action, hence the bound on expected action is $C(n^3\log\beta/\beta+n^2)$. A wall square occurs on at most two cells. Multiply these bounds by $2(aR)^3\beta^{4/5}$ to obtain the assertion. No translation invariance of an infinite law is required.

Let $\mathcal H$ consist of the coarse walls and the interiors of the bad cells. Conditioning on it still leaves independent good interiors. In one such cell use $\mathbb E_0$ for expectation at the given coarse boundary. Let $T=\beta S_R$ and $P_r T$ be its expectation given the internal $r$-walls in this cell. All $r$-cell boundaries have action at most $\beta^{-73/100}$ except on an event of superpolynomially small conditional probability. Indeed the total including coarse faces is at most $\beta^{-3/4}+\beta^{-4/5}$ except on that event. Using conditional independence and (9) on the fine cells gives
$$
 \begin{aligned}
 \mathbb E_0\operatorname{Var}_0(T\mid r\text{-walls})
   &=(R/r)^3\,3q_r/2+O(\beta^{-c}),\\
 \operatorname{Var}_0(P_r T)
   &=R^3(\rho_r-\rho_R)+O(\beta^{-c}).
 \end{aligned}\tag{10}
$$
Here one can use $|T|\le C\beta R^3$ for the exceptional wall configurations. For nested grids the mixed covariance is the variance of the coarser projection by the tower property. For weighted energies replace each by the value of its test in the coarse cell times $T$ before projecting. The last estimate in Section 3 and conditional contraction make the error $O(\beta^{-c})$ in these covariance formulas. The fourth moments after conditional centering remain polynomial in $R$. Coarse face terms are already fixed.

In (1) the multiplier on the $\beta$-weighted sum is exactly $a^{3/2}/\sqrt{\rho_r}$. The conditional covariance sums from (10) are Riemann sums for (4), with three errors tending to zero in $L^1$. The discarded term $\rho_R/\sqrt{\rho_{r_i}\rho_{r_j}}$ is $O(R^{-3/4})$, the missing volume tends to zero, and the summed Taylor and discretization errors vanish since $1/\rho_r=O(R^{1/4})$. The sum of conditional absolute third moments of any fixed linear combination of centred normalized cell contributions is at most $C_t a^{3/2} R^C$. Taylor expansion of the individual characteristic functions with remainder bounded by the third absolute moment, followed by multiplication, proves (4). More explicitly the total variance is bounded and the maximum individual variance tends to zero, so replacing the factors $1-v_j/2$ by $\exp(-v_j/2)$ costs $O(\sum v_j^2)=o(1)$.

Total variance gives (5). For the interval assertion, in the single-probe case the conditional distribution functions of $Z$ converge uniformly in probability to the nondegenerate Gaussian distribution function. For example, on every subsequence pass to a further subsequence where the conditional variance converges almost surely and use the same deterministic characteristic-function bounds and continuity of the normal distribution function. Thus even after the $\mathcal H$-measurable shift, the conditional mass of an interval with vanishing normalized length tends to zero in mean, uniformly in its location.

## 5. Thermodynamic curvature on a prescribed sequence

Now work on canonical periodic tori. Define $P_{K,N}(b)=N^{-3}\log Z_N(b/a)$ with normalized Haar, and
$$
 H_{K,N}(b)=b^2 P_{K,N}''(b)=\beta^2 N^{-3}\operatorname{Var}(S).
$$
On any compact positive $b$-interval, uniformly in the allowed sizes,
$$
 H_{K,N}(b)\ge 3-\rho_R-O(\beta^{-c}),\qquad
 P_{K,N}(b)=C_K-3\log b+O(K/R).\tag{11}
$$
For the first assertion use just the conditional variances of good $R$-cells, (9), and the full-torus mean energy bound. The expected fraction of bad cells is at most $C R^3\beta^{-1/5}\log\beta$, independently of $N$.

We give the comparison for the second assertion because a leading pressure equivalent cannot simply be differentiated twice. Denote by $G_D,G_F$ the single-component Gram matrices in (8) for the interior and the free cube of side $R$. With $h$ the normalized Haar density at the origin in the three real coordinates, put
$$
 \mathcal L(G,q)=q\log h+\frac{3q}{2}\log(2\pi/\beta)
                          -\frac32\log\det G .
$$
The log integral for a free cube equals $\mathcal L(G_F,q_R^{\,F})+O(\beta^{-c})$. This is Section 3 with the full tree, every plaquette included and no fixed bonds. In the pinned case with all wall bonds within $\beta^{-2}$ of $1$ the corresponding non-face log integral is $\mathcal L(G_D,q_R)+O(\beta^{-c})$. Indeed after the boundary tree gauge $|z|\le C R^C\beta^{-2}$, so $\beta\min Q_z=O(\beta^{-c})$. The integral estimates follow from the relative density comparison before normalization and the two negligible relative tails. By (8) and interlacing, the difference of the two log determinants is bounded in absolute value by $C R^2\log(2R)$: the dimensions differ by $6R^2-1$, and each deleted eigenvalue in the interlacing bounds costs $O(\log(2R))$.

For a lower bound on $Z_N$ restrict **all** wall bonds to these small balls. There are at most $C N^3/R$ of them, at a log cost $O(N^3\log\beta/R)$, and the wall plaquettes contribute at most $C N^3\beta^{-3}$ to the exponent in absolute value. The remaining integrals factor. For an upper bound retain only squares of disjoint free cubes with disjoint **vertices**, taking $\lfloor N/(R+1)\rfloor^3$ cubes. The omitted energy is nonnegative, and unused bonds integrate to one. The normalized counts differ from $R^{-3}$ by a relative $O(R^{-1}+R/N)$. Both log integrals are $O(R^3 K)$ in magnitude. Hence the pressure equals $R^{-3}\mathcal L(G_D,q_R)+O(K/R)$. Absorb the $b$-independent terms into $C_K$ and use (7) to obtain (11).

Convexity and secants of width $R^{-1/3}$ on a slightly enlarged compact interval give
$$
 |P_{K,N}'(b)+3/b|\le C(R^{-1/3}+K R^{-2/3})\le C'R^{-1/3}.
$$
In particular the mean action per site is $O(1/\beta)$. Integrating $b^2(P''-3/b^2)$ by parts against $1$ on the interval $J$, then using the pointwise lower bound in (11) for the negative part, gives
$$
 \int_J |H_{K,N}(b)-3|\,db\le C_J R^{-1/3}.\tag{12}
$$

## 6. Exponential bounds on small shifts

Write $c_x$ for half the sum of the six face energies of unit cube $x$, so $\sum_x c_x=S$. For any real array $v_x$, the periodic expectation satisfies
$$
 \mathbb E_N\exp\left(\sum_x v_x c_x\right)
 \le \prod_x \big(\mathbb E_N e^{v_x S}\big)^{1/N^3}.
 \tag{13}
$$
Here the cutting planes pass **through sites**. In a fixed direction regard a layer of weights as a letter. Conditional on the two opposite separating planes, the two halves have independent interiors and reflected conditional laws. Weights in each half use its own cubes including the half-face terms on the interfaces, which are fixed when conditioning. A cube sum is invariant in form under reflection. Cauchy–Schwarz therefore bounds the expectation for a word by the geometric mean of those for the two words obtained by copying either half by reflection.

Divide each word expectation by the product, over its letters with multiplicity, of the $1/N$ powers of their constant-word expectations. The same inequality holds for these ratios. Among words on this finite alphabet maximizing the ratio, take one with longest cyclic constant run. A nonconstant one is impossible: put a cut at the end of the run and duplicate the half containing its end. This makes a run at least twice as long, capped at $N$, and the new ratio must still be maximal. The maximum is thus one. Applying this argument successively in three directions gives (13), without requiring a power-of-two side.

For an infinite **periodic Gibbs** law $\nu$ and finite weight support, the left side with $\nu$ in place of $\mathbb E_N$ is bounded by the liminf of the right side along any sequence of allowed $N\to\infty$ at this fixed mesh. We give the argument, adapting the packing step in YM3 I, IV-18-28 and IV-18-38. Let $F=\exp(\sum v_x c_x)$, $M=\|F\|_\infty$, and pack $n\ge c_F N^3$ translated copies into the box, with disjoint cube sets, away from the seam, using translations that are periods of $\nu$. Here $c_F$ may depend on the state and mesh. For fixed $\beta$ the marginal on the positive bonds starting in the box is bounded by $\exp(C\beta N^2)$ times the torus law, by comparing conditional weights and their normalizations. Only $O(N^2)$ bounded plaquette terms differ, including the wrap terms. Apply Jensen to the product of $1+t F_j$ on the copies, for $0<tM\le1/2$. On expanding this product the torus expectation of every product of $k$ copies is bounded by $D_N^k$, where $D_N$ denotes the right side of (13) for one pattern. Hence
$$
 n(t\nu F-t^2M^2)\le C\beta N^2+n\log(1+tD_N).
$$
Let $N$ increase first, then $t$ decrease to zero. Shared fixed bonds cause no problem, since the weights in (13) are assigned to distinct cubes.

Put $d_K=K a^{3/2}R^{1/8}$ and for $K$ large enough on any compact positive label interval set
$$
 J_{K,N}(b)=d_K^{-1}\int_{b-d_K}^{b+d_K}|H_{K,N}(u)-3|\,du.
$$
Use $J_K=J_{K,N_K}$ on prescribed tori. For the infinite lattice use $J_K=\liminf_{j\to\infty} J_{K,2L^{K+j}}$. Fubini on slightly enlarged intervals, (12) and Fatou give $\int_J J_K\le C_J R^{-1/3}$ in both cases. Because $\sum_K K R^{-1/12}<\infty$, on a common full-measure set
$$
 K R^{1/4} J_K(b)\longrightarrow0 .\tag{14}
$$
Take a countable exhaustion of positive labels. Fix one such $b$ throughout the rest of the proof.

For $|\delta|\le d_K$, integrate the pressure second derivative twice to get
$$
 P_{K,N}(b+\delta)-P_{K,N}(b)-\delta P'_{K,N}(b)
 \le \frac{3\delta^2}{2b^2}+C_b|\delta|^3+
 C_b|\delta|d_K J_{K,N}(b).\tag{15}
$$
The constant part comes from $3/u^2$ and the remainder bound is independent of the sign of $\delta$. For a cube term $v_x$ the corresponding shift in (13) is $\delta_x=-a v_x$. The linear term is exactly the torus mean contribution $v_x\mathbb E_N c_x$.

For clarity about centering in infinite volume, at **each fixed sufficiently large** $K$ choose a sequence realizing $J_K(b)$, then a subsequence where $\mathbb E_N c_0$ converges to $m$ (bounded by $C/\beta$ by Section 5). Apply the infinite packing bound to a single weight of either sign and use (15). To identify the linear term one needs a remainder $o(|\delta|)$ at this fixed mesh. We can and do exclude a further null set as follows. The pressure has a limit $P_{K,\infty}$ as $N\to\infty$ at fixed $K,b$: divide the torus into vertex-disjoint cubes of $n$ sites per side and drop seam and remainder plaquettes. The per-site log error is at most $C\beta(1/n+n/N)$ because each dropped square costs at most $2\beta$ in the exponent. Let $N\to\infty$ and then $n\to\infty$ to see that the limsup and liminf agree. This convex limit is differentiable outside a countable set of $b$ for each $K$. Bound the finite derivatives between secants and shrink the secants at such a $b$ to see that $P'_{K,N}(b)\to P'_{K,\infty}(b)$. Thus the one-weight bound with the **limiting pressure** at $b+\delta,b$ gives $\nu c_x=-aP'_{K,\infty}(b)=m$ by taking derivatives from both sides. This holds for every $x$ and every periodic Gibbs state at the mesh. We excluded only countably many more labels. Passing (15) along the chosen sequence in the packing bound is now legitimate with the actual centering.

Let $u_x$ be bounded uniformly, with at most $C a^{-3}$ nonzero entries, and set $\widetilde W(u)=a^{3/2}\beta\sum_x u_x(c_x-\mathbb E c_x)$. In either volume, putting $\delta_x=-b\lambda a^{3/2}u_x$ and summing (15) gives, uniformly for $|\lambda|\le C' R^{1/8}$,
$$
 \log\mathbb E e^{\lambda\widetilde W(u)}
 \le \tfrac32\lambda^2 a^3\sum_x u_x^2+o(1). \tag{16}
$$
Indeed $|\delta_x|\le d_K$ eventually. The total errors are at most $C(a^{3/2}R^{3/8}+K R^{1/4} J_K)$, tending to zero by (14).

For $f\in C^2$ use $u_x=f$ at the cube centre. The induced weight at a face is the average at the two adjacent centres, differing from $f(x_p)$ by at most $C_f a^2$. Let $\eta$ be a nonnegative smooth cube envelope equal to one on a slightly enlarged patch, or identically one on the fixed torus. Put
$$
 W=B a^{3/2}X(f)=a^{3/2}\beta\sum_p f(x_p)(A_p-\mathbb E A_p),\qquad I_f=\int f^2 .
$$
By positivity before centering, $\lambda W$ is bounded above by $\widetilde W(\lambda u+C_f|\lambda|a^2\eta)$ plus $O_f(|\lambda| a^{1/2})$. The latter term allows for twice the weighted envelope mean, using $\mathbb E c_x=O(1/\beta)$. Apply (16) to weights $\operatorname{sign}(\lambda)u+C_f a^2\eta$ and multiplier $|\lambda|$. The Riemann-sum error is $O_f(\lambda^2 a)=o(1)$. Thus
$$
 \log\mathbb E e^{\lambda W}\le \tfrac32\lambda^2 I_f+o(1)
 \qquad (|\lambda|\le C'R^{1/8}). \tag{17}
$$

## 7. Cancelling the correct variance before taking the limit

Projection alone in (17) would lose a factor of order $r$ in the exponent. Instead write $W_r=\mathbb E[W\mid\mathcal F_r]$ and $\lambda=t/\sqrt{\rho_r}$ for any fixed real $t$. We show
$$
 \limsup_{K\to\infty}\log\mathbb E e^{\lambda W_r}\le t^2 I_f/2. \tag{18}
$$

Call an $r$-cell regular if its boundary action is at most $\beta^{-73/100}$. Let $G$ be the event that the irregular $r$-cells intersecting the test patch have total physical volume at most $\beta^{-1/10}$. This event is $\mathcal F_r$-measurable. Its complement has probability at most $\exp(-\beta^{3.1})$ for all sufficiently large $K$. In fact on that complement the action in a slightly larger patch is at least
$$
 \tfrac12 (ar)^{-3}\beta^{-1/10-73/100}
   \ge c_b\beta^{2.17} R^{-3}.
$$
Use the conditional or whole-torus bound from Section 4: the reference Haar integral is at most one, and the inverse partition function for that patch is at most $\exp(C\beta^3\log\beta)$ since its side is of order $\beta$. The negative exponent from the event is of order at least $\beta^{3.17}/R^3$. This also proves the assertion for a bounded fixed torus using the whole action.

Conditionally on the $r$-walls, $W-W_r$ is a sum of independent centred variables $D_j$ from the interiors. On $G$, by Section 3 and (7),
$$
 \sum_{j\ {\rm regular}}\mathbb E[D_j^2\mid\mathcal F_r]
      =(3-\rho_r) I_f+O(\beta^{-c}).
$$
The loss is bounded by the missed physical volume times a constant, the Riemann error and the uniform cell errors. Each regular variance is $O(a^3 R^C)$ and its absolute third moment is $O(a^{9/2}R^C)$. For a centred $D_j$, use $e^x\ge 1+x+x^2/2+x^3/6$ and then $\log(1+v)\ge v-Cv^2$ near zero. The total third-order error is $O(|\lambda|^3a^{3/2}R^C)$ and the summed log errors are $O(a^3 R^C)$, both vanishing. Each irregular interior contributes a nonnegative log moment by Jensen. Uniformly on $G$ this gives
$$
 \log\mathbb E[e^{\lambda(W-W_r)}\mid\mathcal F_r]
       \ge \tfrac12\lambda^2(3-\rho_r) I_f-o(1).
$$
Since $G$ is wall-measurable, (17) gives (18) for the expectation restricted to $G$. On $G^c$, Cauchy–Schwarz and conditional Jensen bound the contribution by
$\mathbb P(G^c)^{1/2}(\mathbb E e^{2\lambda W})^{1/2}=o(1)$, again by (17). This proves (18), including $r=1$.

The inequality $\cosh x\ge 1+x^2/2$, applied to (18) with both signs of $t$, gives
$$
 \limsup_K \mathbb E Y_r(f)^2 \le 2(e^{t^2 I_f/2}-1)/t^2.
$$
Sending $t$ to zero and using (4) with total variance proves (6). Removing the conditionally measurable shift in (4) now gives the asserted joint characteristic functions. For every fixed set of probes, (18) at both signs supplies uniform integrability of products of all fixed orders by Hölder. On any subsequence, extract a further one along which the bounded covariance matrices $M_K$ converge. Characteristic-function convergence and uniform integrability give the stated Gaussian moment comparison there, and hence on the original sequence. This completes the proof.


## 8. Flat tests and a quantitative Wilson-loop representative

For a Schwartz test $\varphi$ of $n$ positions, the unscaled array means
$$
 a^{-n}\sum_{p_1,\ldots,p_n}\varphi(x_{p_1},\ldots,x_{p_n})
 \ \mathbb E\prod_i (A_{p_i}-\mathbb E A_{p_i}). \tag{19}
$$
Use the analogous expression with conditional means of the individual face variables. First take any one grid $r$ with $ar\le a^\epsilon$. The two summands agree whenever no two plaquettes involve the same cell interior, by conditioning. They can differ only if some pair of centres is within $2\sqrt3\,ar$. The same reasoning with a coarsest grid applies to nested levels. On that set, flatness to all orders and Taylor expansion onto the corresponding diagonal give, with $x$ denoting the full tuple,
$$
 |\varphi(x)|\le C_{m,n,\varphi}(ar)^m(1+|x|)^{-3n-2}
$$
for every integer $m\ge0$. The constant uses finitely many Schwartz seminorms, since the shift is bounded. Each product has magnitude at most $2^n$. The sum of $(1+|x|)^{-3n-2}$ over all tuples of plaquette centres is at most $C a^{-3n}$ by lattice counting. Thus the error including the prefactor is $O(a^{-4n+\epsilon m})$. This proves the first claim for every desired power by taking $m$ sufficiently large. The one-point assertion follows directly by centering. This argument does not take a limit in $n$.

Here is a finite loop prescription requiring no assumption on the existence of continuum loops. A wall plaquette is already a loop observable. For an interior plaquette let $F$ be its uncentred conditional mean, an integral ratio with the cell boundary held fixed. On the boundary take a tree of shortest paths from a corner. Its depth is at most $3r$: to reach a point on the surface one keeps a zero coordinate fixed, or first reaches a far face along a coordinate edge and then stays on the face. In the tree gauge the remaining $d=6r^2-1$ link values are the based holonomies $H_j$ of fundamental loops of at most $6r+1$ steps. The function $F$ of these variables is invariant under common conjugation.

Uniformly in the other real variables, vary one value as $H_j\mapsto g H_j$, with $g=\cos\theta+\omega\sin\theta$ and $\omega$ a unit imaginary quaternion. With the other tree-gauge boundary links fixed, this varies only one boundary edge. For complex $\theta$ in $|\operatorname{Im}\theta|\le c_0/\beta$, $\beta\ge1$, the change from the real part of the angle in the exponent is at most $C c_0$. Indeed at most four plaquettes are affected and quaternion products and inverses here are evaluated by analytic continuation of the real formulas. Each changed factor has bounded derivative in a fixed strip, the other factors being unitary. Choose $c_0$ so the weight multiplier $w$ satisfies $|w-1|\le 1/2$. The integrated denominator then has modulus at least half the real denominator, and the numerator is bounded by a fixed multiple of that same real denominator. Hence the ratio is uniformly bounded and holomorphic in the strip.

Define the operator $T_M$ in that variable by convolution with
$$
 k_M(g)=\sum_{n=0}^M(n+1)\frac{\sin((n+1)\theta)}{\sin\theta},
 \qquad M=\left\lceil\beta(1+r^2)(K+1)^2\right\rceil .
$$
Use normalized Haar for $g$ and the value at $gH_j$ in the integral. This has sup operator norm at most $\sum_{n\le M}(n+1)^2$. Changing variables to $gH_j$ shows the result is a polynomial of degree at most $M$ in the real components of $H_j$, since the sine ratio is a degree $n$ polynomial of the scalar component of $g$.

To check the error, let $A(\theta)$ be the average of the shifted $F$ over $\omega$. It is even and periodic. With $a_n=\pi^{-1}\int_0^\pi A(\theta)\cos(n\theta)\,d\theta$, contour shift gives $|a_n|\le C e^{-c n/\beta}$. The radial Haar density $(2/\pi)\sin^2\theta$ gives
$$
 T_M F=\sum_{n=0}^M(n+1)(a_n-a_{n+2}).
$$
The finite sum is $a_0+2\sum_{n=1}^M a_n-M a_{M+1}-(M+1)a_{M+2}$, so its limit is $A(0)=F$. Thus the one-variable error is at most $C(\beta+M+1)^C e^{-c M/\beta}$. Apply the operators in all $d$ variables. Telescope the product minus the identity, bounding earlier operators by their sup norms and applying each one-variable error to the original $F$. The error is at most
$$
 d\,[C(M+1)^3]^d C(\beta+M+1)^C e^{-c M/\beta}=O(a^P)
$$
for every $P$, uniformly on all boundaries. Indeed $\log(M+1)=O(K+1)$ whereas $M/\beta\ge (1+r^2)(K+1)^2$. The product commutes with simultaneous conjugation by centrality of each kernel.

Finally, a simultaneous-conjugation-invariant polynomial in unit quaternions is a polynomial in scalar parts, dot products and scalar triple products of their imaginary parts. For a direct verification, average monomials over a uniformly rotated oriented orthonormal frame. The first axis is uniform on the sphere, the second uniform on its perpendicular circle, the third their cross product. Integrate the second axis first. Odd moments vanish and even moments are sums of pairwise products of the perpendicular projection tensor, by expanding the moment of a linear form (a constant times the corresponding power of its squared projected length) and polarizing. The sphere average of the first axis works identically with the identity tensor. This leaves contractions by Kronecker deltas and alternating tensors. Two alternating tensors reduce to deltas by the determinant formula, leaving only dots and triples. Scalar parts of $H_i$, $H_iH_j$ and $H_iH_jH_k$ recover all these invariants by quaternion multiplication. In fact the scalar part of a product of two is the product of the scalar parts minus the dot product, and that of three is the product of scalar parts minus the three products of a scalar part and the opposite dot product, minus the ordered triple product.

Each scalar part is a half-trace of a single, double or triple concatenated based loop on the wall. This gives the claimed $18r+3$ bound, permitting retracings. Centre each approximant under the same law. The uniform error at most doubles, and the approximants are uniformly bounded for large $K$. Telescoping a fixed product and absorbing the $O(a^{-4n})$ factor in (19) costs only a fixed power, proving Theorem 3. The same supremum error also preserves (4)–(6) on the stated smaller grids for the polynomial replacements, since every scaling and number of terms **in the plaquette sum** for a compact test is polynomial in $1/a$.

## 9. Meaning for YM-D4

On the flat Schwartz space of YM3 I a limit exists for the original array if and only if it exists for the corresponding sequence of wall polynomials, and any such limits agree. The local contours shrink in physical units, but control of a fixed list of Wilson loops would not justify passing through the growing combinations. At the normalization (1) the covariance vanishes across disjoint supports in Theorem 2. At the original normalization the separated signal is unchanged by (3). Its nonzero existence still requires estimates on separated wall data at order one. This work establishes neither that limit nor the identification of a full local continuum hierarchy, Wightman reconstruction or a positive mass gap. See [the audit and comparisons](review.md).
