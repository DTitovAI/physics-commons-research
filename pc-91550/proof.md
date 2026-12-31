# Finite designs for distant-impulse trapping, uniformly in the source distance

## 1. Claims and the open part

In [PC-91550](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91550) the chain has unit springs, nonnegative mass deficits $d_j$ of finite support on $j\ge0$, $\sum d_j\le1/L$, and a unit velocity impulse at $-L$, $L\ge2$. The objective $F_L$ is the sum of squared values at $-L$ of the mass-normalized modes above frequency two. Write $B_L$ for the supremum and $B_{L,K}$ for that with at most $K$ altered sites.

**Theorem.** There is an absolute constant $C$ such that, for every $L\ge2$ and $K\ge1$,
$$
             0\le L(B_L-B_{L,K})\le C/K .                           \tag{1}
$$
In fact any individual design can be replaced by one on at most $K$ of its sites, of the same total deficit, with loss at most $C/(LK)$. There is no range cutoff or minimum separation. The bound is an order estimate with unspecified absolute constant.

Write $C_\infty=\lim_L LB_L$ and $C_K=\lim_L LB_{L,K}$. At the specified budget,
$$
 \sum_{j\ge0}\big[2^j(C_\infty-C_{2^j})\big]^6<\infty,\qquad
                  C_\infty-C_K=o(1/K).                              \tag{2}
$$
If some maximizing continuum measure has finitely many negative levels, $C_\infty-C_K=O(K^{-2})$ even if its support is infinite. In particular for any fixed tolerance one number of sites works uniformly in distance for the scaled energy. Whether **zero** limiting loss is possible for some fixed $K$ remains open.

**Inputs.** [Zhang and Cui, §§1–2](https://raw.githubusercontent.com/DelicateNorman/impulse-trapping-mass-budget/332d2554842cfd1adfaf49a32f4ffa2df0a0f985/proof.md) identify $C_\infty,C_K$ with the unrestricted and $K$-point maxima of the continuum objective below. [Soga, §§1–2](https://raw.githubusercontent.com/gawakkyu0603-bit/physics/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/proof.md) gives a threshold summability theorem used only for (2), and proves finite support at positive dilation derivative. [Issue 15960](https://raw.githubusercontent.com/sultan11th/physics-commons-research/49c0a0e4cd260a78ab98cdf9cef24bdf9b791fc9/pc-91550/proof.md) treats the growth of the budget and finite attainment with at most two levels. [Kuang](https://raw.githubusercontent.com/fykuang02/open-problem/f36676dd714a862afb462332bd825e29d3ca7afc/problems/PC-91550/README.md) bounds the unrestricted objective. The variable here is the number of sites at **fixed** budget. The proof controls coarsening through the threshold itself.

## 2. A common resolvent

Use $h=1/L$, $x=jh$, sampling measure $\ell_h=h\sum_j\delta_{jh}$ and potential measure $a=4\sum_j(d_j/h)\delta_{jh}$, of mass at most four. Use the continuous piecewise linear interpolants on the grid. The scalar product for the operator uses
$$
                 dm_a=d\ell_h-(h^2/4)\,da ,
$$
so $\ell_h/2\le m_a\le\ell_h$. Include the continuum by setting $h=0$, $d\ell_0=dx$, and taking any nonnegative measure $a$ on $[0,\infty)$ of mass at most four. This $a$ is four times the measure in the first two references. The closed form is
$$
 H_a[f]=\int|f'|^2dx-\int |f|^2 da .
$$
In the continuum take the $H^1$ form domain and on a grid its piecewise linear subspace. Write $\|f\|$ for the Lebesgue $L^2$ norm of the interpolant. It is uniformly equivalent to the grid norm, by integration on a cell (the squared ratio lies between $1/3$ and $1$). The estimate $\|f\|_\infty^2\le\|f\|\|f'\|$ gives $H_a\ge-8$ in $m_a$ norm, and coercivity after a fixed shift. The potential form is compact relative to $H^1$ by local compactness and its small tails. Below zero the spectrum therefore consists of isolated eigenvalues, with possible accumulation only at zero.

Let $J_h(a)$ be the mass of the negative point spectral measure at $-1$, meaning the spectral measure evaluated on $(-\infty,0)$ for the point functional $f\mapsto f(-1)$. In form language the measure $\sigma_a$ is that of $(H_a+25)^{-1/2}\delta_{-1}$ multiplied by $E+25$. For $h=0$, $J_0(a)$ is the sum of $|\psi(-1)|^2$ over the normalized negative modes. On the grid, staggering by $(-1)^j$ changes the spring matrix $D$ into $4I-D$. The form eigenvalues are $(4-\omega^2)/h^2$ with the eigenvectors rescaled by $1/\sqrt h$ from the mass norm. Thus $J_h(a)=L F_L(d)$ exactly.

For $z$ on the imaginary segment $0<|z|\le16$ or on the left semicircle $|z|=16$, put $t=\sqrt{|z|}$ and $\zeta=1-zh^2/4$. Write $u=u_a(z)$ for the resolvent applied to point evaluation at $-1$. It satisfies
$$
 -u''=z u\,\ell_h+\zeta u\,a+\delta_{-1},\qquad
 G_a(z)=u(-1)=\int\frac{d\sigma_a(E)}{E-z}.                           \tag{3}
$$
The distribution equation follows by the grid slope jumps, or weak testing in the continuum. On this contour $|\zeta|\le2$ and
$$
 |H_a[f]-z\|f\|_{m_a}^2|\ge c t^2\|f\|^2,\qquad
             |G_a|\le C/t,\qquad \|u\|^2\le C/t^3 .                   \tag{4}
$$
Letters $c,C$ may change and are absolute. The first inequality follows from the imaginary part or the distance of the arc from $[-8,\infty)$. Applied to $u$ it gives $ct^2\|u\|^2\le |u(-1)|$. On the free left side $\|u\|^2\ge c|u(-1)|^2/t$. Indeed in the continuum the solution is an exponential with decay $\operatorname{Re}\sqrt{-z}$. On the grid its values going left are $u(-1)e^{-j\alpha}$ at distance $jh$, with $\cosh\alpha=1-zh^2/2$ and $\operatorname{Re}\alpha>0$. Here $\operatorname{Re}\alpha\le Cth$ by the expansion at zero and compactness for $th\le2$. Sum the geometric series including the initial node and use the interval norm comparison on that half-line. Combining the inequalities proves (4).

## 3. A random replacement with bounded support size

Fix $0<\delta\le1$. It suffices first to consider finitely supported $a$, also in the continuum. Divide the half-line from left to right into zones. Starting from a left endpoint, stop as soon as the accumulated mass reaches $\max(\delta,1/\ell)$, where $\ell$ is the length since the start. Split atoms to achieve equality. If the decreasing threshold meets the accumulated mass in a gap, stop there, including a possible gap past the last site. If the remainder is at most $\delta$, take one final infinite zone. Each finite zone consumes at least $\delta$ and has positive length. Any split endpoint atom is assigned in the specified fractions.

* A sparse zone has mass at most $\delta$ and length at least $1/\delta$ (possibly infinite). Replace its mass, if positive, by one atom sampled from its normalized measure.
* A dense zone has mass $M=1/\ell\ge\delta$. Subdivide simultaneously by mass at most $\delta$ and length at most $\delta/M^2$, by merging two lists of cuts with atoms split as necessary. There are at most $2\lceil M/\delta\rceil-1\le3M/\delta$ pieces. On each nonempty piece choose at most two of its original sites at random, preserving total mass and first moment **in every draw** and preserving the measure **in expectation**. Such a choice exists by decomposing the original vector of weights as a convex combination of extreme points of the polytope with those two constraints. An extreme point cannot have three positive weights, by linear dependence of the corresponding columns $(1,x)$. Equivalently, perturb the weights both ways along a dependence until one disappears on either side, then recurse with the convex decomposition.

Call the new measure $b$ and put $\Delta=b-a$. Use independent choices, although only the mean will matter. At most $24/\delta+1$ sites are used. The mass and the grid condition are preserved, hence the grid weights still obey the same bounds. The cumulative difference on any initial segment has modulus at most $\delta$, since the ordered pieces have the same mass before and after replacement and each has mass at most $\delta$. This remains true at shared endpoints by ordering split masses from left to right. On any subinterval the discrepancy is at most $2\delta$. In a zone interior only the measures of that zone enter.

## 4. Local derivative control

Write $w=u_b-u_a$ and $u=u_a$. On $(0,\infty)$,
$$
 -w''=zw\,\ell_h+\zeta w\,b+\zeta u\,\Delta .
$$
In a zone $I$ of length $\ell$ and mass $M$, put $p=t+1/\ell+M$, interpreting the inverse infinite length as zero. Use Lebesgue norms on the zone. Uniformly,
$$
 \|u'\|_I\le Cp\|u\|_I,\qquad
 \|w'\|_I\le C(p\|w\|_I+\delta\|u\|_I).                               \tag{5}
$$
On a dense zone when $t\le M$, also
$$
 \sup_I |u|\le C\sqrt M\|u\|_I,\qquad
 \sup_I |w|\le C\sqrt M(\|w\|_I+\delta\|u\|_I/M).                     \tag{6}
$$

To verify these estimates split $I$ into intervals $J$ of length $l$ between $1/(2p)$ and $1/p$, possible since $p\ell\ge1$. On the interior of each, the coefficient measures of $u$ and $w$ in their own equations have total variation at most $t^2(l+h)+2M\le C/l$ since $th\le2$. If $v''=v\chi+\eta$ with $|\chi|(J^\circ)\le C/l$ and $|\eta(J')|\le B$ for all interior subintervals, comparison of the derivative with the secant slope gives
$$
 \|v'\|_{\infty,J}\le C_1 l^{-1}\|v\|_{\infty,J}+B,\qquad
 \|v\|_{\infty,J}\le C_2(l^{-1/2}\|v\|_J+lB).
$$
For the second inequality average around a maximum of $|v|$ over a one-sided interval of length a sufficiently small fixed multiple of $l$ and absorb the term from the first inequality. First apply this with $v=u$, $B=0$. Integrating $u\,d\Delta$ by parts on subintervals now bounds the forcing for $w$ by
$B\le C\delta(\sup_J|u|+\int_J|u'|)\le C\delta l^{-1/2}\|u\|_J$.
These estimates give (5) after squaring and summing, and (6) since $p\le3M$ in that case. No lower bound on the distance between sites was used.

## 5. Quadratic error after averaging

For $t\ge\delta$ and either $v=w$ or $v=\bar w$, the key estimate is
$$
 \left|\int u v\,d\Delta\right|
       \le C\big(\delta t\|u\|\|w\|+\delta^2\|u\|^2\big).              \tag{7}
$$

On a sparse zone or a dense zone with $t\ge M$ we have $p\le3t$. Use the zero total discrepancy of the zone and integrate by parts against its cumulative difference, bounded by $\delta$. This costs at most $\delta\int_I |(uv)'|$, which gives the local version of (7) by (5).

On a dense zone with $t<M$, put $U=\|u\|_I$ and $W=\|w\|_I$. The distributional second derivative on the interior satisfies
$$
 |(uv)''|(I^\circ)\le C M^2(UW+U^2).
$$
Indeed each coefficient measure has variation at most $t^2(1/M+h)+2M\le CM$. Use (6) on the terms with $u''$ or $v''$, including the forcing of total variation at most $4M\sup_I|u|$, and (5) on $2u'v'$. On a subpiece of length $l'$ subtract an affine function from $uv$, at no cost by the two preserved moments. The residual in supremum norm is bounded by $l'$ times the variation of its derivative on the piece interior, by comparison to its secant. Zero-length pieces give no error. Multiply by at most $2\delta$ and use $l'\le\delta/M^2$. Summing over disjoint interiors gives $C\delta^2(UW+U^2)$, sufficient since $\delta\le t$. Summation over the zones gives (7).

Testing the difference equation for the $b$ form against $w$ gives
$$
 ct^2\|w\|^2\le|\zeta|\left|\int u\bar w\,d\Delta\right|,
 \qquad t\|w\|\le C\delta\|u\| .
$$
The symmetric bilinear resolvent identity (no conjugation) now reads
$$
 G_b-G_a=\zeta\int u^2d\Delta+\zeta\int u w\,d\Delta .
$$
The first term vanishes in expectation. By (7) and (4), for the whole contour,
$$
 |\mathbf E G_b-G_a|\le
 \begin{cases}
 C/t,&t<\delta,\\
 C\delta^2/t^3,&t\ge\delta .
 \end{cases}                                                           \tag{8}
$$
The averaging takes place after the resolvent expansion. A first-order absolute error estimate alone can incur a logarithm here.

## 6. Integration up to the edge of the band

Orient the boundary of the left half-disk counterclockwise. For $f=1$ or $f_\rho(z)=-z/(\rho^2-z)$ with $\rho>0$,
$$
 -\frac1{2\pi i}\oint f(z)G_a(z)\,dz
       =\int_{E<0}f(E)d\sigma_a(E) .                                  \tag{9}
$$
The integral uses the improper limit along the diameter. In fact (4) at $z=ir^2$ gives $\sigma_a([-r^2,r^2])\le Cr$ for $0<r\le4$ by the imaginary part. There is no atom at zero. This estimate integrates $1+|\log|E||$ near zero, which dominates the absolute contour integral of the scalar kernel there up to a constant. Away from zero use semiboundedness, the separation of the arc, and integrability of $(E+25)^{-1}$. Thus Fubini and the scalar residue formula give (9), also for $b$.

Take $f=1$ and use $|dz|=2t\,dt$ on either half of the diameter. From (8),
$$
 |\mathbf E J_h(b)-J_h(a)|\le C\left(\delta+
                  \delta^2\int_\delta^4 t^{-2}dt+\delta^2\right)
                  \le C'\delta .
$$
At least one realization attains the average or better. For $K\ge32$ use $\delta=32/K$. For smaller $K$ use the uniform bound on $\sigma_a([-8,0))$ and combine all deficits at one original site if any. This proves (1), including the individual-design assertion.

For $0<\delta\le\rho\le1$, the factor $f_\rho$ has modulus at most $\min(1,t^2/\rho^2)$ on the diameter and at most one on the arc. On negative energies it is between zero and one. Equations (8)–(9) give for $h=0$
$$
 J_0(a)-\mathbf E J_0(b)\le
       \int_{E<0}\frac{\rho^2}{\rho^2+|E|}d\sigma_a(E)+C\delta^2/\rho . \tag{10}
$$
Indeed the small part costs $O(\delta^3/\rho^2)$ and the two pieces divided at $t=\rho$ cost $O(\delta^2/\rho)$ together.

## 7. The limiting deficit

For an arbitrary continuum maximizer $a$ of mass at most four, (10) holds with $\mathbf E J_0(b)$ replaced by $C_K$ for $\delta=32/K\le\rho$. To see this, approximate $a$ by finite atomic measures of the same mass converging vaguely. One can take finite partitions of a growing compact interval and collect the tail at its right end. The left-hand objective is continuous by the point-resolvent argument in Zhang and Cui. The same proof applies to the bounded weight on the right of (10), whose only discontinuity on the common spectral range is at zero, of zero spectral mass. Alternatively, on the fixed continuum $H^1$ domain these approximations converge in form norm by the uniform $1/2$-Hölder bound on bounded subsets and the small mass of the tail. Apply (9) and dominated convergence using (4).

Set $\rho_j=2^{-j}$ and
$$
 b_j=\rho_j^{-1}\int_{E<0}\frac{\rho_j^2}{\rho_j^2+|E|}\,d\sigma_a(E).
$$
By [Soga's theorem, part 1](https://raw.githubusercontent.com/gawakkyu0603-bit/physics/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91550/proof.md) (the first threshold assertion), $a_l=2^l\sigma_a([-4^{-l},-4^{-l-1}))$ belongs to $\ell^3$ for $l\ge0$. His measure is taken at zero. Each negative level of ours has the additional factor $e^{-2\sqrt{-E}}$ from the free left tail, so the assertion transfers. We have
$$
 b_j\le C2^{-j}+4\sum_{l\ge0}2^{-|j-l|}a_l ,
$$
by separating $E<-1$ and the dyadic shells. Consequently $\sum_j b_j^3<\infty$. Also $b_0>0$ since a single nonzero atom already gives a positive objective.

Write $K=32\cdot2^n$ and $D_n=2^n(C_\infty-C_K)$. For $0\le j\le n$, (10) implies
$$
 D_n\le 2^{n-j} b_j+C2^{-(n-j)} .                                    \tag{11}
$$
For large $n$ choose the smallest $l$ in $[0,n]$ such that $4^l b_{n-l}\ge1$, possible by $b_0>0$. If $l>0$, use (11) at $j=n-l+1$ to obtain $D_n\le C'2^{-l}$. If $l=0$ the same bound follows from boundedness of $b_n$. For each fixed $j=n-l$ sum over all indices choosing it. Their sixth powers total at most
$$
 C''\sum_{l\ge0:\,4^l b_j\ge1}2^{-6l}\le C'''b_j^3.
$$
This proves (2), using monotonicity between consecutive dyadic counts for the little-oh statement. No moment assumption on the positions was made.

Finally suppose a maximizing $a$ has only finitely many negative levels. Apply the random replacement directly in the continuum. The construction extends to arbitrary measures. On a dense piece with normalized law $P$ and mean $m$, keep its atom at $m$ as the probability of selecting the one-point law there. For $x<m<y$ sample the two-point law with mean $m$ using mixing measure $(y-x)P(dx)P(dy)/D$ where $D=\int_{x<m}(m-x)P(dx)$. Multiplying by its barycentric weights shows the mean law is exactly $P$, including normalization. If $D=0$ use the point mass at $m$. Sparse zones require no finite first moment. For any $f,g\in H^1$,
$$
 \left|\int fg\,d\Delta\right|\le\delta\int |(fg)'|
                   \le2\delta\|f\|_{H^1}\|g\|_{H^1}.
$$
On fixed disjoint contours enclosing all old negative levels away from zero the form resolvent $H^{-1}\to H^1$ is uniformly bounded, by the shifted form equivalence and spectral calculus. A Neumann expansion therefore has a uniform quadratic remainder $O_a(\delta^2)$ at the source after the mean-zero linear term. Integrating on the contours counts the perturbed clusters, which stay negative. Other new negative levels can only help. This yields $C_\infty-C_K=O_a(K^{-2})$.

The random choice proves existence of a deterministic design by averaging. Neither the uniform bound nor the summability statement implies that the limiting gap becomes exactly zero at any finite $K$.

