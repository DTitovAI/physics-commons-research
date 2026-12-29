# Sharp limitation of the two-vertex transport test

This note concerns **only** the exact reduced conditions (4), (6) in [the routing proof](routing.md). It does not construct a Navier–Stokes flow. In particular, choosing routing levels in this auxiliary problem does not prove that such levels can be chosen for actual solutions.

## Statement

Fix any $S,H,T,\mathcal E>0$ and the incident profile $I(Y)=\mathcal E G'_T(Y)$. For each pair of finite real thresholds $\alpha,\beta$ solve (4), without imposing (6) at first. Define
$$
 A_u(\alpha,\beta)=\int_0^S U(\tau,Y)\,d\tau+\int_0^H C(\tau,Y)\,d\tau
 \quad (Y<\min(\alpha,\beta)),
$$
and define $A_l$ by replacing U by L and taking $Y>\max(\alpha,\beta)$. They do not depend on the selected $Y$ within these respective ranges. Put $M_*=A_l(0,0)=-A_u(0,0)$. Then
$$
 M_*\ge\frac{\mathcal E}{2\pi}\big(\sqrt{S/T}-\arctan\sqrt{S/T}\big)>0 .
$$

**Claim.** For every $0<M<M_*$ there is a pair $\alpha<\beta$ with $(A_u,A_l)=(-M,M)$. There is also one with $\alpha>\beta$. For all the geometric parameters of [the preceding exclusion](geometry.md) satisfying the necessary physical power bound, $0<M=m_0(S+H)<M_*$. Thus the leading transport and circulation conditions allow the required strengths with unequal thresholds even though they exclude equal ones.

## 1. Well-posedness and the two constants

For each finite pair the partial sums of the incident contributions in §6 of the routing note converge pointwise by absolute domination by $\|I\|_\infty\sum_{j\ge0}K^j J1\le\|I\|_\infty$. They give the unique bounded solution. Positivity and the permutation rules bound all the other profiles by the same number.

On $Y<\min(\alpha,\beta)$ the second distributional derivative of the first integrated expression in $Y$ is $U_1-U_0+C-C_0$. This vanishes by (4). The expression is affine, and boundedness on a half-line forces constancy. For $Y>\max(\alpha,\beta)$ the same proof uses $L_1-L_0+C-C_0=0$. Continuity at the finite endpoints follows by integrating the heat kernels over positive times. At $(0,0)$ odd reflection gives the claimed relation and the calculation in §7 of the routing note gives the lower bound without reference to the physical value of $M$.

In fact the limiting interior values of the return are $A_u/(S+H)$ at $-\infty$ and $A_l/(S+H)$ at $+\infty$. Translate the stream variable along any sequence tending to one end. The bounded returning trace has a locally uniformly convergent subsequence, since $H>0$ gives uniform derivative bounds. On compact intervals of the translated coordinate both switches eventually select the same side. Passing to the limit in the Gaussian convolutions by dominated convergence gives $C=P_{H+S}C$ on the whole line. Boundedness forces a constant by differentiation of arbitrarily high convolution powers. The constant is determined by the integrated expression in that region. Hence all subsequences give the same limit. The corresponding outer branch on the interior side has this same limit. The outer branch on the exterior side and the outgoing trace tend to zero at the appropriate ends.

## 2. Continuity and loss of one mean at large shifts

The map $(\alpha,\beta)\mapsto(A_u,A_l)$ is continuous. Indeed use the same subsequence compactness of the returning trace for any convergent sequence of finite thresholds. Pointwise convergence away from the finitely many switch points and Gaussian domination pass the equations to the limit, and uniqueness identifies every subsequential limit. Evaluate the expressions well inside the respective half-lines and use dominated convergence in time. This argument also works in translated coordinates if one threshold stays finite while the other tends to infinity, using §6 of the routing note for uniqueness.

In the half-plane $\alpha\le\beta$, if $\alpha\to-\infty$ then $A_u\to0$. Translate by $\alpha$, so the thresholds become $0,\beta-\alpha$ and the incident data tend to zero on compact sets. Pass to a subsequence for the second threshold in $[0,+\infty]$. The only bounded solution of the limiting homogeneous problem is zero, even if that threshold escapes. Evaluate the upper integral at the translated coordinate $-1$. Similarly $A_l\to0$ if $\beta\to+\infty$, by centering at $\beta$ and using $+1$. Hence along any unbounded sequence escaping to infinity in this half-plane some subsequence has at least one mean tending to zero.


## 3. A winding argument

Use the continuous planar map
$$
 F(\alpha,\beta)=
 \left(\frac{A_l-A_u}{2}-M,\;\frac{A_l+A_u}{2}\right)
 \quad(\alpha\le\beta).
$$
On the diagonal $\alpha=\beta=d_0$ the second coordinate has the strict sign of $-d_0$ for $d_0\ne0$. Indeed translate by $d_0$. The even-sum proof in §6 of the routing note applies to the *computed* means, without assuming they are opposite. For $d_0>0$ both the integrated outer sum at zero and the return sum are strictly negative, and for $d_0<0$ they are positive. At $d_0=0$ the first coordinate equals $M_*-M>0$.

On a sufficiently large semicircle in the half-plane, the image misses the entire closed ray $\{(x,0):x\ge0\}$. Otherwise a sequence of points escaping to infinity would have opposite means of absolute values at least $M>0$, contradicting §2.

The boundary of the half-disk therefore maps to a loop avoiding zero and crossing the positive ray exactly once, with a change of side. Its winding number about zero has absolute value one. This needs no transversality of the map. Cut the argument function along the positive ray. Traversing the loop from just after to just before that single crossing yields limiting arguments differing by $2\pi$ because the imaginary part changes sign there. A loop extending to a disk in the punctured plane would have winding number zero. Thus $F$ vanishes somewhere in the open half-disk, proving the claim for $\alpha<\beta$. The transformation $(\alpha,\beta)\mapsto(-\alpha,-\beta)$, with negative reflection of the profiles and interchange of U and L, proves the other order since the incident data are odd.

Finally, in the physical comparison (12)–(14) give $M_*/M>4/\pi$ from the independent power bound and the first-pass estimate. The strict inequality required for the winding argument holds. No tuning of $H$ is needed, apart from positivity.

## 4. Consequence

Estimates that are consequences only of the above reduced equations, the two specified interior strengths, and the power and geometry comparison cannot exclude every displacement. An additional necessary condition has to use information discarded in that reduction. A concrete candidate is a relation for the two stream heights from the velocity induced by the entire vorticity distribution. For a path from near F to near R the exact integral of the transverse velocity gives the difference of stream values. To use this at order $\sqrt\epsilon$ one has to control the endpoints at the corresponding connectivity levels and the correction to the velocity over the entire path. Uniform convergence of velocity without a rate is insufficient.

