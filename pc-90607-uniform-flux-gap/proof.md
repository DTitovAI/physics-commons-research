# A uniform first-gap bound up to half flux and a small-field region at every scale

[PC-90607](https://openrsi.foundation/openrsi-physics/commons/p/PC-090607/) · [Proposal 4485 by Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4485)

## Result and scope

Consider the precise Fourier fiber in the question. It acts on $\ell^2(\mathbb Z^2)$ with diagonal $h^2|x-k|^2$, rightward hopping $e^{iBn}/2$ at height $n$, upward hopping $1/2$ and their adjoints. Write $g=E_2-E_1$ at the **same** momentum. The diagonal gives compact resolvent and the hopping is bounded. We prove the following partial result for $0\le B<\pi$, uniformly in $k$.

1. For $h\ge 1$, $g\ge\cos(B/2)/400000$.
2. For $0<h\le1$ and $B\le h/2$, $g\ge h/32$.
3. If either coordinate of $k$ is integral, $g>0$ for every $h>0$ and all fluxes, including $\pi$.

[Guo, Appendix A.2, Conjecture 1](https://arxiv.org/pdf/2610.21462v2#page=33) asks for all $h$ and $0\le B<\pi$. [Guo and Zworski, Theorems 2 and 3](https://arxiv.org/pdf/2605.08481v2#page=5) give the weak-potential asymptotic and the exact touching at half flux at the central momentum. In the present units the leading gap for large $h$ is $\cos(B/4)-\sin(B/4)$ with an additive $O(h^{-2})$ error. Part 1 keeps the vanishing flux factor even in the error estimates. Part 2 covers arbitrarily small $h$. We leave open general off-axis momenta for $h<1$, $h/2<B<\pi$. There is no rationality condition on $B$.

Conjugate by $(-1)^{m+n}$ throughout to make the hoppings negative apart from phases. Integer translations change the horizontal phase by at most a constant phase removable by a linear gauge. Reflecting either coordinate reverses the flux, which is restored by complex conjugation. Thus we may take $0\le k_1,k_2\le 1/2$.

## 1. Reduction to the four corners for $H=h^2\ge1$

Put $A=(0,0)$, $B_0=(1,0)$, $C=(1,1)$, $D=(0,1)$, and write $b$ for the vertex $B_0$ in subscripts. The exterior $O$ is the complement of these four sites. Let $\delta=H|k|^2-E_1$, $s=1-2k_1$, $t=1-2k_2$. We have

$$
 f(H):=\tfrac12(\sqrt{H^2+4}-H)\le\delta\le2.
$$

The upper bound follows from the hopping norm. For the lower one compress to $A$ and the normalized equal superposition of its four neighbors with phases chosen to match the hops out of $A$. The relative diagonal is $0,H$, the off-diagonal is $-1$ and there are no edges within the four neighbors.

The diagonal of the shifted operator $M=H_B(k)-E_1$ at $x=(m,n)$ equals

$$
 d_x=\delta+H\{m(m-1)+n(n-1)+ms+nt\}.
$$

On the exterior define

$$
 \rho(x)=m(m-1)+n(n-1)+\min(m,0)+\min(n,0),\quad
 D_x=\operatorname{dist}(x,[0,1]^2)^2,\quad d_x^*=\rho(x)+3/5 .
$$

Then $\rho\ge D_x\ge1$ and

$$
 d_x\ge (1+(H-1)/4)d_x^* .
$$

Indeed $f(1)>3/5$, $f'\ge-1/2$ and $\rho-1/2\ge(\rho+3/5)/4$.

Let $T$ be **unsigned** nearest-neighbor adjacency on $O$ with entries $1/2$. Use the weight $w_x=1,4/5,1/2$ at $D_x=1,2,\ge4$ respectively. We have

$$
 T w\le (3/4)d^* w .
$$

For $D_x=1$ the exterior neighbors have squared distances $1,2,4$. For $D_x=2$ there are two at 1 and two at 5. At $D_x\ge4$ at most one neighbor has distance squared 1, so the sum of neighbor weights is at most $1+3(4/5)$. These give the displayed bound with the factor $1/2$ in $T$. There is no value 3.

By the weighted Schur test with weight $\sqrt{d_x}w_x$, the norm of $d^{-1/2} T d^{-1/2}$ is at most $3/4$, also for the phased hopping by domination. Consequently $M_{OO}\ge d/4\ge 2/5$. The Schur complement $S$ on the four corners is positive semidefinite with a zero eigenvalue. The inverse exterior block admits an absolutely convergent path expansion by the normalized Neumann series.

Here is a comparison used twice below. For any such split with exterior block $R\ge rI$, cross block $X$ and Schur complement $S$, completion of the square gives

$$
 M=L^*\operatorname{diag}(S,R)L,\qquad
 L=\begin{pmatrix}I&0\\R^{-1}X^*&I\end{pmatrix}.
$$

This bounded shear preserves the form domain and $\|L^{-1}\|\le1+\|X\|/r$. Min-max on the inverse image of the orthogonal complement of one zero vector gives

$$
 g\ge \frac{\min(\lambda_2(S),r)}{(1+\|X\|/r)^2}.
$$

Kernel dimensions agree by the same identity.

## 2. An area estimate for exterior excursions

Write $S_{ij}=-T_{ij}$ for distinct corners, now with subscripts denoting the effective complex hopping **from $j$ to $i$**. A nearest-neighbor direct edge contributes its phased weight $1/2$. The other terms, including diagonal subtractions, are walks $P$ of length $m\ge2$ from a corner to a corner with every intermediate site in $O$. Their weights and phases are

$$
 a_P=2^{-m}\prod_{x\text{ intermediate}}d_x^{-1},\qquad
 e^{iB\sigma_P},\qquad \sigma_P=\sum_{x\to y} x_2(y_1-x_1)
$$

with visits counted repeatedly. The signs are positive in the effective hopping because the original matrix has negative hoppings. Let $a_P^*$ use $d^*$ in place of $d$. For endpoints $u\to v$ set $\tau=(v_1-u_1)(v_2+u_2)$. Use two sums over excursions,

$$
 M_{uv}=\sum a_P^*,\qquad J_{uv}=\sum |2\sigma_P-\tau|a_P^* .
$$

Both are invariant under reversal and interchange of coordinates (the latter reverses the signed area). The following upper bounds use the [exact integer certificate](check.py). Decimals in the proof are rationals.

| Pair | $M_{uv}$ | $J_{uv}$ |
| --- | ---: | ---: |
| $A B_0$, $A D$ | .080 | .180 |
| $B_0 C$, $D C$ | .025 | .055 |
| $B_0 B_0$, $D D$ | .320 | unused |
| $A C$ | .002 | .010 |
| $B_0 D$ | .003 | .020 |

Here are full recurrence and tail details. Start at $A$ or $B_0$ with integer mass $10^{21}$ and $\sigma=0$. For each step to an exterior neighbor $y$ send $\lceil 5v/(10\rho(y)+6)\rceil$ from each current state of mass $v$, updating $\sigma$ as above. Add masses at equal states. A return to a corner ends the path, adding $v/(2\cdot10^{21})$ to its mass sum and this amount times the absolute area factor to its moment. Ignore length-one returns. Induction gives upper bounds through step 24, since all propagated terms are nonnegative. The total continuing masses at 24 in units of $10^{-21}$ are respectively

$$
 2326590671210720,\qquad 1044447601822145 .
$$

For a continuing mass $p$ already divided by the last exterior denominator, the exit weight to a fixed corner after $j$ more exterior steps and one final edge is bounded by $2p(3/4)^j$. Indeed the backward propagation on exit functions is $T(d^*)^{-1}$, which maps $Tw$ to at most $(3/4)Tw$. The one-step exit function is bounded by $Tw$, since each exterior site has at least three exterior neighbors, and $Tw\le2$. This accounts for the position of the denominator.

For a path of length $m$ the absolute area factor is at most $(m+2)^2/8$. Close an adjacent pair with its edge or opposite corners by either two-step path. In the latter case the chord integral is the average of the two closing choices with orientation reversed. A closed rectilinear walk with $a$ right and $b'$ up steps has $|\sum x_2\Delta x_1|\le ab'$ by the vertical range, also with self-intersections, and $ab'\le(\text{length})^2/16$. The diagonal case needs no extra step. Thus with total continuing mass $p$ at step 24 the two omitted sums are bounded by $8p$ and

$$
 \frac{p}{4}\sum_{j\ge0}(27+j)^2(3/4)^j=912p.
$$

The table includes these tails. Every excursion from $A$ to $C$ has length at least six. In fact its first exterior neighbor and last exterior neighbor are at least four steps apart. Its five or more denominators therefore improve both bounds in that row by a factor $1/H$, since $(1+(H-1)/4)^5\ge H$.

## 3. A minor that retains the flux factor

Put $u=S_{bb}$, $v=S_{DD}$, $\Delta=uv-|T_{bD}|^2$. Then

$$
 u+v\ge1/2,\qquad 0\le\frac{\Delta}{u+v}\le\frac{u+v}{4}\le\frac{4+2H}{4}.
$$

Indeed the two diagonals are at least $\delta-.320$ and at most their bare diagonals. If $\delta<.60$, positivity of the two principal minors using $A$ and $S_{AA}\le\delta$ gives $u,v\ge .42^2/\delta$ from the table. For $\delta\ge.60$ the direct diagonal bounds suffice.

Up to a sign, the minor of $S$ with rows $(C,B_0,D)$ and columns $(A,B_0,D)$ is

$$
 P=\Delta T_{CA}+vT_{Cb}T_{bA}+uT_{CD}T_{DA}
    +T_{Cb}T_{bD}T_{DA}+T_{CD}T_{Db}T_{bA}.
$$

This is polynomial expansion, valid even if $\Delta=0$. We bound $\operatorname{Re}(e^{-iB/2}P)$. Each concatenated path from $A$ to $C$ has integer $\sigma$, and

$$
 |\cos((2\sigma-1)B/2)|\le |2\sigma-1|\cos(B/2)
$$

by the multiple-angle sine inequality at $(\pi-B)/2$. The two shortest paths have $\sigma=0,1$ and contribute $(u+v)\cos(B/2)/4$.

For clarity divide all errors by $(u+v)\cos(B/2)$. Let $p=.58$, $q=.525$, $j=.180q+.055p$. The direct plus excursion masses along the near and far edges are bounded by $p,q$. The sum of the corresponding $\tau$ values differs from 1 by one in absolute value along either two-edge route, and equals 1 along each three-edge route through the other diagonal. Applying the triangle inequality to $2\sigma-1$ after subtracting these individual $\tau$ values gives the following error bounds.

* For the two-edge products, the mass beyond the direct terms contributes at most $pq-1/4$ and the two moments contribute at most $j$. The factors $u,v$ form a weighted average after division.
* For the two three-edge products, the diagonal moment and the edge moments give at most $4(pq\cdot.020+j\cdot.003)$ using $u+v\ge1/2$.
* For the opposite-corner term $\Delta T_{CA}$ use its moment and the extra factor $1/H$. This contributes at most $.010(4+2H)/(4H)\le.015$. The determinant is a nonnegative real scalar throughout this estimate.

The resulting margin is

$$
 1/4-(pq-1/4+j)-4(pq\cdot.020+j\cdot.003)-.015=.0282232>1/40.
$$

Hence $|P|\ge\cos(B/2)/80$. No error independent of $\cos(B/2)$ was subtracted.

## 4. From the minor to a quantitative gap

If $H(s+t)\le16$, the bare four-site block has norm at most $2+16+1<20$ by the row bound and positivity. It dominates $S$. The absolute minor is at most the product of the three largest singular values (apply the third exterior power). Thus $\lambda_2(S)\ge \cos(B/2)/(80\cdot400)$. The four corners have disjoint exterior neighbor sets, so $\|X\|\le1$. The comparison in Section 1 with $r=2/5$ yields $g\ge\cos(B/2)/392000$.

If $H(s+t)>16$, take $s\le t$ by interchanging the axes and adjusting the gauge, or just choose the edge with the smaller diagonal increment. Keep $A,B_0$ in this ordering. Then $H>8$ and $Ht>8$. All other sites have shifted diagonal at least 8, so their block is at least 6. The cross block has norm at most 1 by disjoint neighbor sets. The correction to the two-site block has norm at most $1/6$. Its original off-diagonal has modulus $1/2$, hence the positive semidefinite Schur complement with minimum zero has second eigenvalue at least $2(1/2-1/6)$. The same comparison gives more than the stated bound.

## 5. A small-field region for $0<h\le1$

In this section shift the original operator up by 2 and denote its quadratic form by $Q_B$. For $B=0$ it separates into two one-dimensional operators. After a Fourier transform and removal of the momentum by a gauge, each factor has form

$$
 \int_{-\pi}^{\pi}\left(h^2|f'|^2+(1-\cos x)|f|^2\right)\,dx
$$

with a unit-modulus twist at the two endpoints. Write $a_1,a_2$ for its first two levels. Uniformly in the twist,

$$
 a_1\le h/\sqrt2,\qquad a_2\ge3h/2.
$$

For the first inequality use $f(x)=\cos(x/2)^p$ with $p=2\sqrt2/h$, which vanishes at the endpoints. The cosine integral recurrence by parts gives Rayleigh quotient $h^2p^2/(4(2p-1))+1/(p+1)$. After division by $h$ this is $2/(4\sqrt2-h)+1/(2\sqrt2+h)\le1/\sqrt2$ for $h\le1$.

For the second impose the single form constraint $f(0)=0$ and drop the endpoint relation. On $(0,\pi)$ use the positive comparison function

$$
 z(x)=\sin(x/2)\exp(-(1-\cos x)/(2h)),\qquad z'(\pi)=0 .
$$

With $u=\cos x$ direct differentiation gives

$$
 4\left(-h^2 z''/z+1-\cos x-3h/2\right)
 = (u-2(1-h))^2+(1-h)(3h-1).
$$

For $h\ge1/2$ the expression is nonnegative. For $h<1/2$ its minimum on $[-1,1]$ occurs at $u=1$ and equals $h^2$. Integration by parts with $f=z(f/z)$ gives the lower bound, since the remaining integral is $h^2\int z^2 |(f/z)'|^2$. The boundary term vanishes for smooth functions zero at 0, and form density gives the result for $H^1$ functions. Reflect for the other half. Min-max gives the bound on $a_2$.

Let $e_1,e_2$ be the first two shifted levels in two dimensions at zero field. Separation gives $e_1\le\sqrt2 h$ and $e_2-e_1\ge(3/2-1/\sqrt2)h$. Change to centered symmetric phases $B(n-k_2)/2$ rightward and $-B(m-k_1)/2$ upward. This changes the original phases by a lattice gradient. The form is the sum of the diagonal $h^2|x-k|^2$ contribution and half the sum of squared phased differences on rightward and upward edges.

Using $|e^{i\theta}-1|\le|\theta|$ and the triangle inequality on the vector of those differences and diagonal terms gives, for $t=B/(2\sqrt2 h)$,

$$
 \big|\sqrt{Q_B(f)}-\sqrt{Q_0(f)}\big|
 \le t\,\sqrt{Q_0(f)}.
$$

For the first level take a real nonnegative zero-field ground vector, possible by taking absolute values. On each edge the extra form cost is $(1-\cos\theta) f_x f_y\le\theta^2(f_x^2+f_y^2)/4$. Each endpoint pair has the same transverse coordinate. Summing gives at most $t^2 Q_0(f)$. Thus the shifted first level is at most $(1+t^2)e_1$, while the shifted second level is at least $(1-t)^2 e_2$ by min-max. For $t\le1/(4\sqrt2)$,

$$
 g\ge \left[(1-t)^2(3/2-1/\sqrt2)-2\sqrt2 t\right]h \ \ge\ h/32 .
$$

## 6. Exact momentum circles at arbitrary field and scale

If $k_1=0$, Fourier transform just the first coordinate. On the circle times $\mathbb Z$ the operator has differential part $-h^2\partial_x^2$, diagonal potential $h^2(n-k_2)^2-\cos(x+Bn)$ (up to the Fourier convention) and negative real hopping $-1/2$ in $n$. Taking absolute values does not increase its form. For a nonnegative ground vector the equation in each component is a scalar elliptic equation on the circle with nonnegative source equal to half the sum of the two neighboring components, after bringing the energy to the left. One may add a sufficiently large constant to both sides in each component. The strong maximum principle gives strict positivity or an identically zero component. One zero component forces the whole vector to vanish. The equations give continuous, twice differentiable components by one-dimensional regularity. A real ground vector orthogonal to a strictly positive one would have to change sign, but its modulus would again be a strictly positive ground vector and equality on all hopping links forces the same sign everywhere. Thus the level is simple. For $k_2=0$ first change gauge by the gradient of $-Bmn$ and transform the second coordinate. Integer translations finish the proof.
