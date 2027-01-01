# Balanced adsorption with a growing number of neutral sites

Denis Titov (DTitovAI) · [PC-91553](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91553) · Partial result

**Theorem.** There is an absolute finite constant $M$ such that if $1\le k\le T$, $h=T-k$ and $T\ge M h^2$, the maximizers of the critical reward increment among all $k$-sets are exactly the cyclic translates of
$$
                   B=\{\lfloor iT/k\rfloor:0\le i<k\}.
$$
The constant is existential. Combined with [T2, Theorem 1], this gives the same conclusion for $T\ge M'\min(k,T-k)^2$. The original question at general density remains open.

The physical distinction between the two regimes matters. In [T2] the rare objects are attractive, with interaction decaying as $d^{-3/2}$. Here the rare objects are neutral, with a centered inverse interaction of order $d^{-1/2}$. Soga [S] proved the neutral result for each fixed $h$ at sufficiently large period depending on $h$. The new steps are a tangent truncation in **index** distance that works even for colliding holes, and an inverse estimate on a space of zero-sum kernels. All constants below are absolute. Increase $M$ as necessary. The cases $h=0,1$ have one orbit. Assume $h\ge2$.

## 1. Comparison at one spectral parameter

By the marked-contact reduction of Zhang and Cui [Z], the critical increment for the attractive set $A$ is $1/\lambda_A$, where $\lambda_A=\rho(P_{AA})$ and
$$
 P_{ij}=\sum_{n\ge1,\ n\equiv j-i\bmod T}K(n),\quad
 K(n)=4^{-n}\binom{2n}n/(n+1),\qquad
 p(z)=\sum_{n\ge1}K(n)z^n=\frac{1-\sqrt{1-z}}{1+\sqrt{1-z}}.
$$
Indeed marking a subset of rewarded visits gives the unrestricted Dyck partition functions between marks, with positive lengths between successive marks. $P$ is strictly positive and stochastic. Uniformly in $A$,
$$
 0<1-\lambda_A\le C h/T .
 \tag{1}
$$
For the lower estimate on $\lambda_A$ take a positive eigenvector, divide each equation by the corresponding component and average. Group jumps by how many attractive sites they advance in the periodic lift. For a jump of $l$ sites the mean length is $lT/k$ and the geometric mean of the vector ratios is one. Log convexity of the beta interpolation $K(x)=\Gamma(x+1/2)/(\sqrt\pi\Gamma(x+2))$ gives a contribution at least $K(lT/k)$. Sum and use $|K'(x)|\le C x^{-5/2}$ for $x\ge1$, by differentiating its beta integral.

Fix a minimizer $A$, write $\lambda=\lambda_A$ and $H=A^c$. Use the centered inverse of [S],
$$
 G_\mu(d)=T^{-1}\sum_{z^T=1,\ z\ne1} z^{-d}/(\mu-p(z)),\qquad
 G_H(\mu)=(G_\mu(j-i))_{i,j\in H},\quad \lambda\le\mu\le1.
$$
At $\mu=\lambda$, for some strictly positive vector $b$,
$$
 G_H(\lambda)b=\mathbf1,\qquad \mathbf1^t b=T(1-\lambda).
 \tag{2}
$$
In fact extend a right Perron vector by zeros and apply $P-\lambda I$. The result is positive on $H$ and zero elsewhere. Inverting and restricting to $H$ gives (2) after scaling, since the omitted constant mode of the inverse of $\lambda I-P$ is $-\mathbf1\mathbf1^t/[T(1-\lambda)]$.

For a competitor hole set $J$ whose matrix is invertible write
$$
 C_J(\mu)=\mathbf1^t G_J(\mu)^{-1}\mathbf1.
$$
Put $m=T/h,\ \eta=m^{-1/2},\ \theta=\eta\sqrt h=h/\sqrt T$. We show below that, for all $J$ with consecutive gaps in $[m/2,2m]$,
$$
                 C_J(\lambda)\le T(1-\lambda).
 \tag{3}
$$
Unlike $J$, the original minimizing set of holes is not assumed separated in (2).

## 2. Uniform kernel estimates

Write $D=G_\mu(0)$. For $0\le d<T$ integral, with $d_*=\min(d,T-d)$,
$$
 |G_\mu(d)|\le C(1+d_*)^{-1/2},\qquad
 |\partial_\mu G_\mu(d)|\le C[1+\log(T/(1+d_*))],\qquad D=1+o(1).
 \tag{4}
$$
Here and below smallness is uniform as $M$ increases. Indeed for $z=e^{2\pi i j/T}$, $1\le j\le T/2$, $|1-p(z)|\ge c\sqrt{j/T}$, and the perturbation in (1) is at most $C\theta/\sqrt T$. For powers $a=1,2$ the multiplier $(\mu-p)^{-a}$ has size at most $C(T/j)^{a/2}$ and derivative in the continuous index $j$ at most this bound times $C/j$. Sum absolutely through $\min(\lfloor T/2\rfloor,\lfloor T/(1+d_*)\rfloor)$ and by parts in the tail, using the geometric sum bound $CT/d_*$ when $d_*>0$. Conjugacy handles the other half. At one, $(1-p)^{-1}=(1+(1-z)^{-1/2})/2$ off the constant mode. Its Riemann sums tend to one by integrability at zero and the binomial series with a radial limit. Moving to $\mu$ changes the mean by $O((h/T)\log T)=o(1)$.

For a separated $J$, the off-diagonal absolute row and column sums are $O(\theta)$ by (4). Both inverse norms in row and column sum are bounded. The derivative matrix has row sums in absolute value at most $C(h+\log T)$ by summing (4). Hence $|C_J'|\le C h(h+\log T)<T/2$. By minimality $\lambda_{J^c}\ge\lambda$, and (2) for this competitor at its own root gives (3) by strict increase of $C_J(\mu)-T(1-\mu)$.

At the fixed parameter $\lambda$ let $g(y)$ interpolate $G_\lambda(my)$ for $0<y<h$. Use [S, (9)], with $a=(1-\lambda)/(1+\lambda)$, $\beta=1-a^2$ and $d=my$:
$$
 g(y)=\frac1{T(1-\lambda)}+\frac2{(1+\lambda)^2}
 \left[-\frac{2a\beta^{T-1-d}}{1-\beta^T}
 +\frac1\pi\int_0^\infty\frac{\sqrt s}{s+a^2}
       \frac{(1+s)^{-1-d}}{1-(1+s)^{-T}}\,ds\right].
 \tag{5}
$$
This follows by expanding the pole of $(\sqrt{1-z}-a)^{-1}=2a/(\beta-z)+(\sqrt{1-z}+a)^{-1}$ in negative powers and the Stieltjes integral for the second term in positive powers including zero. The isolated constant $1/(1+\lambda)$ in $(\lambda-p)^{-1}$ contributes only on the diagonal before centering.

Uniformly on the part of this interval where $my\ge 1$,
$$
 -g'(y)\asymp\eta y^{-3/2},\qquad
 g''(y)\asymp\eta y^{-5/2},\qquad
 |g(y)|\le C\eta y^{-1/2}\qquad (my\ge1).
 \tag{6}
$$
For the first two bounds, differentiate in $d$ and put $v=\log(1+s)$. The absolute integral for derivative order $r=1,2$ is bounded above by
$C\int_0^\infty v^{r-1/2} e^{-dv}(1+1/(Tv))\,dv\le C d^{-r-1/2}$.
The interval $1/d\le v\le 2/d$ gives a matching lower bound since $a^2 T\le C\theta^2$. The pole derivatives are bounded by $C a^{2r-1}/T$, negligible even at $d=T$ for small $\theta$. Rescale by $m^r$. Integrate the first derivative from an integer nearest $T/2$ using (4) there to get the last estimate.


## 3. Excluding close pairs without constants depending on the hole count

Write the hole positions in units of $m$ as $s_i=i+x_i$, $s_{i+h}=s_i+h$, indices modulo $h$. Let $G(x)$ have diagonal $D$ and entries $g(y)$ at forward index jump $1\le l<h$, $y=s_{i+l}-s_i$. Let $G_0=G(0)$, with row and column sum $d_0=1+o(1)$. When there is an inverse put $C(x)=\mathbf1^tG(x)^{-1}\mathbf1$.

For each $l$ separately replace $g$ below $l/2$ by its tangent at $l/2$. Call the function $g_l$ and the modified matrix $Q$. At all actual separations it is an entrywise minorant by (6). Its off-diagonal entries have absolute value at most $C\eta l^{-1/2}$, so $Q$ is invertible with bounded row and column inverse norms, and $Q^{-1}\mathbf1$ and $Q^{-t}\mathbf1$ have entries $1+o(1)$. From (2), $Qb\le\mathbf1$. Multiply by the positive left test $\mathbf1^tQ^{-1}$ to get
$$
                 T(1-\lambda)\le \mathbf1^t Q^{-1}\mathbf1 .
 \tag{7}
$$
This comparison needs no control of the original inverse at close pairs.

Set $\Delta=Q-G_0$, $B_{il}=g_l(y)-g(l)-g'(l)(y-l)$, $E=\sum_{i,l} B_{il}$. The sum of entries of $\Delta$ equals $E$ by periodicity. On $l/2\le y\le 3l/2$ use the intersection with the physical interval and (6). Outside this range use the accumulated tangent error at $l/2$ or $3l/2$ and convexity. This gives
$$
  B_{il}\ge c\eta l^{-1/2}\min\{(y/l-1)^2,|y/l-1|\},\qquad
  |\Delta_{i,i+l}|^2\le C\eta l^{-1/2} B_{il}.
 \tag{8}
$$
For the linear lower bound outside, the slope has already changed by at least $c\eta l^{-3/2}$ at the relevant endpoint. For the second bound use the derivative locally and bounded size of the truncated kernel elsewhere. Cauchy–Schwarz in each row and column now gives
$\|\Delta\mathbf1\|_2^2+\|\Delta^t\mathbf1\|_2^2\le C\theta E$.
The exact second resolvent identity gives
$$
 \mathbf1^t Q^{-1}\mathbf1
 = C(0)-d_0^{-2} E+d_0^{-2}\mathbf1^t\Delta Q^{-1}\Delta\mathbf1
 = C(0)-d_0^{-2}E+O(\theta E).
 \tag{9}
$$
The inverse has bounded Euclidean norm by its row and column bounds.

For the balanced holes $s_i=\lfloor im\rfloor/m$, all deviations $|y-l|\le 1/m$. There is no truncation and $E\le C\eta h/m^2$ by (6). This configuration is separated. Combining (3), (7), (9) shows that any minimizer satisfies the same upper bound on $E$ with another absolute constant. Taking $l=1$ in (8), since $h/m^2$ is small,
$$
       \epsilon:=\max_i|x_{i+1}-x_i|\le C\sqrt h/m.
 \tag{10}
$$
In particular the true matrix is now untruncated and $C(x)=T(1-\lambda)$.

## 4. A cyclic cancellation estimate

Use cyclic distance $|j|_h$ and $w_a(j)=(1+|j|_h)^{-a}$. Constants in the following estimates are uniform in $h$. Let $\nabla$ be forward difference. For a kernel $v$ of sum zero let $\|v\|_{\mathcal D}$ be the smallest $L$ with
$$
       |v|\le Lw_{3/2},\qquad |\nabla v|\le Lw_{5/2}.
$$
Convolution is unnormalized. We record three estimates.

1. If $u,v$ have this norm at most one, $|u*v|\le C w_2$.
2. For $v$ as above, if $|\nabla^r a|\le w_{1/2+r}$ for $r=0,1,2$, then $|a*v|\le Cw_1$ and $\|a*v\|_{\mathcal D}\le C\sqrt h$.
3. The bound $C w_1(i-j)$ for $\sum_l a_{il}v(l-j)$ needs only $|a_{il}|\le w_{1/2}(i-l)$ and first differences in $l$ bounded by $w_{3/2}(i-l)$. No translation invariance is needed here.

For 1, at distance $d$ large, separate the two balls of radius $d/3$ about the two convolution centers. Near one center subtract the other kernel's central value there. The error is at most $C d^{-5/2}\sum_{l\le d/3} l(1+l)^{-3/2}\le C d^{-2}$. The subtracted term costs at most $C d^{-3/2}d^{-1/2}$ by the zero total sum. Repeat at the other center. Elsewhere use a supremum $C d^{-3/2}$ times a tail $C d^{-1/2}$. Small distances throughout are immediate by absolute sums.

For 3 do the same subtraction only near the center of $v$. The cost is $C d^{-3/2}\sqrt d+C d^{-1/2}d^{-1/2}$. Near the other center use $C d^{-3/2}\sum_{l\le d/3}(1+l)^{-1/2}$, and on the remainder use the supremum of the first kernel times the tail of $v$. This proves also the value bound in 2. For the difference in 2 use 1 on $(\nabla a)*v$, since $\nabla a$ has sum zero. Convolution preserves zero sum here. The bounds $w_1,w_2$ imply the claimed norm by $1+|j|_h\le h$.

Write $R_0=G_0^{-1}$. The off-diagonal part of $G_0$ satisfies the bounds on $a$ in 2 with multiplier $C\eta$ by (6), treating differences crossing the diagonal directly. Thus the Neumann series in that part divided by $D$ converges on $\mathcal D$ with bounded inverse norm for small $\theta$. It follows that $R_0$ and its transpose preserve the estimates of $\mathcal D$ up to a fixed constant. Reflections of kernels cost at most a fixed constant in these estimates.


## 5. Strict mixed sign in the required neighborhood

Throughout the region (10), write $R=G(x)^{-1}$, $r=R\mathbf1$, $l=R^t\mathbf1$, and use subscripts for differentiation in $x$. The entries of $r,l$ are $1+o(1)$. We claim
$$
                 C_{ij}>0 \qquad(i\ne j).
 \tag{11}
$$

Put $U=G(x)-G_0$. Entrywise in the cyclic separation, (6) gives
$$
 |U|\le C\eta\epsilon w_{1/2},\qquad
 |\nabla U|\le C\eta\epsilon w_{3/2}
 \tag{12}
$$
for a difference in either index. Indeed a forward distance $v$ changes from its index distance $j$ by at most $\epsilon j$, and a unit step in it changes by $1+O(\epsilon)$. Apply the mean value theorem to $g'$ on the segment, or use the value bound for a step crossing zero. Consequently $r,l$ differ from $d_0^{-1}\mathbf1$ by $O(\theta\epsilon)$ in sup norm.

Define $v_j=G_j r$, $u_i=G_i^t l$. At $x=0$ these are translates of zero-sum kernels with $\mathcal D$ norm at most $C\eta$. For example $G_j$ has off-center entries in column $j$ equal to $g'$ of the forward distances to $j$, and the row at $j$ subtracts the sum of the outgoing derivatives on a constant vector. At equal spacing the sums cancel. The adjoint swaps incoming and outgoing. Also
$$
 |v_j-v_j^0|\le C\eta\epsilon w_{3/2}(\cdot-j),\qquad
 |u_i-u_i^0|\le C\eta\epsilon w_{3/2}(\cdot-i).
 \tag{13}
$$
Here a superscript zero means evaluation at the regular polygon. The change in each derivative is bounded using $g''$ and the relative distance change, and the center uses summability.

For clarity we give the perturbation details. Below $d=|i-j|_h$ and weights on the right of matrix products use the distance between their free indices, or distance to their indicated center. The elementary bounds
$$
 w_{1/2}* w_{1/2}\le C\sqrt h\, w_{1/2},\qquad
 w_{1/2}* w_{3/2}\le C w_{1/2},\qquad
 w_{3/2}* w_{3/2}\le C w_{3/2}
$$
follow by splitting according to which distance is at least $d/2$ (for the middle bound sum $w_{1/2}$ up to $d/2$ near its center and use its supremum outside). Thus $|R|\le C(I+\eta w_{1/2})$ by the ordinary Neumann series. By §4, $R_0 v_j^0$ is centered at $j$ with $\mathcal D$ norm $O(\eta)$. Estimate 3 there gives $|U R_0 v_j^0|\le C\eta^2\epsilon w_1$. From $R=R_0-R U R_0$,
$$
 |R v_j^0|\le C\eta w_{3/2}+C\eta^2\epsilon(w_1+\eta w_{1/2}\log(2h))
             \le C'\eta w_{3/2}.
$$
Indeed $w_{1/2}*w_1\le C\log(2h)w_{1/2}$ by the same split. In the last inequality use $\eta\sqrt h=\theta$ and $\epsilon\le C\theta^2/\sqrt h$. The transpose estimate holds for $R^t u_i^0$.

Apply §4, estimate 1, to $(u_i^0)^t R_0 v_j^0$. The correction $-(u_i^0)^t R U R_0 v_j^0$ is bounded using the preceding two estimates and $w_{3/2}*w_1\le C w_1$ (the near part costs at most $C(1+d)^{-3/2}\log(2+d)$). Expanding (13), we obtain
$$
 |u_i^t R v_j|
 \le C\left[\eta^2 w_2+\eta^3\epsilon w_1+
 \eta^2\epsilon w_{3/2}+\eta^2\epsilon^2(w_{3/2}+\eta w_{1/2})\right]\!(d).
 \tag{14}
$$
The single errors use the transpose and direct estimates for $R$ on the flat vectors. The double error uses the ordinary absolute inverse bound. Relative to $\eta w_{5/2}(d)$ the right side is at most
$C[\theta+\eta^2\epsilon h^{3/2}+\eta\epsilon h+\eta\epsilon^2 h+\eta^2\epsilon^2 h^2]$, uniformly small by (10).

Finally
$$
 C_{ij}=-l^tG_{ij}r+u_i^t R v_j+u_j^t R v_i.
$$
The first term is at least $c\eta w_{5/2}(d)$ since $G_{ij}$ has exactly the two cross entries $-g''$ at the two directed separations, one of which is at most $2d$. This proves (11).

## 6. Integer crossing and complementation

Compare the minimizing hole lift $s$ with $t_i=s_{i+a}-p/m$ for any index shift $a$ and integer site translation $p$. Both have the same objective (2). Take their componentwise minimum $b'$ and maximum, and put $U'=(s-t)_+$, $V'=(t-s)_+$. The entire rectangle $b'+uU'+vV'$ for $0\le u,v\le1$ satisfies (10): both bounds on consecutive gaps pass to minima and maxima, then to convex combinations. All four corners are feasible after rescaling. If both positive parts are nonzero, integration of (11) against their disjoint supports yields
$$
 C(b')+C(b'+U'+V')>C(s)+C(t)=2T(1-\lambda)
$$
where $C$ on positions means the function of their displacements. This contradicts (3) at the two new corners.

Thus $m(s_{i+a}-s_i)$ takes only the two bracketing integers of its mean $ma$, or just the mean if integral. Otherwise some integer $p$ separates two values strictly. Hence the numbers $ms_i-mi$ have range less than one. Taking their maximum as intercept gives $ms_i=\lfloor mi+\mathrm{intercept}\rfloor$. Its fractional part belongs to the grid generated by $m$ modulo one, so the set is a translate of the floor set with $h$ points. Finally the indicator of $B$ at $j$ is $\lceil(j+1)k/T\rceil-\lceil jk/T\rceil$. Its complement is $\lfloor(j+1)h/T\rfloor-\lfloor jh/T\rfloor$, a translate of the balanced hole word by the same rounding argument. Existence of a minimizer and translation invariance finish the proof.

## References

- [Z] X. Zhang and Z. Cui, [problem and marked-contact reduction, #15693](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md).
- [S] Y. Soga, [fixed-hole argument, #15807](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553/holes.md) and [positional comparison](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553/proof.md).
- F.-Y. Kuang, [uniform sparse attractive regime, #15927](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91553/README.md).
- D. Titov, [#16050](https://github.com/DTitovAI/physics-commons-research/blob/a02607e7466ab9ae3e1c6292c39dfa33cb4d26e9/pc-91553/proof.md) and [T2, #16127](https://github.com/DTitovAI/physics-commons-research/blob/4a8f232349331a24075bddf368d26cbc2e097703/pc-91553-quadratic/proof.md). Only the paired corollary uses the earlier sparse-attraction theorem.

