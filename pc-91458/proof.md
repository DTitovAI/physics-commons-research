# One transition per large stripe count

Denis Titov (DTitovAI) · PC-91458

## Result

Fix any $a>0$. Write $q=e^{-a}$ and use normalized Lebesgue measure on the circle. In the model of [PC-91458](https://github.com/OpenRSI-Foundation/physics-commons/issues/14257), the real, mean-zero control $g$ satisfies $|g|\le 1$ and its response $V$ has Fourier multiplier $k_0=1$, $k_j=a|j|/\sinh(a|j|)$ otherwise. Maximize $V(0)$ subject to $V\ge-b$. Let $m(b)$ count the positive stripes of the optimizer over the entire circle.

**Theorem.** For all sufficiently small $0<b_1<b_2$ one has $m(b_1)\ge m(b_2)$. More precisely, for each sufficiently large integer $m$ there is just one boundary between counts $m$ and $m+1$. At the boundary itself the count is $m$. The threshold for "sufficiently small" may depend on $a$.

The key is uniqueness at a transition, with estimates relative to the difference between two putative transitions. Leading asymptotics alone would allow repeated crossings.

### Inputs and notation

I use the pinned [note of X. Zhang and Z. Cui](https://github.com/DelicateNorman/magnetic-wall-stripes/blob/b9b69e480f4f86bc0dafbaa01926094c1bb67012/proof.pdf), abbreviated ZC. In particular, I use their estimates for the primal optimizer and their transition structure, not any assumption about the direction of a transition. Here are the precise inputs.

* By ZC §§2–4, with the maximum at zero, $g$ is even, unique up to null sets and takes alternating values $\pm1$. As $b\downarrow0$, $m\to\infty$, $b\asymp_a m^2 q^m$ and, writing $g_k=\widehat g(k)$,
  $|g_k|\le C_a(1+m-k)^2 q^{m-k}$ for $1\le k\le m$. Indeed their index $N$ with $c_a B_N\le b<c_a B_{N-1}$, $B_N=2aN^2q^N$ and $c_a=(1-q)^3/32$, differs from $m$ by $O_a(1)$. Use (14) for $k<N$ and $|g_k|\le1$ for the bounded remaining offsets. In particular $m$ stays bounded on compact positive budget ranges, also by §7.
* Call $b$ a transition of order $m$ if $m(b)=m$ and $m+1$ occurs arbitrarily close to $b$. By ZC §7, locally the only counts are the count at the point and possibly one more, with finitely many changes on compact positive intervals. At a transition $W=V+b$ has exactly $m$ distinct real contacts, all double zeros. There is an even dual
  $D=K*\nu-c$, with $g=\operatorname{sign}D$, where $K$ has multipliers $k_j$ and the positive measure $\nu$ has an atom at each contact and a unit atom at zero. The $2m$ switches are simple zeros of $D$, and there is one extra double zero at $0$ or $\pi$.
* The continuations in ZC §7 have periods $2\pi,2ia$. Modulo these periods $W$ has a simple pole at every switch shifted by $ia$ and $D$ has double poles with zero residue at the atom locations shifted by $ia$. The lists of zeros and poles just given are exhaustive by degree.

All estimates below are for fixed $a$. No uniformity as $a\downarrow0$ is needed. We compare only transitions, not arbitrary budgets.

## 1. A common annulus and a phase of degree m

Use $z=e^{it}$ and set $U(z)=W(t-ia)$. For $q<|z|<1$,

$$
 U=b+2a\sum_{k\ge1}\frac{k g_k}{1-q^{2k}}(z^k+q^{2k}z^{-k}).
 \tag{1}
$$

It is zero-free there and has winding $m$ on each centered circle. Indeed $U(q^2/z)=U(z)$ by evenness, and there are $2m$ zeros counted with multiplicity on $|z|=q$ and no other divisor between that circle and its two nearby reciprocal circles. The windings on the latter are opposite.

Set

$$
 G=2\sum_{k\ge1}g_k z^k,\qquad \phi=\tan(\pi G/4),\qquad
 L=\frac{\pi U}{4a m z^m},\quad J=\frac{\phi}{z^m}.
$$

The disk function $\phi$ is a real-coefficient finite Blaschke product of degree $m$, with $\phi(0)=0$. In fact $|\Re G|<1$ by the Poisson formula, and $\Re G=\pm1$ on the arcs. The function $\exp(i\pi G/2)$ is rational with one simple zero or pole at each switch. This follows by inserting $ikg_k=\sum_j [g]_j e^{-iky_j}/(2\pi)$ at the switch angles $y_j$, whose jumps $[g]_j$ alternate between $2$ and $-2$, and summing the logarithms. There are $m$ zeros and $m$ poles. The tangent is a Möbius transform of this rational function, has modulus one on the boundary and no poles on the closed disk. Factoring its disk zeros gives the stated product. On the boundary $g=\operatorname{sign}\Re\phi$ off the switches, which occur exactly at $\phi=\pm i$.

Uniformly on compact subannuli of $q<|z|<1$,

$$
 G/z^m=O(1),\qquad L-J=O(1/m).
 \tag{2}
$$

For the first estimate sum the low-frequency bound with ratio $q/|z|$ and the upper tail with ratio $|z|$. The derivative $z\partial_z(G/z^m)$ is bounded there as well. In (1) the terms left after subtracting $a zG'$ are $O(m^2 q^m)$ there, by the same geometric summation. Finally $\phi=\pi G/4+O(G^3)$.

The functions $L$ are bounded away from zero on each such compact subannulus for large $m$. To see this, take any subsequential analytic limit using (2). It cannot vanish identically. Writing $\phi=\sum f_k z^k$, the boundary modulus and winding give

$$
 \sum |f_k|^2=1,\qquad \sum k|f_k|^2=m
$$

by integration of $\bar\phi z\phi'$. On any fixed radius $r\in(q,1)$, (2) gives $|f_{m-j}|\le C_r r^j$ for $j>0$. Hence the first absolute moment about $m$ of the squared coefficients is uniformly bounded, so some fixed finite band around $m$ contains at least half their squared norm. Local convergence to zero would annihilate that band. Since $L$ is zero-free, Hurwitz's theorem gives the claim. On any such fixed circle $J$ therefore also has winding zero for large $m$. **All $m$ zeros of $\phi$ lie inside that circle.**

Write $R_k=\sum_{\phi(\alpha)=0}\alpha^k$, with multiplicity. These sums are real. On circles outside the zeros,

$$
 J=\sigma\exp\!\left(\sum_{k\ge1}R_k(z^k-z^{-k})/k\right),\qquad \sigma=\pm1 .
 \tag{3}
$$

For every fixed $r\in(q,1)$, $|R_k|\le C_r k r^k$ for all positive $k$ and large $m$. Indeed the negative Laurent coefficients of $\log J$ are $-R_k/k$, and a branch of this logarithm is bounded on the circle by (2), the lower bound and the derivative bound on a neighborhood. Equivalently one can use $zJ'/J$ directly.

For $\phi(e^{it})=e^{i\beta(t)}$ this gives $\beta'=m+2\sum R_k\cos kt=m+O(1)$. In fact $\sigma=1$. On the segment $z\in[q,1]$ the function $U$ is real, has no zero or pole, and $U(q)=W(0)>0$. At $z=1$ the analytic remainder $U-a zG'$ in (1) is $O(m^2q^m)$. Since $zG'=4z\phi'/[\pi(1+\phi^2)]$, the sign of $U(1)$ is $\sigma$ for large $m$. Thus $g$ is positive near zero. The extra double zero of $D$ must be at $\pi$. Otherwise $D(iy)<0$ for small $y>0$ but $D(iy)>0$ just below $y=a$ by the negative double-pole coefficient of the folded sech-squared kernel at $ia$. There is no intervening zero.
## 2. Two exact moment identities

Denote the contact angles together with angle $0$ by $x_i$ ($l=m+1$ points). Put

$$
 S_k=\sum_i e^{ikx_i},\quad X_k=S_k-1,\quad
 H_k=\tfrac12\sum_{j=1}^{2m} e^{iky_j}.
$$

These are real even sequences. Write $d=q^k$ within a coefficient indexed by $k>0$ and put $c_0=[z^0]\log L$. The branch is real on the positive radius. Then

$$
 \log L=c_0+\sum_{k\ge1}
 \frac{2(H_k-dX_k)z^k+2(d^2 H_k-d X_k)z^{-k}}{k(1-d^2)} .
 \tag{4}
$$

For the second identity put $D_*(t)=D(t+ia)$. The product $W D_*$ has just one double pole at $0$ and one double zero at $\pi+ia$. Thus on the real line

$$
 \log|D_*|=\mathrm{const}-2\sum_i\log|2\sin((t-x_i)/2)|
 -\sum_{k\ge1}B_k\cos(kt)/k,\qquad
 B_k=\frac{4[d(H_k+(-1)^k)-d^2S_k]}{1-d^2}.
 \tag{5}
$$

In particular the simple-pole coefficient of $D_*$ vanishes at every $x_i$, giving

$$
 \sum_{j\ne i}\cot((x_i-x_j)/2)=\sum_{k\ge1}B_k\sin(k x_i).
 \tag{6}
$$


Here is a derivation of the expansions to fix the signs and multiplicities. Use

$$
 P(w)=(1-w)\prod_{j\ge1}(1-q^{2j}w)(1-q^{2j}/w).
$$

Since $P(q^2w)=-P(w)/w$, an elliptic divisor in the multiplicative coordinate is represented up to a constant and a monomial by the product of $P(z/w)$ over its zeros $w$ divided by that over its poles. In this case for $U$ the zeros are $qe^{ix_i}$ twice (omit the origin angle) and the poles are $e^{iy_j}$ once. Their product ratio is $q^{2m}$ since all switches occur in reflected pairs. The monomial is $z^{-m}$, making the quotient periodic under $z\mapsto q^2z$. The remaining zero-free elliptic factor is constant. Expand the logarithms, extracting $-z/w$ from $1-z/w$ at the inner zeros. This gives (4). For $D_*$ the poles are all $e^{ix_i}$ twice and the zeros are $qe^{iy_j}$ once and $-q$ twice. The same argument on the real phase circle gives (5). After removing the logarithmic singularity at $x_i$, the derivative of the regular part there is zero, which gives (6).

Multiplying (6) by $\sin(k x_i)$ and summing gives

$$
 (l-k)S_k+\sum_{j=1}^{k-1}S_j S_{k-j}
   =\tfrac12\sum_{j\ge1}B_j(S_{k-j}-S_{k+j}).
 \tag{7}
$$

Indeed, symmetrize the left side over pairs, use $\cot((x-y)/2)=i(e^{ix}+e^{iy})/(e^{ix}-e^{iy})$ and the difference of two $k$th powers.

Some uniform bounds will be useful. On the unit circle $\beta'=m+O(1)$ and $\beta(0)=0$. Each switch differs from its equally spaced phase position $(j-1/2)\pi/m$ by $O(1/m)$. Thus $H_k=O(k)$ for all positive $k$ (use $m\le k$ at grid aliases). Negative Laurent coefficients of (4) on any fixed circle $r\in(q,1)$ imply $q^k |X_k|\le C_r k r^k$, since $\log L$ is uniformly bounded there by the argument used for (3). Consequently $\sum k|B_k|=O(1)$. For each fixed $k>0$, $S_k=O_k(1)$ by induction in (7), initially bounding the entire right side by $O(l)$. The scale $c_0$ is bounded too.

## 3. Two transitions cannot be arbitrarily close

Suppose there are two distinct transition budgets of the same order along a sequence $m\to\infty$. Use $\Delta$ for differences of their quantities. Fix $\sqrt q<\eta<1$ and define

$$
 N=|\Delta c_0|+\sup_{k\ge1}\eta^k(|\Delta H_k|+|\Delta S_k|).
$$

Here $N$ is a comparison norm, unrelated to the truncation index of ZC. It is positive by (4) and the constant coefficient of (1). We retain the factor $N$ even in exponentially small errors.

On every compact subannulus of $q/\eta<|z|<\eta$, (4) gives $\Delta\log L=O(N)$ and hence $\Delta L=O(N)$ by bounded real parts. We claim

$$
 \Delta J=O(N),\qquad \Delta(L-J)=O(N/m)
 \tag{8}
$$

on such subannuli. To see this, write $L=\sum_j L_jz^j$. Formula (1) gives the exact inversion

$$
 \frac{\pi G}{4z^m}=\sum_{j>-m}\frac{m(1-q^{2(m+j)})}{m+j} L_j z^j .
$$

For $|j|\le m/2$ the multiplier differs from one by $O((1+|j|)/m)$, and on all remaining indices the error is at most $m+1$, including omitted terms. Cauchy's estimate on two slightly more separated circles in the same annulus bounds $|\Delta L_j z^j|$ by $C N \lambda^{|j|}$ with some $\lambda<1$. This proves (8) with $\pi G/(4z^m)$ in place of $J$. Passing through the tangent contributes $O(N |z|^{2m})$ by (2) and the cubic remainder.

On any fixed circle in this smaller annulus we have $J,L$ bounded away from zero. Equations (2) and (8) imply

$$
 \Delta\log L-\Delta\log J=O(N/m)
 \tag{9}
$$

by taking the near-one logarithm of $L/J$ with the real normalization. In particular $\Delta c_0=O(N/m)$, since (3) has zero logarithmic constant. Taking negative coefficients in (3) gives $|\Delta R_k|\le C k r^k N$ on one such radius $r<1$. Thus $\|\Delta\beta'\|_\infty=O(N)$ and, with both lifts fixed at zero, corresponding switch positions differ by at most $C N/m$. It follows that

$$
 |\Delta H_k|\le C k N \quad(k\ge1).
 \tag{10}
$$

For each fixed $k$ we also have $\Delta H_k=\Delta R_k+o(N)$. In detail, write $\phi=z^m Q(1/z)/Q(z)$ with $Q(z)=\prod_\alpha(1-\alpha z)$, using the real symmetry and positive sign. The polynomial $Q(z)^2(1+\phi(z)^2)$ has constant one and its $2m$ roots are exactly the switches. Hence

$$
 2H_k=2R_k-k[z^k]\log(1+\phi^2).
$$

The difference of the last logarithms is $O(r^{2m}N)$ on the chosen circle by (8). Now the sum of the coefficients at $k,-k$ in (9) gives, for each fixed $k$,

$$
 \Delta H_k=\frac{2d}{1+d^2}\Delta S_k+o(N).
 \tag{11}
$$


To control the contact differences, list $x_i$ increasingly in $[0,2\pi)$ starting with zero. Their sum is fixed by reflection. Write $h_i=\Delta x_i$ and subtract (6) at an index where $h_i$ is largest. On the segment between the two ordered configurations the derivative of $\cot(t/2)$ is at most $-1/2$ and no difference crosses a pole. Thus the left side changes by at most $-l h_i/2$. The change of the right side in absolute value is bounded by $C N+C|h_i|$, since $\sum|\Delta B_j|=O(N)$ directly from the norm and $\sum j|B_j|=O(1)$. At the smallest $h_i$ the reverse bound holds. Consequently

$$
 \max_i|h_i|\le C N/l,\qquad |\Delta S_k|\le C k N.
 \tag{12}
$$

Subtract (7) and divide by $l$. All fixed-index products on the left after the leading term are $O_k(N/l)$. On the right only $S_0=l$ at $j=k$ survives to leading order. For the tails, $\sum |\Delta B_j|/N$ has uniformly exponentially decreasing tails, $|S_{k\pm j}|/l\le1$, and terms with $B_j\Delta S_{k\pm j}$ are controlled by (12). Hence

$$
 \Delta S_k=\tfrac12\Delta B_k+o(N)
           =\frac{2d}{1+d^2}\Delta H_k+o(N),
 \tag{13}
$$

where the second equality follows after rearranging (5).

For fixed $k>0$ the factor $2d/(1+d^2)=\operatorname{sech}(ak)$ is strictly below one. Equations (11) and (13) imply $\Delta S_k,\Delta H_k=o(N)$. By (10) and (12) the weighted tails divided by $N$ are bounded by $C\sup_{k>K}k\eta^k\to0$. Together with the constant coefficient estimate from (9), this contradicts the definition of $N$. Thus for all large $m$ there is at most one transition of order $m$.

## 4. Direction of the change

There is a small topological subtlety. Uniqueness of a transition point by itself does not exclude an isolated downward spike unless one also knows that the same level has to be crossed elsewhere. Fix a positive budget $b_*$ and take $m$ sufficiently large that $m(b_*)<m$. In $(0,b_*)$ the set $\{b:m(b)\le m\}$ contains a neighborhood of the right end and misses a neighborhood of zero. Every boundary point has count exactly $m$ with $m+1$ arbitrarily close, by the local count rule. A boundary therefore exists and is unique. The set is relatively closed by the same local rule, hence it is the entire interval from that boundary, included, to $b_*$, excluded. Counts on a sufficiently small initial range exceed all the finitely many levels for which the argument was not used. This proves the theorem.

### Physical scope

The argument concerns the specified weak-field convolution model at each fixed positive $a$. It gives no explicit universal transition scale. The crossed-ratchet papers [PRL 100, 037203](https://doi.org/10.1103/PhysRevLett.100.037203) and [PRB 83, 214403](https://doi.org/10.1103/PhysRevB.83.214403) provide physical context. I use the mathematical formulation and inputs from ZC.
