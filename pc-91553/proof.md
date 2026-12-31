# Uniform comparison for periodic Dyck adsorption near a lattice

Denis Titov (DTitovAI) · [PC-91553](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693) · Partial result

## 1. Two regimes

For $k$ marked positions on a period of $T$ pairs of steps, put $B=\{\lfloor iT/k\rfloor:0\le i<k\}$. There are absolute constants $C,q_0$ such that $B$ uniquely maximizes the critical contact increment up to cyclic translation in either of the following cases, for every $k\ge2$:

1. $T=qk+1$ or $qk-1$, with integer $q\ge q_0$.
2. $T\ge C k^{5/2}\sqrt{\log(2k)}$, with arbitrary remainder.

In case 1 one can keep $q$ fixed while both populations grow, so the limiting marked fraction can be positive. The constants are existential. The result leaves general comparable densities open.

We use the reduction of [Zhang and Cui, §1–3](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md), the equal-spacing Hessian of [Soga, #15807, §3](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553/proof.md), and the moment argument of [Kuang, #15927](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91553/README.md). The latter obtains $T\ge C k^{13/2}$. We supply uniform perturbation estimates using the **spatial** decay of the reduced Green function and an expansion in total gap variation for a single rounding defect. We give details of the inputs to specify the uniformity required.

## 2. Normalization and the central curvature

Write $m=T/k$, $s_{i+k}=s_i+T$ for the ordered positions, $x_i=s_i/m-i$ and $h_i=x_{i+1}-x_i$. Indices on $x$ and on vectors run modulo $k$. Use unnormalized sequence norms throughout. Define
$$
 a(z)=\sqrt\pi\,m^{3/2}K(mz),\qquad
 K(v)=\frac2\pi\int_0^\infty e^{-(v+1/2)t}\sqrt{1-e^{-t}}\,dt,
\qquad
 (M(x)v)_i=\sum_{n\ge1} a(n+x_{i+n}-x_i)v_{i+n}.
$$
Here $K(n)=4^{-n}\binom{2n}n/(n+1)$. Put $r(x)=\rho(M(x))$, $f=\log r$ and $r_0=r(0)=\sum_{n\ge1}a(n)$. Minimizing $f$ maximizes $w_c=\sqrt\pi m^{3/2}/r(x)$. Indeed, expanding the factors $1+w$ selects marked contacts separated by nonempty Dyck paths. With length fugacity $z<1$ each such step contributes $wK(j)z^j$ for displacement $j\ge1$ in the correct residue class. The first and last pieces have finite generating functions for $z<1$ and positive access to all residues. The resulting matrix series diverges once its Perron multiplier reaches one. Taking $z\uparrow1$ gives the formula by monotonicity, continuity and the radius test. The jump $n=k$ in $M$ is allowed.

The measure $d\mu(t)$ in $a(z)=\int e^{-zt}d\mu(t)$ has density
$$
 \frac2{\sqrt\pi}\sqrt m\,e^{-t/(2m)}\sqrt{1-e^{-t/m}}.
$$
For $m\ge1$ this is at most $C\sqrt t$ everywhere and at least $c\sqrt t$ on $(0,2)$. Hence $r_0\asymp1$, $a(n)\asymp n^{-3/2}$ and $|a^{(l)}(z)|\le C_l z^{-3/2-l}$ for $z>0$. Constants below are uniform for $m\ge1,k\ge2$, and may change between estimates. The function $F=\log a$ is convex with $F''\ge c>0$ on $[1/2,3/2]$ by the variance formula and two separated subintervals of $(0,2)$. Averaging the Perron equations divided by their respective right eigenvector entries and applying AM–GM at each $n$ gives
$$
 r(x)\ge \sum_{n\ge1}\exp\left(k^{-1}\sum_i F(n+x_{i+n}-x_i)\right)\ge r_0 .
$$
Keeping $n=1$ in the excess and using the tangent bound on all other terms gives
$$
 \sum_i \{F(1+h_i)-F(1)-F'(1)h_i\}\le C k(r(x)-r_0). \tag{1}
$$
The summands cost at least $c h_i^2$ for $|h_i|\le1/2$ and at least a positive constant outside, for feasible gaps.

Let $d(i,j)$ be cyclic distance, $p_{ij}=(1+d(i,j))^{-1/2}$. The central input is
$$
 -k f_{ij}(0)\ge c p_{ij}^{5}\quad(i\ne j), \tag{2}
$$
where subscripts denote derivatives in **positions** $x_i$. We recall why the bound uses actual distance. In $L^2(\mu)$ write $E=e^{-t}$ acting by multiplication, $b=e^{-t/2}$, $D=E+w b\otimes b$, $w=1/r_0$, $u=tb/(1-E)$, $z=(1-D)u$. Then $0\le D\le1$ by weighted Cauchy since $\langle b,(1-E)^{-1}b\rangle=r_0$ in the quadratic form sense. The cited Soga formula (4), retaining the shorter direction of propagation, gives
$$
 -k f_{ij}(0)\ge w\langle z,D^{d(i,j)-1}z\rangle.
$$
In a finite positive exponential sum the factor in each non-leading eigenmode $\lambda$ is $(1-\lambda)^2(\lambda^{d-1}+\lambda^{k-d-1})/(1-\lambda^k)$ times its squared $u$ projection and $w$. The top mode is killed by $1-D$. The inequality passes to this kernel by truncating to $[1/J,J]$ and then taking positive quadratures with mesh tending to zero at fixed $J$. Indeed the central matrix and two derivatives converge for fixed $k$ by the summable jump bounds on truncation and geometric tails at fixed $J$. Simplicity gives convergence of the derivatives of $f$, and the retained finite power on the right involves only convergent integrals of $b,u$ with powers of $E$.

For completeness, with $R_s=(1+s-E)^{-1}$, $0<s\le1$, the rank-one inverse gives
$$
 \sum_{j\ge0}\frac{a_j}{(1+s)^{j+1}}
 =\langle u,R_su\rangle+
 \frac{w\langle u,R_sb\rangle^2}{1-w\langle b,R_sb\rangle}
 \asymp s^{-1/2},\quad a_j=\langle u,D^ju\rangle .
$$
The denominator in the fraction is $ws\int b^2/[(1-E)(1+s-E)]\,d\mu\asymp\sqrt s$ and the other integrals are bounded above and below. The $a_j$ are nonincreasing and nonnegative. Taking $s=1/(j+1)$ bounds $a_j$ above by $C/\sqrt{j+1}$. Taking $s=\delta/(j+1)$ with fixed small $\delta$ makes the first $j$ terms, by this upper bound, at most half the lower estimate for the whole sum. The remaining tail is at most $a_j/s$, giving the matching lower bound. Thus for a fixed large integer $L$, $a_{j+L(j+1)}\le a_j/2$. Spectral Cauchy and $1-\lambda^l\le l(1-\lambda)$ imply
$$
 a_j/2\le L(j+1)\sqrt{a_j\langle z,D^j z\rangle}.
$$
This proves (2), as in Kuang's moment argument, with the moment index chosen as the separation minus one.

## 3. A uniform expansion and the single exceptional gap

Let $H_\delta$ be the inverse of $(r_0+\delta)I-M(0)$ on mean-zero vectors, extended as zero on constants, for real $\delta\ge0$. Write $H=H_0$. Its Fourier symbol away from the constant mode is $(\delta+D_0(\theta))^{-1}$ with
$$
 D_0(\theta)=\sum_{n\ge1}a(n)(1-e^{in\theta}),\qquad
 \Re D_0(\theta)\ge c|\theta|^{1/2},\quad 0<|\theta|\le\pi .
$$
For small frequencies take $n$ between $1/|\theta|$ and $2/|\theta|$, and away from zero take $n=1$. Averaging the absolute multiplier, or its square, over nonzero cyclic frequencies gives
$$
 \|H_\delta\|_{1\to\infty}\le C,\qquad
 \|H_\delta\|_{2\to\infty}\le C\sqrt{\log(2k)}. \tag{3}
$$
These hold for transposes as well.

Let $\tau=\|h\|_1$, $\eta=\|h\|_2$, $P=M(x)-M(0)$. For $\|h\|_\infty\le1/2$ let $\operatorname{row}(P)$ and $\operatorname{col}(P)$ denote absolute row and column sums. For $l=1,2$,
$$
 \|\operatorname{row}(P)\|_l+\|\operatorname{col}(P)\|_l\le C\|h\|_l. \tag{4}
$$
Indeed each jump is bounded by $C n^{-5/2}|x_{i+n}-x_i|$ and the displacement has $l$-norm at most $n\|h\|_l$. Also $\mathbf1^\top P\mathbf1=O(\eta^2)$ by canceling the first derivatives at each jump and using $\sum n^2 n^{-7/2}<\infty$.

Take $\delta=r(x)-r_0\ge0$ and the right Perron vector $v$ of mean one. Then
$$
 v=\mathbf1+H_\delta P v,\qquad k\delta=\mathbf1^\top P v. \tag{5}
$$
For $\tau$ sufficiently small, (3)–(5) give $\|v-\mathbf1\|_\infty\le C\tau$ and $k\delta=O(\tau^2)$. More precisely
$$
 k(f(x)-f(0))=\tfrac12 k f''(0)[x,x]+O(\tau^3). \tag{6}
$$
To see the uniform remainder, write $P=P_1+P_2+O(\tau^3)$ in total absolute entry sum, with $P_l$ homogeneous of degree $l$ and of size $O(\tau^l)$. This follows from the derivative bounds and $\sum_i|x_{i+n}-x_i|^l\le(n\tau)^l$. The resolvent identity gives $\|H_\delta-H\|_{1\to\infty}\le C k\delta$. Hence $v=\mathbf1+HP_1\mathbf1+O(\tau^2)$ in sup norm. In $k\delta$ only $\mathbf1^\top(P_2+P_1 H P_1)\mathbf1$ remains through second order. Taking the logarithm proves (6) by identification of the quadratic Taylor coefficient.

For $T=qk+\sigma$ with $\sigma=\pm1$, the floor set has one exceptional gap $q+\sigma$ and all others $q$, so $\tau\le2/m$. By (5) and (1) any minimizer has $\eta^2\le C/m^2$ for large $m$. In fact, writing $a_i^*=s_{i+1}-s_i-q$ for the integer deviations, we have
$$
 \sum_i(a_i^*)^2=m^2\eta^2+1/k\le C,\qquad
 m\tau\le1+\sum_i |a_i^*|\le1+\sum_i(a_i^*)^2 .
$$
Thus (6) applies uniformly to every competitor that could win.

Translation invariance and cyclic symmetry express the quadratic term of (6) as
$$
 \frac14\sum_{d=1}^{k-1}(-k f_{0d}(0))\sum_i (x_{i+d}-x_i)^2.
$$
For each $d$ the integer lengths $s_{i+d}-s_i$ sum to $dT$. Their sum of squared deviations is minimized by rounding to the two surrounding integers, which the floor set does simultaneously. Any configuration outside its translates costs at least $2/m^2$ extra in the inner sum at $d=1$ by integer smoothing, since one exceptional gap determines the translate. By (2) this gain dominates both $O(m^{-3})$ errors for sufficiently large absolute $m$. This proves case 1.

## 4. Localized resolvent bounds

We give the estimates for case 2 in detail. In this section subscripts on $M$ mean position derivatives. With $e_i$ the $i$-th coordinate vector, put
$$
 b_i^0=M_i(0)\mathbf1,\qquad s_i^0=\mathbf1^\top M_i(0).
$$
The following uniform bounds use cancellation of the total of a differentiated row or column source:
$$
 |H_{ab}|\le C p_{ab},\qquad
 |(H b_i^0)_a|+|(s_i^0 H)_a|\le C p_{ai}^{3}. \tag{7}
$$

Indeed for $l=1,2$ we have $|D_0^{(l)}(\theta)|\le C_l|\theta|^{1/2-l}$. This follows by integrating the derivatives of the geometric sum against $\mu$. The differentiated sum is bounded by $C_l e^{-t}|1-e^{-t+i\theta}|^{-1-l}$ and the integral near zero is bounded by $C_l\int_0^1 t^{1/2}(t+|\theta|)^{-1-l}dt$. Differentiation can first be done on compact arcs off zero in this integral representation. The multiplier of a shifted source in (7) is, up to reflection or sign, $\sum_{n\ge1}a'(n)(e^{in\theta}-1)$. It is $O(|\theta|)$ with bounded first derivative by absolute summability of $n|a'(n)|$. Its second derivative is $O(|\theta|^{-1/2})$ by the same integral with the extra factor $t$. Consequently the symbols for $H$ and the propagated sources, omitting the translation phase, obey derivative bounds $C|\theta|^{\beta-l}$ for $l=0,1,2$ with $\beta=-1/2,1/2$ respectively, and are set to zero at the constant mode.

Here is the cyclic Fourier estimate used to conclude (7). Partition the punctured frequency circle into smooth dyadic bands of widths comparable to their distances $a$ from zero, with a smooth outer part. A band has derivatives of the cutoffs bounded by $C_l a^{-l}$. Only scales $a\gtrsim 1/k$ occur in the nonzero samples. The normalized discrete coefficient at cyclic distance $d$ is bounded by
$$
 C a^{1+\beta}\min\{1,(ad)^{-2}\}
$$
with the first bound at $d=0$. The first bound sums $O(ka)$ samples. The second uses two cyclic differences, each at mesh $2\pi/k$, and divides by $|1-e^{2\pi i d/k}|^2\gtrsim(d/k)^2$. The extended band vanishes near zero and has second derivative $O(a^{\beta-2})$. Summing over scales gives $C(1+d)^{-1-\beta}$.

Set $\epsilon=\eta\sqrt{\log(2k)}$ and suppose $\epsilon\le c/k$ with a sufficiently small fixed $c$. For mean-one right and left Perron vectors $v,u$ (the latter a row), (3)–(5) and their transposes give
$$
 \|v-\mathbf1\|_\infty+\|u-\mathbf1^\top\|_\infty\le C\epsilon,\qquad
 |\delta|\le C\eta/\sqrt{k}.
$$
Put $E_*=P-\delta I$. Its absolute row and column sums have 2-norm at most $C\eta$, and
$$
 |(E_*)_{ab}|\le C\eta p_{ab}^{4}. \tag{8}
$$
For each jump use $|x_{a+n}-x_a|\le\eta\sqrt n$ by deleting whole cycles before Cauchy. Summing $C\eta n^{-2}$ over jumps with the required residue and including the diagonal gives (8).

We will use the positive-kernel bound
$$
 \sum_{a,b} p_{ia}|(E_*)_{ab}|p_{bj}\le C\epsilon p_{ij}. \tag{9}
$$
When $d(i,a)$ is largest among the three successive distances, take out $C p_{ij}$ from the first factor by the triangle inequality. Sum the rest by Cauchy with the column bound and $\|p_{\cdot j}\|_2\le C\sqrt{\log(2k)}$. The last distance works identically with the row bound. If the middle distance $l=d(a,b)$ is largest, use (8) and $p_{ij}^{-1}\le C\sqrt{1+l}$. For either orientation of the displacement of length $l$ the remaining two weights over $a$ sum to at most $C\log(2+l)$ by Cauchy restricted to the two distance-$l$ balls. The sum of $(1+l)^{-3/2}\log(2+l)$ converges, proving (9).

Let
$$
 R_*=(I-H E_*)^{-1}H=H(I-E_*H)^{-1}.
$$
The Neumann series converges by (3),(4) and the row bound for $E_*$. By (7),(9), $|(R_*)_{ij}|\le C p_{ij}$ term by term after summing a geometric majorant. More precisely a vector bounded by $C_1 p_{\cdot j}$ is sent by $H E_*$ to a vector bounded by $C C_1\epsilon p_{\cdot j}$.

## 5. Perturbing the mixed curvature

For $i\ne j$ we prove the following estimate with an explicit separation of the linear and higher errors. Let $L=uv$ (so $L\asymp k$), and use $r=r(x)$ here:
$$
 \left|Lr f_{ij}(x)-k r_0 f_{ij}(0)\right|
 \le C\left(\epsilon p_{ij}^3+\epsilon^2 p_{ij}\right). \tag{10}
$$
Write $s_i=uM_i(x)$ and $b_i=M_i(x)v$. Differentiating a jump at a position changes only the row or column incident to that position. The bound on $a'$ and the mean value estimate using $a''$ and $|x_{a+n}-x_a|\le n\eta$ give
$$
 |(s_i)_a|+|(b_i)_a|\le C p_{ia}^{5},\qquad
 |(s_i-s_i^0)_a|+|(b_i-b_i^0)_a|\le C\epsilon p_{ia}^{5}. \tag{11}
$$
At the center $\mathbf1^\top M_i(0)\mathbf1=0$. Thus $r_i=uM_i v/L=O(\epsilon/k)$. For $M_{ij}$ only jumps between $i$ and $j$ contribute, so
$$
 |uM_{ij}v-\mathbf1^\top M_{ij}(0)\mathbf1|\le C\epsilon p_{ij}^{7}. \tag{12}
$$

Differentiating the mean-one eigenvectors, whose derivatives have mean zero, gives $v_j=R_*(M_j-r_j I)v$ and $u_j=u(M_j-r_j I)R_*$. For example apply $H$ to the differentiated right eigen-equation and invert $I-H E_*$. Hence
$$
 Lr f_{ij}=u M_{ij} v
 +(s_i-r_i u) R_* (b_j-r_j v)
 +(s_j-r_j u) R_* (b_i-r_i v)-L r_i r_j/r. \tag{13}
$$
The last term is $O(\epsilon^2/k)$. In the two bilinear forms the constant parts of $u,v$ next to $R_*$ disappear since both constant modes are annihilated.

We detail the error estimate for $s_i R_* b_j$. On the cycle, convolution of $(1+d)^{-\gamma}$ with $(1+d)^{-\beta}$ is bounded by $C(1+d)^{-\beta}$ for $\gamma\ge3/2$ and $\beta\in\{1/2,3/2\}$. For two summable powers this follows by splitting at half the separation. For $\beta=1/2$ take the slow weight out where its distance exceeds half the separation, and on the other part sum it up to half the separation with the fast weight bounded by $C(1+d)^{-\gamma}$.

By (7),(11), $H b_j$ and $s_j H$ are bounded in absolute value by $C(p_{\cdot j}^3+\epsilon p_{\cdot j})$. The same holds with $R_*$ by (9) and summation. In particular their 1-norms are $O(1+\epsilon\sqrt k)=O(1)$. Thus terms involving $r_i(u-\mathbf1^\top)$ or $r_j(v-\mathbf1)$ in (13) cost at most $C\epsilon^2/k$, including the double correction since the absolute row sums of $R_*$ are $O(\sqrt k)$.

Expanding each source about its central value, (7),(11) and the convolution bound give
$$
 |s_i H b_j-s_i^0 H b_j^0|\le C(\epsilon p_{ij}^3+\epsilon^2 p_{ij}).
$$
For the remaining term $s_i H E_* R_* b_j$ bound the two outer factors by $C(p^3+\epsilon p)$ centered at the appropriate ends. The product with two fast weights costs at most $C\eta p_{ij}^3$ by (8) and convolution. Each product containing a slow weight carries an explicit $\epsilon$ and costs at most $C\epsilon^2 p_{ij}$ by (9). Combining with (12),(13) proves (10). In particular the right side of (10) is at most $C(c+c^2)p_{ij}^5$ for $\epsilon\le c/k$. By (2), after decreasing $c$, all mixed derivatives at distinct positions are strictly negative on this neighborhood.

## 6. Integer comparison for all remainders

For the floor set $|x_i|\le1/m$, so $\eta\le 2\sqrt k/m$. Under the hypothesis of case 2 this gives small $\epsilon$. We need a competitive bound of order $k/m^2$ in (1). To avoid a logarithmic loss, observe that for the floor set
$$
 \|H_\delta P\mathbf1\|_\infty\le C/m.
$$
Indeed the linear term of $P\mathbf1$ is the sum of the central sources $b_i^0 x_i$. The estimate (7) holds with $H_\delta$ in place of $H$, by the same symbol bounds since $\delta\ge0$. The propagated sources are summable in $i$. The Taylor remainder of $P\mathbf1$ is $O(m^{-2})$ in sup norm, and the absolute row sums of $H_\delta$ are $O(\sqrt k)$ by the first estimate in (7). Equation (5) and the contraction bound now give $\|v-\mathbf1\|_\infty\le C/m$. Therefore $k\delta\le C k/m^2$ by (4),(5) and cancellation of the summed linear term.

For any minimizing integer configuration (1) now implies $\eta\le C\sqrt k/m$. Indeed the right hand side is too small for even one gap outside $[1/2,3/2]$ in normalized units. Compare this minimizer $s$ with $s'_i=s_{i+d}-a$ for any integer $a$. Both minimize. If distances $s_{i+d}-s_i$ differ by at least two, choose $a$ strictly between their extremes. The two sequences cross. Their pointwise minimum and maximum still have integer gaps at least one and period increment $T$.

In normalized displacement coordinates the rectangular interpolation from the minimum by adding independent fractions of the two disjoint positive differences has gap 2-norm $\le C\sqrt k/m$ throughout. Indeed the forward difference of a pointwise minimum is bounded in absolute value by the maximum of the two absolute forward differences, and the other corners obey the same bound. The rectangle is a convex combination of its corners. Taking the absolute constant in case 2 sufficiently large puts it inside $\epsilon\le c/k$. Integrate the strictly negative mixed derivatives against the two disjoint nonempty increments on this rectangle. This gives
$$
 f(x\wedge x')+f(x\vee x')<f(x)+f(x'),
$$
contradicting minimality. Thus every jump length is rounded to the neighboring integers of its mean. The errors $s_i-mi$ have range strictly less than one, whence $s_i=\lfloor mi+\theta\rfloor$ with $\theta=\max_i(s_i-mi)$. These words are translates of $B$ since the residues of $mi$ modulo one are the full grid of denominator $k/\gcd(T,k)$, so shifting indices accounts for every rounding phase. This proves case 2.

## Scope

No global submodularity assumption was used. The local sign estimate has a shrinking neighborhood, and case 1 instead uses strict integer separation in the quadratic expansion. The [finite checks](check.py) illustrate the identities and the limitation of a global sign argument. They play no role in choosing the constants.

## Appendix. A limit of the crossing argument

There is a short exact obstruction to extending the mixed sign test globally. At $T=30$ consider the four sets $A_{ij}=(10,11+i,25+j,27)$ for $i,j\in\{0,1\}$ and write $\rho_{ij}$ for their unscaled Perron roots. The rational check in [exact_mixed](check.py) gives
$$
 100\,\rho_{00}\rho_{11}>101\,\rho_{10}\rho_{01}.
$$
Here are the enclosure details. Take $n=3000$. In each residue class sum the positive-index terms $K(j)$ with $j<n$. The tail over all classes is $2(n+1)K(n)$ by telescoping the ratio $K(j+1)/K(j)=(2j+1)/(2j+4)$. The tail sums in two classes differ by at most $K(n)$ by interlacing the decreasing terms, since $n$ is a multiple of 30. Therefore add the total tail divided by 30 with error $\pm K(n)$ to each partial sum. Round out to multiples of $10^{-12}$. For each matrix the script constructs a positive integer vector $v$ by 60 rescaled iterations of the lower matrix. With the two enclosing matrices $L,U$, take $\min_a(Lv)_a/v_a$ and $\max_a(Uv)_a/v_a$ as lower and upper bounds. The displayed comparison uses the lower bounds on the left and upper bounds on the right. The number of iterations affects only tightness. This reverses the global submodular inequality for the log root. It gives no reversed comparison with the balanced set.
