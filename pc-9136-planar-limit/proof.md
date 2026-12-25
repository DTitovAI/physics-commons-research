# The Gaussian discrepancy limit on compact Riemann surfaces

## 1. Result and definitions

Let $S$ be a closed connected Riemann surface with a smooth positive probability area form $\mu$. Use its conformal metric $g$ of area $\mu$. For a divisor $D$ of $n$ points counted with multiplicity write $V_D=\sum_{x\in D}U(\cdot,x)$ using the mean-zero logarithmic Green function with measure Laplacian $2\pi(\delta_x-\mu)$. For fixed $\beta>0$ write
$$
 C_n=\inf_{D,b>0}\int_S (b e^{\beta V_D}-1)^2\,d\mu,\qquad
 P_R=\inf_{p\in\mathbb C[w]}\frac1{\pi R^2}
 \int_{|w|<R} (e^{-|w|^2}|p(w)|^\beta-1)^2\,dA(w).
$$
Here $dA$ is ordinary plane area. Both numbers lie in $[0,1]$ by taking the amplitude to zero. Put $P=\liminf_{R\to\infty}P_R$ and $\alpha=\min(1,\beta)$.

**Theorem.** For each such surface and exponent,
$$
 \lim_{n\to\infty} C_n=P=\lim_{R\to\infty}P_R=\sup_{R>0}P_R .
$$
In fact, for large $R,n$,
$$
 0\le P-P_R\le C R^{-\alpha/3},\qquad
 |C_n-P|\le C n^{-\alpha/24}. \tag{1}
$$
Constants may depend on the fixed geometry and $\beta$. The rates are not asserted to be optimal. This gives the equality asked for in [PC-9136](https://openrsi.foundation/openrsi-physics/commons/p/PC-009136/) and [Hedenmalm, Conjecture 8.2.3](https://arxiv.org/abs/1602.03358). The metric in that question, after normalization, is included.

## 2. Holomorphic representation and local scales

Use $g_n=n g$, its distance $d_n$ and its area $\nu_n=n\mu$. Denote its balls by $B_r(x)$. For a divisor $D$, give the canonical section of $\mathcal O(D)$ norm $\exp V_D$. This defines a smooth Hermitian metric. In a disk the section is a product of local zero factors times a frame. Subtracting their logarithmic moduli from $V_D$ leaves a smooth log frame norm by the Green equation. These local norms are compatible on overlaps. In particular
$$
 b e^{\beta V_D}=|h|^\beta
$$
for that section multiplied by $b^{1/\beta}$. Conversely, in any one such bundle every nonzero holomorphic section has $n$ zeros counted with multiplicity and its log norm differs from their Green sum by a constant. Indeed the measure Laplacian of the log norm is $2\pi$ times the zero counting measure minus $2\pi n\mu$. Integrate to get the degree and use harmonic uniqueness for the difference. Thus the upper bound can use the single bundle $\mathcal O(n x_0)$ for a fixed point $x_0$. The lower bound must work for every divisor.

Write $g=\rho_0|dz|^2$ on a chart centered at a point $x$. Take a holomorphic frame of norm $e^{-n\phi}$, with
$$
 \Delta_{\rm flat}\phi=2\pi\rho_0,\qquad
 \phi(z)=\frac{\pi}{2}\rho_0(0)|z|^2+O(|z|^3).
$$
To see uniformity, solve the scalar Poisson equation once in each of finitely many slightly larger coordinate disks. Any difference of log frame norms with the same Laplacian is harmonic and may be removed by multiplication by a nonvanishing holomorphic function on a disk. After shifting the coordinate origin remove the harmonic terms through degree two in the Taylor expansion in the same way. Coordinate radii, positive density bounds and Taylor constants may be fixed uniformly on smaller disks covering $S$, independently of the divisor.

In the coordinate $w=\sqrt{n\beta\pi\rho_0(0)/2}\,z$ and on $|w|\le K L$ for fixed $K$, $L\ge1$ and $L^3/\sqrt n$ sufficiently small, we have
$$
 n\beta\phi=|w|^2+O(L^3/\sqrt n),\qquad
 d\mu=\frac{2}{\pi n\beta}(1+O(L/\sqrt n))\,dA(w). \tag{2}
$$
We use the elementary comparison, for $t\ge0,\ |u|\le\delta\le1$,
$$
 (e^u t-1)^2\le (1+C\delta)(t-1)^2+C\delta . \tag{3}
$$
Expand the difference of the squares and use $t^2+t\le C((t-1)^2+1)$. Interchanging the two amplitudes gives the reverse comparison.

## 3. From the surface to every fixed disk

For $R\ge1$ and $R^3/\sqrt n$ sufficiently small we claim
$$ C_n\ge P_R-C R^3/\sqrt n. \tag{4} $$
The bound holds for fixed $0<R<1$ with an error $O(n^{-1/2})$ as well. For any competitor write its amplitude as $|h|^\beta$ and put $J=(|h|^\beta-1)^2$. At each $x$ take the frame of §2. The local component $f$ of $h$ in the $w$ coordinate is holomorphic on a neighborhood of the closed disk of radius $R$, indeed on a larger concentric disk. Its Taylor polynomials converge uniformly there. Consequently the disk average of $(e^{-|w|^2}|f|^\beta-1)^2$ is at least $P_R$, with no degree constraint. By (2) and (3), with $\delta=\max(1,R)^3/\sqrt n$, the integral of $J$ over the coordinate disk is at least
$$ \frac{2R^2}{n\beta}(P_R-C\delta). $$
The coordinate disk is contained in $B_r(x)$ for
$$ r=\sqrt{2/(\pi\beta)}\,R(1+C R/\sqrt n), $$
by the straight radial path and smoothness of the density. The $\mu$-area of any such ball is at most $(2R^2/(n\beta))(1+C\delta)$ by the uniform small-ball area expansion for $g$. Since $J\ge0$ the lower bound holds on each of these balls. Integrate in $x$ with measure $\mu$ and use symmetry of distance and Fubini. The resulting left side is
$$ \int_S J(y)\mu(B_r(y))\,d\mu(y)\le \frac{2R^2}{n\beta}(1+C\delta)\int_S J\,d\mu . $$
This proves (4), using $P_R\le1$. Averaging balls avoids any need for a measurable choice of frames.

## 4. A localized correction estimate

The upper bound needs small errors in power $q=2\beta$, even when $q<1$. We give details of the analytic estimate so that no regularity of optimizing zero sets is needed. Use form norms for $g_n$ and integrals against $\nu_n$ in this section.

For a smooth bundle-valued $(0,1)$-form $h$ supported in $B_1(y)$ there is a linear choice of solution $u$ to $\bar\partial u=h$ with
$$ |u(z)|\le C e^{-c d_n(z,y)}\sup |h|,\qquad n\ge n_0. \tag{5} $$
First write $\rho=n\rho_0$, $\psi=2n\phi$. For a compactly supported local form $v=a\,d\bar z$ in the frame set $l=a/\rho$, $\chi=\psi-\log\rho$. The adjoint has component $-2\rho^{-1}(\partial_z-\psi_z)a$. An integration by parts gives
$$
\begin{aligned}
\|\bar\partial^*v\|_2^2
&=4\int |(\partial_z-\chi_z)l|^2 e^{-\chi}\,dA(z)\\
&=4\int (|\partial_{\bar z}l|^2+\chi_{z\bar z}|l|^2)e^{-\chi}\,dA(z),\\
\|v\|_2^2&=2\int |l|^2\rho e^{-\chi}\,dA(z).
\end{aligned}
$$
Here $\chi_{z\bar z}=\pi\rho-(\log\rho_0)_{z\bar z}\ge c_0\rho$ for large $n$. Apply the local estimate to products of a global form with a fixed smooth finite partition whose squares sum to one. In the combined $L^2$ norm the extra terms from partition derivatives are at most $C n^{-1/2}\|v\|_2$. Absorption gives $\|\bar\partial^*v\|_2\ge c_1\|v\|_2$ globally.

Let $W=c d_n(y,\cdot)$ with $c>0$ small. The operator $T=e^W\bar\partial e^{-W}$ differs from $\bar\partial$ by multiplication by $-\bar\partial W$, of operator norm $O(c)$ since the distance is Lipschitz. Thus $\|T^*v\|_2\ge (c_1/2)\|v\|_2$ on smooth forms. Represent the functional $T^*v\mapsto\langle e^W h,v\rangle$ on the closed span of these test vectors. This gives a linear choice of $U$ with $TU=e^W h$ weakly and $\|U\|_2\le C\|e^W h\|_2$. The weight is bounded and Lipschitz for each $n$. The equation implies a local $L^2$ distributional $\bar\partial U$, so the weak product rule applies, for example by local smoothing of $U$. Hence $u=e^{-W}U$ solves the required equation, is smooth by the local Cauchy formula, and
$$ \|e^W u\|_2\le C\sup |h| $$
since the volume of a unit ball is bounded.

In centered coordinates $\sqrt n\,z$ the metric and frame norm on any fixed-radius ball are bounded above and below uniformly by §2. For any holomorphic section $v$ on $B_2(z)$ and $q>0$ the submean inequality gives
$$ \sup_{B_1(z)}|v|^q\le C_q\int_{B_2(z)} |v|^q\,d\nu_n . \tag{6} $$
For $d_n(z,y)>3$ apply (6) with exponent two to $u$ using the weighted bound. Near the support, solve the local component equation on a small fixed scaled disk by the Cauchy transform of the data cut off on a slightly larger disk. Its supremum is bounded by $C\sup |h|$ since the kernel $1/|\zeta|$ is locally integrable in two dimensions. The remaining holomorphic component has the same bound on the smaller disk by its $L^2$ bound. This proves (5).

## 5. From one large planar disk to the whole surface

Take $L$ large, $s=\sqrt L$, $L^3/\sqrt n$ small and $A\ge2K L$ for a fixed sufficiently large $K$. We prove
$$
 C_n\le P_A+C\left(\frac{L}{A}+\frac{L^3}{\sqrt n}+L^{-\alpha/2}\right). \tag{7}
$$

**Tiles.** Cover $S$ by the interiors of finitely many closed coordinate squares inside larger charts. In their order remove all preceding closed squares from each interior. The disjoint open pieces miss at most a union of finitely many boundary curves. Grid each piece in its chart with squares of side $L/\sqrt n$, keeping those whose closures lie inside the piece. The omitted area in $\mu$ is $O(L/\sqrt n)$ since it lies within that distance up to a fixed factor of the finitely many smooth arcs. A kept tile has scaled diameter $O(L)$ and area comparable to $L^2$ in $\nu_n$. On each tile $Q$ take a smooth cutoff $\xi_Q$ supported in its interior, between zero and one, equal to one except within strips of scaled width $O(s)$ along its edges and with $|d\xi_Q|_{g_n}\le C/s$. The union of strips has $\mu$-area $O(s/L)$ by summing their areas. A ball of scaled radius one meets at most a bounded number of tiles since every such tile lies in a ball of scaled radius $O(L)$ and tile interiors are disjoint. These area estimates use only compact smooth geometry.

**Translated pieces.** Choose a polynomial $p$ whose average cost in the disk of radius $A$ is at most $P_A+\varepsilon$, $0<\varepsilon<1$. In the bundle $\mathcal O(n x_0)$ use §2 at each tile center. In this coordinate $|w|\le K L$ on the tile and its scaled 5-neighborhood, taking $K$ sufficiently large. Let $a$ be uniform on $|a|<A-K L$. On each of these neighborhoods take a holomorphic section $V_Q$ with local component
$$
 p(w+a)\exp\left(-\frac{2\overline a w+|a|^2}{\beta}\right).
$$
Its norm to power $\beta$ is **exactly**
$$
 |V_Q|^\beta=e^{|w|^2-n\beta\phi}\ e^{-|w+a|^2}|p(w+a)|^\beta. \tag{8}
$$
In particular the multiplicative error in (8) is independent of the translation size. For every fixed $w$ the translated sampling disk is inside $|w+a|<A$ up to its boundary. By nonnegativity, the expected planar cost at that point is bounded by $(1-KL/A)^{-2}(P_A+\varepsilon)$. Thus (2), (3) and $t^2\le 2(t-1)^2+2$ give
$$
 \mathbb E (|V_Q|^\beta-1)^2\le P_A+\varepsilon+C(L/A+L^3/\sqrt n),\qquad
 \mathbb E |V_Q|^q\le C,\quad q=2\beta . \tag{9}
$$
The same $a$ works as the random variable on all tiles. No independence is necessary. Sum $F=\sum_Q \xi_Q V_Q$ with zero extensions. Apply (9) on interiors, the bounded moment on strips and unit cost on omitted pieces to get
$$
 \mathbb E\int_S (|F|^\beta-1)^2\,d\mu
 \le P_A+\varepsilon+C(L/A+L^3/\sqrt n+s/L+L/\sqrt n). \tag{10}
$$

**Global correction.** Choose a maximal $1/2$-separated net $y_i$ for $d_n$ and a smooth nonnegative partition of unity $\lambda_i$ supported in $B_1(y_i)$. The bound $\nu_n(B_r)\le C r^2$ for all $r$ and the uniform lower volume at radius $1/4$ imply at most $C(1+j)^2$ centers within distance $j+1$ of any point. Put $h_i=\lambda_i\bar\partial F$, $M_i=\sup |h_i|$. The only derivatives in $\bar\partial F$ are those of the tile cutoffs. For the bounded number of tiles meeting $B_1(y_i)$, the sections are defined on $B_2(y_i)$ including across tile edges. Using (6) and (9) gives
$$
 \mathbb E M_i^q\le C s^{-q}
 \sum_{Q\cap B_1(y_i)\ne\varnothing}
 \mathbb E\int_{B_2(y_i)} |V_Q|^q\,d\nu_n\le C s^{-q}. \tag{11}
$$
Let $u=\sum_i u_i$ be the sum of solutions from (5) with data $h_i$. This finite construction is measurable in $a$ by linearity and the bounds in (5). At $z$, $|u(z)|\le C\sum_i e^{-c d_n(z,y_i)}M_i$. For $q\le1$ use subadditivity of the $q$th power, yielding summable weights $e^{-qc d_n}$. For $q>1$ use
$$
 \left(\sum_i b_i M_i\right)^q\le
 \left(\sum_i b_i\right)^{q-1}\sum_i b_i M_i^q,\qquad b_i=e^{-c d_n(z,y_i)}.
$$
Both exponential sums are uniformly bounded by the net count. It follows that $\mathbb E\int_S|u|^{2\beta}\,d\mu\le C s^{-2\beta}$.

Now $H=F-u$ is a global holomorphic section. With $L^2$ taken on the product of translation probability and $\mu$,
$$ \big\| |H|^\beta-|F|^\beta\big\|_2\le C s^{-\alpha}. \tag{12} $$
For $\beta\le1$ the absolute difference is bounded by $|u|^\beta$. For $\beta>1$ it is at most $C_\beta(|F|^{\beta-1}|u|+|u|^\beta)$, so Hölder with the bounded $2\beta$ moment of $F$ and the estimate for $u$ proves (12). The square root of (10) is bounded, hence (12) changes the expected squared cost by at most $C s^{-\alpha}$. Each nonzero $H$ gives a legal divisor by §2. Even if $H$ vanishes identically its cost is one, an upper bound for $C_n$. Therefore $C_n$ is at most the expected corrected cost. Letting $\varepsilon\downarrow0$ proves (7).

## 6. Order of limits and rates

Taking $n\to\infty$ in (4) first yields $P_R\le\liminf_n C_n$ for every fixed $R>0$. For fixed sufficiently large $L$ and $A\ge2K L$, (7) gives
$$
 \limsup_n C_n\le P_A+C(L/A+L^{-\alpha/2}).
$$
Send $A\to\infty$ along a sequence realizing the lower limit, then $L\to\infty$. Thus
$$
 \sup_{R>0}P_R\le\liminf_n C_n\le\limsup_n C_n\le P\le\sup_{R>0}P_R.
$$
Equality implies the ordinary planar limit as well. Taking $n\to\infty$ in (7) with $L=A^{2/3}$ gives $P-P_A\le C A^{-\alpha/3}$ for large $A$. Finally, in (4) use $R=n^{1/8}$, and in (7) take $L=n^{1/8}$ and send $A\to\infty$ for each $n$. The lower error is $O(n^{-\alpha/24}+n^{-1/8})$ and the upper error $O(n^{-\alpha/16}+n^{-1/8})$. This proves (1).

## Context

See [Hedenmalm, §8.2](https://arxiv.org/abs/1602.03358), [Wennman on planar discrepancy densities](https://arxiv.org/abs/1605.08674), [Etayo, Hedenmalm and Ortega-Cerdà, §3.2](https://arxiv.org/abs/2507.20303), and [Hedenmalm and Xie on uniform Green packing](https://arxiv.org/abs/2610.14990). The local correction calculation in §4 adapts my earlier [PC-12332 submission, §2](https://github.com/DTitovAI/physics-commons-research/blob/310c05f6525b6dc313ccbe29b50aba79c46973e5/pc-12332-green-covering/proof.md) and is proved here. No conclusion on the zero sets in that submission, no conjectured lattice and no formula for the planar constant are required. The companion PC-11582 problem concerns a different, logarithmic comparison across polynomial degrees.
