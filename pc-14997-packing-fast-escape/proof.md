# Full packing dimension from maximum-modulus patches

## 1. Claim

For a transcendental entire function $f$ let $M(r)=\max_{|z|=r}|f(z)|$. Write $M^n$ for **iteration** of this increasing real function, starting with $M^0(r)=r$. Fix any $R$ large enough that $M(r)>r$ for $r\ge R$. We prove
$$
 \dim_P A_R(f)=2,\qquad
 A_R(f)=\{z:\ |f^n(z)|\ge M^n(R)\text{ for every }n\ge0\}.
$$
In particular the escaping set $I(f)$ has packing dimension two. This gives an affirmative answer to [PC-14997](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14997) and [Bergweiler–Rempe, arXiv:2507.11370, Question 9.14](https://arxiv.org/pdf/2507.11370).

[Bergweiler, Theorem 1.1 and its corollaries](https://arxiv.org/abs/1101.3479) prove full packing dimension under a growth assumption, with a Julia-set conclusion when there are no multiply connected Fatou components. [Cui, Theorem 1.2](https://arxiv.org/abs/2612.39482) proves a Hausdorff-dimension result at finite order under a bounded-curve hypothesis. Our conclusion concerns packing in the entire escaping set. It imposes no growth, tract or Fatou hypothesis and makes no Julia-set or Hausdorff-dimension assertion.

We count branches at **every** step in logarithmic coordinates. Each branch can choose its own regular next radius. Separation and mass are measured along a path at scales depending on that path. This avoids requiring one final expansion to dominate all preceding expansions.

## 2. Good logarithmic radii

Let $F(s)=\log M(e^s)$ and $m(s)=F'_+(s)$. By the three-circles theorem $F$ is convex. Cauchy's coefficient bounds applied to arbitrarily high nonzero coefficients give $F(s)/s\to\infty$, hence $m(s)\to\infty$. Work sufficiently far to the right. Fix $0<\delta<1/4$ and abbreviate
$$
 m=m(s),\qquad \rho=m^{-\delta},\qquad L=m\rho .
$$
Call $s$ good if
$$
 m(s-8\rho)\ge m/2,\qquad m(s+8\rho)\le 2m.                    \tag{1}
$$
The bad set has finite length on a right half-line. Indeed on the interval where $2^j\le m(s)<2^{j+1}$ the two conditions hold if both shifted points remain in that interval. Its excluded ends have total length at most $16\cdot 2^{-j\delta}$. Empty levels and endpoints do not affect the bound. In particular every sufficiently far right interval of length one contains a good point. No bound on jumps of $m$ has been assumed.

## 3. A patch with many usable centers

At a good $s$ choose $w_{\max}=s+i\theta$, $|\theta|\le\pi$, with $|f(e^{w_{\max}})|=e^{F(s)}$. In the auxiliary complex $z$-plane write $D_r=\{|z|<r\}$ and put
$$
 h(z)=e^{-F(s)} f(\exp(w_{\max}+\rho z)),\qquad u(z)=L^{-1}\log|h(z)|.
$$
We have $u(0)=0$, $u\le16$ on $D_8$, and $u(z)\le-1/2$ there for $\Re z\le-1$. These follow by integrating the slope bounds in (1). We prove that a fixed positive area inside $D_3$ consists of points with
$$
 u>-1/2,\qquad c\le |\nabla u|\le C                               \tag{2}
$$
for absolute positive constants. All area integrals below use ordinary planar area.

Jensen's formula at radius $7$ (or a limit of radii increasing to $7$) gives at most $16 L/\log(7/5)$ zeros $a$ of $h$ in $D_5$, counted with multiplicity. In $D_5$ write
$$
 u=v+L^{-1}\sum_a\log |z-a| .
$$
The remainder $v$ is harmonic and has bounded $L^1(D_5)$ norm independently of $s$. Indeed $u^+\le 16$ and its disk mean is nonnegative by subharmonicity and $u(0)=0$, so $\int|u|$ is bounded. The logarithms have uniformly bounded absolute integrals there. Interior harmonic estimates bound the first two derivatives of $v$ in $D_4$. Since $|z-a|^{-1}$ has uniformly bounded $L^{3/2}(D_4)$ norm, the triangle inequality yields
$$
 \|\nabla u\|_{L^{3/2}(D_4)}\le C_0.                              \tag{3}
$$
The derivative bounds are understood away from the zeros of $h$ in the indicated disk.

Use $v_0=\max(u,-1/2)$, locally Lipschitz even at zeros. Its mean on $D_{1/4}$ is at least zero, while it equals $-1/2$ on $D_{1/4}-2$. Integrating along horizontal segments gives
$$
 |D_{1/4}|/2
 \le \int_{D_{1/4}}\int_0^2 |\nabla v_0(z-t)|\,dt\,dA(z)
 \le 2\int_{D_3\cap\{u>-1/2\}}|\nabla u|\,dA .
$$
The truncation has zero gradient almost everywhere on its constant set. The contribution below $c$ is at most $c|D_3|$, and above $C$ at most $C_0^{3/2}/\sqrt C$ by (3). Choosing $c$ small and $C$ large proves (2) on a set of area at least a fixed $\eta>0$.

## 4. Analytic inverse branches

Fix a constant $B$ so large that $cB/2>20$. For each $a$ discard $D(a,2B/L)$ from the centers of (2). This costs $O(B^2/L)$ area. On the remainder in $D_3$,
$$
 \int \frac1L\sum_a |z-a|^{-2}\,dA(z)=O(\log L),
$$
by radial integration outside those disks. Discard also points at which this sum including $1/L$ exceeds $\sqrt L$. This costs $O((\log L)/\sqrt L)$. At least $\eta/2$ area survives for large $s$.

For any surviving $z_*$ the disk of radius $B/L$ about it is zero-free. A holomorphic branch $P=L^{-1}\log h$ there satisfies $|P'(z_*)|=|\nabla u(z_*)|$ and
$$
 \sup_{D(z_*,B/L)}|P''|\le C_1+4\sqrt L .
$$
Indeed the harmonic part has bounded second derivatives and the distances to all listed zeros decrease by at most a factor two. Thus $P'$ throughout that disk differs from $P'(z_*)$ by at most $B(C_1+4\sqrt L)/L<c/2$. Integrating the **complex** derivative relative to this fixed value along straight segments gives lower and upper Lipschitz constants $c/2$ and $C+c/2$ for $P$. In the original log coordinate $w=w_{\max}+\rho z$,
$$
 W(w)=F(s)+L P((w-w_{\max})/\rho)
$$
is a branch of $\log f(e^w)$ on $D(w_*,B/m)$ with $w_*=w_{\max}+\rho z_*$. Its two constants are $(c/2)m$ and $(C+c/2)m$. In particular $W$ is univalent and its image contains $D(W(w_*),20)$, by the boundary distance estimate (or Rouché).

Choose a maximal $4B/L$-separated family of surviving centers. The covering by disks of that radius shows that its size is at least
$$
 N(s)\ge c_2 L^2=c_2 m^{2-2\delta}                                   \tag{4}
$$
where $N(s)$ denotes the number chosen. Their $w$-disks of radius $B/m$ have mutual distances at least $2B/m$. All lie in $D(w_{\max},4\rho)$, hence in $K_s=\overline{D(s,10)}$, with real parts greater than $s-1$, for large $s$.

For each individual center select a good $s'$ in
$[\Re W(w_*),\Re W(w_*)+1]$. This is possible uniformly since, by (1) and (2),
$$
 \Re W(w_*)\ge F(s)-L/2,\qquad F(s)-F(s-1)\ge4L
$$
once $8\rho<1$. In particular
$$
 s'-1\ge F(s-1),\qquad s'\ge s+1.                                  \tag{5}
$$
Choose $j\in\mathbb Z$ with $|2\pi j-\Im W(w_*)|\le\pi$. The translated disk $K_{s'}+2\pi i j$ lies strictly inside the image disk of radius $20$ since $10+\sqrt{1+\pi^2}<20$. Hence
$$
 \psi:K_{s'}\to K_s,\qquad \psi(v)=W^{-1}(v+2\pi i j)
$$
is defined on a neighborhood of the closed disk and satisfies
$$
 f(e^{\psi(v)})=e^v,\qquad
 \frac{\alpha}{m}|v-v'|\le|\psi(v)-\psi(v')|\le\frac{\beta}{m}|v-v'|,  \tag{6}
$$
for fixed $0<\alpha\le\min(1,2B)$ and $\beta<\infty$, by the two estimates for $W$. Distinct child images are separated by at least $\alpha/m$. The translation in (6) allows any next maximizing argument. Injectivity of the exponential on a full $K_{s'}$ is unnecessary.

## 5. Iteration and packing

Start with a good $s_0$ larger than every threshold used above and with $s_0-1\ge\log R$. Repeat (4)–(6) at every child, selecting its own centers and next radii. We can ensure $\beta/m<1/2$ throughout. A cylinder of depth $n$ is the image of $K_{s_n}$ under a composition of $n$ successive inverse maps. These are nested compact sets along each path, with diameters at most $20\cdot 2^{-n}$. Their limit set $K$ is compact, with disjoint cylinders of each fixed depth.

For a path let $w_j$ be the limit point beginning at level $j$. Every $w_j$ lies in a child image with $\Re w_j>s_j-1$. Thus $f^j(e^{w_0})=e^{w_j}$, and (5) gives $s_j-1\ge F^{\circ j}(s_0-1)\ge\log M^j(R)$ and thus $|e^{w_j}|\ge M^j(R)$. The entire root limit set lies in the one disk of radius $4\rho(s_0)$ around the root maximum. Taking this radius less than $1/4$ makes the exponential bi-Lipschitz there (integrate its derivative relative to its central value). Therefore $\exp K\subset A_R(f)$ and it suffices to bound $\dim_P K$ from below.

Give children equal conditional mass at every vertex and push the resulting probability to $K$. For a point $w\in K$ along one path put $m_j=m(s_j)$ and
$$
 r_n=\tfrac12\prod_{j=0}^{n-1}\frac{\alpha}{m_j}.
$$
Any other path that differs in its first $n$ choices splits at some $k<n$. Separation at that split and the lower bounds in (6) through the common prefix give distance at least $\prod_{j=0}^k(\alpha/m_j)\ge 2r_n$. Consequently
$$
 \mu(B(w,r_n))\le\prod_{j<n} N(s_j)^{-1}
 \le c_2^{-n}\exp\left(-(2-2\delta)\sum_{j<n}\log m_j\right).
$$
As $m_j\to\infty$, the sum divided by $n$ tends to infinity. For every $0<t<2-2\delta$, $\mu(B(w,r_n))\le r_n^t$ eventually along each path.

For clarity, take any bounded set $E$ of upper box dimension less than $t$, replacing it by its closure. Choose $d$ between that dimension and $t$. For all large $l$ at most $O(2^{ld})$ squares of diameter at most $2^{-l-1}$ cover $E$. In each that meets
$$
 E_l=\{w\in E\cap K:\ \mu(B(w,2^{-l}))\le 2^t 2^{-lt}\}
$$
choose one such point. Its ball covers the square, so $\sum_l\mu(E_l)<\infty$. Every point in $E\cap K$ belongs to infinitely many $E_l$ by taking $2^{-l}\le r_n<2^{-l+1}$. Thus $\mu(E)=0$. A countable cover of $K$ by such sets is impossible. This is the upper-box-cover definition of packing dimension and proves $\dim_P K\ge 2-2\delta$ on taking $t$ up to that value.

Finally $\delta$ may be arbitrarily small, with the starting radius chosen anew and the same prescribed $R$. The ambient upper bound gives $\dim_P A_R(f)=\dim_P I(f)=2$. The small radii used for the mass estimate can have arbitrarily large gaps between successive logarithmic scales, so the proof gives no analogous assertion about Hausdorff dimension.
