# A uniform zero-field pressure bracket and a positive polynomial series that detects the Ising transition

Denis Titov · PC-625 · partial result

## 1. Statements and scope

Use one copy of each nearest-neighbour bond of the simple cubic lattice, coupling $K=\beta J\ge0$, field $h$ in the exponent and natural logarithms. Write $P(K,h)$ for the thermodynamic log partition function per site, $P=P(K,0)$, $m(h)=\partial_h P(K,h)$ for $h>0$ and $m_+=m(0+)$. Write $\chi=\lim_{h\downarrow0}m(h)/h$ (allowed to be infinite). In the disordered phase this is the zero-field susceptibility in these units. Put $y=e^{-4K}$.

The starting data are the first Fourier moments $g_k$ of the Lee–Yang zero measure. Each is an explicitly finite integer polynomial in $y$ of degree at most $3k$. They are related by an invertible triangular change of basis to the moments in Li, Li, Qi and Sun [L], §§5–7. Their Theorem 5.3 gives a direct truncation error at most $1/\sqrt n$, of this order in the ordered phase. Our improvement concerns truncation at a fixed amount of moment data. The cost of generating those data can grow very rapidly.

**Theorem 1 (uniform bracket).** For integer $N\ge1$, use only $g_1,\ldots,g_{N-1}$. The explicit bounds in §3 give a common interval for $P(K,h)$ and the pressure per site of every periodic cube of side $L\ge\max(3,N)$. Its length is at most

$$
\frac{1-\tanh(N|h|)}{N}.
$$

For periodic cubes the difference from bulk is in fact uniformly $o(1/L)$ over both coupling and field (Theorem 4 in §9). At $h=0$ the upper endpoint $U_N^{(1)}$ is $3K$ plus a polynomial of degree at most $3(N-1)$ in $y$. Uniformly for $0\le K<\infty$,

$$
U_N^{(1)}-P=\frac{m_+\log 2+o(1)}{N}.
$$

In particular $2U_{2N}^{(1)}-U_N^{(1)}$ has uniform error $o(1/N)$. This last assertion is asymptotic. The integral bracket is certified at every finite $N$. Section 10 combines the direct expansion with this approximation at the same data cost. It gives an upper bound at least as tight as either and preserves the first $N-1$ orders about infinite temperature.

**Theorem 2 (positive increments).** For $c\ge1$ put

$$
a_c=\tfrac12\log(2+2c),\qquad
w_{jk}^{(c)}=\int_0^1\frac{t^{k-1}-t^{2j-k-1}}{1+2ct^j+t^{2j}}\,dt,\qquad
U_j^{(c)}=3K+\frac{a_c}{j}-\sum_{k=1}^{j-1}g_k w_{jk}^{(c)} .
\tag{1}
$$

Use $c=4$ and set

$$
S_N=\frac1N\sum_{j=N}^{2N-1}U_j^{(4)},\quad
D_N=S_N-S_{2N},\qquad
H=\int_0^\infty\frac{x\,dx}{4+\cosh(2x)} .
$$

Then $D_N$ is a strictly positive polynomial **on** $0\le y\le1$ of degree at most $3(4N-2)$, with no assertion of coefficientwise positivity. One has

$$
P=3K+a_4-\sum_{r=0}^\infty D_{2^r},\qquad
D_N\le S_N-P\le10 D_N,\qquad S_N-P\le \frac5{2N}.
\tag{2}
$$

There are explicit absolute constants $0<b<B$ such that

$$
b\,m(1/N)\le N D_N\le B\,m(1/N).
\tag{3}
$$

**Theorem 3 (phase test).** Without assuming a critical exponent,

$$
\lim_{N\to\infty}N D_N=\tfrac12 a_4\log(2)\,m_+,\qquad
\lim_{N\to\infty}N^2 D_N=\tfrac32 H\chi
\tag{4}
$$

where the second identity includes $+\infty$. In particular, among finite $K$ the critical coupling is the unique one for which $ND_N\to0$ and $N^2D_N\to\infty$. These are limits of explicit polynomials, not a finite decision test. If the logarithmic field exponent exists at criticality, it equals $-\lim_{N\to\infty}\log(ND_N)/\log N$, and conversely.

The series uses unbounded orders. We obtain neither a fixed-dimensional Onsager-type formula nor a decision on D-finiteness of $P$ in $\tanh K$. The first theorem is an accelerated reconstruction. The second and third use differences of pressure approximants alone, with no derivatives or division by an unknown pressure error.

## 2. Local data, the thermodynamic measure and the field

For $h\ge0$ put $t=e^{-2h}$. On a periodic cube of volume $V=L^3$, $L\ge3$, factoring out the all-plus term gives

$$
Z_L=e^{V(3K+h)}Q_L(t),\qquad
Q_L(t)=\sum_{A\subseteq V} t^{|A|}y^{|\partial A|/2}.
$$

Here $V$ also denotes the vertex set and $\partial A$ is the set of crossing bonds. Its half-size is $3|A|-e(A)$, with $e(A)$ the number of internal bonds. By the Lee–Yang circle theorem [L, §5], $Q_L$ has roots on the unit circle. Their empirical angle distribution $\mu_L$ is even, of mass one, and

$$
g_{k,L}=\int\cos(k\theta)\,d\mu_L=-\frac{k}{V}[t^k]\log Q_L(t).
\tag{5}
$$

**Locality.** For $L>k$, $g_{k,L}=g_k$ is independent of $L$. To see this give every vertex a variable $z_v$ in place of $t$. Set variables outside the support of a monomial to zero. Disconnected supports give zero in the formal logarithm because the resulting partition polynomial factors over connected components. By translation, the coefficient in (5) with its prefactor equals the negative of the degree-$k$ coefficient after setting all variables equal to $t$ in

$$
\frac{z_0\partial_{z_0}Q_L}{Q_L}.
$$

This pins the support at the origin, includes the multiplicity at that vertex, and gives integral coefficients by formal inversion. In every product of total degree $k$ the $y$-degree is at most $3k$.

A connected support of at most $k$ vertices lifts uniquely with its origin fixed. Lift a spanning tree by unit steps. Each remaining edge closes a cycle of length at most $k<L$, hence of zero winding. Conversely a connected support upstairs projects injectively since intrinsic distances are at most $k-1$. An additional adjacency would give a nonzero winding in at most $k$ steps. This bijection preserves all induced edges and monomial weights, including multiplicities. It proves the assertion and supplies a finite algorithm.

By compactness and uniqueness of trigonometric moments there is a weak limit $\mu$ with these moments. The change from $\cos^{2k}(\theta/2)$ in [L] follows from $\cos(k\theta)=T_k(2\cos^2(\theta/2)-1)$ with $T_k$ the Chebyshev polynomial. The field derivative in finite volume and its limit for $h>0$ are the integrals against $\mu_L$ and $\mu$ of

$$
p_h(\theta)=\frac{\sinh(2h)}{\cosh(2h)-\cos\theta}
=\frac{1-t^2}{|1-te^{i\theta}|^2}.
$$

Indeed the logarithmic derivative of the product over roots gives $1+2\sum_{k\ge1}g_{k,L}t^k$. These derivatives are increasing in $h$ by convexity, at least $\tanh h$ by the minimum of $p_h$ and at most one by the spin bound. This passes to the limit. Integrate back from infinite field, where the normalized pressure correction vanishes. Domination by $1-\tanh h$ gives even at $h=0$

$$
P(K,h)=3K+|h|+\int_{|h|}^{\infty}(1-m(u))\,du,\qquad
m(h)=\int p_h\,d\mu\quad(h>0).
\tag{6}
$$

The expression is differentiable at every positive field by continuity of the integral defining $m$. The free cube differs by at most $3K/L$ in pressure per site by deleting its seam bonds. Fixed exterior spins add at most $6K/L$ relative to the free cube. The same argument applies to any change with total bond or field cost $o(V)$ at fixed $K$.

Finally

$$
\frac{m(h)}{\tanh h}=\int\frac{d\mu(\theta)}{1-\cos^2(\theta/2)\operatorname{sech}^2 h}
\ \uparrow\ \int\frac{d\mu(\theta)}{\sin^2(\theta/2)}=\chi
\quad(h\downarrow0).
\tag{7}
$$

Thus $m(h)/h$ is nonincreasing in $h$, and

$$
\min(1,x)m(h)\le m(xh)\le\max(1,x)m(h) \quad (x,h>0).
\tag{8}
$$

## 3. Finite reconstruction and pressure bounds

For $j\ge1$, $c\ge1$ let

$$
R_j^{(c)}(h,\theta)=\frac{c+\cos(j\theta)}{c+\cosh(2jh)},\qquad
B_j^{(c)}(h)=\int p_h(\theta)(1-R_j^{(c)}(h,\theta))\,d\mu(\theta).
$$

The pole cancels exactly. With $t=e^{-2h}$,

$$
p_h(1-R_j^{(c)})=
\frac{1-t^2}{1+2ct^j+t^{2j}}
\left|\sum_{r=0}^{j-1}(te^{i\theta})^r\right|^2,\qquad
B_j^{(c)}=\frac{1-t^{2j}+2\sum_{k=1}^{j-1}g_k(t^k-t^{2j-k})}{1+2ct^j+t^{2j}} .
\tag{9}
$$

These identities follow by multiplying the geometric sum by $1-te^{i\theta}$. In particular they hold for finite tori with the same moments. We have $0\le R_j^{(c)}\le1$. Integrating $1-B_j^{(c)}$ from zero to infinity gives $U_j^{(c)}-3K$ in (1). For the constant term use
$1-\sinh(2jh)/(c+\cosh(2jh))$ and its primitive $h-\log(c+\cosh(2jh))/(2j)$. Thus

$$
E_j^{(c)}=U_j^{(c)}-P=\int_0^\infty\int p_h R_j^{(c)}\,d\mu\,dh \ge 0.
\tag{10}
$$

For $c=1$, write $B=B_N^{(1)}$, $A=\tanh^2(Nh)$ and $C=\min(1,B/A)$ for $h>0$. Since $R_N^{(1)}\le1-A$,

$$
A m\le B\le m\le C,\qquad C-B\le (1-A)C\le\operatorname{sech}^2(Nh).
$$

In (6) use $C$ instead of $m$ for the lower endpoint and $B$ for the upper. Integration proves the claimed common bracket. The point $h=0$ in the integrands requires no value. An especially simple explicit bracket at zero is $[U_N^{(1)}-1/N,U_N^{(1)}]$.

**Two refinements.** For $0<h<1/N$ the upper estimate for $m(h)$ can be reduced to $\min(C(h),C(1/N))$ by monotonicity. This keeps the bracket valid for all the same tori. Its zero-field width is at most

$$
\frac{m(1/N)}{N\tanh^2(1)}
\left(1+\int_1^\infty x\operatorname{sech}^2 x\,dx\right).
\tag{11}
$$

Use $C(1/N)\le m(1/N)/\tanh^2(1)$ below the split and $C-B\le m(h)\operatorname{sech}^2(Nh)/A$ above it, then (8). Thus it is $O(N^{-2})$ at fixed $K<K_c$. More generally $m(h)=O(h^\alpha)$ gives $O(N^{-1-\alpha})$ for $0<\alpha\le1$.

In addition the periodic pressure $P_L$ is an upper bound on $P$. With the two transverse sizes fixed, the transfer matrix in the remaining direction is a positive diagonal congruence of a tensor power of the two by two matrix with entries $e^{Kss'}$, $s,s'=\pm1$. Its eigenvalues are nonnegative. The pressure is the log of their $\ell^L$ norm divided by transverse area, hence decreases weakly as that size increases. Increase the three sizes in turn and take a limit. From (10) at $j=L$ we therefore obtain

$$
0\le P_L(K,0)-P
\le\int_0^\infty m(h)\operatorname{sech}^2(Lh)\,dh
\le\min\left(\frac1L,\frac{\chi\log2}{L^2}\right).
\tag{12}
$$

The last bound uses $m(h)\le\min(1,\chi h)$ with the extended-real convention.

## 4. Positive pressure differences

For $c=4$ put $I_j=\int_0^\infty m(h)/(4+\cosh(2jh))\,dh$. Equation (10) gives

$$
3 I_j\le E_j^{(4)}\le5 I_j,\qquad
I_{2j+1}\le I_{2j}\le I_j/2.
$$

The last step uses $m(h/2)\le m(h)$ after rescaling. Pair the terms $2j,2j+1$ of $S_{2N}$ with $j$ of $S_N$. With $\overline I_N=N^{-1}\sum_{j=N}^{2N-1} I_j$ this gives

$$
\tfrac12\overline I_N\le D_N\le S_N-P\le5\overline I_N\le5/(2N).
$$

Indeed $(4+\cosh(2x))^{-1}\le\operatorname{sech}^2(x)/2$. As $S_1=3K+a_4$, telescoping proves (2), uniformly and absolutely for the correction to $3K$. Substitute $h=x/N$ and use (8) for the explicit constants

$$
b=\tfrac12\int_0^1\frac{x}{4+\cosh(4x)}\,dx,\qquad
B=5\int_0^\infty\frac{\max(1,x)}{4+\cosh(2x)}\,dx.
$$

This proves (3), also at $y=0$ by continuity with $m(h)=1$. The lower bound would not follow by simply dropping the cosine for $c=1$, since atoms may lie exactly at its minima.

## 5. Leading bias without a density hypothesis

We prove the stronger assertion, for every fixed $c\ge1$,

$$
\sup_{0\le K<\infty}|jE_j^{(c)}-a_c m_+|\longrightarrow0.
\tag{13}
$$

Here are details of the small-angle limit. By continuity of spontaneous magnetization for the nearest-neighbour cubic ferromagnet [A, Corollary 1.5], $m_+(K)$ is continuous. For fixed positive field $m_K(h)$ is continuous in $y\in[0,1]$ by polynomial locality and the uniformly convergent Fourier series. At $y=0$ all $g_k=0$ and $\mu$ is uniform, so set $m(h)=m_+=1$ there. The supercritical lower bound in [D, Theorem 2.1 with correction] gives $m_+(K)\to1$ as $K\to\infty$. Monotone convergence of continuous functions to a continuous limit on this compact interval gives uniform convergence $m_K(h)\to m_+(K)$ as $h\downarrow0$.

Take any sequence $y_j\to y_*$, with corresponding measures $\mu_j$ (infinite volume), and put $m_*=m_+(y_*)$. Fix $x>0$. On the compactified half-line $[0,\infty]$ push the finite measure $p_{x/j}(\theta)\,d\mu_j$ forward by $s=j|\theta|$, $|\theta|\le\pi$. Its mass tends to $m_*$. For every $z>0$ the ratio

$$
\frac{p_{z/j}(\theta)}{p_{x/j}(\theta)}\longrightarrow
r_z(s)=\frac{z}{x}\frac{4x^2+s^2}{4z^2+s^2}
$$

has vanishing uniform error on $0\le s\le\pi j$. Indeed the exact ratio is the quotient of the two hyperbolic sines times
$(\sinh^2(x/j)+\sin^2(s/(2j)))/(\sinh^2(z/j)+\sin^2(s/(2j)))$. Use Taylor expansion on compact sets and $\sin(s/(2j))\ge s/(\pi j)$ for the tails, where the second factor differs from one by $O_{x,z}(s^{-2})$.

Every subsequential weak limit therefore integrates each $r_z$ to $m_*$ by the field formula. The unique such measure is

$$
m_*\frac{4x}{\pi(4x^2+s^2)}\,ds,\qquad 0\le s<\infty,
$$

with zero mass at infinity. Direct integration verifies it. For uniqueness, $r_x=1$ and the linear span contains $(4z^2+s^2)^{-1}$ for $z\ne x$, hence its uniform closure contains these functions for all $z>0$. Partial fractions and continuity under coalescing parameters make that closure an algebra. It separates points including infinity, so is dense by Stone–Weierstrass. This proof also covers $m_*=0$.

Since the limit has no mass at infinity we may integrate $\cos s$ by continuous cutoffs and then use the elementary Fourier transform of the Cauchy density. Consequently

$$
\int p_{x/j}(\theta)\cos(j\theta)\,d\mu_j\longrightarrow m_* e^{-2x}.
$$

Substitute $h=x/j$ in (10). The domination $(c+1)/(c+\cosh(2x))$ is integrable, and the limiting integral divided by the factor $m_*$ is

$$
\int_0^\infty \frac{c+e^{-2x}}{c+\cosh(2x)}\,dx
=\int_0^\infty\left(1-\frac{\sinh(2x)}{c+\cosh(2x)}\right)dx=a_c.
$$

The limit is zero when $m_*=0$. Compactness and the arbitrary converging parameter sequence prove (13). It gives Theorem 1 and, by averaging $1/j$ over $[N,2N)$, $N(S_N-P)\to a_4\log(2)m_+$ uniformly. Subtract at $2N$ to obtain the first limit of (4).

## 6. Susceptibility and the transition

Suppose first $\chi<\infty$. Write $f_j(x,\theta)=j\,p_{x/j}(\theta)$. For fixed $x>0$ this converges off zero to $x/\sin^2(\theta/2)$. The same expression dominates it, by the pointwise identity used in (7) and $j\tanh(x/j)\le x$. In (10) write $h=x/j$ and take $c=4$. In $j^2 E_j^{(4)}$ the integrated error from replacing $f_j$ by its limit tends to zero, even when multiplied by $4+\cos(j\theta)$, by domination using $5H\chi$. Thus

$$
j^2 E_j^{(4)}
=4H\chi+H\int\frac{\cos(j\theta)}{\sin^2(\theta/2)}\,d\mu+o(1).
$$

The cosine integral need not decay for an atomic measure. In $N^2(S_N-P)$ it occurs with weights $N/j^2$ for $N\le j<2N$. These weights sum to $1/2+o(1)$ and their exponential sum tends to zero for every $\theta\ne0\bmod 2\pi$ by summation by parts (bound $2/(N|1-e^{i\theta}|)$). Domination against the finite measure $d\mu/\sin^2(\theta/2)$ gives

$$
N^2(S_N-P)\to 2H\chi.
$$

Subtracting the value at $2N$ with factor $1/4$ gives (4). If $\chi=\infty$ use $N^2D_N\ge b N m(1/N)\to\infty$ directly. The averaging therefore handles atoms, and the lower estimate prevents cancellation at criticality. For example $(S_N-6S_{2N}+8S_{4N})/3$ has error $o(N^{-2})$ at fixed $K<K_c$ and $o(N^{-1})$ uniformly. Equation (3) transfers logarithmic exponents because $m(h)$ is squeezed between its values at $1/(N+1)$ and $1/N$ on each such interval.

Here we specify the standard Ising inputs to the phase interpretation. The positive-field magnetization is the usual infinite-volume magnetization, for example by using free boxes. Indeed their mean spin converges to the derivative in (6) by convergence of convex pressures and differentiability. By ferromagnetic monotonicity that mean tends to the infinite-volume one-point function, as seen by sandwiching sites a fixed distance inside the box between a smaller centred box and infinite volume, then sending that distance to infinity. The zero-field right limit is the convention in [D]. For $K<K_c$ the free-box mean spin divided by $h$ is at most its zero-field susceptibility per site by (7) applied to the empirical distribution of Lee–Yang zeros of that box. That susceptibility is bounded above by the infinite correlation sum by the Griffiths inequalities, finite by [D, Theorem 2.1]. Conversely the limiting ratio dominates each centred free-box spin response at zero by taking the volume limit first at positive field and then sending the field to zero. Increasing the centred box gives the free infinite-volume correlation sum by monotone convergence. At zero magnetization free and plus states coincide by monotone coupling. This proves the stated susceptibility identification. At and below $K_c$ the right limit vanishes by [A]. Above $K_c$ it is positive. We prove divergence of $\chi$ at $K_c$ in the next section, also a consequence of the usual critical field bound in [D].

## 7. A finite lower certificate for the critical coupling

The field sample used in §3 can itself be used to bound $K_c$. For every $K\ge0$, $h>0$ and any upper bound $u\in[m_K(h),1]$,

$$
\boxed{\displaystyle K_c\ \ge\ \left(K+\frac{h}{6u}\right)\sqrt{1-u^2}.}
\tag{14}
$$

In particular take $u=C(h)$ from §3 (strictly positive). The extra field term comes from comparing different couplings while decreasing the external field.

For the proof the Griffiths–Hurst–Sherman inequality in [D, proof of Lemma 2.8] yields on a periodic cube at positive field

$$
\partial_K m_L\le 6m_L\,\partial_h m_L.
$$

In detail, for the derivative of the spin at zero, the covariance with an edge product is at most the sum of its covariances with the two endpoint spins, each multiplied by the mean of the other spin. Sum over edges and use translation invariance and degree six. For $u'>u$ choose large $L$ so $m_L(K,h)<u'$. Along $(K+s,h-6u's)$ the derivative is at most $6(m_L-u')\partial_h m_L$. Thus the value cannot increase to $u'$ and stays at most its starting value for $0\le s<h/(6u')$. Send $L$ to infinity **at positive field**, then $s$ up to the endpoint. For the latter step use monotonicity in the coupling to bound the spontaneous magnetization at every smaller coupling and continuity from [A]. This gives $m_+(K+h/(6u'))\le u$. Let $u'\downarrow u$. Apply $m_+(K')\ge\sqrt{1-(K_c/K')^2}$ from [D] if $K'=K+h/(6u)>K_c$. If $K'\le K_c$ the bound is immediate. This proves (14).

At $K=K_c$, with $u=m_{K_c}(h)$, (14) implies

$$
h\le\frac{6K_c\,u^3}{\sqrt{1-u^2}(1+\sqrt{1-u^2})}.
$$

Since $u\to0$, this proves $m_{K_c}(h)\gtrsim h^{1/3}$ and $\chi=\infty$, completing Theorem 3. In particular $D_N(K_c)\gtrsim N^{-4/3}$.

**A convergent implementation.** At order $N$ take $t=N/(N+1)$, $h=-\tfrac12\log t$. Maximize (14) with $u=C(h)$ over $y=r/N$, $1\le r\le N$, $K=-\tfrac14\log y$. Keep the running maximum. All filter values are rational at these arguments. Square roots and logarithms can be enclosed to arbitrary accuracy, for instance rounding all candidates down with errors at most $1/N$. The result increases weakly to $K_c$. Indeed along grid points approaching any fixed $K<K_c$, the field tends to zero and $Nh\to1/2$. By monotonicity in $K$ and a fixed intermediate coupling strictly below criticality, $m(h)=O(h)$ there. Hence $C(h)\to0$ and the limit inferior of the maximum is at least $K$. Then send $K$ up to $K_c$. There is no matching finite upper certificate here and no claim of a competitive numerical critical temperature. Theorem 8.1 of [L] already gives a converging one-sided scheme by a different threshold construction.

## 8. Resolution and limitations

The $1/N$ scale in Theorem 1 cannot in general be improved using only $N-1$ moments and the spin bound, even within one-dimensional ferromagnets. Compare an infinite chain with a periodic ring of length $N\ge3$ at the same $K$. They share those moments by the lifting argument. At zero field the transfer eigenvalues $2\cosh K$ and $2\sinh K$ give a pressure difference $\log(1+\tanh^N K)/N$, with supremum $(\log2)/N$ over $K$. This illustrates the information lost in a finite prefix. It is not an impossibility result for the specified infinite cubic lattice, where (13) in fact permits extrapolation.

The calculation applies the Lee–Yang representation from [L] with different polynomial weights. None of the phase statements assumes a fitted exponent, smooth zero density, or interchange of a finite-torus spontaneous moment and the thermodynamic limit. The series in (2) has a constructive tail at all temperatures. It still needs successively larger connected supports. We leave the requested stronger representation and the alternative differential obstruction open.

## References for §§1–8

- [L] J. Li, Y. Li, Y. Qi and H.-Y. Sun, [An exact solution to the three-dimensional Ising model: the arithmetic construction](https://arxiv.org/abs/2612.31314), in particular Theorem 5.3, §§6.7, 7.1–7.3 and Theorem 8.1. We use the classical circle theorem in the form used there and rederive the local moments and reconstruction.
- [A] M. Aizenman, H. Duminil-Copin and V. Sidoravicius, [Random currents and continuity of Ising model's spontaneous magnetization](https://arxiv.org/abs/1311.1937), Corollary 1.5.
- [D] H. Duminil-Copin and V. Tassion, [A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model](https://arxiv.org/abs/1502.03050), Theorem 2.1 and proof of Lemma 2.8, with the [published correction](https://doi.org/10.1007/s00220-018-3118-8). We use the standard ferromagnetic correlation inequalities as in that paper.

## 9. Periodic cubes have no uniform surface-order bias

The explicit $1/L$ bound in (12) can be improved asymptotically for the periodic cubic model itself, uniformly even along temperature sequences varying with the size.

**Theorem 4.** With nearest-neighbour isotropic ferromagnetic interaction in three dimensions,

$$
\lim_{L\to\infty}L\,\sup_{K\ge0,\ h\in\mathbb R}
\big(P_L(K,h)-P(K,h)\big)=0.
\tag{15}
$$

The difference is nonnegative as proved in §3. We claim no explicit rate in (15) or optimal finite-size exponent.

**Proof.** For even $L$ let $M_L=L^{-3}\sum_z\sigma_z$ in zero field, and take a sequence $K_L\to K_*\in[0,\infty]$. We first prove

$$
\liminf_L {\mathbb E}_{L,K_L,0}M_L^2\ \ge\ m_+(K_*)^2.
\tag{16}
$$

For finite $K_*>0$ use the periodic infrared bound [B, Theorem 3.3]. With
$G_L(z)=\mathbb E(\sigma_0\sigma_z)$ and unnormalized Fourier transform on the torus it gives

$$
0\le \widehat G_L(k)\le C/(K_L |k|^2),\qquad
k\in(2\pi/L)\mathbb Z^3\cap[-\pi,\pi)^3,\quad k\ne0.
$$

This is the nearest-neighbour case of [B], using $1-\frac13\sum_i\cos k_i\gtrsim |k|^2$ and absorbing the fixed coupling normalization in $C$. Let $A_r$ be the spin average on a fixed $r$-cube and $w_r$ its normalized site weights. By translation invariance and Parseval,

$$
0\le\mathbb EA_r^2-\mathbb EM_L^2
=L^{-3}\sum_{k\ne0}|\widehat w_r(k)|^2\widehat G_L(k)
\le C'/(K_L r)\quad (r\le L).
\tag{17}
$$

Indeed up to radius $1/r$ use $|\widehat w_r|\le1$ and group integer frequencies by unit annuli with $O(n^2)$ points at radius $n\ge1$. Outside, bound $|k|^{-2}$ by $r^2$ and use $L^{-3}\sum|\widehat w_r(k)|^2=r^{-3}$.

Every local subsequential limit is a translation-invariant zero-field Gibbs state at $K_*$ by passage in the finite-range conditional probabilities. By Raoufi [R, Theorem 1] it is a mixture of the plus and minus states (the cubic lattice is amenable and transitive, the interaction invariant, ferromagnetic, irreducible and summable). Both states have $\mathbb EA_r^2\ge m_+(K_*)^2$ by Jensen. Take the lower limit in (17) for fixed $r$, then let $r\to\infty$. The case $K_*=0$ is automatic. If $K_*=\infty$, use monotonicity of zero-field two-point correlations in the coupling to compare with every fixed finite coupling and send it to infinity. This proves (16).

For any fixed $x>0$ we now have

$$
m_{L,K_L}(x/L)\longrightarrow m_+(K_*).
\tag{18}
$$

For the lower bound, if $m_+(K_*)>0$, take $0<v<w<m_+(K_*)$. By (16), $|M_L|\le1$ and symmetry, the zero-field probability of $M_L\ge w$ is bounded below by some $p>0$. Under the exponential tilt $\exp(xL^2 M_L)$ the probability of $M_L\le v$ is at most $p^{-1}\exp[-xL^2(w-v)]$. Let $v$ approach the indicated limit. For zero right limit the lower bound is immediate. For the upper bound compare with any fixed positive field $h_0$ by monotonicity. At that field the common moment bound in §3 gives $|m_{L,K_L}(h_0)-m_{K_L}(h_0)|\le\operatorname{sech}^2(Lh_0)$. Use continuity at positive field, then send $h_0$ down to zero.

Finally for $x>0$ both magnetizations at $x/L$ lie in the same bracket of length at most $\operatorname{sech}^2 x$, and the bulk one has the same limit by §5. Thus

$$
L\sup_h |P_L(K_L,h)-P(K_L,h)|
\le\int_0^\infty |m_{L,K_L}(x/L)-m_{K_L}(x/L)|\,dx\longrightarrow0
$$

by (6) and dominated convergence. Compactness in $y$ makes the conclusion uniform in $K$. For odd $L$ sandwich its pressure between those for the even sizes $L-1$ and $L+1$ at **the same** coupling and field by the transfer argument in §3. This proves (15).

**Additional references for §9 only**

- [B] M. Biskup, [Reflection positivity and phase transitions in lattice spin models](https://arxiv.org/abs/math-ph/0610025), Theorem 3.3, finite even torus infrared bound.
- [R] A. Raoufi, [Translation-invariant Gibbs states of the Ising model: General setting](https://arxiv.org/abs/1710.07608), Theorem 1.

## 10. Matching the high-temperature coefficients at fixed data cost

There is a useful way to combine the direct truncation of [L] with (9). Put $\lambda=\cos^2(\theta/2)$, $z=\operatorname{sech}^2h$, $M_k=\int\lambda^k\,d\mu$. For integers $r\ge0$, $j\ge1$, $r+j=N$, replace the residual $R_N^{(1)}$ by

$$
R_{j,r}=(z\lambda)^r R_j^{(1)} .
$$

Write $U_{j,r}$ for the corresponding zero-field upper endpoint (integrate one minus the new field approximation as in §3) and $V_N=\min_{j+r=N} U_{j,r}$. Then

$$
0\le V_N-P\le \min\left(U_N^{(1)}-P,\ \tfrac12\sum_{k\ge N}M_k/k\right).
\tag{19}
$$

All candidates require only the same $N-1$ moments. Hence $[V_N-1/N,V_N]$ is also a common zero-field bracket. For any $0<\rho<1$ small enough, at $w=1-y\in[0,\rho]$ we have $V_N-P=O_N(w^N)$. Thus the envelope reproduces the first $N-1$ high-temperature orders, also in $v=\tanh K$. The minimum can have corners away from zero. A single polynomial choice $r=\lfloor N/2\rfloor$, $j=N-r$ retains error $\le2/N$ everywhere and matches orders through $r-1$ when $r\ge1$.

To verify the claims use the exact identity

$$
p_h(1-R_{j,r})=\tanh h\sum_{k=0}^{r-1}(z\lambda)^k+
(z\lambda)^r p_h(1-R_j^{(1)}).
\tag{20}
$$

It follows from $p_h=\tanh h/(1-z\lambda)$. The second summand is a trigonometric polynomial of degree at most $j-1+r$ by (9). For $r=0$ this is the unmodified filter, and for $j=1$ we have $R_1^{(1)}=z\lambda$, giving exactly the direct truncation through order $N-1$ since $\int_0^\infty\tanh h\,z^k\,dh=1/(2k)$ for $k\ge1$. The full positive series follows from (6) by monotone convergence applied to $m(h)-\tanh h$. The signs and both extreme choices give (19). For a fixed split, bounding the residual by $R_j^{(1)}$ gives $1/j$ and bounding it by $(z\lambda)^r$ gives the moment tail from $r$ for $r\ge1$.

Here is a short way to check the Taylor statement. For $k\ge1$, $M_k(y)$ is a polynomial of degree at most $3k$ by §2. It has a zero of order at least $k$ at $y=1$, also consistent with [L, (5.19)]. To verify this directly take a single fixed torus with $L>k$ and $L\ge3$. Expand each bond factor as $\cosh K(1+v\sigma_i\sigma_j)$. After the independent-spin sum, an edge subset $F$ contributes $v^{|F|}(\tanh h)^{|\partial_{\rm odd}F|}$ after common factors are removed. The number of odd-degree vertices is even and at most $2|F|$. Thus at order $d>0$ in the formal logarithm the field dependence is a polynomial in $(\tanh h)^2$ of degree at most $d$. Differentiation in $h$ and division by $\tanh h$ gives a polynomial in $z$ of degree at most $d$, with order zero equal to one. On the other hand the ratio is $\sum_{k\ge0}M_{k,L}z^k$ by (7). The finite-volume rational function is analytic near $(v,z)=(0,0)$, so coefficients commute. Apply locality and the nonzero linear term of $w=4v/(1+v)^2$.

For completeness, these zeros give a common complex radius. Interpolate the polynomial $M_k(1-w)$ at the $d+1$ equidistant nodes on $[0,1]$, $d=3k$. Its values there have modulus at most one. For $|w|=1$ the Lagrange bound is $\sum_{i=0}^d 2^d d^d/(i!(d-i)!)\le(4e)^d$. Divide by $w^k$ and apply the maximum principle. This gives $|M_k(1-w)|\le ((4e)^3|w|)^k$ on the unit disk. The asserted contact with the analytic pressure near zero now follows from the geometric tail and (19). The envelope equals one analytic branch in some right neighbourhood of zero because it is the minimum of finitely many polynomials plus the common $3K$. This argument has no implication of a uniform bound on differential order.

The mixed choices can strictly improve on both endpoints. For $y=3/5$ with ten moments, the certified upper approximations after subtracting $3K$ are about $0.350706$ (direct) and $0.344204$ (unmodified), while $j=5,\ r=6$ gives an upper approximation in $[0.3378576513,0.3378576514]$. See [the interval calculation](hybrid.txt) and [its derivation](audit.md). These are values of upper bounds, not a ten-place evaluation of the bulk pressure.
