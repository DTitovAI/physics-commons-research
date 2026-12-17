# An area-law stability criterion at logarithmically weakened inverse power 2D

Denis Titov (Independent researcher) · PC-2702

## 1. Result

Let $\Lambda$ range over finite rectangular boxes in $\mathbb Z^D$, $D\ge1$, with spin dimensions at most $d$. Use max distance for ranges. Let $H(s)$, $0\le s\le1$, be a $C^1$ path of self-adjoint one- and two-site terms with a simple ground state and gap $\gamma>0$ uniformly in $s,\Lambda$. Suppose a single even nonnegative displacement majorant $j$ bounds the norms of both the terms and their derivatives by $j(y-x)$, including $j(0)$ for onsite terms. A linear path needs only endpoint bounds, with a factor two for its derivative. No translation invariance of the terms or of the states is assumed.

Write $\ell(r)=\log(e+r)$, $\ell_2(r)=\log(e+\ell(r))$. Assume, for dyadic integers $r\ge1$,
$$
 r^D\sum_{|z|_\infty>r}j(z) \ \le C\lambda(r),
 \qquad
 \lambda(r)=\ell(r)^{-(D+1)}\ell_2(r)^{-b},
 \qquad b>D+1.                                      \tag{1}
$$
The near terms are uniformly bounded. In particular $\sum_z(1+|z|_\infty)j(z)$ is finite. Indeed sum the bound for each dyadic annulus after multiplication by $2r$, using $D+1>1$ even for $D=1$.

**Theorem.** For every region $V\subseteq\Lambda$ and every $s,u\in[0,1]$ the ground state entropies satisfy
$$
 |S_V(s)-S_V(u)|\le C' |s-u|\,|\partial V| .                \tag{2}
$$
Here $\partial V$ counts sites in $V$ with a nearest neighbor in $\Lambda\setminus V$. The constant is volume and region independent. Thus an area law at one point of the path persists. We also obtain an exact ground-ray transport with a displacement-summable interaction first moment, (4) below.

Consequences of (1) by shell counting include the following.

* Isotropic power bounds $\alpha>2D$ suffice. In particular $\alpha_c(D)\le 2D<2D+2$ for $D\ge2$ in the [written question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2702).
* At power **exactly** $2D$, one may take $j(z)=C(1+r)^{-2D}\ell(r)^{-(D+1)}\ell_2(r)^{-b}$ with $r=|z|_\infty$, or use $\ell(r)^{-a}$ alone as the extra factor with $a>D+1$. For example $r^{-4}\log^{-4}(e+r)$ in dimension two is covered, although it obeys no fixed stronger power.
* If the allowed common displacements in each annulus $r<|z|_\infty\le2r$ number at most $C r^k$, the power $D+k$ with the same logarithmic weakening suffices. Every strict power above $D+k$ then suffices too. These statements allow arbitrary short-range couplings in all directions. For example in two dimensions long bonds parallel to a fixed axis may decay as $r^{-3.1}$ even in the presence of transverse nearest-neighbor couplings. Sparsity only separately at each site does not imply the common-envelope hypothesis.

This is a partial result. It neither settles the bare isotropic endpoint $\alpha=2D$ nor determines the optimal exponent or constructs a violating path at lower exponents. The strict-power implication already follows from earlier tools, as explained in [the comparison](README.md). The additional target here is the moment condition (1) without an extra positive power, together with a proof valid for arbitrary cuts.

## 2. Exact filter with controlled high moments

Fix $\delta>0$ such that $(1+\delta)(D+1)<b$. There is a real integrable filter $F$ with
$$
 \widehat F(\omega)=\int_{\mathbb R}F(t)e^{it\omega}dt=-i/\omega
 \quad(|\omega|\ge\gamma),\qquad
 \int |F(t)|(1+|t|)^Ndt
 \le C^{N+1}[(N+1)\ell(N+1)^{1+\delta}]^N                 \tag{3}
$$
for every integer $N\ge0$.

Take $a_k=c/[k\ell(k)^{1+\delta}]$, $k\ge1$, with $2\sum a_k<\gamma$ and define $g$ proportional to $\prod_{k\ge1}\operatorname{sinc}^2(a_k t)$, normalized to integral one, with $\operatorname{sinc}x=\sin(x)/x$. Local uniform convergence follows from $\sum a_k^2<\infty$, and the first factor alone gives an integrable majorant. The Fourier support lies in $[-2\sum a_k,2\sum a_k]$ by convolution for finite products and $L^1$ convergence. Define $F(t)=-\operatorname{sgn}(t)\int_{|t|}^\infty g(x)\,dx$. Its distributional derivative is $g-\delta_0$, giving the asserted sign. For the moment estimate use the first $N+3$ factors to bound $g(t)$ by
$C\min(1,(a_{N+3}|t|)^{-2(N+3)})$.
Interchanging nonnegative integrals bounds the moment by $2\int_0^\infty (1+x)^{N+1}g(x)\,dx$. Splitting at $1/a_{N+3}$ gives at most $C^{N+1}(1+1/a_{N+3})^{N+2}$. The two extra powers are absorbed by the exponential constant. This proves (3).

For fixed $s$, put $K=H(s)$, $A=H'(s)$ and
$$
 f_t(S)=e^{itS} A e^{-itS},\qquad G(s)=\int F(t)f_t(K)\,dt .
$$
If $P(s)$ is the ground projector then $P'=-i[G,P]$. In the excited-to-ground block the derivative has entries $-A_{m0}/(E_m-E_0)$ by the eigenvalue equation, and (3) gives exactly these entries for $-i[G,P]$. The remaining blocks follow by adjunction and $P^2=P$. This construction uses only the gap of $K$. No gap is assumed for spatial truncations.

## 3. From the interaction estimate to arbitrary cuts

We prove in [the dyadic estimate](shells.md) that $G$ has a self-adjoint interaction representation $G=\sum_ZG_Z$, with disconnected supports allowed, such that for any fixed $p\ge1$
$$
 \sum_{z\in\mathbb Z^D} (1+|z|_\infty)
 \sup_{x:\,x,x+z\in\Lambda}
 \sum_{Z\ni x,x+z}|Z|^p\|G_Z\| \ \le C_p .                \tag{4}
$$
An empty supremum here is zero. Denote the inner expression including the supremum by $g_p(z)$. This norm keeps the supremum **inside** the displacement sum. All constants can be chosen independently of $s$ and of the box.

By small incremental entangling with arbitrary ancillas ([Mariën et al., Theorem 3](https://arxiv.org/abs/1411.0680)), each crossing term contributes in absolute value at most $C\log(d)|Z|\|G_Z\|$ to the entropy rate. Terms on just one side give zero. This follows by linearity of the first variation at the given pure state. At zero Schmidt values the same formula uses the occupied subspace. In finite volume the coefficient matrix is differentiable in a smooth local gauge and the function $-\sigma^2\log\sigma^2$ of each singular value is $C^1$ at zero with zero derivative. At repeated positive values the trace derivative is basis independent. Equivalently apply the rate bound almost everywhere and use absolute continuity of the singular values and the entropy.

Overcount each crossing support by all its ordered pairs with one point inside and one outside. For each fixed displacement $z$, at most $|z|_1|\partial V|$ choices of $x\in V$ have $x+z\notin V$ in the box. Indeed follow the same coordinate-ordered path for every translate. The path stays in the rectangular box. The index of its first exit step and the interior endpoint of that step determine $x$. No regularity or connectivity of $V$ is required. Therefore
$$
 \sum_{Z\text{ crossing}} |Z|\|G_Z\|
 \le |\partial V|\sum_z |z|_1 g_1(z)\le D C_1|\partial V| .
$$
Integration proves (2).
