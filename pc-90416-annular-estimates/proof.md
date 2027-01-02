# A three-tenths logarithmic lower bound for a buckled edge dislocation

## 1. Statement and strategy

For the free three-dimensional model in [PC-90416](https://github.com/OpenRSI-Foundation/physics-commons/issues/3460), with the same volume normalization, Frobenius distance, intact annulus and Burgers vector $\epsilon e_1$, I obtain
$$
 \boxed{\quad m(\epsilon,h)/h^2\ \ge\
 c\min\{\log(1/\epsilon),[\log(\epsilon/h)]^{3/10}\}\quad}                 \tag{1}
$$
when the minimum is sufficiently large. There is no pointwise bound on strain and no injectivity hypothesis. This gives exponent $3/10$ for every fixed $\epsilon=h^\beta$, $0<\beta<1$. The question motivated by [Kupferman, Maor and Padilla-Garza](https://arxiv.org/abs/2608.23134) asks for exponent one and remains open here.

I build on the extraction in [Zhang and Cui's note](https://github.com/DelicateNorman/edge-dislocation-fold/blob/929c36c74049314285076b2d2800823a063dacd2/proof.md) and especially on Zonglin Di's [submission 3992](https://github.com/OpenRSI-Foundation/physics-commons/issues/3992), [proof §§2–9](https://github.com/ElegantLin/pc-90416-edge-dislocation/blob/16ea5fff8a63edc38ff17642a39ca9bf62fd9abb/proof.tex), which gives exponent $1/4$. I give the estimates used below. The new steps are a truncated variance sum, removal of the high-variance disks by simultaneous growth, control of the signed Jacobian on each removed region from an annulus by Korn's inequality, and a power sum over the first-loss levels. No estimate on the strain inside any removed disk is assumed.

## 2. Surface estimates in core units

Rescale domain and image by $1/\epsilon$. Write $R=1/\epsilon$, $t=h/\epsilon$, $L=\log(1/t)$, $r=|X|$, $A_{a,d}=\{a<r<d\}$ and
$$ K=I_2+(2\pi)^{-1} e_1\otimes d\phi,\quad
 P=K\oplus 1,\qquad dA=\det K\,dX. $$
Here $d\phi=(-X_2,X_1)/r^2$. On simply connected patches use the developed coordinates $Y=X+(2\pi)^{-1}\arg(X)e_1$, and denote derivatives in $Y$ by $D$. Different lifts differ by translations. For an arbitrary rescaled $W^{1,2}$ competitor put
$$ E=t^{-3}\int_{A_{1,R}\times(0,t)}
 \operatorname{dist}^2(D_{X,z} f\,P^{-1},SO(3))\,dA\,dz,\qquad M=1+E . $$
The angular average of $\det K$ is one. Thus $m/h^2=\inf E/[\pi(1-R^{-2})]$. Constants are universal and can change. We may suppose
$$ M\le L^{3/10},\qquad S=\exp(A M),\qquad 4S<R,                         \tag{2} $$
with a large fixed $A$ chosen below, since otherwise the required bound on $M$ follows directly for large $R,L$. In particular $S=\exp(o(L))$. Below, exponentially small terms mean at most $C\exp(-cL)$ with a fixed $c>0$, which can decrease from line to line.

Let $\mathcal V=\{W\in\mathbb R^{3\times2}:W^TW=I_2\}$. On $A_{2,2S}$ there is a smooth single-valued surface $u$ with $T=Du$ and
$$ \int \left(|DT|^2+t^{-2}\operatorname{dist}^2(T,\mathcal V)\right)dA
 \le C M.                                                               \tag{3} $$
Indeed smooth $f$ at height $t/2$ with a smooth probability kernel in a developed three-dimensional ball of radius $t/20$. The charts exist because the angular correction has derivative of norm below $1/2$ on the small disks in use. Translated charts give the same values. On each ball apply [Friesecke, James and Müller, Theorem 3.1](https://doi.org/10.1002/cpa.10048) to approximate the developed gradient in squared integral by one rotation with cost bounded by the local squared distance integral. The first two columns average to $T$ up to this error, and differentiating the averaging kernel kills the constant rotation. The pointwise bound for $\operatorname{dist}^2(T,\mathcal V)+t^2|DT|^2$ is $C t^{-3}$ times that local integral. Each point is counted by centers of area at most $Ct^2$, giving (3).

Smooth again in developed planar coordinates by a fixed smooth nonnegative unit-mass kernel scaled to radius $s\in[t^{1/3},t^{1/4}]$. Set
$$ T_s=Du_s,\quad H=DT_s,\quad H_i=D^2(u_s)_i,\quad
 G=T^T T-I_2,\quad G^s=T_s^T T_s-I_2 . $$
Work on $\mathcal D=A_{3,S}$ with fixed small collars inside $A_{2,2S}$ for local estimates. With $B_s$ the disk average of $|G|$ and $V_s$ the disk average of $|T-\operatorname{avg}T|^2$ about the disk mean, we have
$$
 \begin{split}
 &|T_s|+\sqrt{V_s}\le C,\qquad
 \int |H|^2\le CM,\qquad
 \int(\operatorname{dist}^2(T_s,\mathcal V)+|G^s|^2+V_s)\le Cs^2 M,\\
 &\int B_s\le C(St\sqrt M+t^2 M),\qquad
 |H|\le Cs^{-1}\sqrt{V_s},\qquad |G^s|+s|DG^s|\le C(B_s+V_s).             \tag{4}
 \end{split}
$$
All surface integrals use $dA$. For the uniform bound use (3) and the squared distance average $\le Ct^2M/s^2$. For the integral bounds use Jensen, Poincaré on disks, the $L^2$ translation estimate for $T$ and $|G|\le C(d+d^2)$ for $d=\operatorname{dist}(T,\mathcal V)$. For the last bound write $G^s$ as the convolution of $G$ minus the covariance of $T$. Subtracting the constant disk mean leaves both covariance and its derivative unchanged when that mean is held fixed during differentiation. Kernel bounds give (4). All estimates can be integrated in fixed small patches with bounded overlap and fixed enlargements, by the uniform local bounds on $K,K^{-1}$.

Two identities used by Di are
$$
 \sum_i\det H_i=-\tfrac12\operatorname{inc} G^s,\quad
 \left|\det H_i-c_i(T_s)\sum_l\det H_l\right|
 \le Cs^{-2}(B_s\sqrt{V_s}+V_s^{3/2}),                                   \tag{5}
$$
where $\operatorname{inc}g=\partial_{11}g_{22}+\partial_{22}g_{11}-2\partial_{12}g_{12}$ and $c_i(U)=[(Ue_1)\times(Ue_2)]_i^2$. The first follows by differentiation. For the second choose a nearest frame $W$ at the point, with $|W-T_s|\le |G^s|$. Twice the inner product of $H_{\alpha\beta}$ with column $\gamma$ of $T_s$ is $\partial_\alpha G^s_{\beta\gamma}+\partial_\beta G^s_{\alpha\gamma}-\partial_\gamma G^s_{\alpha\beta}$. Thus its component tangent to $W$ is bounded by $C(|DG^s|+|G^s||H|)$. For the normal parts alone the separation is exact with coefficient $c_i(W)$. Restoring the tangential parts and changing the coefficient costs $C(|H||DG^s|+|G^s||H|^2)$, which gives (5).

## 3. Selecting a scale and growing the exceptional disks

Take dyadic $s\in[t^{1/3},t^{1/4}]$, at least $c L$ choices. Put $\lambda=1/L$. There is a single such $s$ for which
$$
 \int_{\mathcal D} s^{-2}V_s^{3/2}\le C M/L,\qquad
 \int_{\mathcal D\cap\{V_s\le\lambda\}}s^{-2}V_s^{3/2}
       \le C M/L^{3/2}.                                                \tag{6}
$$
Indeed on each fixed patch put $Z=(\mathcal M(|DT|^{3/2}))^{2/3}$ with the function inside the centered maximal operator extended by zero from the enlarged patch. The $L^{4/3}$ maximal theorem bounds $\int Z^2$ by $C\int |DT|^2$ on the enlargement. Sobolev–Poincaré gives $\sqrt{V_s}\le CsZ$. For $0<d\le C$,
$$ \sum_s s^{-2}\min(d,sZ)^3\le C d Z^2 $$
by splitting at $sZ=d$. Use the uniform bound in (4) and then $d=\sqrt\lambda$ on the truncated set. Integrate, sum the bounded-overlap patches and average the two normalized quantities together. This proves (6).

For packing the high-variance set, we also require the **first** bound of (6) with $V_{2s}$ in place of $V_s$ on a fixed small enlargement of $\mathcal D$. Include this third quantity in the same average. For any point with $V_s>\lambda$, every center within Cartesian distance $s/4$ has developed $2s$-disk containing the original developed $s$-disk. The variance on the larger disk is at least $\lambda/4$ by minimizing over constant matrices on the smaller disk. A maximal disjoint collection of the Cartesian $s/4$-disks therefore has cardinality
$$ n\le C (M/L)\lambda^{-3/2}= C M\sqrt L=o(L)                         \tag{7} $$
by (2). Disks of radius $s$ about their centers cover the bad set.

Grow these disks in the Cartesian plane. Merge intersecting disks at once into a containing disk of radius the sum, iterating until disjoint. For disks with centers $c_a,c_b$ and radii $r_a,r_b>0$, use $c=(r_a c_a+r_b c_b)/(r_a+r_b)$. Then $|c-c_a|=r_b|c_b-c_a|/(r_a+r_b)\le r_b$, and likewise $|c-c_b|\le r_a$. A disk of radius $r_a+r_b$ about $c$ contains both disks, also in the case of tangency. Between mergers all radii grow by the same exponential factor in a time variable $\tau$, starting at zero. The sum of radii is $ns\exp(\tau)$, the union increases and there are at most $n-1$ mergers. Use $L/32\le\tau\le L/16$. Divide this interval into blocks of length $\log 16$, ignoring a final remainder and discarding blocks touching a merger. At least $cL$ blocks remain by (7). In each such block the annuli between the beginning and ending disks are disjoint, and annuli of different blocks have disjoint interiors by nesting of the unions. The disks stay within the fixed enlarged domain, since the sum of radii is exponentially small throughout and each contains an initial center.

By (4) take one block for which, writing $a_i,r_i$ for the starting centers and radii and $\mathcal A_i=B_{16r_i}(a_i)\setminus B_{r_i}(a_i)$ for the annuli,
$$
 \sum_i\int_{\mathcal A_i}|H|^2dA\le C M/L,\qquad
 r_i\ge s\exp(L/32),\qquad \sum_i16r_i\le16ns\exp(L/16).               \tag{8}
$$
The starting disks cover every bad point. If there are none, simply use the empty collection in what follows.

On a chart around each disk put $\psi_i=1$ up to developed distance $2r_i$ from its center and $\psi_i=0$ from $4r_i$ on, using a smooth radial cutoff between them. Its derivatives are bounded by $C/r_i$ and $C/r_i^2$. It covers the starting disk, and the round developed annulus $U_i$ of radii $2r_i,4r_i$ lies inside $\mathcal A_i$ in the physical coordinates, by the small angular correction. The supports are disjoint. Thus $1-\sum_i\psi_i$ in $\mathcal D$ is supported, up to its zero set, where $V_s\le\lambda$.

## 4. A loaded cap and the power sum required by first losses

We recall the first-loss method from Di, with changes to the exponent and the outer radius choice. Choose $32<r_*<S$ avoiding all the **ending** disks. Their excluded radii have exponentially small total length by (8). The integral of $|\partial_\phi T_s|^2+\operatorname{dist}^2(T_s,\mathcal V)$ against $d\phi\,dr/r$ on this range is $\le CM$ by (4). Averaging on the remaining radii and using the one-dimensional oscillation bound gives a circle on which $|T_s-T_*|<\eta$ for some constant frame $T_*\in\mathcal V$. Any fixed sufficiently small $\eta$ is obtained by making $A$ in (2) large. This choice leaves (2) sufficient for all exponentially small errors.

On every circle $12\le r\le16$ single-valuedness and the period of $K$ give
$$ \oint(T_s-T_*)K\,dX=-T_*e_1. $$
The right side has length one. By bounded circumference and (4) there is a subset of area at least $c$ on which $|T_s-T_*|\ge c$. From 16 equally spaced directions choose, at each point, two adjacent unit vectors $n$ within $\pi/4$ of the radial direction. Their perpendiculars form a uniformly conditioned basis. By a finite choice of $n$, a perpendicular $e$, sign $\sigma$ and component $l$, on a subset of area $\ge c$ we have $n\cdot X\ge12/\sqrt2$ and $\sigma[(T_s-T_*)e]_l\ge5a$ for a universal $a>0$. Take $\eta<a/2$ above. Use the developed chart with angle measured from $n$ on $n\cdot X>2$, so $|Y-X|\le1/4$ and the chart is injective by the Lipschitz bound on its correction. Set $x=e\cdot Y,\ y=n\cdot Y$. Take the cap $\Omega$ there with $r<r_*$ and $y>5$, and write
$$ w=\sigma[u_s-T_*Y]_l,\quad p=w_x,\quad q=w_y . $$
On the curved boundary $|p|<a/2$. For some $y_0\in[7,17]$ a set of $x$-length $\ge c$ has $p\ge5a$, by the area bound.

Set $N=\lceil M\rceil$, $\Delta=a/N$, $a_j=a+j\Delta$ for $0\le j\le N$. Take smooth increasing step functions $\chi_j$ zero up to $a_j$, positive thereafter and one from $a_j+\Delta/2$, by scaling one fixed profile. Their derivatives of order $k$ are bounded by $C_k\Delta^{-k}$ and derivative supports are disjoint. Define
$$ F_j(y)=\int_{\Omega_y}\chi_j(p)\,dx,\qquad
 F_j''(y)=-\int_{\Omega_y}\chi_j''(p)\det D^2w\,dx .                   \tag{9} $$
The identity follows by integrating $\partial_{yy}\chi_j(w_x)=\partial_x(\chi_j'(p)w_{yy})-\chi_j''(p)\det D^2w$. Extension by zero across the curved boundary is smooth, and all $F_j$ vanish above $S+1$. Let $\ell_j$ be the first distance after $y_0$ to a zero of $F_j$. Then
$$ c/M\le\ell_N\le\cdots\le\ell_0\le S+1. $$
For the lower bound use a fixed profile rising from $3a$ to $4a$ below $\chi_N$, whose initial mass is at least $c$ and whose derivative in the slice integral is bounded by $CM$ from (9), integrated from infinity using (4).

For $j<N$ put $b_j=\Delta^2\sup_{y_0\le v\le y_0+\ell_j}F_j(v)/\ell_j$. With $e_j$ the integral of $p_x^2$ on the band $a_j+\Delta/2<p<a_{j+1}$, $\sum e_j\le CM$. Before the next level's first loss a row crosses this whole band, whose length is at most $F_j$ on the row. Hence by Cauchy–Schwarz
$$ e_j b_j\ge c\Delta^4\ell_{j+1}/\ell_j. $$
Taking the power $2/5$, summing and using AM–GM on the successive ratios gives
$$ c N\Delta^{8/5}(\ell_N/\ell_0)^{2/(5N)}
 \le\sum_{j<N}(e_j b_j)^{2/5}
 \le (CM)^{2/5}\left(\sum_{j<N} b_j^{2/3}\right)^{3/5} . $$
Since $\log(S+1)+\log M=O(M)$, this yields
$$ \sum_{j<N} b_j^{2/3}\ge c M^{-5/3}.                                  \tag{10} $$

## 5. The part outside the disks

For $v\in[y_0,y_0+\ell_j]$ let $k(y)=\min((y-v)_+,y_0+\ell_j-v)$. Integration of (9) twice from infinity and subtraction at $y_0+\ell_j$ give
$$ F_j(v)=-\int_\Omega k\,\chi_j''(p)\det D^2 w\,dA .                    \tag{11} $$
Here $0\le k\le\ell_j$, $|Dk|\le1$. Split the integral by $1=\theta+\sum_i\psi_i$ with $\theta=1-\sum_i\psi_i$. Write $b_j^0$ for the bound defined like $b_j$ using the absolute value of the $\theta$ part, and $b_{ji}$ for each disk part. Then $b_j\le b_j^0+\sum_i b_{ji}$.

Since $\det D^2w=\det H_l$ in the rotated basis, substitute (5) in the $\theta$ part. Write $Z_j=\chi_j''(p)c_l(T_s)$, supported with its derivatives in $I_j=\{a_j\le p\le a_j+\Delta/2\}$. We have $|Z_j|\le C\Delta^{-2}$ and $|DZ_j|\le C\Delta^{-3}|H|$. For $\sum\det H_i$ integrate the incompatibility once by parts against $\theta k Z_j$, which vanishes near the cap boundary. The terms in which the derivative hits $k$ or $\theta$ are exponentially small even after multiplying by $\Delta^2/\ell_j$. Indeed
$$ \int |DG^s|\le C s^{-1}(St\sqrt M+t^2M+s^2M),\qquad
 \|D\theta\|_\infty\le C s^{-1}\exp(-L/32) $$
by (4) and (8), and $\ell_j^{-1}\le CM$. The term with $DZ_j$ and the error in (5) together are bounded, after normalization, by
$$ C\Delta^{-1}\int_{I_j\cap\{\theta>0\}}
           s^{-2}(B_s\sqrt{V_s}+V_s^{3/2})\,dA . $$
The $B_s$ term is exponentially small by (4). By disjointness and (6),
$$ \sum_j b_j^0\le C\Delta^{-1}M L^{-3/2}+C\exp(-cL),\qquad
 \sum_j (b_j^0)^{2/3}\le C\Delta^{-2/3} M/L+C\exp(-cL).                 \tag{12} $$
The second estimate uses $N^{1/3}$ times the first bound to power $2/3$ and $N\le 2M$.

## 6. Boundary control of the removed contributions

No disk meets the outer circle by construction. Only disks intersecting $y\ge y_0$ in the cap can contribute. Each such cutoff is wholly inside the cap since its diameter is exponentially small, $y_0\ge7$ and the lower side is $y=5$. Within one cutoff replace $k$ by its center value. The normalized error is bounded by $C M r_i\int_{\operatorname{supp}\psi_i}|H|^2$, exponentially small even after summation over disks and levels. Thus it suffices to bound
$$ \Delta^2\left|\int\psi_i\,\chi_j''(p)\det D^2w\,dA\right| .             \tag{13} $$

Rescale locally by $r_i$ in developed coordinates, dividing the surface and $w$ by $r_i$ so gradients are unchanged. In this section use $D$ in these rescaled coordinates. Both the Jacobian integral and the squared Hessian integral are scale invariant. Write $U=\{2<|Y|<4\}$ after recentering and rescaling, $\psi=\psi_i$, $V=T_s$ in the rotated input basis, and
$$ \alpha_i^2=\int_U |DV|^2\,dY+\exp(-L/64). $$
By (8), $\sum_i\alpha_i^2\le C M/L$. In these coordinates the metric error on the whole radius-four disk has $L^2$ norm at most $Cs\sqrt M/r_i\le C\sqrt M\exp(-L/32)$ by (4). In particular this is at most $C\alpha_i^2$.

**Tangential estimate on the annulus.** For its average $\bar V$ on $U$,
$$ |\bar V^T\bar V-I|\le C\alpha_i^2 $$
by subtracting the covariance and using Poincaré. Take the polar frame $W$ of $\bar V$ so that $W^T\bar V$ is symmetric and $|\bar V-W|\le C\alpha_i^2$. For each fixed finite $p_0\ge2$, $\|V-W\|_{L^{p_0}(U)}\le C_{p_0}\alpha_i$ by planar Sobolev–Poincaré. In fact
$$ \|W^T(V-W)\|_{L^2(U)}\le C\alpha_i^2 .                              \tag{14} $$
This matrix field is a gradient of a single-valued planar map and its skew part has zero mean. Twice its symmetric part equals $V^TV-I-(V-W)^T(V-W)$. Use the metric bound, the $L^4$ estimate and [Korn's inequality, e.g. Bella et al., (5.5)](https://sites.pitt.edu/~lewicka/preprints/Bella_Feireisl_Lewicka_Novotny_2015.pdf#page=19) modulo constant skew matrices on the fixed connected Lipschitz annulus. The zero mean skew condition removes the constant. Only this annulus needs small bending.

**The unweighted integral.** Denote the columns of $V$ by $V_1,V_2$. For two constant unit output vectors $a,b$ write
$$ D_{ab}=\int\psi\,J(a\cdot V_1,b\cdot V_2)\,dY,\qquad
 J(A,B)=\partial_1 A\,\partial_2 B-\partial_2 A\,\partial_1 B . $$
If either unit vector is tangent to $W$, integrate by parts putting the undifferentiated factor on that vector, subtracting its constant value at $W$. The derivative on $\psi$ is supported inside the closed annulus. By (14) and Cauchy–Schwarz this gives $|D_{ab}|\le C\alpha_i^3$. Also the sum of $D_{aa}$ in any orthonormal output basis is exponentially small by the first identity of (5), putting two derivatives on $\psi$ and using the disk metric estimate. In a basis adapted to $W$ the normal-normal term is consequently $O(\alpha_i^3)+O(\exp(-cL))$ as well. Expansion in that basis now gives
$$ \left|\int\psi\,J(p,q)\right|\le C\alpha_i^3+C\exp(-cL).              \tag{15} $$
Affine shifts in $p,q$ and their simultaneous sign do not affect the Jacobian.

**Summing nonlinear tests.** Let $\bar p$ be the mean of $p$ on $U$. Write
$$ B_j(p)=\chi_j'(p)-\chi_j'(\bar p)-\chi_j''(\bar p)(p-\bar p). $$
Then the signed integral before absolute values and the factor $\Delta^2$ in (13) is
$$ \chi_j''(\bar p)\int\psi J(p,q)+\int\psi J(B_j(p),q). $$
Only one index can contribute to the first term, controlled by (15). Integration by parts bounds the second by $C\alpha_i\|B_j(p)\|_{L^2(U)}$. With $d_j$ the distance from $\bar p$ to $[a_j,a_j+\Delta/2]$, Taylor's formula gives
$$ |B_j(p)|\le C\Delta^{-3}|p-\bar p|^2\,{\bf1}_{|p-\bar p|\ge d_j}. $$
Use the $L^4$ and $L^8$ Sobolev–Poincaré estimates to conclude
$$ \|B_j(p)\|_2\le C\Delta^{-3}\alpha_i^2
      \min(1,(\alpha_i/d_j)^2), $$
using 1 at zero distance. By (2), $\alpha_i/\Delta\le C M^{3/2}/\sqrt L=o(1)$. There are at most a constant number of bands at distance below $\Delta$ and at most a constant number in each distance range $[m\Delta,(m+1)\Delta)$ for integer $m\ge1$. The sum of the displayed minimum to power $2/3$ is bounded since $\sum_{m\ge1}m^{-4/3}<\infty$. Restoring (13) gives
$$ \sum_j b_{ji}^{2/3}\le C\Delta^{-2/3}\alpha_i^2+C\exp(-cL) .            \tag{16} $$
Here and throughout, exponentially small errors survive taking fixed positive powers and summing polynomially many terms. Taking absolute values of the determinant **inside** a removed disk before the boundary calculation would invalidate the gain.

## 7. Conclusion

By subadditivity of the $2/3$ power, (8), (10), (12) and (16) imply
$$ c M^{-5/3}\le\sum_j b_j^{2/3}
 \le C\Delta^{-2/3}M/L+C\exp(-cL)\le C M^{5/3}/L . $$
Thus $M^{10/3}\ge c L$. Combining with the alternative to (2), absorbing the additive one and taking the infimum proves (1). In particular the estimate applies to the entire class in the question. A loss survives both from the number of gradient levels and from the derivatives of the level cutoffs. I have no argument removing it to give the conjectured logarithm.
