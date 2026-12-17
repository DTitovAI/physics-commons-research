# Pointwise surface-order estimate for one smoothed tetrahedron

Use the notation of [mixing.md](mixing.md). Fix the volume-$1/24$ centered tetrahedron $\Delta$, its tiling and a probability mollifier $\eta_\delta$ as in LLS (31)–(32). Take a smooth radial mollifier of radius $\delta/10$ with finite Fisher integral, for example a normalized smooth squared bump. Put $u_{\ell,\delta}=\mathbf1_{\ell\Delta}*\eta_\delta$ and $V_\ell=|\ell\Delta|$.

For $\ell\ge C\delta>0$ and any $a\ge0$,
$$
 \left|E[a u_{\ell,\delta}]/V_\ell-f(a)\right|
 \le {C\over\ell}\left((1+\delta^{-1})a+\delta w(a)+\delta^3 a^2\right). \tag{S}
$$
The upper side is [LLS](https://arxiv.org/abs/1903.04046), Proposition 3, (57). We prove the lower side at the prescribed size, without averaging the size. At fixed $a,\delta$ this replaces the slower term $\ell^{-2/5}$ in (59) by a surface-order error. The shell is related to the skeleton of [Csirik and Laestadius](https://arxiv.org/abs/2603.21200), (30). Here its unsmoothed charge imbalance has zero integral on **every ray** in a tile, which gives a short-range divergence representation.

## 1. Periodic mask

Tile space with the tetrahedra of size $S=\ell+3h$, where $h=c\delta$ and $c$ is fixed so the distance between consecutive concentric homothetic faces exceeds $4\delta$ (use the minimum face distance of $\Delta$). In each tile, in its own centered coordinates, convolve the following mask with $\eta_\delta$:
$$
 m_0=\mathbf1_{\ell\Delta}
 +b\big(\mathbf1_{(\ell+2h)\Delta}-\mathbf1_{(\ell+h)\Delta}\big),\qquad
 b={S^3-\ell^3\over(\ell+2h)^3-(\ell+h)^3}.
$$
The core and shell remain disjoint, including across tiles. The constant $b$ is bounded. The total periodic smoothed mask $m$ has mean one. Its shell part $v$ has mean at most $C\delta/S$. For each convolved indicator piece $u$, $|\nabla\sqrt u|^2\le C/\delta^2$ by convolution Cauchy–Schwarz applied to $\eta_\delta$ and its square root, and this derivative is supported within distance $\delta/10$ of the boundary. Thus the periodic means of $|\nabla\sqrt v|^2$ and of the sum of core Fisher densities are at most $C/(S\delta)$.

Write $m-1=\operatorname{div}F$. To see the cost, let $g(r)$ be the unsmoothed mask minus one on $0<r<S$, expressed in the gauge $r$ of the rotated unit tetrahedron about its center. In each tile take
$$
 F_0(x)=x r^{-3}\int_0^r t^2g(t)\,dt
$$
in centered coordinates. It vanishes up to $\ell$ and at $S$, by the choice of $b$. Since $x\cdot\nabla r=r$ almost everywhere, its divergence is $g$. The field is continuous across radial wedges and vanishes on tile boundaries, so no surface measure occurs. Its magnitude is bounded by $C\delta$ in a fraction $O(\delta/S)$ of space. Convolve the periodic field with $\eta_\delta$, then subtract its mean. The resulting smooth mean-zero field $F$ satisfies
$$
 \langle |F|^2\rangle\le C\delta^3/S. \tag{1}
$$
Brackets denote spatial mean over the period cube. This construction limits the cost of separating supports when averaging over translations.

## 2. Mixing translations

Let $n$ have compact support and $\sqrt n\in H^1$. Translate the mask by a uniform shift $\tau$ in one period cube. Write $u_{j,\tau}$ for the disjoint cores. One has
$$
 E[n]\le \mathbb E_\tau\left[\sum_j E[n u_{j,\tau}]+E[n v_\tau]+D[n(m_\tau-1)]\right]. \tag{2}
$$
For a fixed shift, independent gauge-invariant states on disjoint supports combine by exterior product. All cross repulsions equal the direct cross terms. This gives the sum upper bound for $E[nm_\tau]$ by a finite product. For mixing shifts apply Jensen to the convex lower semicontinuous $F_{\rm GC}$ of LLS §2.1 (also [Universal Functionals, Theorem 5](https://arxiv.org/abs/1912.10424)), then subtract $D[n]$. The direct excess is exactly the last term since $\mathbb E m_\tau=1$. This uses only density functionals, with no selection of optimizing states depending on $\tau$. For this lower semicontinuity, bounded $F_{\rm GC}$ along a strongly $L^1$-convergent subsequence bounds the square roots in $H^1$ by Hoffmann–Ostenhof. Strong $L^2$ convergence of the square roots then identifies the weak $H^1$ limit. The density paths are continuous in $L^1\cap L^3$, the energies measurable and bounded above by the quasi-free estimate. The shell cost by (29) of LLS satisfies
$$
 \mathbb E E[n v_\tau]\le C\left({\delta\over S}\int n^{5/3}
 +{\delta\over S}G(n)+{1\over S\delta}\int n\right). \tag{3}
$$

## 3. Test the exact cell in a large volume

Fix $\ell,\delta,a$. Write $n_R=a u_{R,R^{1/4}}$ and let $R\to\infty$. Equation (56) of LLS gives $E[n_R]/V_R\to f(a)$ since the smoothing width $b_R=R^{1/4}$ satisfies $b_R^3/R\to0$. The following estimate is uniform in translations after averaging:
$$
 \limsup_R V_R^{-1}\mathbb E D[n_R(m_\tau-1)]\le C a^2\delta^3/S . \tag{4}
$$
Indeed $D[\operatorname{div}Q]\le 2\pi\|Q\|_2^2$ by the Coulomb Fourier multiplier, and $D[g]\le C\|g\|_{6/5}^2$. Write
$$
 n_R(m_\tau-1)=\operatorname{div}(n_R F_\tau)-\nabla n_R\cdot F_\tau.
$$
The first part costs at most $C\langle|F|^2\rangle a^2 V_R$ on average. For the second use a bounded smooth periodic matrix $P$ with $F_i=\sum_j\partial_j P_{ij}$, obtained by solving the mean-zero periodic Poisson equations at **fixed** period. Another product rule bounds its Coulomb cost by
$$
 C_P(\|\nabla n_R\|_2^2+\|\nabla^2 n_R\|_{6/5}^2)
 \le C_{P,a}(R^2/b_R+R^{10/3}b_R^{-7/3})=o(R^3).
$$
The derivatives are of order $b_R^{-1}$ and $b_R^{-2}$ on a layer of volume $O(R^2 b_R)$. Use the squared triangle inequality in Coulomb norm for these bounds. The constants involving $P$ drop out before any change of cell size.

The number of cores wholly inside the plateau divided by $V_R$ tends to $1/V_S$ uniformly in the shift. Only $O_{\ell,\delta}(R^2(b_R+S))$ other cores intersect the transition region. Their upper energy per core is bounded at fixed parameters by (29) and the cutoff estimates. Also $G(n_R)=O(aR^2/b_R)$. Divide (2) by $V_R$ and use (3)–(4):
$$
 f(a)\le E[a u_{\ell,\delta}]/V_S+
 {C\over S}(\delta a^{5/3}+a/\delta+a^2\delta^3).
$$
Now $V_S/V_\ell=1+O(\delta/\ell)$ and $|f(a)|\le Cw(a)$ by LLS §4.6. This proves (S), also at zero density. The argument keeps the small cell exactly at $\ell$.

## 4. A bulk bound for a changing profile

For the upper bound in [proof.md](proof.md) start with a mask of size $L$ and width 1 for sufficiently large $L$. Average over shifts, uniform rotations and a common dilation $t$ uniform on $[1,2]$, independently. Then for arbitrary $n\in L^1\cap L^2$
$$
 \mathbb E D[n(m-1)]\le {C\over L}\int n^2. \tag{5}
$$
Index the Fourier series by $p\in\mathbb Z^3\setminus\{0\}$. Averaging translations in a period cube first diagonalizes the Fourier modes. Dilate **all lengths** by the same $t$, so the Fourier coefficients in rescaled coordinates are independent of $t$. Thus the cores have size $\ell=tL$ and width $\delta=t$, the period is $t(L+3c)$, and the relative shell is unchanged. All estimates used above are uniform on this range. With $m_p$ the **fixed** coefficients of $m-1$ at the initial size and $k_p=2\pi p/(L+3c)$, Parseval and (1) give
$$
 \sum_{p\ne0}|m_p|^2/|k_p|^2\le\langle |F|^2\rangle\le C/L.
$$
For each $p$, the random vector $O k_p/t$ with Haar rotation $O$ has density bounded by $C|k_p|^{-3}$ supported in a ball of radius $|k_p|$. Hence uniformly in $\xi$, the expectation of $|\xi+O k_p/t|^{-2}$ is at most $C|k_p|^{-2}$, by integrating over a ball of comparable radius near the singularity and bounding the integrand elsewhere. Apply this to the translated Fourier series multiplied by $n$, with Coulomb multiplier $2\pi/|\xi|^2$. All terms after translation averaging are nonnegative. This proves (5) with precisely the common dilation just described. The fixed-size assertion (S) did not use this extra averaging.
