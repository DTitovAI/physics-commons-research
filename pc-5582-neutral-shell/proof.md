# A two-sided $N^{5/6}$ remainder in the quantum local density approximation

For [PC-5582](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5582) take the grand-canonical constrained search for Coulomb repulsion, spin multiplicity $q$ fixed, $E[n]=F_{\rm GC}[n]-D[n]$, and uniform gas energy per volume $f(a)$ after direct subtraction. Use $-\Delta$ as in [Lewin, Lieb and Seiringer (LLS)](https://arxiv.org/abs/1903.04046). All comparisons to LLS use arXiv v2. At a fixed kinetic coefficient $k>0$ one can instead use $\widetilde n(y)=k^3 n(ky)$, $E_1[\widetilde n]=k E_k[n]$ and $f_k(a)=k^{-4} f_1(k^3a)$.

Let $u=\sqrt n\in H^1(\mathbb R^3)$, $\nabla u\in L^4$, and $n\in L^2$. For constants depending only on $q$ and universal choices, $0<\varepsilon\le1$,
$$
 \left|E[n]-\int f(n)\right|\le
 C\left(\varepsilon\int (n+n^2)+\varepsilon^{-1}\int|\nabla u|^2+
 \varepsilon^{-7}\int|\nabla u|^4\right). \tag{1}
$$
Thus the power 15 in LLS (8) for $p=4,\theta=1/2$ is reduced to 7. For $n(x)=\rho(x/N^{1/3})$ the three unweighted integrals scale as $N,N^{1/3},N^{-1/3}$. Choose $\varepsilon=N^{-1/6}$, yielding $|R_N|\le C_{\rho,q}N^{5/6}$ in place of (9)'s $O(N^{11/12})$. Here $D[n]=N^{5/3}D[\rho]$ and $\int f(n)=N\int f(\rho)$. The extra hypothesis on $\nabla\rho^{1/3}$ of the question is unnecessary for this bound. The proposed $N^{1/3}$ gradient expansion remains open.

Two ingredients proved separately are [the two-input inequality](mixing.md), including the conjecture after LLS (65), and [the neutral shell estimate](shell.md), including a pointwise lower bound at the same order in cell size as LLS (57). No fixed-number approximation or crystallization hypothesis enters.

## 1. Local estimate

Take $L\gg1$. Use a core $\chi=\mathbf1_{\ell\Delta}*\eta_\delta$, up to isometry, with $L\le\ell\le 2L$, $1\le\delta\le2$. Put $w(a)=a^{4/3}+a^{5/3}$. In a ball $B$ of radius $C L$ containing the core and its boundary layer, let $m=\sup_B u$, $d=\operatorname{osc}_B u$. Use the continuous representative. Denote
$$
 J_B=L^{-1}\int_B(n+n^2)+L\int_B |\nabla u|^2+
 L^7\int_B|\nabla u|^4,\qquad H_\chi=\int n|\nabla\sqrt\chi|^2.
$$
We claim
$$
 \left|E[n\chi]-\int\chi f(n)\right|\le C(J_B+H_\chi). \tag{2}
$$

By Morrey on the ball $d^4\le CL\int_B|\nabla u|^4$, hence $|B|d^4\le CL^4\int_B|\nabla u|^4$. For any $z\ge0$ and $\nu=5/3,7/3$, Young's inequality gives
$$
 d z^\nu \le C\left[L^3d^4+ L^{-1}(z^2+z^4)\right], \tag{3}
$$
since $4\nu/3$ lies between 2 and 4. If $d\ge m/16$, $w(n)\le16 d(u^{5/3}+u^{7/3})$. Equations (19), (29) and the bulk bounds in LLS give (2) by (3) and $G(n\chi)\le2\int_B|\nabla u|^2+2H_\chi$. This covers zero cells and all cells of large relative oscillation.

Otherwise $u$ is comparable to $m>0$ throughout $B$. Set $a=m^2$, $s=8d/m+1/L\le 1$ for $L\ge2$. For both orderings of $z,y$ equal to $n\chi,a\chi$, the residual $z-(1-s)y=\chi r_0$ satisfies
$$
 csa\le r_0\le Csa,\qquad |\nabla r_0|\le 2m|\nabla u|\quad\text{in }B.
$$
Indeed $0\le a-n\le2md$. The residual Fisher integral is at most $C s a\int|\nabla\sqrt\chi|^2+C s^{-1}\int_B|\nabla u|^2$. Apply (2) of [mixing.md](mixing.md) in both directions. This gives
$$
 |E[n\chi]-E[a\chi]|\le C s|B|w(a)+C H_\chi+C L\int_B|\nabla u|^2.
$$
The first term is bounded by $C J_B$ using (3) at $z=m$ and comparability. By (S) in [shell.md](shell.md), the constant cell can be replaced by $V_\ell f(a)$ at cost $C L^{-1}|B|(a+a^2)\le C J_B$. Finally $\int\chi=V_\ell$ and LLS Proposition 5 gives
$|f(a)-f(n)|\le C d(m^{5/3}+m^{7/3})$. This proves (2).

## 2. Summation

For the lower side use LLS Proposition 2, (47), with $\ell=L,\delta=1$. The cores are an exact partition after smoothing. For every rotation and translation, the balls in (2) have bounded overlap, so $\sum J_B$ costs at most a constant times
$$
 J=L^{-1}\int (n+n^2)+L\int|\nabla u|^2+L^7\int|\nabla u|^4.
$$
Uniform translation gives $\mathbb E\sum H_\chi\le C L^{-1}\int n$ by the boundary-layer estimate of [shell.md](shell.md), §1. The prefactor $1-C/L$ of the lower localization bound changes the bulk integral by at most $C J$, since $|f|\le C w$. The explicit remainder in (47) is also bounded by $C J$. Thus $E[n]\ge\int f(n)-CJ$.

For the upper side take the separated cores and shell of [shell.md](shell.md), (2), with exactly the common averaging of §4 there. Again ball overlap is bounded and the mean of the sum of cutoff gradient squares is $O(L^{-1})$. The mean of the sum of the cores is $L^3/(L+3c)^3=1-O(L^{-1})$. Thus the bulk integral is recovered to within $CJ$ even for a sign-changing $f$. Equations (3) and (5) there give a total shell and Coulomb cost at most $C J$. Hence $E[n]\le\int f(n)+CJ$.

These arguments apply first to compactly supported $u$. For general $u$ approximate by multiplying by expanding smooth cutoffs. The right side converges, as do the bulk integral and the direct term by dominated convergence and the Coulomb inequality. Lower semicontinuity of $F_{\rm GC}$ passes the **upper** bound. The lower proof uses LLS (47) directly on the whole density, with (2) summable by the preceding overlap and average bounds. Finally take $L=1/\varepsilon$ for small $\varepsilon$. The rough bounds LLS (19), (29) and $|f|\le Cw$ cover the remaining interval. This proves (1).
