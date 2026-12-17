# Other gradient norms and periodic densities

The exponents in [the main estimate](proof.md) can be varied. Write $u=\sqrt n$ and $v=n^\theta$. For $p>3$, $0<\theta<1$ and
$$
 2-p/3\le p\theta\le1+p/3,
$$
one may replace the last term $\varepsilon^{-7}\int|\nabla u|^4$ of (1) by
$$
 \varepsilon^{-(2p-1)}\int |\nabla v|^p, \tag{P}
$$
assuming $u\in H^1$, $n\in L^2$, $v\in W^{1,p}_{\rm loc}$ with the displayed gradient integral finite. The constant can depend on $p,\theta$. This range need not cover all the parameters in LLS (7).

Indeed in the local proof let $A=\sup_B n$ and $d=\operatorname{osc}_B v$. Morrey gives $|B|d^p\le C L^p\int_B|\nabla v|^p$. For $\alpha=4/3,5/3$, use
$$
 d z^{\alpha-\theta}\le C \big[L^{p-1} d^p+L^{-1}(z+z^2)\big],\quad z\ge0.
$$
The conjugate powers $(\alpha-\theta)p/(p-1)$ are in $[1,2]$ by the two restrictions. If $d\ge c_\theta A^\theta$, integrate this with $z=n$ to handle $w(n)$ as for the bad cells. Otherwise $A-n\le C_\theta d A^{1-\theta}$ by the mean value theorem. Choose $s=4 C_\theta d/A^\theta+1/L$, with $c_\theta$ small enough that $s\le1$ for $L\ge2$. The same residual comparison now costs $O(s |B| w(A))$ plus the previous Fisher terms, and Young applies with $z=A$. This proves (P) after summing. For the upper estimate on a noncompact density truncate $u$ by a smooth cutoff raised to an integer power $k$ with $2k\theta\ge1$. The cutoff part of the new gradient integral on the shell of radius $R$ is bounded by $C R^{-p}\int_{\rm shell} n^{p\theta}$, which tends to zero. For $p\theta\ge1$ use boundedness of $n$ and its integrability. For $p\theta<1$ use Hölder and $3(1-p\theta)<p$. Here boundedness follows by Morrey on unit balls for $v$, each containing a point where $n$ is bounded by a constant times its global mass.

## Thermodynamic application

Take a periodic density $\zeta$ in the setting of [Csirik and Laestadius, arXiv:2603.21200v1, Theorems 3.3–3.4](https://arxiv.org/abs/2603.21200), with fixed positive kinetic coefficient. Suppose $\sqrt\zeta\in H^1_{\rm per}$ and $\zeta^\theta\in W^{1,p}_{\rm per}$ in the above range. Write $\langle\cdot\rangle$ for the cell mean. Then
$$
 |e_{\rm NUEG}(\zeta)-\langle f(\zeta)\rangle|\le
 C\left(\varepsilon\langle\zeta+\zeta^2\rangle+
 \varepsilon^{-1}\langle|\nabla\sqrt\zeta|^2\rangle+
 \varepsilon^{-(2p-1)}\langle|\nabla\zeta^\theta|^p\rangle\right).
$$

Use the averaged definition (10) and Theorem 3.3(i) there, taking expanding cubes and fixed smoothing width 1. The cutoff $\chi_R=\mathbf1_{Q_R}*\eta$ is one inside and zero outside up to a boundary layer of volume $O(R^2)$. Choose the admissible smooth normalized radial kernel to be a sufficiently high even power of a smooth bump. For $a=1/2,\theta$, $|\nabla\chi_R^a|\le C_a$ uniformly: $|\nabla\eta|\le C_a\eta^{1-a}$ and the convolution estimate follows by Hölder over the support of the kernel. Apply the whole-space estimate to $\chi_R$ times the translated and rotated profile. The profile is bounded by Morrey. After averaging the phases of the lattice, every interior integral gives the indicated cell mean times the interior volume. Boundary contributions are $O(R^2)$ at fixed accuracy by the cutoff bound and finite cell integrals, also for the bulk energy density. Divide by volume and take the thermodynamic limit. This proves the displayed estimate.

In particular for $\zeta(\lambda\,\cdot)$ take that limit at each fixed $\lambda$ first, then choose $\varepsilon=\lambda^{1/2}$ as $\lambda\downarrow0$. The three terms are $O(\lambda^{1/2}),O(\lambda^{3/2}),O(\lambda^{1/2})$. On the intersection of the parameter ranges, in particular at $p=4,\theta=1/2$, balancing the first and last terms of Theorem 3.4 there with its power $4p-1$ gives $\lambda^{1/4}$. Neither rate is asserted optimal.
