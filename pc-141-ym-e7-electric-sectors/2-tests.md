# 2. Detecting slow flux by finite labels on Wilson slabs

Use the notation of [section 1](1-sectors.md). We give a test with no supplied vacuum vector, no optimization over unknown eigenstates and only finite temporal lengths. There is still a variational problem over measurable partitions. For the simply connected target the following conditions must hold on the selected family in the order specified in section 1.

## An equivariant partition

For a character $\chi$ of order $p$ in the list, let $F$ range over measurable functions on the **gauge orbit space** with values in the $p$th roots of unity and $F(cx)=\chi(c)F(x)$ almost everywhere. Such functions exist by the transversal. Write
$$
 \eta_\chi=\inf_F\Pr_{\pi Q}\{F(X)\ne F(Y)\},\qquad
 c_p=\frac{1-\cos(2\pi/p)}{(1+\sqrt2 p)^2}.
$$
Then
$$
              c_p\,g\,\eta_\chi\ \le\ d_\chi\ \le\ 2\eta_\chi . \tag{3}
$$
For $p=3$ the upper factor can be replaced by $3/2$. The upper bound tests $F$ directly. For the lower bound let $f$ be a unit lowest-energy vector of charge $\chi$. The homogeneous power $R_p(f)$ from section 1 is neutral with unit norm. Its variance is at most $p^2d_\chi/g$. Rotate $f$ by a constant phase so the mean of $R_p(f)$ is nonnegative real. Then
$$
 \|R_p(f)-1\|_2^2\le 2\operatorname{Var}_\pi R_p(f)\le 2p^2d_\chi/g.
$$
Round the phase of $f$ to its nearest root of unity, breaking angular ties in the same oriented direction, and use an equivariant choice at zeros. The angular error is at most $\pi/p$, so multiplying that error by $p$ only increases the chord distance to the unit root at the given radius. Hence $\|F-f\|_2\le\|R_p(f)-1\|_2$. Since $0\le I-Q\le I$, the square root of the energy of $F$ is at most $\sqrt{d_\chi}+\sqrt{2p^2d_\chi/g}$. A label change costs at least $1-\cos(2\pi/p)$ in the energy. This proves (3), including the case of a vanishing mean.

Rounding using control by a base gap has precedents in [Bandeira, Singer and Spielman](https://arxiv.org/abs/1204.3873). Cyclic frustration and magnetic Cheeger inequalities are studied by [Lange, Liu, Peyerimhoff and Post](https://arxiv.org/abs/1502.06299). The specific test here combines the charge selection of (1), the homogeneous power and a neutral Wilson return slab.

## A positive return with a certified length

Let $\Pi_0$ denote the seam average, different from vertex gauge projection. Write $S_0^j=\Pi_0 S^j$ and $Z_0(j)=\operatorname{Tr} S_0^j$. These are nonnegative Wilson kernels and partition functions, averaging over every central seam shift at the temporal join with **equal unnormalized weights**. We use the neutral purity
$$
 P_0(\ell)=Z_0(2\ell)/Z_0(\ell)^2 .
$$
Set $A_*=12bDV$. The transition density $p_1$ of $P$ relative to $\pi$ satisfies
$$
                     e^{-A_*}\le p_1(x,y)\le e^{A_*}. \tag{4}
$$
Indeed after removing $\sqrt{W(x)W(y)}$ the averaged kernel is between $\kappa=e^{-6bDV}$ and one, using the $3V$ crossing plaquettes. The eigenfunction equation puts $\Omega(x)/\sqrt{W(x)}$ between $\kappa C$ and $C$ with $C$ independent of $x$. At fixed $y$ the ratio of any two values of $S(x,y)/(\lambda_0\Omega(x)\Omega(y))$ is at most $\kappa^{-2}$. Its average over $x$ is one. In particular $\operatorname{Tr}P\le e^{A_*}$ by the diagonal formula. All these estimates hold at any finite positive $b$.

Choose a fixed physical stride $\tau>0$, $n=\lceil\tau/a\rceil$, and a positive number $s$ independent of the regulator. Put
$$
 J=2+\lceil(A_*+\log 8)/s\rceil,\qquad \ell=nJ,\qquad L=\ell+2.
$$
The first test is
$$
                     1-P_0(\ell)\le\tfrac12 e^{-sJ}. \tag{5}
$$
It implies $\gamma=-\log(1-g)\ge s$, and is implied by $\gamma\ge2s$. To see this, normalize $P^\ell$ in the neutral sector to trace one. If the unnormalized excited weight is $R$, the largest probability is $1/(1+R)$, so the purity lies between its square and itself. In particular the deficit is at least $e^{-\gamma J}/2$ since $R\ge e^{-\gamma J}$. The other way,
$$
 1-P_0(\ell)\le2R\le2 e^{A_*-\gamma(J-1)}.
$$
The definition of $J$ gives the claim. This is a neutral use of the spectral inequalities in [Yu, section 3](https://raw.githubusercontent.com/hmyuuu/OP/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md) and [my earlier two-period estimate](https://github.com/OpenRSI-Foundation/physics-commons/issues/6454).

Use the probability law
$$
 d\nu(x,y)=\frac{S^n(x,y) S_0^L(y,x)}{Z_0(n+L)}\,dx\,dy . \tag{6}
$$
Here $dx$ is pushed-forward Haar, with only vertex gauges divided out. The **forward** kernel has no center averaging. Provided (5) holds, the neutral return density $p_L^0$ of $\Pi_0 P^L$ relative to $\pi$ satisfies
$$
 \sup_{x,y}|p_L^0(x,y)-1|\le e^{A_*-\gamma J}\le1/8 .
$$
Indeed write the two outer steps as $p_1(x,\cdot)-1$ and $p_1(y,\cdot)-1$ for the centered kernel, and apply the neutral contraction over $J$ strides between them. Their squared norms are at most $e^{A_*}$ by (4). In (6) the factors of $\lambda_0$ and $\Omega$ cancel, leaving $p_L^0$ divided by its average against $\pi Q$ as the likelihood ratio. Consequently
$$
               \tfrac79\,\pi Q\le\nu\le\tfrac97\,\pi Q.
$$

## Finite-length criterion for the full bound

Compute $\widehat\eta_\chi$ as in (3) with the positive law (6) in place of $\pi Q$. The simply connected target holds **if and only if** there are fixed $s>0,\eta>0$ such that (5) holds and
$$
                    \widehat\eta_\chi\ge\eta
               \quad\hbox{for every }\chi\in\mathcal F . \tag{7}
$$
An empty list requires only (5). For example, on an SU(3) cube (2) and (3) give
$$
 D_*\ge (1-e^{-s})\min\{1/16,7c_3\widehat\eta_{(1,0,0)}/72\}.
$$
In general substitute $g\ge 1-e^{-s}$ and $d_\chi\ge (7/9)c_p g\widehat\eta_\chi$ in (1). Conversely, a full physical rate $\Delta$ gives (5) for $s=\Delta\tau/2$ and (7) for $\eta=(7/18)(1-e^{-\Delta\tau})$. This proves both implications, on the same spatial tori and with no exchange of limits.

The forward label comparison has bounded physical time. The neutral measurements and return need much longer periods and possibly exponential relative resolution on small quantities. The infimum in (7) includes irregular measurable labelings. Checking one convenient Polyakov-loop label gives an **upper** bound on the infimum. It cannot certify (7). Averaging over the center in the forward direction too would destroy the test, making the labels at its ends conditionally independent and uniform given the two seam orbits.

[Next, the low spectrum on SU(3) cubes](3-spectrum.md)
