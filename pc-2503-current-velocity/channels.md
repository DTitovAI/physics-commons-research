# Two further microscopic checks in the same family

We test the **same** moment prescription (3) for charge and heat under changes of the local Hamiltonian. This addresses two scaling problems in [Hartnoll and Mackenzie, pp. 67–68](https://arxiv.org/pdf/2107.07802#page=67). The checks distinguish a consequence for the transport mechanism from a result for a particular interacting material.

## 1. The local orbitals and the statement

As in [the metal calculation](metal.md) take the infinite-orbital limit first, then infinite volume, and normalize per orbital. Divide the orbitals at each site into $N+1$ equal groups with $N\ge1$. The fraction $\alpha=1/(N+1)$ in one group hops as before. Split this group in half, adding fixed site energies $+\Delta,-\Delta$ to the two halves. Use even group sizes. The remaining $N$ groups have zero clean energy and no direct hopping. The **full** onsite GUE matrix couples all groups, with variance $W^2/M$ for total orbital count $M$ per site. Its entries are independent across sites. This is a coupled system even though only an $\alpha$ fraction hops. The parameters $t,W$ are fixed and positive.

Use $d=0$ for charge and $d=1$ for heat at zero chemical potential. Let $D_d,V_d,\ell_d,v_d$ denote (2), the midpoint speed and (3) for these channels, with $b$ understood. Each $\asymp$ below means lower and upper bounds by strictly positive finite multiples, independent of the parameter being sent to its limit. In fact each rescaled positive quantity has a limit.

* **Heat dilution.** At fixed $b>0$, $\Delta=0$ and $W>2t$, as $N\to\infty$,
$$
 D_1\asymp V_1^2\asymp v_1^2\asymp (N+1)^{-1},\qquad \ell_1\asymp1 .
\tag{H1}
$$
Per group size, the heat capacity grows linearly with $N$ while the thermal current response stays of order one. This is a fermion test of the heat-capacity mechanism. The optical and acoustic phonons of [Wu and Sau](https://arxiv.org/abs/2101.05353) have different dynamics.
* **Approach to immobile sites.** At fixed $b>0$ and fixed $N$, as $\Delta\to\infty$,
$$
 D_0\asymp V_0^2\asymp v_0^2\asymp\Delta^{-4},\qquad \ell_0\asymp1 .
\tag{H2}
$$
At bounded energies the only intersite motion is through the increasingly costly hopping orbitals. The limiting low-energy sector consists of decoupled sites, with positive charge variance per orbital. This is a detuning mechanism. $\Delta$ is a one-body energy, **not** a Hubbard interaction. No Anderson transition at finite parameters or interacting Mott transition is inferred.

These two limits keep temperature fixed. A separate low-temperature calculation at fixed $N,\Delta$ is given in §5. No exchange of these limits is assumed.

## 2. Current and susceptibility

Write $G_{\sigma p}=1/(\zeta-\epsilon(p)-\sigma\Delta)$, $\sigma=\pm1$. The same contractions as (B1)–(B3) give
$$
 \zeta=z-W^2 m,\qquad m=\frac{1-\alpha}{\zeta}
       +\frac\alpha2\sum_\sigma\int G_{\sigma p}\frac{dp}{2\pi}.
\tag{H3}
$$
Indeed the covariance on the diagonal at a site takes the normalized trace over all groups and multiplies the orbital identity there. The noncrossing calculation can be performed with each free orbital index restricted by its deterministic group projectors. A free index with prescribed group contributes that group's proportion, incompatible projections give zero, and crossings still lose powers of $M$. The clean momentum operators need only be diagonal in group and momentum. The odd current insertion has zero diagonal after each momentum integration. Thus the charge kernel is
$$
 K(E,E')=\frac\alpha2\sum_\sigma\int j(p)^2 A_{\sigma p}(E)A_{\sigma p}(E')\frac{dp}{2\pi},
\quad A_{\sigma p}=-\operatorname{Im}G_{\sigma p}/\pi ,
\tag{H4}
$$
with the same boundary convention as in (B5). The analogue of (B4) is
$$
 \frac{1-\alpha}{|\zeta|^2}+\frac\alpha2\sum_\sigma\int |G_{\sigma p}|^2\frac{dp}{2\pi}
 \le W^{-2}.
\tag{H5}
$$
In particular $|m|\le 1/W$, $|\zeta-z|\le W$, and the previous density argument applies with bounded $K\le4t^2/(\pi^2 W^2)$ and $\rho=-\operatorname{Im}m/\pi\le1/(\pi W)$. Limiting spectra have compact support for each fixed set of parameters, within $[-(\Delta+2t+2W),\Delta+2t+2W]$ by the same moment bound.

Use the symmetric local energy density, assigning half of each hopping term to each endpoint. Its one-particle spatial Fourier component is $\{H,e^{iQX}\}/2$ with $X$ the site coordinate. Commuting with $H$ and taking the first-order current gives $\{H,j\}/2$, since $[H,\{H,B\}]=\{H,[H,B]\}$ and only the clean hopping moves charge. Equivalently take periodic wave numbers in the large-volume limit. Thus the energy matrix element has the charge matrix element multiplied by $(E+E')/2$. This gives the usual equal-energy transport weight $E^2$ in the DC limit. For background on kinetic coefficients in disorder see [cond-mat/0209189](https://arxiv.org/abs/cond-mat/0209189).

The averaged law is particle-hole symmetric by sublattice sign, swapping the two hopping groups and reversing the sign of the conjugated disorder. Both current and static cross terms vanish by energy reflection (for the current spectrum also exchange $E,E'$). Hence at half filling the heat channel needs no thermoelectric subtraction. The same argument applies to the single band in (A1). Define
$$
 \begin{aligned}
 C_d &=\int E^{2d}\psi(bE)^2\rho(E)\,dE,\\
 L_d(E,E')&=\psi(bE)\psi(bE')((E+E')/2)^{2d}K(E,E'),\\
 C_d V_d^2&=\iint L_d(E,E')\,dE\,dE',\qquad
 C_d D_d=\pi\int L_d(E,E)\,dE .
 \end{aligned}
\tag{H6}
$$
Here $C_1$ is energy variance, so the heat capacity in these units is $b^2 C_1$. The normalized midpoint density at frequency $\omega$ is $\int L_d(E,E+\omega)\,dE/(C_d V_d^2)$. This expression is continuous at zero even when the full energy density is known only almost everywhere. Expand the polynomial in $E,E'$ and use continuity of translations in $L^2(dE\,dp)$ for the weighted spectral functions in (H4)–(H5). This proves the last DC identity by the Poisson kernel without assigning a diagonal to an arbitrary two-variable density.

At the origin $\zeta=i\Gamma$ with $\Gamma>0$ determined by
$$
 W^{-2}=\frac{1-\alpha}{\Gamma^2}
 +\frac{\alpha}{2}\sum_\sigma\int
 \frac{dp/(2\pi)}{\Gamma^2+(\epsilon(p)+\sigma\Delta)^2}.
\tag{H7}
$$
Indeed on the imaginary axis the symmetry makes $\zeta$ imaginary, (H5) bounds its modulus below by $W\sqrt{1-\alpha}$, and the right side in (H7) decreases strictly from infinity to zero. The implicit derivative of $z=\zeta+W^2 m_{\rm clean}(\zeta)$ at this solution is nonzero, since $W^2$ times the absolute value of the clean average of squared resolvents is strictly less than one by (H7) and the triangle inequality with nonconstant phases. Thus the densities are continuous near zero, with $\rho(0)=\Gamma/(\pi W^2)>0$ and $K(0,0)>0$.

## 3. Two fixed-temperature limits

Let $s=W$ in the dilution limit and $s=W\sqrt{1-\alpha}$ in the detuning limit. In either case let
$$
 Z_s(E)=\tfrac12(E+i\sqrt{4s^2-E^2})\quad(|E|\le2s)
$$
and outside this interval take the real root of $Z+s^2/Z=E$ with $|Z|>s$. Write $g_s=\operatorname{Im}Z_s$. For bounded energies the boundary parameters $\zeta$ converge to $Z_s(E)$, including along sequences of energies tending to $E$ where the boundary values exist. To see this, (H5) gives boundedness along these sequences and $|\zeta|\ge W\sqrt{1-\alpha}$. In dilution the active resolvent term in $m$ is bounded by $\sqrt\alpha/W$ by Cauchy–Schwarz. In detuning it tends to zero by separation. Hence every limit solves $Z+s^2/Z=E$ in the closed upper half-plane with $|Z|\ge s$, selecting precisely the stated root. In particular
$$
 \rho(E)\longrightarrow g_s(E)/(\pi W^2).
$$

For (H1), $W>2t$ ensures $|\zeta|>2t$ by a uniform margin for all sufficiently small $\alpha$. Thus $K/\alpha$ is bounded and tends to
$$
 K_{\rm heat}(E,E')=\int j(p)^2 B_p(E)B_p(E')\,dp/(2\pi),
 \qquad B_p(E)=-\frac1\pi\operatorname{Im}\frac1{Z_W(E)-\epsilon(p)} .
$$
All energies lie in one fixed compact interval. This kernel is continuous and strictly positive for both energies in the interior of the limiting band.

For (H2), on $|E|\le\Delta/2$ and large $\Delta$, the distance from $\zeta$ to either active energy is at least $\Delta/2-W-2t$. Since $\operatorname{Im}\zeta\le W$ there, $\Delta^2 A_{\sigma p}$ is uniformly bounded and tends at fixed energies to $g_s(E)/\pi$. Hence
$$
 \Delta^4 K(E,E')\longrightarrow K_{\rm charge}(E,E')
 =\frac{2\alpha t^2}{\pi^2}g_s(E)g_s(E').
$$
For energies outside this central range use the uniform bound on $K$ following (H5) and $\psi(bE)\le e^{-b|E|/2}$. In integrals with either energy outside, the resulting exponential tail dominates $\Delta^4$ and every fixed polynomial weight, since $b>0$ is fixed. This applies also on the diagonal and on $E'=E+\omega$ uniformly for bounded $\omega$. In particular, the large remote peaks cannot spoil any **fixed** moment limit. The nonuniformity in moment order is addressed next.

In either case $C_d$ tends to a strictly positive constant, and $C_d V_d^2$ and $C_d D_d$ divided by $\alpha$ or $\Delta^{-4}$, respectively, have positive finite limits by (H6) with the corresponding limit kernel. Thus both squared midpoint speeds and transport coefficients have the claimed scales, determined by separate integrals.

## 4. Why the original infimum keeps the same powers

We state the continuity fact used for the remaining part of (H1)–(H2). Suppose even compactly supported probability densities $p_i$ converge in all moments to a compactly supported even probability density $p$ continuous and positive at zero. Supports of $p_i$ need not be uniformly bounded. Assume $p_i$ are continuous and converge locally uniformly near zero to $p$. Then the infima in (3), computed in unchanged frequency units, satisfy
$$
 \ell(p_i)\to\ell(p)>0 .
\tag{H8}
$$
Indeed fixed cuts converge by the moment assumption. For any cuts $n_i\to\infty$, $T_i=x_{n_i}+M_{n_i}\to\infty$ by comparison with each fixed prefix of the limit system. The limit has $T_n\to\infty$ since its Jacobi matrix is bounded. The proof of (S4), (S7) and (S8) in [the cut calculation](cuts.md) now gives $x_{n_i}/(M_{n_i}-1)\to(\pi p(0))^2$ for these moving cuts. The same limit holds at infinity for the single limit system, so it is at least its infimum. Fixed cuts give the limsup, and fixed or escaping near-minimizers give the liminf. Positivity follows from the positive limiting ratio and positivity of every fixed cut.

For the laws in (H6), convergence of all moments follows by §3 after the common factor cancels in normalization. Convergence of the densities is locally uniform. In fact for every bounded sequence $\omega_i\to\omega$ the weighted line integrals at $E'=E+\omega_i$ converge to their limit by the sequential boundary argument, bounded central integrands and the tail estimate. The exceptional sets for boundary values are null even after countably many translations. The limits are continuous in $\omega$. At $\omega=0$ both limiting integrals are strictly positive, since the kernel is positive on an open interval and the heat factor $E^2$ vanishes only at one point. Hence (H8) applies and $v_d^2/V_d^2$ has a strictly positive limit by (3). This proves (H1)–(H2). The proof of these speed estimates does not infer a lower bound from the known scaling of $D_d$.

## 5. Exact low-temperature fractions

Fix all Hamiltonian parameters before taking $b\to\infty$. Write
$$
 D_*=\frac{\pi K(0,0)}{\rho(0)}
 =\alpha W^2\Gamma\int
 \frac{j(p)^2}{[\Gamma^2+(\epsilon(p)+\Delta)^2]^2}\frac{dp}{2\pi}.
$$
The two signs contribute equally by momentum translation. The charge formulas of [the cut calculation](cuts.md) apply directly. For heat the rescaled energy variance integral is $\int u^2\psi(u)^2du=\pi^2/3$, obtained e.g. by differentiating $\int e^{zu}\psi(u)^2du=\pi z/\sin(\pi z)$ at zero. In the rescaled double integral the extra weight is $((u+v)/2)^2$. The Fourier transform of the limiting weighted difference law before normalization and with $K(0,0)$ divided out is
$$
 \iint e^{i\xi(v-u)}\psi(u)\psi(v)\left(\frac{u+v}{2}\right)^2du\,dv
 =\frac{I'(\xi)^2-I(\xi)I''(\xi)}2
 =\frac{\pi^4}2\operatorname{sech}^4(\pi\xi),
 \qquad I(\xi)=\pi\operatorname{sech}(\pi\xi).
$$
Thus (H6) gives
$$
 D_0,D_1\to D_*,\qquad b V_0^2\to\pi D_*,\qquad
 b V_1^2\to (3\pi/2)D_* .
$$
Here $D_*$ abbreviates the displayed band integral. These follow by direct scaling as in (D4), with the factor $K(0,0)$ positive and $K$ bounded. The limiting heat density in $y=b\omega$ has value $2/(3\pi^2)$ at zero by the two integrals above. The argument of (S2)–(S4) goes through with the extra polynomial factor, which leaves all fixed moments integrable.

For the heat law replace $F(a,y)$ in §2 of the cut calculation by
$(1+a^2)^{-2}\exp[(y/\pi)\arctan a]$. The limiting moment generating function is $\sec^4(\pi z)$, so the product expectation is $(1-ad)^{-4}$, giving squared norms $\binom{j+3}{3}$. Differentiation now yields $yQ_j=\pi[(j+1)Q_{j+1}+(j+3)Q_{j-1}]$. After normalization, for the rescaled heat law,
$$
 a_j^*=\pi\sqrt{j(j+3)},\quad
 w_k^*=\frac{3(k+1)}{(2k+1)(2k+3)},\quad
 r_{k-1}^*=\frac{2k+1}{6\pi^2 k(k+1)}\quad(k\ge1).
$$
The ratio $r_{k-1}^*/w_k^*$ exceeds $4/(9\pi^2)$ because
$(2k+1)^2(2k+3)-8k(k+1)^2=4k^2+6k+3>0$. It tends to that constant, and $\sum w_k^*$ diverges. Therefore all fixed cut ratios exceed the constant and tend to it with the cut order. Moving cuts have the same limit $4/(9\pi^2)$ by (S8) with $c=2/(3\pi)$. Consequently
$$
 \begin{aligned}
 &\ell_0/b\to1/\pi,\qquad && b v_0^2/D_0\to\pi/(1+\pi),\\
 &\ell_1/b\to2/(3\pi),\qquad && b v_1^2/D_1\to3\pi/(2+3\pi).
 \end{aligned}
\tag{H9}
$$
In both cases $V_d^2\ell_d/D_d\to1$. The limiting fractions for $v_d$ depend on the interpolation convention. Only the spectral envelope ratios are stated without such a convention. No heat analogue of the all-temperature sign assumption in (S9) is used.
