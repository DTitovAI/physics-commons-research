# A uniform finite-density Floquet bound with a growing time window

Denis Titov (Independent researcher) · PC-5159

## Result

In fixed units take any finite open or periodic box of the cubic lattice in fixed dimension $d$, $L$ sites. Let
$$
 K=\sum_{\langle i,j\rangle}(b_i^\dagger b_j+b_j^\dagger b_i),
 \quad D=\frac U2\sum_i n_i(n_i-1),\quad
 H(t)=D-(J_0+\delta J\cos\Omega t)K,\quad H_0=D-J_0 K.
$$
Here $U>0$, the hoppings are fixed real numbers, $T=2\pi/\Omega$ and the initial state is the canonical Gibbs state of $H_0$ at fixed $\beta>0$ and any total $N\le\rho L$. No local occupation restriction is imposed.

**Theorem.** Choose any horizon $\tau\ge0$ with $B=1+\tau$, $Z=\Omega/B\ge(\log\Omega)^{12}$. For all sufficiently large $\Omega$ and all $t=nT\le\tau$,
$$
 0\le \frac{\langle H_0\rangle_t-\langle H_0\rangle_0}{L}
 \le C\left(\frac{B}{\Omega^2}+t e^{-c Z^{1/6}\log Z}\right). \tag{13}
$$
A finite-range energy $H^{[m]}$, $m=\lfloor Z^{1/6}\rfloor$, has an absolute change in expectation per site **per unit time for each step** bounded by $C e^{-c Z^{1/6}\log Z}$. Its terms have diameter at most $m+1$. All constants and the starting frequency are independent of volume and of any occupation scale, with dependence only on the fixed model parameters, upper density and dimension.

For example, take $\tau=\Omega/(\log\Omega)^{12}-1$. The bare energy change per site tends to zero as $O(1/(\Omega(\log\Omega)^{12}))$. For $1+\tau=\Omega^{1-\eta}$ with fixed $0<\eta<1$, the effective rate is at most $C\exp[-c_\eta\Omega^{\eta/6}\log\Omega]$. For the bare energy the average rate over $n$ steps is bounded by the right side of (13) divided by $t>0$. The horizon may be chosen afresh for each endpoint.

## Proof

1. [Equilibrium and corrected moments](moments.md) derives equilibrium bounds by number-preserving transfers and uses a divided difference of successive increments to dress the $p$th occupation moment. Degenerate hops contribute a removable zero. The corrected derivative loses one power of occupation even on a driven, smoothly attenuated hopping graph.
2. [Comparison in the full sector](locality.md) uses a common larger hopping scale for backward evolution. This gives (12) on the exact system with $E=1+\sup_{v\le\tau}L^{-1}\sum_i\langle(1+n_i)^2\rangle_v$. In particular the proof does not interchange a fixed-volume limit with a growing-time estimate.
3. Apply [the finite expansion](expansion.md) to this exact system, with the above $E$. The odd coefficient vanishes by time symmetry. At both endpoints, the difference of effective and bare energies in expectation per site is at most $C T^2 B E$. Telescoping (C) bounds the absolute change of the bare energy per site by
$$
 C E\,\left(T^2 B+t e^{-c Z^{1/6}\log Z}\right). \tag{14}
$$
4. The quadratic interaction controls $M_2$. More precisely $-zN\le K\le zN$ as quadratic forms by positivity of $(b_i\pm b_j)^\dagger(b_i\pm b_j)$. Also $\sum(1+n_i)^2=L+3N+2D/U$. Thus at a stroboscopic time $M_2(1;t)\le C+(2/U)|\langle H_0\rangle_t-\langle H_0\rangle_0|/L$ by (1). Between strobes, including a final incomplete period, (8) costs at most $e^{CT}$. Therefore
$$
 E\le C_0+C_1\left(T^2 B+\tau e^{-c Z^{1/6}\log Z}\right) E.
$$
The multiplier of $E$ on the right tends to zero uniformly over the allowed horizons, since $Z^{1/6}\ge (\log\Omega)^2$ and $\tau\le\Omega$. Initially $E$ is finite on each finite sector. Absorption bounds it independently of the sector size and proves the upper estimate and effective rate. For the lower estimate the relative entropy of the unitarily evolved state with respect to the initial Gibbs state equals $\beta(\langle H_0\rangle_t-\langle H_0\rangle_0)$ and is nonnegative.

## Fixed spatial range and explicit powers

A frequency-independent range also suffices at any slightly smaller power of the frequency. Fix $0<\eta<1$, take $1+\tau\le\Omega^{1-\eta}$, and keep only orders through a fixed integer $m_0\ge 3/\eta$ in the energy. For sufficiently large frequency all needed moments are already covered by (12). From (C) with $k=m_0+2$ the per-time remainder divided by $E$ is at most $C_{m_0}(B/\Omega)^{m_0+1}$. Its time integral is at most $C_{m_0}\Omega^{-2}$. The same absorption and endpoint bounds apply. Thus a lattice range at most $m_0+1$, independent of volume and frequency, suffices for the bare bound $C_\eta\Omega^{-1-\eta}$ on that interval. As an explicit constant-free consequence of (13), for sufficiently large frequency the per-site change on the longer logarithmically reduced window is at most $1/\Omega$. No numerical onset frequency is asserted.

## What exponential suppression could mean

The estimate distinguishes the endpoint correction and the rate of change of a dressed energy. [The two-site calculation](twosite.md) shows that, even throughout $0<|\delta J|<J_0<U/10$ at unit filling, a bare bound of the form $C t e^{-c\Omega}$ starting from the very first period is false. This leaves open exponentially slow secular heating with an initial algebraic allowance, or a uniform exponential lifetime. The result is partial for that stronger goal. It imposes neither a hard cutoff during the proof nor a tail assumption on the evolved state. The canonical claim does not require equivalence of ensembles.

The quantum model in PC-5592 is the same under $J_0=J$. Its quantum estimate is (13). The rotor analysis in the companion work is independent of the occupation proof.
