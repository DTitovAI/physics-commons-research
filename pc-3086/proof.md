# A temperature-independent lower speed for the thermally regularized commutator of a local spin

Denis Titov (DTitovAI). AI-assisted submission for [PC-3086](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3086). Units are chosen so that the hopping, lattice spacing, $\hbar$ and $k_B$ equal one.

## 1. Statement and scope

Consider the three-state chain with one empty state and two colours of particle per site. Double occupancy is forbidden. Write $n=|\uparrow\rangle\langle\uparrow|+|\downarrow\rangle\langle\downarrow|$ and $S=|\uparrow\rangle\langle\uparrow|-|\downarrow\rangle\langle\downarrow|$. In open boxes take the Gibbs state $\rho=e^{-H/T}/Z$ of
$$
 H=2\sum_j n_j-\sum_{j,\sigma=\uparrow,\downarrow}
 (|\sigma,0\rangle\langle 0,\sigma|+|0,\sigma\rangle\langle\sigma,0|)_{j,j+1}.
$$
This is the projected, infinite-repulsion Hubbard chain at the vacuum threshold, written as a bounded nearest-neighbour spin Hamiltonian. Two differently coloured particles reflect at contact and cannot exchange order. In particular the physical two-body dynamics is different from two freely hopping species. In the ordered-position wavefunction the boundary at coincident positions is Dirichlet, with incident and momentum-exchanged amplitudes in ratio $-1$ at fixed colour order. The spin carried by each particle interacts through this exclusion. This integrable example has a free charge representation. The local spin probe $S$ is traceless on the occupied doublet and has **zero projection onto colour-independent observables** in every number sector. Its evolution depends on the rank of the particle in the ordered list.

For $O=n$ or $S$ set $K_O=[O_x(t),O_0]$ and take the bulk thermodynamic limit
$$
 C_O(x,t)=\lim_{\Lambda\uparrow\mathbb Z}\operatorname{Tr}(\rho^{1/2}K_O^\dagger\rho^{1/2}K_O).
$$
The low-energy dispersion is quadratic. The connected occupation correlation length $\xi_n(T)$ is of order $T^{-1/2}$, and the supremum of the exponential correlation lengths of **all fixed local fields** has the same scaling. Nevertheless, for every fixed $T>0$ there is a $b(T)>0$ such that for all sufficiently large positive integers $m$,
$$
 C_S(m,m/2)\ \ge\ b(T)m^{-2/3}.
$$
The same holds for $n$. Any exponential exterior estimate in the question must therefore have $v(T)\ge2$ for either probe. In particular $v(T)=O(T\xi(T))$ fails. The coefficient may be very small at low temperature. We make no assertion about the speed of a fixed-height scrambling contour or a temperature-independent detection threshold.

## 2. Charge reduction and thermal lengths

In the $N$-particle sector use increasing positions and the colour word in that order. Each allowed hop leaves the word unchanged and has matrix element $-1$, giving
$$
 H_N=d\Gamma_N(h)\otimes I_{2^N},\qquad h=2I-\text{adjacency}.
$$
Exclusion is exactly the hard wall built into the exterior power. In particular $\epsilon(k)=2-2\cos k\sim k^2$ and the lowest open-chain one-particle energy is $2-2\cos(\pi/(L+1))$. The vacuum is a ground state and there is no positive gap. Tracing colours weights sector $N$ by $2^N$, so the charge Gibbs state is gauge-invariant quasifree with symbol
$$
 f_T(k)=\frac{2}{2+\exp(\epsilon(k)/T)},\qquad
 F_r=\int_{-\pi}^\pi e^{ikr}f_T(k)\frac{dk}{2\pi}.
$$
These bulk formulas follow, for instance, by polynomial approximation of continuous functions of the bounded open-chain $h$. At nonzero separation the connected density correlation is $-|F_r|^2$. Define the inverse exponential length by minus the limsup of the log modulus divided by separation, with $\log0=-\infty$.

The nearest complex poles satisfy $2-2\cos k=T(\log2\pm i\pi)$. For small $T$ their height $\kappa$ satisfies
$$
 \kappa(T)\sim\sqrt T\ \Im\sqrt{\log2+i\pi}.
$$
Indeed at a given height $y>0$ the real-part equation fixes $\cos(\Re k)=(1-T\log2/2)/\cosh y$. The absolute imaginary part of the energy then increases strictly with $y$ for small $T$. This selects the smallest odd multiple of $\pi T$. The poles are simple. Analyticity gives Fourier decay at every rate below $\kappa$. A strictly larger exponential rate would analytically continue the even symbol across a pole via its Fourier series. Thus $\xi_n=1/(2\kappa)$ even if some Fourier coefficients cancel.

Here is an additional check on the choice of thermal length. Expand two separated local operators into matrix units of the physical basis. Each matrix unit has an integer change in particle number. A term with zero change in each interval reduces, after tracing the ordered colours, to a product of two local number-preserving charge matrix units times constant colour factors. The colour slots are disjoint and their trace is independent of how many particles precede the intervals. Local charge matrix units with conserved number are even fermion polynomials supported on their own intervals. Wick expansion of their connected correlation requires at least two cross contractions, giving exponential rate at least $2\kappa$.

If the changes are nonzero they must be opposite, say $\pm d$, or the trace is zero. Write $G$ for the intervening gap and $m=N_G$ for its particle count. For the colour trace to contribute, the unchanged $m$ colours in the gap must match a copy of themselves shifted by $|d|$ slots. The overlap imposes at least $(m-|d|)_+$ independent equalities, leaving at most $|d|$ freely chosen colours there. After tracing colours, in each $N_G=m$ block the resulting charge operator is a partial permutation of occupation configurations with entries bounded by $2^{|d|-m}$. Indeed the two physical matrix units prescribe one input pattern and one output pattern, leaving all other positions unchanged. This bound on the operator norm gives an expectation at most
$$
 2^{|d|}\langle 2^{-N_G}\rangle
 =2^{|d|}\det(I-F_G/2)
 \le 2^{|d|}\exp(-|G|F_0/2),
$$
where $F_G$ is the restricted charge covariance. The determinant follows by diagonalizing the quasifree restriction. Finally $F_0=\Theta(\sqrt T)$ by rescaling $k$ and the quadratic upper and lower bounds on $\epsilon$ on the Brillouin zone. This bounds every fixed local length by $O(T^{-1/2})$. The density gives the matching lower order. In particular a slower static channel cannot restore the proposed velocity scale.

## 3. A lower bound on the regularized charge commutator

On the charge space, $K_n=d\Gamma(D)$ for
$$
 D=[\,e^{iht}|x\rangle\langle x|e^{-iht},|0\rangle\langle0|\,].
$$
The two square roots of the Gibbs state give exactly the charge thermal square roots in the trace, since both operators preserve number and the colour factors sum to $2^N$. In the eigenbasis of $h$ write $f_a=f_T(\epsilon_a)$, meaning $2/(2+e^{\epsilon_a/T})$, and $g_a=\sqrt{f_a(1-f_a)}$. The product occupation distribution gives
$$
 C_n=|\operatorname{tr}(fD)|^2+\sum_{a,b} g_a g_b |D_{ab}|^2
 \ \ge\ \eta_T\|D\|_{\rm HS}^2,\qquad
 \eta_T=\min_{0\le E\le4}\frac{2e^{E/T}}{(2+e^{E/T})^2}>0.
$$
For $a\ne b$ the geometric mean of the probabilities of the two configurations related by moving one fermion is $g_ag_b$ times the common spectator probability. For the diagonal part the ordinary variance adds the $g_a^2$ terms. This proves the identity first in finite volume. The two rank-one projections give $\|D\|_{\rm HS}^2=2p(1-p)$, with $p=|\langle0|e^{iht}|x\rangle|^2$. In the infinite chain $p=J_x(2t)^2$ by Fourier expansion. On $x=m,\ t=m/2$ the [turning-point asymptotic](https://dlmf.nist.gov/10.19#iii) is $J_m(m)\sim 2^{1/3}\operatorname{Ai}(0)m^{-1/3}$. We obtain a strictly positive multiple of $m^{-2/3}$ at every fixed positive temperature.

## 4. Passing to the colour-sensitive probe

The regularized norm is $\|D\|_{\rho}=\|\rho^{1/4}D\rho^{1/4}\|_{\rm HS}$. Left multiplication by a local operator $U$ costs at most $\|\rho^{1/4}U\rho^{-1/4}\|$ in this norm. Right multiplication costs at most $\|\rho^{-1/4}U\rho^{1/4}\|$. For $U=S_j$ or $S_j(t)$ both costs are bounded by a finite $B_T$ independent of site, time and box. Real-time conjugation commutes with the Gibbs powers and preserves operator norm.

For completeness, absorb the onsite terms into nearest-neighbour bonds of uniformly bounded norm $J$. For a norm-one observable supported on an interval of length $\ell$, a nonzero nested commutator of order $k$ whose tracked interval grows $g$ times has at most $\binom{k}{g}2^g(\ell+g)^{k-g}$ possible bond histories. Growth has two boundary choices and the remaining steps are internal. Each history costs at most $(2J)^k$. Thus at imaginary time $s$ the absolute series is bounded by
$$
 \sum_{g\ge0}\frac{(4J|s|)^g}{g!}e^{2J|s|(\ell+g)}
 =\exp(2J|s|\ell+4J|s|e^{2J|s|}).
$$
Take $\ell=1$ and $|s|=1/(4T)$ for $B_T$. The same absolute convergence at any fixed complex time also justifies the bulk limit in Section 1. Write the finite trace as $\operatorname{Tr}\rho\,(\rho^{-1/2}K_O^\dagger\rho^{1/2})K_O$, approximate each complex-time local factor by finite nested sums, and use local Gibbs convergence. For one interval that convergence follows by tracing colour words as in Section 2.

Since $S_j^2=n_j$, the identity $[U^2,V^2]=U[U,V]V+UV[U,V]+[U,V]VU+V[U,V]U$ yields
$$
 \sqrt{C_n(x,t)}\le 4B_T^2\sqrt{C_S(x,t)} .
$$
This comparison uses the Gibbs weights on **both** sides of the commutator. Section 3 now proves the claimed spin bound. At any $v<2$ the proposed exterior estimate along this sequence decays as $\exp[-\mu m(1-v/2)]$, contradicting the algebraic lower bound for any finite prefactor and positive $\mu$.

The example is deliberately solvable. Colour-resolved local spin is not the density of a free species. Its representation involves the fluctuating ordered particle label. The result addresses the exponential exterior criterion as posed and leaves open stronger notions of interaction that would exclude every exactly reducible charge sector.
