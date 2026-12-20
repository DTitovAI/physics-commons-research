# When do resolvent samples detect all late revivals?

[PC-5710 · observable weights](weights.md). Here sampling is at fixed integer times in one common unit. Uniform local decay means decay as time tends to infinity uniformly in chain length. This criterion concerns the specified signal, including phases and non-normal contributions.

Consider uniformly bounded, uniformly Lipschitz connected stationary signals $C_N(t)=\operatorname{Tr} A_N e^{t\mathcal L_N}X_N$, $X_N=(B_N-\operatorname{Tr}(B_N\rho_N))\rho_N$. Uniformly bounded local probes and bounded local Lindblad terms touching the first probe in bounded degree suffice. Indeed the Heisenberg semigroup contracts operator norm and the derivative uses the evolved generator applied to the first probe, whose norm is bounded by that local sum. Put $G_N=\mathcal L_N\otimes I+I\otimes\overline{\mathcal L_N}$. For any sequence of positive integers $k_m$ set $s_m=k_m/m$, $w_m=m/\sqrt{k_m}$ for integers $m\ge1$. Write
$$
 Q_{N,m}=\operatorname{Tr}\left[(A_N\otimes\bar A_N)
 \,[s_m(s_m I-G_N)^{-1}]^{k_m}(X_N\otimes\bar X_N)\right]
$$
where the trace encloses the product of the probe with the output. This samples the *square* of the signal. In a diagonalizable visible sector the corresponding pair sum is
$\sum_{\lambda,\mu}w_\lambda\bar w_\mu(1-(\lambda+\bar\mu)/s_m)^{-k_m}$ with $w_\lambda=\operatorname{Tr}(A_N P_\lambda X_N)$. The operator formula includes all nilpotent pieces.

**Theorem 2.** The equivalence
$$
 \sup_N |C_N(t)|\longrightarrow0\quad(t\to\infty)
 \quad\Longleftrightarrow\quad
 \sup_N Q_{N,m}\longrightarrow0\quad(m\to\infty)
$$
holds for every family as above if and only if there are $0<c<C<\infty$ and $D<\infty$ such that every sufficiently late time is within $D$ of an integer $m$ with $c\le w_m\le C$. For a power law $k_m\asymp m^a$ only $a=2$ works. The mesh and sampling family are part of the theorem.

**Proof of sufficiency.** By the Laplace formula (iterate the elementary integral for the resolvent, convolving the exponential densities), $Q_{N,m}=\mathbb E|C_N(U_m)|^2$ for a gamma time of shape $k_m$ and rate $s_m$. Its mean is $m$ and variance $w_m^2$. For any choice of shapes, $\Pr(U_m\le t)\le e^t(1+m/k_m)^{-k_m}\le e^t/(1+m)$ for fixed $t$. This gives the forward implication. In the opposite direction a sequence of peaks bounded away from zero yields intervals of fixed positive length on which the absolute values stay bounded below, by uniform Lipschitz control. At the indicated good indices the gamma densities are bounded below on every fixed interval about $m$, uniformly for large $m$. Indeed Stirling's formula and the expansion of $\log(1+u/m)$ give the density at $m+u$ as $(1+o(1))\exp(-u^2/(2w_m^2))/(\sqrt{2\pi}w_m)$ uniformly for bounded $u$ and $c\le w_m\le C$. Thus an interval under such a peak has positive probability uniformly.

**Failure when gaps are unbounded.** By negating the criterion choose increasing half-integers $T_j\in\mathbb Z+1/2$ tending to infinity such that for every $|m-T_j|\le j$ we have $w_m<1/j$ or $w_m>j$. Use the negation with distance $j+1$ and round the bad time. Take strictly increasing powers of two $N_j>16(T_j+1)^2$. For $N=N_j$, let
$$
 \omega_l=2\pi(2l+1-N)/N,\quad 0\le l<N,\qquad
 F_N(u)=N^{-1}\sum_l e^{-i\omega_l u}.
$$
The geometric sum is $\sin(2\pi u)/(N\sin(2\pi u/N))$ by continuity at common zeros. The probabilities
$N^{-1}(1\pm\cos(T_j\omega_l))$ are strictly positive because $(2T_j)(2l+1-N)$ is odd, and normalized because $F_N(T_j)=0$. Use these two measures as boundary spectral measures on two nearest-neighbor XY spin chains laid side by side, two spins per site. In each, orthonormalizing $1,\omega,\ldots,\omega^{N-1}$ gives a real Jacobi matrix of norm at most $2\pi$ with the desired boundary law. Implement its diagonal by on-site number terms and its off-diagonal by exchanges. Use lowering jumps of amplitude $\sqrt{2/T_j}$ on all spins. The vacuum is uniquely stationary since the total mean excitation decays at rate $2/T_j$. The two Hermitian probes are respectively the difference and sum of the first-site Pauli X operators on the two rails divided by $\sqrt2$. Only one-excitation-to-vacuum coherences propagate. The resulting signal is
$$
 C_N(t)=\tfrac12 e^{-t/T_j}\{F_N(t-T_j)+F_N(t+T_j)\}.
$$
Its value at $T_j$ is $1/(2e)$ and it vanishes at every integer since the numerators vanish there and the odd integers $2(m\pm T_j)$ cannot be divisible by $N$. Its derivative is uniformly bounded. Missing lengths can be filled by identical rails producing zero signal.

Here are bounds uniform in the choice of integer sample as $j$ grows.

* For $t\le N/8$ one has $|F_N(t\pm T_j)|\le\min(1,1/(4|t\pm T_j|))$ by the chord bound, interpreted at zero by continuity. For $t>N/8$ the exponential is uniformly small. Thus outside $[T_j-R,T_j+R]$ the signal is $O(1/R)+o_j(1)$ for fixed $R>1$.
* If $|m-T_j|\le j$ and $w_m<1/j$, the mean square is bounded by the uniform squared Lipschitz constant times $w_m^2$, since the center is an exact zero. If the width exceeds $j$, the density is bounded by $C_0/w_m$, including shape one, by Stirling at its mode. The probability of the displayed interval is at most $2RC_0/j$.
* For $|m-T_j|>j$, if $w_m\ge\sqrt j$, use the density bound again. Otherwise Chebyshev gives probability at most $j/(j-R)^2$.

First take a large fixed $R$ and then $j$ large. Each fixed length has a decaying signal, so the forward implication handles the finitely many remaining lengths. Hence $\sup_N Q_{N,m}\to0$ even though uniform mixing fails.

**Control with exactly the same eigenvalues.** At each exceptional length replace $T_j$ only in the probability weights by $1/2$, keeping the jump rates unchanged. The same chord and tail bounds, now with a bounded shift and large $N$, show uniform decay. At fixed length both rails of both examples have the same one-excitation spectrum. The open XY chain in excitation number $r$ is the exterior lift of its Jacobi matrix (ordered spin configurations, nearest-neighbor exchanges never cross a particle), so all energy lists at fixed occupations agree. The recycling terms of the jumps lower bra and ket excitation numbers together. On each diagonal block the damping is scalar, minus the sum of the two counts divided by $T_j$. The full Lindblad spectra, with multiplicities, therefore agree, also in each sector of fixed occupation differences. No claim of a chaotic spacing law is made.

**Distinction from the earlier result.** [Original §§2–3](https://github.com/OpenRSI-Foundation/physics-commons/issues/2572) used one-copy resolvents of growing order to approximate each value of the signed signal. A fixed-width average of that signal permits cancellations. The positive two-copy test here detects every late peak even at fixed integer times, and the two-rail construction covers irregular sampling widths. The example here diagnoses failure of the sampling rule. The gapped prescribed-spacing construction is in [Theorem 1](proof.md).
