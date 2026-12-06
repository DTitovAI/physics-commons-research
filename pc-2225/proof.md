# Fixed-window thermalization can hide a macroscopic density split

Denis Titov (DTitovAI). AI-assisted partial answer for [PC-2225](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2225). Time averages below take the long-time limit at each finite volume first. A block of length $b$ covers the prescribed diameter $\ell=b-1$.

## 1. Statements

For the nearest-neighbour spin chain below, the following hold.

1. For **every pure initial state**, including coherent superpositions of different particle numbers, regional densities concentrate jointly around their equilibrium values for most times if and only if the initial total density concentrates there. Under the fixed-window microscopic assumption of the question this last condition reduces to $\operatorname{Var}_0(N)=o(L^2)$. It holds, for example, for summably clustered initial density correlations. No state typicality or many-body nonresonance is imposed.
2. For each fixed $b$ there are pure initial states in a subextensive microcanonical energy shell, initially almost surely full in a chosen positive-fraction region, which meet the question's **time average of the spatial maximum** criterion for all windows of length at most $b$. For most times the density in that same region tends in distribution to two equally weighted points $1/2\pm a$ with $a=1/(8b)$. Its equilibrium value is sharply $1/2$. The two branches can have the same fermion parity.
3. The hidden split uses a rank-one perturbation of the local one-body matrix. For two equally weighted number-conserving Gaussian block states averaging to the tracial state, this rank-one condition is necessary as well as sufficient.

The total charge is allowed to fluctuate inside the **energy** shell, as in the question. The example would be excluded by fixing a single charge sector. This distinction is precisely the missing initial-state test for the regional number observables in this model.

## 2. Hamiltonian, energy shell and regional measurements

Use rings of odd prime length $L$ with nearest-neighbour spin hopping
$$
 H=-\sum_{j\bmod L}\left(e^{i\phi}\sigma^+_{j+1}\sigma^-_j+e^{-i\phi}\sigma^+_j\sigma^-_{j+1}\right),
 \quad \phi=1,\qquad n_j=\sigma_j^+\sigma_j^-,\quad N=\sum_j n_j .
$$
In a fixed number sector the ordered-occupation representation gives free fermions with a boundary sign $(-1)^{N-1}$, from moving past the other $N-1$ particles on wrapping. Thus plane waves $e^{ikj}/\sqrt L$ have energies $\epsilon_k=-2\cos(k-\phi)$ at $k=2\pi j/L+\delta$, with $\delta=0$ or $\pi/L$. For each grid, the only integral relations among these energies are constant coefficient vectors. Indeed any relation with coefficients $m_j$ gives
$$
 e^{-i\phi}A+e^{i\phi}\bar A=0,\qquad A=e^{i\delta}\sum_j m_j e^{2\pi i j/L}.
$$
Since $A$ is algebraic and $e^{2i}$ is transcendental by Hermite–Lindemann, $A=0$. The prime cyclotomic polynomial gives the claim. In particular all ordered nonzero one-body gaps are distinct within each grid. The common phase drops out of all expressions below, so long-time averages of balanced phase monomials are precisely those for independent uniform phases. This follows by integrating each exponential and observing that a constant vector with sum zero vanishes.

Take the shell $|H|\le L^{1/3}$, with normalized projector $\omega_L$. It has dimension at least $c2^L L^{-1/6}$ for large $L$. On either grid, the unconstrained trace distribution is the sum of independent Bernoulli-half occupations times $\epsilon_k$, of mean zero, variance $L/2$ and sum of absolute central third moments $O(L)$. The classical Berry–Esseen inequality gives probability at least $cL^{-1/6}$ in the interval of half-width $L^{1/3}-2$, since the CDF error is $O(L^{-1/2})$. Toggle one specified mode when necessary to put each configuration in the parity required by that grid. This moves energy by at most two and has multiplicity at most two.

It follows that every fixed interval of length $b$ has $\omega_L$ marginal tending to $I/2^b$. Indeed translation invariance and entropy subadditivity over $\lfloor L/b\rfloor$ disjoint intervals bound each entropy deficit by $O_b(\log L/L)$, and Pinsker gives the trace-distance assertion. Also any fixed positive-fraction region has sharply concentrated equilibrium density $1/2$, since its tracial binomial tail is exponentially small and shell conditioning costs at most $O(L^{1/6})$ by the rank bound. This trace comparison uses positivity and needs no commutation of the region projector with $H$.

Let $N_R=\sum_{j\in R} n_j$ and $q=|R|/L$. In the momentum basis the one-body projector $P_R$ has every diagonal entry $q$. In the sector, $N_R(t)-qN$ is the off-diagonal one-body sum. Squaring and time averaging leaves only reversed pairs by gap simplicity. Thus for every state
$$
 \overline{\langle(N_R(t)-qN)^2\rangle}
 =\sum_{k\ne l}|(P_R)_{kl}|^2\langle n_k(1-n_l)\rangle
 \le |R|(1-q).
$$
The displayed identity is sectorwise, with the weighted sum over sectors understood. Cross-sector terms vanish. For $D_R=N_R/|R|$, the time-averaged second moment about $1/2$ equals the initial second moment of $N/L-1/2$ plus a nonnegative term at most $(1-q)/|R|$, since the off-diagonal term averages to zero. This proves the criterion for a fixed finite list of positive-fraction regions by boundedness, Markov's inequality and the union bound. Under microscopic equilibration the mean of $N/L$ tends to $1/2$ by summing the one-site means and using conservation. This proves statement 1.

## 3. A pure, initially inhomogeneous state

Fix $b\ge1$, set $a=1/(8b)$, and write $k_0=\phi+\pi/2$. Use a contiguous region $R$ of length $\lfloor L/8\rfloor$, initially full in both branches. Put $m=L-|R|$, $q=|R|/L$. On the remaining interval use plane waves of a separate periodic $m$-site ring. The desired **full-ring spatially averaged** occupation profiles are
$$
 f_\pm(k)=\tfrac12\pm a\sum_{d=-(b-1)}^{b-1}e^{id(k-k_0)} .
$$
They lie in $[1/4,3/4]$. The complement profiles $g_\pm=(f_\pm-q)/(1-q)$ lie in $[0,1]$. For the complement grid $k_j=2\pi j/m$ put $G_s=\sum_{j<s} g_\pm(k_j)$ and occupy mode $j$ when $\lfloor G_{j+1}\rfloor-\lfloor G_j\rfloor=1$. Adjust at most one occupation if necessary to make both total numbers even. The prefix discrepancy is at most two. Summation by parts gives $O_b(1)$ unnormalized errors for each fixed Fourier sum, also for the energy. These choices give two Slater determinants $|\psi_\pm\rangle$ in the physical spin occupation basis. Their numbers differ by $2aL+O_b(1)$.

The occupied part of the full interval is inert for the severed hopping Hamiltonian. The complement has energy $O_b(1)$ since both target profiles integrate to zero against $-2\cos(k-\phi)$, using $\cos(k_0-\phi)=0$. In each fixed sector replacing the full hopping by open hopping on $R$ and periodic fermionic hopping on the complement changes only a bounded number of norm-bounded terms. Therefore $\|H\psi_\pm\|=O_b(1)$. For
$$
 |\psi\rangle=(|\psi_+\rangle+|\psi_-\rangle)/\sqrt2
$$
the normalized energy-shell projection differs in Hilbert norm by $O_b(L^{-1/3})$. This error stays uniform at all times and for all measurements, so we analyze the unprojected state. In particular the shell state still has $D_R=1$ with probability tending to one initially.

## 4. Uniform local equilibration

Use the covariance convention $C_{ij}=\langle c_j^\dagger c_i\rangle$. The time-averaged one-body matrix is the momentum diagonal of the initial covariance. In position space its entry at difference $d$ is the average of the initial covariance along that displaced diagonal, with the wrap sign. For $|d|<b$, dropping the bounded number of boundary terms and using the Fourier rounding gives, in a contiguous block's local ordering,
$$
 \overline C_{\pm,ij}=\tfrac12\delta_{ij}\pm a e^{ik_0(i-j)}+O_b(L^{-1}).
$$
For a block crossing the boundary the Jordan–Wigner cut may be moved outside it. The twisted one-body matrix is then conjugated by a diagonal sign, which cancels the wrap sign in the block. Equivalently use the periodic spin translation of the block in each fixed sector.

We need a spatial maximum, not just a bound at one site. In the momentum basis each centered site-pair entry is a phase sum $\sum_{k\ne l}B_{kl} z_k\bar z_l$ with $\sum|B_{kl}|^2\le\operatorname{tr}(C^2)/L^2\le 1/L$. Its long-time fourth moment is at most $1024/L^2$. For a proof, partition indices independently at random into two sets and retain only pairs going from the first to the second. The mean of the retained sum over partitions is one quarter of the original. Jensen costs $4^4$. Conditional on the first set's phases, apply $\mathbb E|\sum a_j z_j|^4\le2(\sum|a_j|^2)^2$ to the second set, then Cauchy–Schwarz and the same inequality to first-set linear sums. The resulting bound is $4^4\cdot4(\sum|B_{kl}|^2)^2$. Section 2 identifies this phase average with the time average.

Summing the fourth moments over $O_b(L)$ entries and taking a fourth root gives an $O_b(L^{-1/4})$ bound on the mean spatial maximum of covariance errors. Fixed-size number-conserving Gaussian block density matrices are uniformly Lipschitz in the covariance entries by Wick expansion of matrix units. For a contiguous spin block the Jordan–Wigner strings outside cancel in those equal-number matrix units. The number separation of the two branches kills every cross term on a fixed block.

The two limiting Gaussian covariances on the block are $\tfrac12 I\pm a uu^\dagger$, $u_j=e^{ik_0 j}$. All modes but one are tracial in this common block basis. Mixing the two states equally restores the last mode to the tracial state. Thus the long-time mean of the maximum trace distance from the shell marginals goes to zero, including the projection error. Partial trace handles all smaller regions. Conversely, if two equally weighted number-conserving Gaussian states average to the tracial state, their covariances must be $\tfrac12 I\pm D$. Diagonalize $D$ and test each pair of mode occupations. Their deviation from the tracial joint probability is $d_i d_j$, forcing at most one nonzero eigenvalue. This proves statement 3.

By Section 2, for most times each branch's regional density concentrates about its own total density, $1/2\pm a+O_b(L^{-1})$. A density measurement commutes with total number. Its distribution is therefore the equal mixture even for the pure superposition, and shell projection changes it by $o(1)$. This proves statement 2.

The construction fixes the microscopic cutoff before taking $L$ large. It does not satisfy a hypothesis requiring convergence for all fixed window sizes at once. It concerns long-time fractions and does not improve finite-time equilibration results in a fixed particle-number sector.
