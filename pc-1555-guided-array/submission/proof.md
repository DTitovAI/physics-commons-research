# One guided photon mode from any site of an array

Denis Titov · Independent researcher · [PC-1555](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1555)

## 1. Question, resources and observables

Here is a theoretical **yes** in a family of open quantum optical models with growing resources. A driven, trapped atom transfers a stored excitation to the output of a guided resonator and leaves a local internal-state mark. The same controls and the same target optical mode work for every initially occupied site at each size. We include an increasing number of neighboring resonances, fixed spontaneous loss from the bright atomic level and decreasing coupling to each resonance. The price in one explicit design is a mean waiting time of order $N^5$. We also give an exact optimum for a different, one-pass waveguide model with propagation delays.

A trial starts at time zero with one specified atom carrying an excitation and all other atoms in the same spectator state. Include polarization, transverse profile, carrier and temporal envelope at a fixed output plane in a normalized target $f$. Count all failure channels. Write $b_i(f)$ for the probability of one photon in $f$ and $p_i$ for probability in its whole port. For a constant exponential decay, target branching is the total decay rate times the probability of the target outcome divided by that same total rate. For shaped emission we use rates per mean occupied time $L_i$ for the terminal outcomes,
$$
 \Gamma_{i,\mathrm{tot}}=1/L_i,\qquad
 \Gamma_{i,\mathrm{target}}=b_i(f)/L_i,\qquad
 \beta_i(f)=b_i(f).
$$
Equivalently count terminal events per time in independent, immediately reset trials. The ratio is also the integrated single-excitation branching probability, independent of common renewal overhead. A projection onto a whole wavepacket need not have an instantaneous rate. We supply the time-dependent decay law and the optical port fraction separately. For a pure collected waveform $u_i$ with norm squared $p_i$, $b_i(f)=|\langle f,u_i\rangle|^2$. Conditional Hong–Ou–Mandel (HOM) visibility in two independent trials with fixed alignment is $V_{ij}=|\langle u_i,u_j\rangle|^2/(p_i p_j)$ and coincidence probability is $(1-V_{ij})/2$.

The distinction about the final atom matters. A fixed isometry from orthogonal initial sites followed by projection onto one photon mode and a **common** residual state obeys $\sum_i b_i(f)\le1$. With residual span of dimension $r$, the projected map has rank at most $r$ and norm at most one, giving $\sum_i b_i(f)\le r$ as in [#376](https://github.com/OpenRSI-Foundation/physics-commons/issues/376). Here the final atom in a shelf level identifies the site. Each fixed input site still produces a pure conditional photon. These are separate localized trials, with no claim of preserving site-superposition coherence in the light.

## 2. A driven guided resonator with neighboring modes

Use stationary, identically trapped atoms with spectator $|d\rangle$, storage level $|a\rangle$, bright level $|e\rangle$ and shelf $|s\rangle$. A common continuous drive couples $a$ to $e$ with real matrix element $\Omega>0$ in frequency units. The guided band couples $e$ to $s$. The drive and band leave $d$ dark. There is initially one $a$ among the $d$'s. We assume frozen motion, resolved transitions, no initial shelf population, and no optical pumping back after a terminal decay. A successful photon leaves $s_i$ at the initially excited site. No spectator can absorb it.

Use traveling modes $k=-M,\ldots,M$ of a guided resonator with detunings $k\delta$, including one resonant mode. Couplings have magnitude $g$ at every site, and position-dependent phases $e^{i\theta_{ki}}$. Each mode has total energy decay $\kappa$ to independent Markov outputs. The central mode has desired outcoupling fraction $\xi$ to a specified guided traveling port. Other central loss and all side-mode outputs count as failures. This is a normal-mode model with mode-selective damping, as with separate drop channels. We assume those independent baths explicitly. A shared coherent jump operator for an unresolved band would require a separate analysis.

Absorb site phases into the mode coordinates $q_k$ and into the initial drive phase. In the rotating wave, one-excitation model the no-terminal-decay amplitudes satisfy
$$
 \dot a=-\Omega e,\quad
 \dot e=\Omega a-\tfrac{\gamma}{2}e-g\sum_k q_k,\quad
 \dot q_k=g e-(\kappa/2+i k\delta)q_k,\qquad
 (a,e,q)(0)=(1,0,0).                                                   \tag{1}
$$
The off-diagonal pairs are skew-Hermitian coherent couplings, and the diagonal real parts are half the negative jump rates. Equivalently each small time bin extracts amplitude $\sqrt{\gamma\,dt}\,e$ into undetected atomic loss and $\sqrt{\kappa\,dt}\,q_k$ into the corresponding outputs to first order in probability. This gives flux $\gamma|e|^2+\kappa\sum|q_k|^2=-\dot S$, with $S=|a|^2+|e|^2+\sum|q_k|^2$. All eigenvalues have negative real part. A nondecaying eigenvector would have $e=q_k=0$, then $a=0$ by (1).

Thus $L=\int_0^\infty S\,dt$ is the mean time to terminal decay. Define $Q_k=\int |q_k|^2dt$, $E=\int|e|^2dt$ over that half-line. The common target is explicitly $f(t)=q_0(t)/\sqrt{Q_0}$ in the desired port, with the common carrier restored. It is computed from (1) once per size. The output amplitude for each site is $u_i(t)=e^{i\phi_i}\sqrt{\xi\kappa}\,q_0(t)$, differing only by a constant phase. Therefore
$$
 \beta_i(f)=p_i=\xi\kappa Q_0,\qquad V_{ij}=1 \quad(i\ne j).                 \tag{2}
$$
There is no sorting by emission time or acausal change of waveform according to the input. All competing decay channels appear in (1).

### The finite-band estimate

Apply the same energy identity to the differentiated trajectory. Its initial vector has only the bright component $\Omega$. Therefore
$$
 \gamma E+\kappa\sum Q_k=1,\qquad
 \gamma\int|\dot e|^2dt+\kappa\sum_k\int|\dot q_k|^2dt=\Omega^2.             \tag{3}
$$
Integrate $|g e|^2=|\dot q_0+\kappa q_0/2|^2$. Its cross term vanishes at the two endpoints, giving
$$
 E\le E_*=\frac{\Omega^2/\kappa+\kappa/4}{g^2}.
$$
For $k\ne0$, $(\kappa/2+i k\delta)q_k=g e-\dot q_k$ implies
$k^2\delta^2 Q_k\le 2g^2 E+2\int|\dot q_k|^2dt$.
Sum using $\sum_{k\ne0}k^{-2}\le\pi^2/3$. Uniformly in the number of retained modes,
$$
 1-\beta_i(f)\ \le\ 1-\xi+\xi(\gamma E_*+D_*),\quad
 D_*=\frac{2}{\delta^2}\left[\frac{\pi^2}3\kappa g^2 E_*+\Omega^2\right].    \tag{4}
$$
This estimate controls side emission even when the atom-mode coupling exceeds the mode spacing. No single-resonance truncation was used.

### A growing array and its costs

Take $M=N$, $g^2=g_0^2/N$, $\delta=\delta_0/N$, $\kappa=\kappa_0/N^2$, $\Omega=\Omega_0/N^2$, with positive fixed constants and fixed $\gamma>0$. The spacing and coupling correspond to increasing mode length at fixed cross section. This is a prescribed family of effective devices. It requires decreasing linewidth and suppressed unwanted loss. For $\xi=1-O(1/N)$, (4) gives $E_*=O(N^{-1})$, $D_*=O(N^{-2})$. Conversely the central identity gives $\gamma E\ge\gamma\kappa(\kappa Q_0)/(4g^2)$, hence
$$
 1-\beta_i(f)=\Theta(N^{-1}),\qquad V_{ij}=1.
$$
For example the design requires internal central loss $(1-\xi)\kappa=O(N^{-3})$. A fixed fractional internal loss bounds the success away from one.

Put $A=\int|a|^2dt$. Integrating the first equation gives $1/2=\Omega\,{\rm Re}\int \bar a e\,dt$, hence $A\ge 1/(4\Omega^2 E)\ge c N^5$ for a constant $c>0$. For the other direction, (1) yields
$$
 \Omega^2 A\le4\left[\Omega^2/\gamma+\gamma^2 E/4+g^2Q_0
                 +2M g^2 \sum_{k\ne0}Q_k\right]=O(N).
$$
Here (3) bounds the derivative, $Q_0\le1/\kappa$, and $\sum_{k\ne0} Q_k\le D_*/\kappa$. Therefore $L=\Theta(N^5)$. Both rates in the branching ratio are of order $N^{-5}$. The construction exchanges speed for efficiency. Reset and propagation after the common output can only add to the clock.

This sequence also admits small imperfections. Let the contractive no-jump generators differ from (1) by operator norm at most $\epsilon_N$ at each site after phase alignment, with the same desired output map. This includes a further storage decay $\nu_N$ of norm cost $\nu_N/2$, and detunings. Over time $t$ the outgoing waveforms differ in $L^2[0,t]$ by at most $\epsilon_N\sqrt{t L}$. Indeed the response of the perturbed system to any inserted initial vector has outgoing norm bounded by the vector norm, by passivity. Use variation of constants with source equal to the perturbation applied to the ideal trajectory and then Cauchy–Schwarz. The final internal vector difference has the same bound. Since $S(t)\le L/t$, the total waveform difference is at most $2\epsilon_N\sqrt{t L}+2\sqrt{L/t}$ by bounding both remaining tails. Thus $\epsilon_N L=o(1)$ suffices for $\beta_i(f),V_{ij}\to1$ uniformly, for example by taking $t/L=(\epsilon_N L)^{-1}$ for positive perturbation. These are sufficient tolerances. Fixed storage decoherence over a diverging clock is not covered.

### Reproducible finite test

The accompanying program solves integrated amplitude equations for all retained modes. For the symmetric band (1), $a,e$ are real, $q_{-j}=\bar q_j$, and $\int a e=1/(2\Omega)$. Set $\lambda_j=\kappa/2+i j\delta$ and $y_j=\int \bar e q_j/g$. Integration of the product equations gives
$$
 \int \bar a q_j=\frac{g}{\lambda_j}\left(\frac1{2\Omega}-\Omega y_j\right),\qquad
 \int q_j\bar q_k=g^2\frac{y_j+\bar y_k}{\lambda_j+\bar\lambda_k}.
$$
Integrating $\bar e q_j$ and using (3) therefore gives a real linear system
$$
 \left(\gamma/2+\lambda_j+\Omega^2/\lambda_j\right)y_j+
 g^2\sum_k\frac{y_j+\bar y_k}{\lambda_j+\bar\lambda_k}-E
   =\frac1{2\lambda_j},\qquad \gamma E+2g^2\sum_j {\rm Re}\,y_j=1.
$$
Then $\kappa Q_j=2g^2{\rm Re}\, y_j$ and $A=E+\gamma/(4\Omega^2)+(g/\Omega)\sum {\rm Re}\int \bar a q_j$. These integrated identities avoid stepping through a very slow emission with an optical time step. Small cases can also be checked directly by solving the full matrix energy equation. The visibility follows from the common time-dependent mode in (2), with a separate propagation test below.

For $\gamma=g_0=\kappa_0=\Omega_0=1$, $\delta_0=3$ and $\xi=1$, the central probabilities at $N=4,8,16$ are approximately $0.924774,0.966717,0.984051$. The corresponding $L/N^5$ values are $1.06775,1.03258,1.01597$. The energy balance in the reduced system is checked with rational arithmetic. Timing details are in [checks.txt](../checks.txt).
## 3. A complementary exact result with finite one-pass travel times

Consider instead an ideal dispersionless one-way guide, with the same dark spectators and site shelf, simultaneous preparation at all possible sites in independent trials, and no resonator. The available controls are arbitrary preassigned site clocks $0\le k_i\le K$ for the desired guided emission rate, with constant competing decay $\gamma>0$. $K>0$. Keep a fixed carrier and polarization. Let $\tau_i$ be the travel time from site $i$ to the plane, ordered increasingly. Equal times can share the same clock. There is no downstream reabsorption because all other atoms are dark. In arrival coordinates, $k_i(t)$ is the prescribed clock at local time $t-\tau_i$. The candidate waveforms vanish before $\tau_i$ and afterwards have modulus
$$
 |u_i(t)|=\sqrt{k_i(t)}\exp\left[-\tfrac12\int_{\tau_i}^t(\gamma+k_i(s))ds\right].
$$
This follows by the survival law or the time-bin model of (1). Known constant phases have no effect. We can optimize using nonnegative waveforms and $f\ge0$ by the triangle inequality. Write $\ell=K+\gamma$, $\beta=K/\ell$ for the maximum **port** branching. The upper bound on port branching follows by running the guided hazard as early as possible.

For fixed $k_i=K$ the linewidth (angular frequency FWHM of the collected Lorentzian) is $\ell$, and $V_{ij}=e^{-\ell|\tau_j-\tau_i|}$. A carrier mismatch $\omega_i-\omega_j$ multiplies this by $\ell^2/(\ell^2+(\omega_i-\omega_j)^2)$ by direct integration. At a common carrier the best simultaneous one-mode probability for the worst site with these fixed clocks is
$$
 B_{\rm const}=\frac{\beta}{1+\sum_{i<N}\tanh(\ell d_i/4)},\qquad
 d_i=\tau_{i+1}-\tau_i.                                                          \tag{5}
$$
This already shows why high branching into the port alone can fail.

**Tunable clocks.** For each gap $d>0$ define
$$
 r(a)=e^{-(\gamma d+K a)/2},\qquad c(a)=\beta(1-e^{-\ell a}),\qquad
 h(d)=\min_{0<a\le d}\frac{(1-r(a))^2}{c(a)}.
$$
Then the exact optimum for a single prescribed mode common to all sites is
$$
 B=\max_{f,\{k_i\}}\min_i b_i(f)=
 \left(\frac1\beta+\sum_{i<N} h(d_i)\right)^{-1}.                                \tag{6}
$$
The clocks can be realized by one common function of arrival time, shifted once at each site. No routing conditioned on which atom was excited is required.

### Proof of (6)

On a gap $d$, hold $\int k=Ka$ fixed. The survival amplitude at the end is $r(a)$. The in-gap emission probability is at most $c(a)$, attained by using $K$ for the first $a$ units, then zero. Indeed the final survival is fixed, and the integrated competing loss $\gamma\int S$ is minimized by maximizing early cumulative guided hazard, bounded by $\min(Kt,Ka)$. In the terminal interval the probability is bounded by $\beta$ by the same survival comparison.

For unit $f$ let $F_i$ be its squared norm on interval $i$ (last interval extends to infinity). Let $x_i$ be the supremum amplitude against $|f|$ starting alive at $\tau_i$. Splitting and using Cauchy–Schwarz yields $x_N^2\le\beta F_N$ and
$$
 x_i\le\max_{0\le a\le d_i}\{\sqrt{c(a)F_i}+r(a)x_{i+1}\}.
$$
For a minimizer $a_*$ write $R=r(a_*)$, $w=(1-R)/c(a_*)$. We claim
$$
 wc(a)+r(a)^2/R\le1.
$$
Indeed $c$ as a function of $s=r^2$ is $\beta[1-(s e^{\gamma d})^{\ell/K}]$, concave. The inequality is equality at $R^2$. The maximizing ratio $c(s)/(1-\sqrt s)^2$ gives derivative $c'(R^2)=-1/(wR)$ in the interior and at most this at the left endpoint by the one-sided condition. The right endpoint corresponds to $a=0$ and has zero ratio. The supporting line proves the claim. Weighted Cauchy–Schwarz now gives
$$
 F_i\ge w_i (x_i^2-R_i x_{i+1}^2).                                              \tag{7}
$$

We verify that the sum of these inequalities and the tail bound has nonnegative coefficients even for unequal gaps. For $q=e^{\ell a}$, $D=1-\beta+\beta q$, the derivative of $(1-r)^2/c$ has the sign of $rD-1$. The log derivative of $rD$ is at least $K/2$. At $a=0$, $rD=e^{-\gamma d/2}<1$, so take $a_*=d$ if $K e^{\ell d/2}\le\gamma$, and otherwise solve $rD=1$ uniquely. In the endpoint case $w=1/[\beta(1+R)]$, hence $Rw\le 1/(2\beta)\le w$. In the interior $w=q/D$, $Rw=q/D^2$. If $\beta\ge1/2$ these bracket 1 because $q/D$ increases and $q/D^2$ decreases from 1. For $\beta<1/2$ the interior root has $q\ge[(1-\beta)/\beta]^2$ by the endpoint transition and monotonicity of $a_*$ with $d$ (the root solves $\log D-Ka/2=\gamma d/2$). On this range $q/D^2$ decreases and $q/D$ increases, with $Rw\le 1/(2\beta)\le w$ at the transition. Thus in all cases $w_i\ge R_{i-1}w_{i-1}$ and $1/\beta\ge R_{N-1}w_{N-1}$.

Consequently $1\ge\sum F_i\ge(\min x_i^2)(1/\beta+\sum_i w_i(1-R_i))$. This bounds the achievable worst site. For equality use the maximizing early hazard on each interval, repeated on all subsequent intervals of an active site and final constant $K$. Set $f=\sqrt B\,w_i\sqrt K e^{-\ell(t-\tau_i)/2}$ on each initial active piece, zero in the waiting gaps and the same expression with $w_N=1/\beta$ on the last interval. Its norm squared is $B(\sum_i w_i^2 c_i+1/\beta)=1$. Starting from the last site, the overlaps are all $\sqrt B$ by $w_i c_i+R_i=1$. This proves (6). For fixed clocks set $a=d$ in every interval. The upper proof needs the supporting inequality just at that value, and the endpoint weight brackets $1/(2\beta)$ for all $\beta$. Substitution gives (5).

The actual port probabilities and visibilities of this construction are
$$
 p_N=\beta,\qquad p_i=c_i+R_i^2 p_{i+1},\qquad
 V_{ij}=\left(\prod_{l=i}^{j-1}R_l^2\right)p_j/p_i\quad(i<j).
$$
Indeed the waveform after $\tau_j$ is proportional to the whole pulse of site $j$ and its earlier part has disjoint support.

### Consequences and limits

With fixed positive rates and uniform positive gap, (6) is of order $1/N$. For a varying design with total delay $D_{\rm arr}=\tau_N-\tau_1$, $B\to1$ holds exactly when $\beta\to1$ and $\gamma D_{\rm arr}\to0$. Indeed $c(a)\le1-e^{-Ka}$ implies $h(d)\ge1-e^{-\gamma d}$ by $(1-xy)^2\ge(1-x^2)(1-y^2)$ with $x=e^{-\gamma d/2}$ and $y=e^{-Ka/2}$. The sum bounds $1-e^{-\gamma D_{\rm arr}}$ from above. Conversely wait until the last arrival coordinate and then release at $K$ from every site. All conditional photons are identical and the worst probability is $\beta e^{-\gamma D_{\rm arr}}$. This is also optimal under exact identity of normalized pulses, since they must all vanish before $\tau_N$.

The one-pass theorem concerns independent local emission into a single traveling continuum with propagation and no feedback. The normal-mode resonator of section 2 uses different dynamics and a storage state, so its success does not contradict (6). Both answers are theoretical. Neither establishes these parameters for an existing trap or an unmodified two-level array.
