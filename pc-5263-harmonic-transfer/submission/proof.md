# Which quantum harmonics can occur? A sector test, a converse for resonant conversion and sharp moment bounds

Denis Titov · Independent researcher · [PC-5263](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5263)

## 1. What is fixed in a selection rule

A symmetry can force a zero. To say that a signal **may** occur one must specify which dynamics can vary. We give three tests. The first uses covariance, the second works with an actual family of light–matter interactions, and the third gives an explicit necessary and sufficient rule for all normally ordered harmonic words in an inversion-symmetric conversion model. In that model the allowed processes are specified operators, not arbitrary unitaries on each sector. We also find the sharp single-mode moment envelope as a function of the input **density matrix**. The model is an effective resonant model, not a microscopic calculation of the yield of a material.

### Covariance and the preparation

Include all resolved spatial modes, polarizations and, for joint tests, matter observables in the readout. For a compact symmetry group acting on the input and output, suppose the channel intertwines the actions,
$$
 \Phi(U_g\rho U_g^\dagger)=V_g\Phi(\rho)V_g^\dagger.
$$
This follows from an intertwining joint evolution, invariant auxiliary state and covariant readout, including a partial trace over unobserved systems. For a time translation accompanied by a spatial operation, the propagator transforms by shifting **both** endpoints. The preparation and detection window must participate. For example one can include the initial phase as an input and use the corresponding shifted window, or resolve a periodic state over complete cycles. The symmetry of a Hamiltonian alone does not imply covariance for an arbitrarily gated pulse.

For a cyclic operation of order $l$ set $\zeta=e^{2\pi i/l}$. If $V^\dagger O V=\zeta^r O$, only
$$
 \rho_r=l^{-1}\sum_{j=0}^{l-1}\zeta^{-rj}U^j\rho U^{-j}
 \quad\text{contributes to}\quad
 \langle O\rangle=\operatorname{tr}(O\Phi(\rho_r)).
 \tag{1}
$$
This follows by averaging, as in [#337, §2](https://github.com/DTitovAI/physics-commons-research/blob/58dd48e80ea37232efbf213cbc742f2657d20a5e/pc-5263/proof.md). Charges add in products, with an opposite sign on adjoints. Field correlations with several time arguments use a common shift of all times. In frequency space one applies the product rule to the resolved Fourier factors. It applies to higher moments and, by the partition formula, invariant-state cumulants. For a fixed noninvariant input, products of lower moments in a cumulant must be subtracted separately. With a compact non-Abelian group decompose the spans of $U_g\rho U_g^\dagger$ and $V_g^\dagger O V_g$ by matrix coefficients. Equivalently use the invariant pairing on output operators and states under simultaneous conjugation, so only dual irreducible components pair. This follows by Haar averaging the pairing or Schur orthogonality. For mode mixing one first acts on the whole correlation tensor. These statements are immediate for finite sectors, and pass to convergent moments by truncation when invariant cutoffs exist.

Take a combined rotation and time shift by one third period. In a circular basis choose the annihilation charge $r=h-\sigma\bmod 3$ at order $h$ and helicity $\sigma=\pm1$. The counterrotating input modes $(1,+1),(2,-1)$ are neutral. For an invariant joint input only $3j+1$ and $3j-1$ can carry a mean, in opposite helicities. Two charged modes can have an anomalous moment if their charges sum to zero. Single-mode anomalous moments require $2r=0$, intensities are neutral. Thus a forbidden mean alone says nothing about a photon-count zero. Extra modes, such as an unbalanced fluctuation in the opposite circular mode, must be included in applying (1). For example a vacuum plus two photons of charge $r\ne0$ in coherent superposition has no first moment but carries both components $\pm2r$ in its density matrix, permitting additional signals. A mixture with those same populations has neither coherence.

### Exact test with a given interaction family

On any finite invariant truncation with piecewise constant Hamiltonians from a specified set, start with $O$ including spectator identities. Close its complex linear span under $D_H X=i[H,X]$ for each allowed $H$. A basis of the linear span of the Hamiltonians suffices. A signal is identically zero for this preparation at **all** concatenations of independently variable positive durations if and only if the initial state annihilates the resulting space by trace pairing. Indeed the exponential series gives sufficiency. Mixed right derivatives at zero for products of evolutions give every ordered derivative word, proving necessity. Closure stops after at most the square of the joint dimension in strict increases. For one fixed channel just evaluate the pairing in (1). This distinguishes a dynamical zero from an allowed representation. The test includes matter and either symmetry-preserving or symmetry-breaking inputs.

## 2. A converse for linear polarization and inversion

Let $a$ be a pump of frequency one and let $b_h$ be finitely many linearly polarized harmonics, with distinct integer orders $h\in H\subset\{2,3,\ldots\}$. Write $N$ for pump occupation and $n_h$ for harmonic occupations. Start from any pump density matrix $\rho$ and harmonic vacuum. The symmetric scatterers conserve
$$
 E=N+\sum_h h n_h,\qquad P=(-1)^{N+\sum_h n_h}.
$$
Here $P$ is inversion of all field coordinates for an inversion-symmetric medium returning to the same internal parity. A change of matter parity would require its factor in $P$. The half-cycle dynamical symmetry is $P(-1)^E=(-1)^{\sum_{h\ {\rm even}}n_h}$. The incident pump is neutral under this **combined** operation even if displaced or squeezed. Inversion of the pump alone can still distinguish those inputs.

Use switchable real signed interaction strengths and arbitrary finite sequences, in the resonant interaction picture. The allowed conversion Hamiltonians are the following monomials plus their adjoints:
$$
 b_h^\dagger a^h \quad(h\ {\rm odd}),\qquad
 b_h^\dagger b_j^\dagger a^{h+j}\quad(h,j\ {\rm even},\ h\le j).
 \tag{2}
$$
Allow diagonal shifts linear and quadratic in the occupation numbers, including cross terms. These are dispersive and Kerr controls. Each interaction conserves $E,P$. They define unitaries by the direct sum over finite energy sectors, with no use of an unbounded formal exponential series. Composition of resonant components also preserves the two symmetries. No uniform bound on the number of components or on the time of synthesis is assumed.

For a normally ordered word $O=\prod_h(b_h^\dagger)^{p_h} b_h^{q_h}$ put
$$
 e(v)=\sum_h h v_h,\quad j(v)=\sum_{h\ {\rm even}} v_h\bmod 2,\quad
 d=e(p)-e(q).
$$
Let $l(q)=0$ when $j(q)=0$, and otherwise let it be the smallest even harmonic order available. Assume finite pump moments of order $1+\sum_h(p_h+q_h)$, more than sufficient. The identity word is trivial.

**Selection theorem.** Some permitted device has $\langle O\rangle\ne0$ if and only if
$$
 j(p)=j(q)\quad\text{and}\quad
 \exists n\ge e(q)+l(q):\quad \rho_{n,n+d}\ne0.                  \tag{3}
$$
A normally unordered correlation is evaluated after reordering. For linear combinations the span test above handles cancellation. The second test in (3) is a population test when $d=0$.

**Necessity.** Denote by $\psi_n$ the output from $|n,0\rangle$. It has energy $n$ and an even total number in the even modes. The only terms in the expectation are
$\rho_{n,n+d}\langle\psi_{n+d}|O|\psi_n\rangle$.
On the ket there must be occupations $q+r$, on the bra $p+r$, with common residual pump number. Thus both even parities agree and the spectator $r$ must have parity $j(q)$. The smallest spectator energy is $l(q)$. In particular a neutral operator need not be energetically accessible. The expansions converge absolutely by $|\rho_{mn}|\le\sqrt{\rho_{mm}\rho_{nn}}$ and the polynomial growth of a fixed word on energy sectors.

**Control lemma.** On any finite list of incident energies, the closure of operations (2) with the diagonal controls contains the independent special unitary groups on the sectors with even total even-mode occupation. To see this, include all basis vectors at energies up to the highest listed. At a fixed energy every vertex in the indicated sector connects to pure pump by reversing individual odd conversions and pairing off all even photons. This uses no extra photons. The retained sectors are invariant.

A single real diagonal polynomial of degree at most two can separate the absolute transition frequencies of all distinct undirected edges on this finite graph, and avoid zero. Indeed a directed edge from occupation vector $x$ to $y$ gives linear differences $v=y-x$ and quadratic differences
$yy^t-xx^t=(v(x+y)^t+(x+y)v^t)/2$.
For $v\ne0$ these determine $x+y$ by contracting with $v$ and then resolving the parallel component. Equality up to overall sign identifies the same undirected edge. Avoid the finitely many proper hyperplanes for the coefficients. This step separates edges even on different pump ladders.

Take the sum of conversion generators, obtainable in the generated Lie algebra. All edge entries are nonzero in it. Repeated double brackets with the diagonal skew generator multiply each edge by minus its squared frequency. Polynomial interpolation isolates each edge, and one bracket supplies the other quadrature. Their brackets on a path give all off-diagonal matrix units in skew pairs, and their same-edge brackets give diagonal differences. This proves the Lie claim directly. Sum and commutator exponentials lie in the closure by the product formula and the four-factor commutator formula with signed times. Two-coordinate rotations then give the stated groups. The argument is a use of [transition separation and graph controllability](https://arxiv.org/abs/quant-ph/0110147). It does not prescribe independent operations on different input numbers as an extra resource.

**Sufficiency.** For $d\ne0$ take the adjoint if necessary so $d>0$. Pick a witnessing $n$ and choose a cheapest spectator $r$. Map energy $n$ to the basis configuration $q+r$ and energy $n+d$ to $p+r$, using the leftover energy as pump in each. All other energies in a finite cutoff can retain harmonic vacuum. If both $p,q$ are nonempty only the selected matrix element contributes. If $q=0$ the spectator is empty and the selected bra is the only nonvacuum harmonic output, with its unique predecessor. For $d=0$, use the single basis configuration if $p=q$, or an equal superposition of the two configurations otherwise. In the latter case the nonzero occupation shift permits only one direction of the transition within this pair. Other vacuum outputs give zero. Any sector needing nonvacuum output has dimension at least two, so special unitaries suffice. The resulting nonzero signal persists under close enough approximation.

For infinite support take the cutoff well beyond the chosen transition. Terms with one energy outside it are bounded uniformly over all devices by a constant times
$\sum_{n>L-|d|} (1+n+|d|)^{(\sum_h(p_h+q_h))/2}|\rho_{n,n+d}|$
for cutoff $L$, restricting to valid indices. This tends to zero. Approximate the finite construction only after making the tail smaller than the desired signal. This proves (3) for the actual finite protocols.

## 3. A sharp amplitude and correlation budget

For **one selected harmonic only** in the device, write $s=1$ for odd $h$, $s=2$ for even $h$, and $m(n)=s\lfloor n/(sh)\rfloor$. If $s$ does not divide $k\ge1$, the moment $\langle b_h^k\rangle$ is zero. Otherwise its supremum in absolute value over the devices is
$$
 \boxed{\sum_{n\ge0}|\rho_{n,n+kh}|
              \sqrt{\frac{(m(n)+k)!}{m(n)!}}.}                 \tag{4}
$$
Indeed $m(n)$ is the largest allowed occupation. The norm of $b_h^k$ between the two sectors is exactly the displayed factorial factor, since the lowering coefficients increase with occupation and $m(n+kh)=m(n)+k$. Map each incident sector to its maximum occupation, leaving the remainder as pump. Phases of the output vectors can be chosen recursively along each path of step $kh$ to align all nonzero terms. Any dimension-one vertex lies at the beginning of its path, so its phase need not be controlled. The control lemma and tail argument prove sharpness. The photon budget is $\sup\langle n_h\rangle=\sum_n\rho_{nn}m(n)$ by the same construction. This explains both the energy cost of a missing coherence and why a symmetry-allowed signal need not be large. Sharpness is over the specified interaction family. It need not hold for one fixed material or a fixed interaction duration.

For example with even $h$ and incident $\sqrt{1-p}|0\rangle+e^{i\phi}\sqrt p|2h\rangle$, full pair conversion gives
$\langle b_h\rangle=0$, $|\langle b_h^2\rangle|=\sqrt{2p(1-p)}$, mean population $2p$, and $g^{(2)}=1/(2p)$ for $p>0$. The minimum variance of $(b_he^{-i\theta}+b_h^\dagger e^{i\theta})/\sqrt2$ is
$1/2+\langle n_h\rangle-|\langle b_h\rangle|^2-|\langle b_h^2\rangle-\langle b_h\rangle^2|$.
It is below vacuum for $0<p<1/3$. Removing the pump coherence leaves all these number statistics unchanged but eliminates the squeezing. With two distinct even modes, pump coherence between $0$ and $h+j$ can analogously produce a superposition of vacuum and $|1,1\rangle$ by a single pair conversion. The two nonzero Schmidt weights prove intermode entanglement for $0<p<1$. After complete dephasing that example becomes separable.

## 4. Squeezed inputs, matter and the classical limit

**Squeezed vacuum.** An undisplaced pure squeezed vacuum with nonzero squeezing has nonzero amplitudes on every even number and zero elsewhere. By (3) a field word may occur precisely when the parities $j(p),j(q)$ agree and $d$ is even. Thus all single means vanish. Same-parity harmonic pair moments may occur, and opposite-parity pair moments vanish. A phase-randomized squeezed vacuum instead requires $d=0$. A coherent pump of nonzero amplitude has all the needed coherences, leaving the even-order rule in (3). A displaced squeezed input with zeros in its number amplitudes is handled by (3) without assuming generic support. If inversion is broken and all single conversions are enabled, the same proof with all single edges drops the parity test and spectator cost. A change of input alone cannot undo a conserved combined parity on which the entire pump space is neutral.

These effects need no number-selective synthesis in the simplest case. Take one even harmonic and the elementary gate
$$
 U(\theta)=\exp[\theta((b_h^\dagger)^2a^{2h}-b_h^2(a^\dagger)^{2h})].
$$
A phase shift on the harmonic implements this quadrature of (2). Write $M=\langle a^{2h}\rangle$ and $D=\langle(a^\dagger)^{2h}a^{2h}\rangle$. With output vacuum initially, the first excited component is $\sqrt2\theta\, a^{2h}$ acting on the pump with two harmonic photons. Hence
$$
 \langle b_h^2\rangle=2\theta M+O(\theta^2),\quad
 \langle n_h\rangle=4\theta^2D+O(|\theta|^3),\quad
 \langle n_h(n_h-1)\rangle=4\theta^2D+O(|\theta|^3).
$$
Taylor remainders through these fixed orders are justified for squeezed vacuum by polynomial sector norms of the generator and exponentially decaying pump populations. The squeezed state obeys $a|\psi\rangle=c a^\dagger|\psi\rangle$, $0<|c|<1$. Commuting $a^\dagger$ through and using the adjoint equation gives
$(1-|c|^2)\langle a^r\rangle=c(r-1)\langle a^{r-2}\rangle$ for $r\ge2$. Thus $M\ne0$ and $D>0$. At small nonzero angle the even harmonic is squeezed despite a zero mean and has $g^{(2)}\sim1/(4\theta^2D)$. This is allowed pair emission. It does not predict single even-order dipole radiation.

**Light–matter tests.** A remaining matter degree of freedom must be included in the charges. With a neutral input and total pure state in a definite combined sector, branches with distinct field charges have orthogonal complementary matter charges. The reduced field is block diagonal, and its entanglement entropy with matter is at least the Shannon entropy of the charge probabilities by the block entropy formula. This conclusion could fail for a mixed global state. For an explicit source take an even order $h$ and an atom of gap two and opposite level parities. Enable $b_h^\dagger |e\rangle\langle g| a^{h+2}$ plus its adjoint. The change in field energy is $-2$, the atom gains two, and the field inversion factor $(-1)^{1-(h+2)}=-1$ cancels the change of atomic parity. Thus both energy and inversion are conserved. From $|h+2,g,0\rangle$ this is a two-state rotation producing any probabilities $1-p,p$ on that input and $|0,e,1\rangle$. The photon mode is entangled with atom plus pump. For an example with entanglement with the atom **alone**, start with the pure pump superposition of $0$ and $h+2$ and use full conversion. The pump finishes in vacuum and the atom and mode have Schmidt probabilities $1-p,p$. Unobserved matter permits odd occupation of this even mode, outside the hypotheses of (3). A single symmetry-forbidden first moment cannot certify entanglement. For measured pair moments, separability of modes $i,j$ implies $|\langle b_i b_j\rangle|^2\le\langle n_i\rangle\langle n_j\rangle$ by factoring on product components and Cauchy–Schwarz. The vacuum plus pair example violates it.

**Classical field limit.** For a coherent pump $|R\alpha\rangle$, fixed $\alpha$ and $R\to\infty$, take a finite set of odd converters with scaled skew generator
$$
 G_R=\sum_{h\ {\rm odd}}\big(\lambda_h b_h^\dagger (a/R)^h
                 -\overline{\lambda_h}b_h(a^\dagger/R)^h\big).
$$
One may include the even pair converters in skew form with fixed coefficients and scale $R^{-(h+j+1)}$, so their quantum pair output turns off in this particular limit. On a fixed interaction interval, replacing $a/R$ by $\alpha$ gives a product of coherent odd modes with amplitudes $t\lambda_h\alpha^h$, and vacuum in every even mode. This is an actual limit. On the ideal product path the difference of skew generators has vector norm $O(1/R)$ uniformly on the interval. Indeed the scaled annihilator is exact on the pump, creation differs in every fixed power by $O(1/R)$ by displacement to vacuum, and the ideal field moments are bounded. Variation of constants against the exact unitary gives the same state norm error. One can first apply the formula in the finite energy blocks and then sum using the stated norm bound.

For moment convergence let $N_o$ count all harmonic photons. On $E\le CR^2$ all scaled pump factors are bounded for fixed $C$. Each configuration has boundedly many neighbors with changes in $N_o$ at most two and generator matrix elements at most $C'(1+N_o)$. Differentiating the expectation of $(1+N_o)^k$ on these blocks bounds its absolute derivative by a constant times that moment, by the difference of neighboring weights and $2|xy|\le |x|^2+|y|^2$. The initial moment there is at most one. For $C>|\alpha|^2$, the complementary contribution is bounded by the Poisson tail weighted by $(1+E)^k$, exponentially small by an exponential moment. Every fixed positive integer moment is therefore bounded on the interval, and vector convergence implies convergence of every fixed field word by Cauchy–Schwarz. This proves the ordinary odd-harmonic coherent rule in an explicit scaling. At fixed pair strength after pump substitution even-order pair fluctuations can remain, as the selection theorem permits. Equation (1) gives the corresponding classical polarization constraint for any invariant coherent drive.

## 5. Scope of the comparison

The general covariance principle and graph control are established tools. Our earlier [#337](https://github.com/OpenRSI-Foundation/physics-commons/issues/337) used a cyclic projection and optimized photon budgets for prescribed output pair data. The [PC-5263 listing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5263) also credits Ren Asagiri's #1117 for incomplete pair matrices. The present optimization starts from the input state and specified generators. Equations (3) and (4) concern reachability of field correlations and a sharp transfer budget, rather than the cost of completing observed output data. Neither an arbitrary bulk material nor a universal spectrum is inferred. See [scope and checks](../review.md).
