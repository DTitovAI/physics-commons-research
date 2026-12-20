# From continuum return to equilibrium to fixed-shell weak ETH, with an active-mode obstruction to strong ETH

Denis Titov · Independent researcher · [PC-15141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15141)

## 1. A class with a definite answer

Use a two-level system, $H_S=\Delta |1\rangle\langle1|$ with $\Delta>0$, $X=\sigma_x$, and

$$
 H_M=H_S+\sum_{j\le M}\omega_j n_j+
       \lambda X\sum_{j\le M}(g_j a_j^\dagger+\overline{g_j}a_j).
$$

Mode data may depend on $M$. Let $0<a<\Delta<b<\infty$.

1. All frequencies lie in $[a,b]$. The empirical probability law $M^{-1}\sum\delta_{\omega_j}$ converges weakly to an absolutely continuous probability law $\nu$.
2. The coupling measures $\sum |g_j|^2\delta_{\omega_j}$ converge weakly to $J(u)\,du$. Take $J(u)=u^2\int_{S^2}|f(u,\sigma)|^2d\sigma/2$ for a real smooth form factor compactly supported inside the band, with $J(\Delta)>0$.
3. Let the shell be $[E_M-w_M,E_M]$ with $E_M/M\to e\in(0,\infty)$ and $0<w_*\le w_M=o(M)$. The lower bound may be arbitrarily small but fixed.

**Theorem.** For sufficiently small fixed $0<|\lambda|$ at the specified density, in either sector of $\mathcal P=\sigma_z(-1)^{\sum n_j}$, every system observable satisfies weak diagonal ETH. More precisely the mean squared diagonal error tends to zero in **any** energy eigenbasis in the sector, even in fixed-width shells. The limiting system state is the reduction of the interacting equilibrium state. No assumption of random eigenvectors or equilibration of a particular discretization at long times is made.

**Separation.** Within the same class one can have an exceptional eigenstate with an order-one population discrepancy in a fixed parity sector at every large $M$, with every coupling nonzero and the frequencies distinct. This defeats strong ETH already on its diagonal requirement. Neither a generic failure theorem for regular grids nor a classification for arbitrary spectral measures is claimed.

The two measures in conditions 1 and 2 have different roles. The first controls counting in a narrow energy window. The second controls thermodynamic local dynamics.

## 2. The continuum input

Let $\beta_M$ solve
$$
 \sum_j\frac{\omega_j}{e^{\beta_M\omega_j}-1}=E_M.
$$
It exists for large $M$ by monotonicity and tends to the positive solution $\beta$ of the corresponding integral with right side $e$. The variance per mode tends to
$$
 v=\int u^2 e^{-\beta u}(1-e^{-\beta u})^{-2}\,d\nu(u)>0.
$$
All inverse temperatures used below stay in a compact subset of $(0,\infty)$.

We use [Fröhlich and Merkli, Theorem 2.1 and equations (35), (43)–(48)](https://arxiv.org/abs/math-ph/0410011). For the spin coupled to a massless three-dimensional free Bose field via $\lambda X\phi(f)$, $\phi(f)=(a^\dagger(f)+a(f))/\sqrt2$, the standard equilibrium Liouvillian $\mathcal L$ has kernel spanned by the interacting equilibrium vector $\Omega$. Their regularity condition (A1) holds by smooth support away from zero, e.g. with power $p=3$. Condition (A2) holds because the only transition has nonzero matrix element and positive on-shell weight. We use their small-coupling range at $\beta$. The angular and $1/2$ factors in $J$ follow from this field convention.

Write $\varphi$ for this equilibrium expectation. For fixed $A$ put $A^\circ=A-\varphi(A)I$. The mean ergodic theorem gives
$$
 \varphi(B_T)\longrightarrow0,\qquad
 B_T=\left(\frac1T\int_0^T\alpha_t(A^\circ)\,dt\right)^\dagger
     \left(\frac1T\int_0^T\alpha_t(A^\circ)\,dt\right).
 \tag{1}
$$
Indeed the vector being averaged is $e^{it\mathcal L}A^\circ\Omega$, with no stationary component. Only simplicity at frequency zero is used.

## 3. Fixed-time traces at complex inverse temperature

Use $B_M$ for the same finite-time word as a continuum $B$, with finite-volume Heisenberg evolution. We need the identity, a system operator, and products of two time-evolved system operators with bounded times, also their finite-interval averages. For $\eta=\pm1$ put
$$
 Z_\eta(z)=\prod_j(1-\eta e^{-z\omega_j})^{-1},\qquad
 G_{M,\eta}(z;B)=
 \frac{\operatorname{Tr}(\mathcal P^{(1-\eta)/2} e^{-z H_M}B_M)}{Z_\eta(z)} .
$$

For fixed time bounds and compact subsets of $\Re z>0$ these functions are holomorphic and bounded independently of $M$. Moreover, for $z_M\to\beta$,
$$
 G_{M,+}(z_M;B)\to c_\beta\varphi(B),\qquad 0<c_\beta<\infty .
 \tag{2}
$$
Here $c_\beta$ is independent of the word. We give details because replacing interacting microcanonical traces by canonical averages without controlling the width would lose the statement.

### Uniform bound

Expand the Gibbs segment and the real time segments by Duhamel with the free Hamiltonian. Pull the free evolutions to one side of the trace. Their combined length is $z$. Each bath insertion becomes a linear field with coefficients multiplied by $e^{\pm s\omega_j}$ for bounded complex contour positions $s$. For the signed trace leave the oscillator parity next to the final free Gibbs exponential, with $\sigma_z$ in the spin trace. After division by $Z_\eta$ the bath functional obeys Wick pairing with contractions
$$
 \langle a_j a_k^\dagger\rangle=\frac{\delta_{jk}}{1-\eta e^{-z\omega_j}},
 \qquad
 \langle a_j^\dagger a_k\rangle=\frac{\delta_{jk}\eta e^{-z\omega_j}}{1-\eta e^{-z\omega_j}}.
$$
This follows by geometric summation of factorial moments and normal ordering, valid also for complex fugacities of modulus below one. Free spin products, including the parity matrix if present, have norms bounded by the product of the observable norms, the interaction spin norms and an exponential of the bounded total contour length. Each paired field contributes at most $C\sum |g_j|^2$, uniformly bounded. Spin factors cost at most an exponential in the number of insertions. The simplex volumes summed over the segments are bounded by the total absolute contour length to that power divided by its factorial. Thus order $2k$ is bounded by $C_0 C_1^{2k}(2k-1)!!/(2k)!$ and odd orders vanish. The bound is summable for every fixed contour.

Here is one justification of the expansion with unbounded fields. At fixed $M$ first compress to total occupation at most $R$. In the occupation basis, absolute values of the expanded traces before normalization are dominated by removing this cutoff, replacing the field coefficients by their moduli times $e^{C b}$ and using the positive free weight at $\Re z$. Indeed the cutoff only drops paths, and all the remaining oscillator square-root factors are nonnegative. The preceding factorial bound with the positive free partition function now justifies removing the cutoff term by term for that $M$. The field is infinitesimally operator bounded with respect to the finite-mode free Hamiltonian. The compressed operators, extended by the free Hamiltonian on the complement, converge on the finite-particle core, giving strong convergence of real evolutions. The expanding projections converge strongly to the identity. For the trace factor, completing squares or the field form bound gives $H_M\ge \frac12 H_{\rm bath}-C$ also on the compressed spaces. The min-max principle gives a summable bound on the ordered Gibbs tails at fixed $M$, and Rayleigh-Ritz convergence of every finite spectral cluster follows from the form core and compact resolvent. This gives the stated traces in the limit. The normalized Wick bound above is then uniform in $M$.

### Identification at real temperature

For completeness, the following identifies the limit without assuming convergence of a macroscopic time scale. Uniform holomorphic bounds reduce (2) to real $z=\beta$ by Cauchy estimates. Rephase the modes so the $g_j$ are real. Use the Hilbert space of Hilbert-Schmidt operators with the free normalized square root Gibbs vector $\Omega_0$, left observables and free left-minus-right Liouvillian $L_0$. Denote left and right interactions without $\lambda$ by $I_\ell,I_r$. At finite $M$ the vector
$$
 \Psi_M=e^{-\beta(L_0+\lambda I_\ell)/2}\Omega_0
        = e^{-\beta H_M/2}/\sqrt{Z_+(\beta)\operatorname{tr}_S e^{-\beta H_S}}
$$
is literal left and right multiplication on the free vector. The standard dynamics is generated by $L_0+\lambda(I_\ell-I_r)$. Hence $G_{M,+}(\beta;B)$ is $\operatorname{tr}_S e^{-\beta H_S}$ times the unnormalized vector expectation of the corresponding word in $\Psi_M$.

In the doubled oscillator representation the free vector is vacuum. For each mode write $n=(e^{\beta\omega}-1)^{-1}$. Left annihilation is $\sqrt{1+n}\,b_1+\sqrt n\,b_2^\dagger$ and right multiplication by creation is $\sqrt{1+n}\,b_2+\sqrt n\,b_1^\dagger$, where $b_1,b_2$ annihilate this vacuum and the two energies are $\omega,-\omega$. These identities follow by applying the inverse two-mode transformation to the geometric square root Gibbs vector. Right spin multiplication is transposed in the energy basis.

Expand both half Gibbs vectors and all standard real evolutions on this vacuum. At each order the free-evolved fields have one-particle norms bounded by a common constant on the contour, since creation and annihilation only involve frequencies in the band. All vacuum pairings are integrals against $\sum |g_j|^2\delta_{\omega_j}$ of continuous functions of frequency, with the indicated thermal factors. They converge to the same doubled-field pairings with $J(u)\,du$, exactly the free thermal representation of the field in section 2. In particular the mixed left-right pairing uses $\sqrt{n(1+n)}$. The spin part is unchanged.

The vector series are absolutely convergent. A product of $k$ such fields on vacuum has norm at most $C^k\sqrt{k!}$, against a simplex factorial $k!$. The finite-particle vectors generated here have bounded frequency support. On the sector with at most $k$ such particles the free generator costs at most $C(k+1)$, so the series may also be differentiated on a bounded contour. Equivalently the real-time Dyson vector extends analytically to finite imaginary times on this initial vacuum by the same estimates and the spectral theorem (first test on bounded spectral intervals). This justifies the half Gibbs formula also in the continuum representation of the cited equation (48). Products of segments have the same bound with their summed lengths. Thus the limiting vector is precisely the unnormalized interacting equilibrium vector, the normalization being $c_\beta=\operatorname{tr}_S e^{-\beta H_S}\|\Psi_\infty\|^2$. Its norm is finite by the bound and strictly positive by injectivity of the exponential. This proves (2).

## 4. A local limit with insertions

Let $Q_\pm=(1\pm\mathcal P)/2$. For a positive $B_M$ of the type just treated define the positive, possibly unnormalized measure
$$
 d\mu_M^\pm(x;B)=
 \frac{\sqrt M}{Z_+(\beta_M)}
 \operatorname{Tr}\big[Q_\pm e^{-\beta_M H_M}\,
      \mathbf 1_{dx}(H_M-E_M) B_M\big].
$$
Positivity follows since all factors preceding $B_M$ commute and are positive as measures. The Fourier transforms (convention $e^{-itx}$) are half the sum or difference of
$$
 \sqrt M\,e^{itE_M}\frac{Z_\eta(\beta_M+it)}{Z_+(\beta_M)}
       G_{M,\eta}(\beta_M+it;B).
$$

Write $q_j=e^{-\beta_M\omega_j}$. The log modulus of the partition function ratio is
$$
 -\tfrac12\sum_j\log\left(1+
 \frac{2q_j(1-\eta\cos(t\omega_j))}{(1-q_j)^2}\right).
$$
On any compact $t$ interval the minus ratio is exponentially small in $M$. The plus ratio has the same property off every neighborhood of zero. Indeed the empirical averages converge uniformly on compacts by equicontinuity, and an absolutely continuous probability law cannot be supported on any of the relevant resonance sets. Near zero the plus modulus is bounded by $e^{-cMt^2}$. At $t=y/\sqrt M$, its centered complex ratio tends to $e^{-vy^2/2}$ by the second-order Taylor expansion with uniform third derivatives per mode. The linear term cancels by the choice of $\beta_M$.

Fourier inversion against Schwartz functions with compactly supported Fourier transform and (2) now give
$$
 d\mu_M^\pm(x;B)\ \longrightarrow\
 \frac{c_\beta\varphi(B)}{2\sqrt{2\pi v}}\,dx
 \tag{3}
$$
on these tests. This statement also holds locally against continuous compactly supported tests. To see it, dominate a unit interval by a translate of a nonnegative band-limited Schwartz function (square a rescaled inverse transform nonzero near zero). The absolute Fourier integral bound just proved is independent of translation, so all unit intervals have uniformly bounded mass. Approximate compact smooth tests in Schwartz topology by cutting off their Fourier transforms, then approximate continuous tests on a common compact support. Positivity and the absence of limit atoms extend (3) to bounded intervals with endpoints converging to fixed values.

For **uniform eigenstate counting** in the shell undo the Gibbs tilt, integrating $e^{\beta_M x}$ on $[-w_M,0]$ and dividing by the identity test. The unit-interval bound makes the negative tail uniformly exponentially small. Along any subsequence with $w_M\to w\in[w_*,\infty]$ the same strictly positive factor $\int_{-w}^0 e^{\beta x}dx$ cancels. Hence the normalized parity-shell trace of $B_M$ tends to $\varphi(B)$. The number of states in each shell grows exponentially, by (3) for $I$ and the prefactor $e^{\beta_M E_M} Z_+(\beta_M)/\sqrt M$. The calculation allows growing subextensive widths because the tilt was tuned at the upper edge.

## 5. From shell traces to weak ETH

For each exact eigenvector $\alpha$ in the sector,
$$
 |\langle\alpha|A|\alpha\rangle-\varphi(A)|^2
 \le \langle\alpha|B_{T,M}|\alpha\rangle
$$
by invariance of its diagonal under the average and Cauchy-Schwarz. Shell averaging, taking the upper limit in $M$ at fixed $T$ and then using (1) proves the mean-square assertion. Replacing $\varphi(A)$ by the actual shell mean can only decrease the squared error. Chebyshev gives the outlier fraction, and a finite matrix basis gives the analogous reduced-state statement. The proof neither interchanges infinite time and infinite bath nor assumes that the finite closed bath returns to equilibrium.

## 6. Strong ETH can fail within the very same parity sector

Take $\Delta=1$, band $[1/2,3/2]$, uniform $\nu$, a real smooth radial bump $f$ supported in $[3/4,5/4]$ with $f(1)>0$. Take $\beta=1$ and $e$ as in section 2, fixed width 1 and $E_M=eM$. For the first $M-1$ modes use distinct midpoint frequencies and Riemann weights for $J$, adding $M^{-3}$ to each squared coupling to ensure strict positivity. Their total $\sum |g_j|^2/\omega_j$ is uniformly bounded by some $C$. Denote this interacting subsystem by $H'$, its lowest energy by $E'_0$, and the excited-spin projection by $A=|1\rangle\langle1|$.

Completing the oscillator squares gives $H'\ge A-\lambda^2 C$, since $X^2=1$, and the spin-ground vacuum trial gives $E'_0\le0$. Thus in a ground state $\langle A\rangle\le\lambda^2 C$. The ground is simple at sufficiently small fixed $|\lambda|$ uniformly in $M$. Indeed $H'\ge A+H'_{\rm bath}/2-2\lambda^2 C$, whose second eigenvalue is at least $1/4-2\lambda^2 C$. Its parity is positive by continuation from zero coupling. In contrast the limiting thermal population tends to $p=1/(1+\exp(1))$ as $\lambda\to0$ by the convergent vector expansion. Fix a nonzero $\lambda$ small enough for the theorem, the spectral gap just used, $\lambda^2 C<p/8$ and $\varphi(A)>3p/4$.

First take the last mode free. Choose an even integer $k_M$ within 1 of $E_M-E'_0-1/2$, positive for large $M$. There is an open interval of frequencies $\omega_*$ near 1 with
$$
 E_M-3/4<E'_0+k_M\omega_*<E_M-1/4 .
$$
Avoid the existing frequencies and all coincidences with $E'_\ell+n\omega_*$ for other pairs $(\ell,n)$. Only finitely many such pairs can enter this bounded interval at each $M$ because frequencies stay bounded below and $H'$ has compact resolvent. Each coincidence excludes at most one frequency, using ground simplicity when $n=k_M$. This gives a simple **positive-parity** eigenstate at the chosen energy. The last frequency may also be taken outside the rational span of the old frequencies, which is countable. Only pairwise distinctness is used.

Now turn on a **nonzero** last coupling $0<g_*<M^{-2}$. It can be chosen small enough at each $M$ for the eigenvalue to remain in the window and the population below $p/4$. Indeed the perturbing field is infinitesimally operator bounded with respect to the uncoupled composite at this fixed $M$ (use the oscillator number bound and the lower bound on $H'$). The resolvent Neumann series on a circle around the isolated eigenvalue gives a continuous rank-one projection. Parity is conserved. There is no assertion of a uniform isolation gap. The required last coupling can be extremely small.

The two limiting measures, energy density and **fixed** $\lambda$ are unchanged. All finite modes are active, there is no degenerate free-mode combination, and the last number operator no longer commutes with the Hamiltonian. By sections 4–5 the shell mean in this same parity sector tends to $\varphi(A)>3p/4$. The maximum error therefore has lower limit at least $p/2$. This suffices to violate strong ETH regardless of off-diagonal behavior. It is compatible with the vanishing fraction of exceptions. Replacing the even integer by an odd one gives the opposite sector in a separate construction.

This counterexample exploits a rare, very weakly coupled, macroscopically occupied mode. It does not decide strong ETH under two-sided microscopic bounds on individual couplings. A limiting spectral density alone does not exclude this failure mechanism.

## 7. Finite systems beyond a qubit

For a general finite-dimensional impurity, assume the same band, empirical and width hypotheses, simple impurity energies, self-adjoint $X$, and
$$
 |X_{rs}|^2 J(|E_r-E_s|)>0\quad\text{for every }r\ne s
$$
in the energy basis. This is deliberately a sufficient condition. The same weak diagonal conclusion holds for the whole shell and in each resolved sector occupying a fraction bounded away from zero. In fact the continuum input in section 2 applies by the stated all-transitions condition. Use only $\eta=+$ in section 3, without the parity insertion. Section 4 gives the entire shell with twice the coefficient in (3) since there is no parity projector. The estimate of section 5 bounds the mean squared error within any such sector by the whole-shell error divided by its fraction, by extending a sector eigenbasis to a full eigenbasis. Recentring at the sector mean again decreases the error. No claim is made for sectors of vanishing relative dimension. For the qubit the signed trace analysis proved that both sector fractions tend to $1/2$.
