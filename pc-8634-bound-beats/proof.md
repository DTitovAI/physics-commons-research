# A finite frequency test for interacting dots with localized modes

Denis Titov · Independent researcher · [PC-8634](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8634)

## 1. Setting and result

Use spin orbitals and the CAR, in units with $\hbar=1$. Prepare the **coupled**, unbiased system at inverse temperature $0<\beta<\infty$ and chemical potential $\mu\in\mathbb R$. At time zero apply constant lead potentials. Take the infinite-lead limit before large time. All one-body Hamiltonians are bounded. Leads are free half-line nearest-neighbor chains, contacts finite rank. We study a contact current or a fixed-lag dot correlator translated by a common time $t$. A current is the bounded quadratic commutator at its contact, with a sign fixed by the orientation. Both operator orders in the two-point function are allowed.

Here are sufficient structural hypotheses. They include genuinely interacting Hamiltonians but restrict how a localized electron can scatter.

* There may be finitely many dot orbitals with conserved occupations (switches). Allow zero switches. At fixed occupation string $\alpha$, remove the switches and write the initial and final Hamiltonians on all remaining orbitals as
$$
 K_{0\alpha}=e_\alpha+d\Gamma(h_{0\alpha})+V_\alpha,\qquad
 K_\alpha=e_\alpha+d\Gamma(h_\alpha)+V_\alpha,\qquad
 h_\alpha=h_{0\alpha}+\sum_j v_j 1_j ,
$$
where $1_j$ is the lead projection. The scalar $e_\alpha$ includes the switch energy. We require these blocks to come from a number-conserving dot Hamiltonian with at most two-body local interactions. For instance $h_{0\alpha}=h_{00}+\sum_k\alpha_k U_k A_k$ with $A_k$ self-adjoint on the mobile dot, from the interaction $U_k n_k d\Gamma(A_k)$. The mobile interaction $V_\alpha$ can be a common local quartic. The operators in the Hamiltonian notation denote CAR dynamics in infinite volume.
* Each **final conditional** $h=h_\alpha$ has a finite-dimensional point subspace $P$ and absolutely continuous complement $Q$. There is no condition excluding embedded eigenvectors if the spectral and decay hypotheses hold. Require the mobile interaction to split as $V_b+V_c$, even, separately number conserving on $P$ and $Q$. The sum must still be a dot interaction. One can take both zero with nonzero switch couplings. One can also put a genuine residual interaction on dot vectors orthogonal to all the bound modes, subject to the decay test below.
* For $V_c\ne0$, expand $V_c=\sum_\nu u_\nu M_\nu$ in products of $d_\nu$ creation or annihilation fields of unit vectors in a finite set $D\subset Q$. Define
$$
 k(t)=\max_{f,g\in D}|\langle g,e^{ith}f\rangle|,\quad
 a=\sum_\nu |u_\nu|d_\nu(d_\nu-1).
$$
Require $\|k\|_{L^1(0,\infty)}<\infty$, $a\|k\|_1<1$, and integrability of the same amplitudes with $f$ in a dense test subspace of $Q$, $g\in D$. When $V_c=0$ omit this test.

**Theorem.** Under these hypotheses, every indicated expectation at fixed lag $s$ has the form
$$
 \sum_{\omega\in\mathcal D} e^{it\omega} c_\omega(s)+o(1).
 \tag{1}
$$
Here $\mathcal D$ is the union over occupied sectors of differences of eigenenergies in the **finite bound Fock Hamiltonian**
$H_b=d\Gamma(h|_P)+V_b$ within each particle number. Section 3 gives the coefficients. A stationary limit exists precisely when all grouped nonzero-frequency coefficients vanish. Degeneracies, different sectors and equal gaps must be combined before this test. For stationarity of a family, apply it to all requested entries and lags. At zero frequency there can be memory, including coherences in degenerate spaces.

For switch interactions alone the test uses only one-body spectral data, the thermal preparation and, for switch fields, trace-class Fredholm determinants. In Section 5 a sum of two distinct gaps survives even in a retarded dot entry, for every finite positive temperature and arbitrarily small nonzero coupling. This frequency is outside the set of single mobile gaps. For currents in these quadratic blocks only single gaps are needed.

## 2. Scattering and the initial state

All arguments in this section are within one switch sector. First consider the final mobile continuum $Q$. Let $\tau^t$ be its interacting dynamics and $\tau_0^t$ its free dynamics, with free fields $a^\#(e^{ith}f)$ (annihilation is antilinear). We claim that for every continuum CAR element $A$,
$$
 \gamma(A)=\lim_{t\to\infty}\tau_0^{-t}\tau^t(A)
 \quad\text{exists in norm.}\tag{2}
$$
The free case is immediate. For a field write the Duhamel identity
$$
 \tau^t(a^\#(f))=a^\#(e^{ith} f)
 +i\int_0^t \tau^r([V_c,a^\#(e^{i(t-r)h} f)])\,dr.
$$
Take the maximum $F(t)$ of the norms of its anticommutators with a fixed-time field at time zero, allowing either type and both vectors in $D$. In a commutator with an even monomial, one contraction leaves an odd string of length $d_\nu-1$. Taking its anticommutator with the time-zero field expands into $d_\nu-1$ terms, each bounded by $F(r)$ since the other fields have norm at most one. Hence
$$
 F\le k+a\,k*F .
$$
Integration up to any finite horizon gives $\|F\|_1\le\|k\|_1/(1-a\|k\|_1)$ on taking the increasing limit. For a fixed dense test vector $f$ replace $k$ on the right by the corresponding integrable maximum $k_f$ and keep $F$ in the convolution. This proves the integrability of all the required mixed anticommutators. Now $\|[V_c,\tau^t(a^\#(f))]\|$ is bounded by their maximum times $\sum_\nu |u_\nu|d_\nu$. This bounds the derivative in (2) on fields, proving the norm limit there. Products, sums and norm density finish the proof. The map is a gauge-equivariant isometric morphism. Its surjectivity is unnecessary.

Let $f_\beta(x)=(1+\exp(\beta(x-\mu)))^{-1}$. Write $h_L^0,h_L$ for the free unbiased and biased isolated leads, and $J$ for their inclusion. Use the incoming wave operator
$$
 W_-=\lim_{t\to\infty} e^{-ith}J e^{it h_L}.
$$
By Kato–Rosenblum applied to the finite-rank contacts, this strong limit is isometric onto $Q$, by comparison with the disconnected dot plus leads. In particular $e^{ith}g-J e^{it h_L}W_-^*g\to0$ in norm for $g\in Q$. This convention fixes the sign. Define $\omega_{\rm in}$ on the continuum as the gauge-invariant quasi-free state with covariance $W_- f_\beta(h_L^0) W_-^*$. This is stationary under the free continuum dynamics since the lead shifts are constant on each lead.

Let $\omega_\alpha$ be the *initial interacting* conditional state. For a fixed bound operator $B$ and a continuum operator $A$,
$$
 \omega_\alpha(B\,\tau_0^t(A))\ \longrightarrow\
 \omega_\alpha(B)\,\omega_{\rm in}(A).
 \tag{3}
$$
To see this first use the initial coupled quasi-free state of covariance $R=f_\beta(h_{0\alpha})$. The difference $R-J f_\beta(h_L^0)J^*$ is compact by polynomial approximation after disconnecting the contacts. The vectors $e^{ith}g$, $g\in Q$, go weakly to zero by absolute continuity. Thus contractions with any fixed fields vanish, and the moving-moving covariances converge to the displayed incoming covariance by the wave operator. Wick expansion proves (3), also with arbitrary fixed insertions on both sides of the moving block. An odd moving block has zero limit, an even one factors without a sign.

For clarity, pass to the interacting initial state using finite leads of length $N$ and then norm convergence of local insertions. In each finite system put $K_f=d\Gamma(h_{0\alpha}-\mu)$ and
$$
 D_\alpha=e^{\beta K_f}e^{-\beta(K_f+V_\alpha)} .
$$
The conditional Gibbs average of $X$ is the quasi-free expectation of $D_\alpha X$ divided by that of $D_\alpha$. The insertion solves the ordered exponential equation at imaginary time $r\in[0,\beta]$ with left generator $-e^{rK_f}V_\alpha e^{-rK_f}$. The latter is a finite sum of products of fields evolved by the one-body exponentials with signs $\pm r$. Uniform boundedness of the one-body operators and strong convergence of their truncations imply norm convergence of the fields uniformly on that interval. The exponential series is dominated in norm by an ordinary exponential. Thus $D_\alpha$ converges in CAR norm and is a fixed insertion. The denominator lies between $e^{-\beta\|V_\alpha\|}$ and $e^{\beta\|V_\alpha\|}$ by eigenvalue comparison. The moving-block factorization just proved extends by density to this insertion, giving (3). This argument uses neither a product preparation nor a free bound marginal.

The occupations have positive probabilities $p_\alpha$ obtained by normalizing
$$
 e^{-\beta(e_\alpha-\mu|\alpha|)}
 \exp\left[-\beta\int_0^1\operatorname{tr}
 \big(f_\beta(h_{00}+xT_\alpha)T_\alpha\big)\,dx\right]
 \omega_{R}(D_\alpha),\qquad T_\alpha=h_{0\alpha}-h_{00}.
 \tag{4}
$$
Here $\omega_R$ denotes the initial coupled quasi-free state of that sector. Indeed the integral gives the log ratio of the free mobile grand partition functions after multiplication by $-\beta$, by differentiating in finite volume. The limit follows from finite rank of $T_\alpha$ and continuous functional calculus. No infinite partition function is divided by another.

## 3. Frequencies and coefficients

For any fixed lag, form one fixed observable $X(s)$, for example a product of a dot field at lag $s$ and one at zero. Its common translation gives the desired product. Since the initial state commutes with all switches, take the diagonal switch block $X_\alpha(s)$ **after** forming this product. This order keeps transitions between sectors during the lag. The finite switch CAR can be represented first in a graded tensor decomposition. Its diagonal blocks are mobile CAR elements, with parity strings included when required.

Expand that block as
$$
 X_\alpha(s)=\sum_{m,n} |m\rangle\langle n|\, A_{mn}^{\alpha}(s)
$$
in eigenvectors of $H_b$ of definite particle number, bound factors first and continuum factors in their CAR embedding. This is exact even for non-polynomial observables because the bound algebra is finite and the graded product is a finite direct sum as a vector space. Both final dynamics are even and act separately. Apply (2) to each continuum factor and (3) with the fixed matrix unit. The coefficient in (1) is
$$
 c_\omega(s)=
 \sum_{\alpha,m,n:\ E_m^\alpha-E_n^\alpha=\omega}
 p_\alpha\,\omega_\alpha(|m\rangle\langle n|)
 \,\omega_{{\rm in},\alpha}(\gamma_\alpha(A_{mn}^{\alpha}(s))).
 \tag{5}
$$
Only equal-number pairs contribute by gauge invariance. This also handles a zero-dimensional point space. For the necessity in the stationarity test, multiply by $e^{-it\omega}$ and average over $[0,T]$. For $\omega\ne0$ a convergent expectation gives zero in the limit, whereas (1) gives $c_\omega(s)$. Sufficiency follows at once. On compact lag intervals the error tends uniformly to zero by norm continuity, finite nets and uniform boundedness of the maps involved.

In particular if in each sector the initial bound marginal commutes with $H_b$, all these observables settle. This holds automatically for at most one bound orbital per sector. For a particular observable the condition on the marginal may be stronger than needed. A current need not see all coherences.

## 4. A one-body implementation for switch interactions

Take $V_\alpha=0$ but keep the dot interactions $n_k d\Gamma(A_k)$ with their coefficients. Let $P_E$ be full point projections of the final conditional $h$. Put
$$
 R_\alpha(t)=W_- f_\beta(h_L^0) W_-^*+
 \sum_{E,F}e^{it(F-E)}P_E f_\beta(h_{0\alpha})P_F .
 \tag{6}
$$
The actual time-$t$ covariance differs by a weak-operator $o(1)$. This follows by the same argument as (3), with mixed contractions vanishing by weak dispersion. The operator in (6) is itself a positive contraction. Wick's rule and norm approximation therefore allow substitution in the expectation of **any fixed** mobile CAR observable. A mobile two-point lag only inserts one-body propagators, and a contact current is a finite-rank form. Their oscillations are linear in (6).

For a switch $k$ denote its annihilator by $b_k$. For $\langle b_k(t+s)b_k^\dagger(t)\rangle$, sum over $\alpha$ with switch $k$ empty and put $\alpha'$ equal to $\alpha$ with it filled. The asymptotic expression is
$$
 \sum_{\alpha:\alpha_k=0}
 p_\alpha e^{is(e_\alpha-e_{\alpha'})}
 \det\!\left[I+R_\alpha(t)(U_{\alpha\alpha'}(s)-I)\right],
 \quad U_{\alpha\alpha'}(s)=e^{ish_\alpha}e^{-ish_{\alpha'}} .
 \tag{7}
$$
Indeed the switch signs cancel, leaving the two different evolutions during the lag. The difference $U-I$ is trace class by the Duhamel integral for a finite-rank change. The finite-dimensional identity for the expectation of $\Gamma(U)$ follows by diagonalizing $U$ and expanding the product of $1+(u_j-1)n_j$ using Wick minors. For the infinite-volume identity truncate the spectral expansion of the normal compact $U-I$. The trace-norm tail controls the norm tail of the product by telescoping unitary factors and Fredholm determinants are continuous in trace norm. This product is the relative evolution: in finite leads the identity is exact, and the embedded relative one-body evolutions converge in trace norm of the difference by the same Duhamel integral and strong convergence on finitely many contact vectors. Their second quantizations converge in norm since $\|\Gamma(U)-\Gamma(V)\|\le\|U-V\|_1$ by applying the product bound to $U^*V$. This also justifies use of (6) with a fixed CAR element rather than an inference of determinant convergence from weak operator convergence alone. In the opposite ordering use the same product of one-body evolutions with the preparation and probability of $\alpha'$ instead. A mixed switch/mobile entry or a pair of different switches vanishes by the change of occupation.

For extraction of coefficients replace $e^{-itE_j}$ in the bound orbital part of (6) by independent unit phases $z_j$, one per orthonormal bound eigenvector, and take Fourier coefficients on this finite torus. In each determinant each phase occurs at most once on each side of a minor. To see this, expand a finite determinant by multilinearity in the continuum and bound updates and apply Cauchy–Binet to the latter. Each choice uses two equal-size subsets of the bound labels without repetitions within either subset. The finite Fourier support survives the uniform trace-class approximation. Substitute the true frequencies and group equal values as in (5). No rational independence or invertibility of a background determinant is needed.

## 5. A persistent combination frequency at all finite positive temperatures

Use a dot with mobile sites $d_1,d_2$ and one switch. Each site couples to its own half-line (lead hopping one) with contact hopping $g_1=2$ or $g_2=\sqrt5$. Choose bare site energies equal to the subsequent lead shifts $v_1,v_2>0$, for instance $1/5,1/3$. Add the local two-body interaction
$$
 u\, n_k(n_{d_1}+n_{d_2}),\qquad 0<|u|\ll1 .
$$
A switch energy $\epsilon$ is arbitrary and finite. Consider the empty-switch sector of a single channel first, measuring energies from the final lead center. The post-quench one-body matrix $H$ has dot energy zero. With $m=g^2-1$, a decaying eigenvector has dot amplitude $d$ and tail $g d r^n$, $n\ge1$, with
$$
 r=\pm1/\sqrt m,\quad E_\pm=\pm g^2/\sqrt m,\quad
 w=|d|^2=(m-1)/(2m),\quad \Delta=2g^2/\sqrt m .
$$
These follow from $E=r+r^{-1}=g^2r$ and normalization. In the filled sector $m r^2+u r-1=0$ and $E=u+g^2r$, so the gap becomes
$$
 \Delta(u)=g^2\sqrt{u^2+4m}/m>\Delta .
$$
Both roots stay strictly inside the unit circle for small $u$. There are no other eigenvalues: oscillatory or threshold tails are not square summable, and a zero tail forces zero dot amplitude. The dot is cyclic and its resolvent is the reciprocal of $z-u-g^2(z-\sqrt{z^2-4})/2$ with the decaying branch. Its algebraic boundary values give only an absolutely continuous band and the stated poles (by Stieltjes inversion off the finitely many exceptional points).

Write $D=|d_j\rangle\langle d_j|$ for the site projector. The *unbiased* coupled initial one-body operator in the empty sector is $H_0=H+vD$ in absolute energy units. This follows since the final absolute operator is $H+vI$. Choose both bound vectors with positive real dot amplitude $\sqrt w$. Then
$$
 \langle+| f_\beta(H_0)|-\rangle <0. \tag{8}
$$
In fact $q(x)=(f_\beta(x)-f_\beta(E_+))/(x-E_+)$, continuously extended, is strictly negative on the compact spectrum. Write the matrix element as
$$
 v\sqrt w\,\langle d_j|q(H_0)|-\rangle
 =\langle -|(H_0-E_-)q(H_0)|-\rangle .
$$
The first equality uses the left eigenvector of $H$ and the second the right one and its adjoint. Since $H_0\ge E_-$ and $\langle -|(H_0-E_-)|-\rangle=vw>0$, the strict sign follows for every finite $\mu$ and $0<\beta<\infty$. In particular the coefficient $b_j$ at frequency $+\Delta_j$ of the asymptotic local density is $w\langle -|f_\beta(H_0)|+\rangle\ne0$.

With the switch initially empty the two channels are independent, so the determinant in (7) is a product. In each factor the coefficient at $+\Delta_j$ is
$$
 -iu s\, b_j+O(s^2)
$$
as $s\to0$, by the trace-norm derivative of the relative propagator $-iuD$. Each channel has just the modes $0,\pm\Delta_j$. Therefore the coefficient of
$$
 \Delta_1+\Delta_2=8/\sqrt3+5
$$
in the greater switch correlator, omitting conventional Green-function prefactors, is
$$
 -p_0 e^{-is\epsilon}u^2s^2 b_1 b_2+O(s^3)\ne0
$$
for sufficiently small positive fixed lag at fixed nonzero $u$. The other ordering has frequencies obtained from $0,\pm\Delta_j(u)$ in each channel. For small nonzero $u$ the largest positive sum strictly increases, and all other positive frequencies stay below the displayed sum. Thus even the retarded anticommutator has this beat. For the indicated voltages it is outside all single mobile gaps, including interchannel gaps. The contact current into each site has the corresponding single-channel beat: its matrix element is that of $i[h,D]$, multiplying the density harmonic by $i\Delta_j$. The other sector shifts that gap, precluding cancellation. This argument evaluates the current directly and does not differentiate an asymptotic remainder.

### Robustness and a contrasting case

A small real hopping between the mobile sites gives a conducting path between the two leads. For the displayed parameters all four poles per sector are strictly outside the union of bands and simple. For each fixed small nonzero $u$ the conclusion persists for sufficiently small nonzero hopping. Here are details. Outside the bands the two-by-two inverse dot Green matrix has diagonal entries given by the two single-channel denominators at $z-v_j$ and constant off-diagonal entries minus the hopping. Its derivative is positive definite there by the resolvent derivative of the eliminated leads. The bands overlap, hence there can be at most two roots on either exterior interval. The isolated simple poles continue by continuity. An eigenstate at any energy in the union would have to vanish on one full channel, including its dot, forcing the other dot and then its tail to vanish. The algebraic matrix resolvent and cyclicity of the dot subspace exclude singular continuous spectrum.

The extreme bound Fock gap is the sum of the two highest minus the two lowest pole energies. It is unique as an ordered pair of subsets within a sector and is separated from the other sector's gaps at zero hopping. At order $s^2$ in (7) its coefficient uses **two** bound covariance entries with the $-iu(D_1+D_2)$ update on each. A first-order minor, even with a second-order lag correction, cannot give this gap. The coefficient at that order is continuous in the isolated projections and the initial Fermi operator by the minor expansion. Its nonvanishing at zero hopping thus persists, and the positive sector probability cannot eliminate it. The current coefficients continue by the same isolation argument for the corresponding single gaps with these voltages (or by grouping within a channel at zero hopping). For fixed $u$ the allowed hopping can shrink as the splitting between sectors shrinks.

Conversely take a single mobile site of energy $4$ coupled to two leads of hopping one with shifts $\pm1/10$, both contacts nonzero and sum of squared contact hoppings one. Allow a switch shift $|u|<1/2$. The scalar inverse Green function $z-4-\alpha u-\sum g_j^2 m_j(z)$, with $m_j$ the lead boundary resolvent, increases strictly on both exterior intervals. At the two outer band edges $|m_j|\le1$, so its exterior values there are negative. Thus there is exactly one root above, none below. The tail argument excludes embedded eigenvalues, and the free lead resolvents with the finite dot Schur complement have only algebraic singularities on a finite exceptional set for all finitely supported vectors. Consequently the spectrum otherwise is absolutely continuous. Formula (5) gives convergence for **all** the listed observables, including the switch. Both behaviors occur with bound states in the one-particle problem and nonzero interactions.

## 6. Scope

For a general dot interaction there can be terms converting bound electrons into continuum electrons during the entire translation. They prevent the finite bound matrix expansion from evolving independently. A nonzero switch coupling is treated exactly here, including changes of conditional eigenvectors, but the occupations defining the sectors must be conserved during translation. Neither a lifetime formula nor convergence for unrestricted bound-to-continuum scattering follows. No rate uniform in small coupling, temperature or lag is asserted. See [the comparison and checks](review.md).
