# A finite-contact Floquet–Gibbs bound for interacting spins with resonant thermal streams

Denis Titov · Independent researcher · [PC-5158](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5158)

## 1. Statement

We give sufficient microscopic conditions for a driven interacting spin system. The reservoir is a macroscopic repeated-interaction bath: a product of infinitely many fresh thermal cells with exactly specified local spectra. Contacts are pulsed, bounded and energy matched to the **mean** system Hamiltonian. They need not be energy matched to the truncated Floquet Hamiltonian. No weak-coupling master equation or secular approximation is assumed. This is a different bath from the static continuum contact in [our earlier quadratic result #336](https://github.com/OpenRSI-Foundation/physics-commons/issues/336).

Use $\hbar=k_B=1$ and fixed local energy units. Take finite graphs of uniformly bounded degree with one qubit at each site. The isolated Hamiltonian $H(t/T)$ is periodic, bounded in local interaction strength and finite range, with supports in connected sets of bounded size. Write
$$
 H_0=\int_0^1 H(u)\,du=\sum_X h_X(Z_X)
$$
for a finite-range diagonal mean, where $Z_i$ has values $\pm1$. Use the graph of all interactions in $H_0$ to define the star $S_i$ consisting of $i$ and all sites sharing a diagonal term with it. Write $s=\max_i|S_i|$ with a common upper bound in the family. A larger graph including the drive can be used for locality. We require:

1. On the second half-period the Hamiltonian is $H_0$. On the first half it is symmetric about the midpoint of that half, with mean $H_0$. Equivalently for this argument it suffices that the full second Magnus term vanish and the contact slots be at $H_0$. Driven noncommuting finite-range interactions are allowed.
2. At fixed inverse temperature $0<\beta<\infty$, let $m_i(c)$ be the mean of the central spin conditional on the neighboring pattern $c\in\{\pm1\}^{S_i\setminus i}$ in the Gibbs law of $H_0$. Write its Boolean Fourier expansion $m_i(c)=\sum_D \widehat m_i(D)\prod_{j\in D}c_j$, with uniform-measure coefficients. For $a=\log(3/2)$ assume
$$
 \sup_{i,\ a\le u\le \log 2}\sum_D|\widehat m_i(D)| e^{u(|D|-1)}
 \le \kappa<1. \tag{1}
$$
3. Use the thermal cells of §2. Color the stars with $q$ colors so that stars of the same color are disjoint, with $q$ bounded in the family. A greedy coloring of the intersection graph suffices. One color is contacted per equal slot of the second half. Contact strength is $0<g\le1$, and
$$
 p=\sin^2(gT/(2q)).
$$

Let $H_*(T)$ be the stroboscopic isolated Magnus Hamiltonian truncated at $m=\lfloor c_0/T\rfloor$ with a sufficiently small constant $c_0>0$ as in §3. For every fixed $b$ and observable $A$ of support size at most $b$, the actual reduced state satisfies
$$
 \left|\operatorname{tr}\big[(\rho(nT)-G_*)A\big]\right|
 \le C_b\|A\|\left[e^{-\delta pn}+
       \beta T^2+\frac{T}{p}e^{-c_1/T}\right],
 \qquad G_*=\frac{e^{-\beta H_*}}{\operatorname{tr}e^{-\beta H_*}} . \tag{2}
$$
This holds for any initial system state independent of the incoming bath. Here $\delta=(1-\kappa)/(2s)$, and $C_b,c_0,c_1>0$ and the smallness cutoffs are independent of the volume. Require $T$ sufficiently small and $C T^3\le\delta p$ with the local constant of §4. For every fixed nonzero $g$ this holds at high frequency. In a joint limit $T/g^2\to0$ suffices with other parameters fixed. There is a unique periodic reduced steady state in each finite volume. Its stroboscopic bound is (2) without the transient. A local relaxation time at fixed precision is $O(T/p)=O(1/(g^2 T))$ in physical units. This grows as the pulses shorten at fixed amplitude. The exponentially small isolated error is controlled on that scale. The constants need not be uniform as $\kappa\to1$.

This is a stroboscopic Floquet frame with a phase cut just before the drive half. The bath shifts by one fresh layer every cycle. Periodicity refers to reduced system observables and to the repeated contact protocol, not to return of the spent bath cells.

## 2. Local reservoirs and detailed balance

Write $E_i(x,c)$ for the sum of diagonal energies touching $i$ at central value $x$ and neighboring pattern $c$. At each star in each fresh layer use one thermal qubit for **each** $c$, with energies $E_i(+,c),E_i(-,c)$, up to a common shift. This supplies precisely the local flip gaps, including zero gaps. Use additional zero-energy qubits as a record register and an independent zero-energy coin. The layer is the product Gibbs state at $\beta$. Layer size per contact is bounded in volume by a function of $s$. The bath spectrum and refresh are part of the hypotheses.

Let $P_c$ be the projector on the neighbor pattern. Write $R_c$ for the product of bit flips on record qubits indexed by minus positions in $c$, with one record qubit per neighbor. Put
$$
 V_i=\sum_c P_c\otimes{\rm SWAP}_{i,b_c}\otimes R_c .
$$
Each $V_i$ is a Hermitian unitary. It commutes with $H_0+H_{\rm bath}$: the neighbors stay fixed, the selected thermal qubit carries the matching conditional energy, and the other factors cost no energy. Use coupling Hamiltonian $g Z_{\rm coin} V_i$ in its slot. It has norm $g$ and zero thermal coin mean. In the interaction picture of the free evolution the two coin values give opposite angles. Averaging removes the cross terms exactly. The Heisenberg contact map is
$$
 K_i=(1-p)I+p C_i ,
$$
where $C_i$ is the reduced full $V_i$ conjugation. In its two-sided pattern expansion the thermal record trace of $R_c R_{c'}$ is $\mathbf 1_{c=c'}$. Thus $C_i$ first pinches the neighbors, then takes a thermal conditional average at the center, tensoring identity there. It leaves operators on other sites as spectators. In particular on a Pauli word it kills every term with $X$ or $Y$ anywhere in the star. For diagonal letters it replaces $Z_i$ by $m_i(Z_{\rm neighbors})$ and preserves the other letters. Conditional swaps without the records would not justify this pinching.

The transition ratio at fixed neighbors is
$$
 \frac{W(x\to -x\mid c)}{W(-x\to x\mid c)}
 =\exp[-\beta(E_i(-x,c)-E_i(x,c))].
$$
Each $C_i$ is a unital idempotent with range the algebra diagonal on the neighbors and independent of the center. It is a bimodule map over this range and preserves expectation in $G_0\propto e^{-\beta H_0}$. Hence it is an orthogonal projection in $\langle A,B\rangle_{G_0}=\operatorname{tr}(G_0 A^\dagger B)$, by applying the bimodule property to a left factor in the range. In particular $\sum_i(C_i-I)$ is a detailed-balance dissipative generator for $G_0$ (Poisson jumps by these channels). Each $K_i$ is reversible in the same sense. The ordered sweep $K$ of the $K_i$ in Heisenberg order preserves $G_0$ but need not be reversible. Its first-order dissipative generator per physical time is $(p/T)\sum_i(C_i-I)$. The difference of one sweep from $I+p\sum_i(C_i-I)$ on a fixed local observable is $O_b(p^2)$ by bounded depth and finite branching. Equation (2) uses the exact sweep, not this first-order generator.

The maps commute with the free $H_0$ evolution by energy conservation and stationarity of the bath. Thus the exact one-period adjoint on system observables is
$$
 F=\mathcal U K,\qquad
 \mathcal U A=U_T^\dagger A U_T,
$$
where $U_T$ includes the entire isolated period and the first bath slot is after the driven half. Reuse of an outgoing cell is excluded.

## 3. Two local estimates for the isolated evolution

We give details to track volume independence. For an interaction presentation define $N_a(D)=\sup_i\sum_{X\ni i}e^{a|X|}\|D_X\|$. At any fixed positive weight $b_0$ the finite-range bounds below are uniform. Let $U_z$ solve the isolated period over a unit phase interval with generator $z L(u)$, $L(u)=-iH(u)$. Write $Q_m(z)$ for the formal logarithm through degree $m$, and $Q_m(T)=-iT H_*$. The second term is zero: reflection cancels the commutator integral on the first half, the second half is constant and the cross integral is proportional to $[H_0,H_0]$.

Three estimates will be used:
$$
 N_{b_0}(H_*-H_0)\le C T^2,\quad
 N_{b_0}(B'(z)B(z)^{-1})\le C 2^{-m}\quad (0\le z\le T),
 \quad B(z)=U_z e^{-Q_m(z)}, \tag{3}
$$
$$
 N_{b_0}(W'(z)W(z)^{-1})\le C z^2,\qquad W(z)=e^{izH_0} U_z. \tag{4}
$$
Scalar phases may be retained. Below one may take $b_0=s\log 4+1$. All constants can depend on the fixed range and strengths.

Here is a derivation, using the local series estimates of [#268, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/3f94fc53a91c2dcb72252521aef2c01f1e0cc7d2/pc-5157/proof.md) in the Hamiltonian case. Direct overlap counting gives $N_a([D,E])\le 4N_{a+\xi}(D)N_{a+\xi}(E)/(e\xi)$ by marking a site of the union and paying for the number of possible intersection sites. Spending total width one equally over $k$ nested brackets costs at most $4^k k!$ times the product of norms at the starting weight.

Take $M\ge1$ bounding $N_{b_0+4}(L(u))$. In degree $j$ of the logarithm there are at most $2^{j-1}$ ordered-integral products with coefficients and simplex volumes at most one in magnitude. Each word may be replaced by its nested commutator divided by $j$ in the homogeneous Lie polynomial (the primitive-word identity, or the direct coproduct argument in #268). Thus at weight $b_0+3$ the coefficient is bounded by $M(8M)^{j-1}(j-1)!$. Take $c_0=1/(64M)$. At radius $2T$ the successive scalar majorants up to $m$ have ratio at most $1/4$. The absolute series norms of $Q_m$ and $Q_m'$ are at most $8TM/3$ and $16M/9$, respectively. Summing from degree three gives the first estimate of (3).

For the second estimate use
$$
 B'B^{-1}=U_z'U_z^{-1}-
 \operatorname{Ad}_{U_z}\sum_{k\ge0}
 \frac{\operatorname{ad}_{-Q_m}^k Q_m'}{(k+1)!}.
$$
Here $\operatorname{Ad}_U A=UAU^{-1}$. The first term is the integral of $L(u)$ conjugated by the remaining part of the evolution. Conjugations by partial propagators have ordered volumes $1/k!$ in their $k$-bracket expansions. With one width per such series their absolute majorants are geometric when $8TM<1$ and $4\|Q_m\|_{b_0+3,2T}<1$, where the second subscript denotes absolute series summation. There is enough width for the nested exponential and outer conjugation. The series for $B'B^{-1}$ is therefore bounded uniformly at $2T$ at weight $b_0$. Its degrees below $m$ vanish as whole operators by formal matching. Discard these zero operators before estimating the remaining series at $T$ to obtain (3). The right derivative of $W$ is $iH_0+\operatorname{Ad}_{e^{izH_0}}(U_z'U_z^{-1})$. The same argument at a small fixed radius works here without any truncation. Its first two degrees vanish since $U_z=e^{-izH_0}+O(z^3)$ in formal series, proving (4). These are local estimates, without a global small-norm logarithm assumption.

In particular for any observable $D$ on $k$ sites,
$$
 \|\mathcal U D-e^{iTH_*}D e^{-iTH_*}\|\le C k T e^{-c_1/T}\|D\| . \tag{5}
$$
Indeed conjugate the difference by $e^{-iTH_*}$ on the left and its adjoint on the right to reduce the norm to $\|B(T)^\dagger D B(T)-D\|$. Differentiate this conjugation. Only terms meeting the original support of $D$ contribute to the commutator with $B'B^{-1}$, and the surrounding factors are unitary for real $z$. Take $c_1=c_0\log 2$ with the floor absorbed into the constant.
## 4. Relaxation in the rotating frame

For a Pauli expansion $D=\sum_P d_P P$, let $|P|$ count its nonidentity sites, and use the seminorm
$$
 f_u(D)=\sum_{P\ne I}|d_P|e^{u|P|}.
$$
It ignores additive scalars, as do all expectation differences. For a $b$-site observable, $f_a(D)\le 2^b e^{ab}\|D\|$ by Cauchy–Schwarz on the Pauli basis with normalized trace.

**Loss per sweep.** Call an update active on a word if the center is nonidentity or the star includes a transverse $X$ or $Y$. Other updates fix the word. For an active update the total absolute outgoing weight divided by incoming weight is at most $1-p(1-\kappa)$ for $a\le u\le\log 2$, by (1) and cancellation of repeated $Z$ letters. This bound may include identity output. Each path through the sweep starting at a word of size $k$ encounters at least $k/s$ active updates. Indeed each initial occupied site either persists until its own update or is altered by a preceding active update covering it. One update covers at most $s$ such sites. Normalize the outgoing absolute weights at active updates by the upper bound on their sum and leave the other updates deterministic. The resulting path weights sum to at most one. Restoring the factors gives
$$
 f_u(KD)\le f_{u-2\delta p}(D). \tag{6}
$$
If a path terminates at identity it may be discarded. In applying this reasoning to one initial nonidentity word, the original scalar part of an observable cannot contribute to a nonscalar output.

**Growth due to driving.** Define $\mathcal S D=e^{iTH_0}D e^{-iTH_0}$, $\mathcal W D=W(T)^\dagger D W(T)$, so $\mathcal U=\mathcal W\mathcal S$. Put $D_j=\mathcal S^{-j} F^j A$. Covariance of the contacts gives
$$
 D_{j+1}=(\mathcal S^{-(j+1)}\mathcal W\mathcal S^{j+1})K D_j .
$$
The adjoint inside parentheses is generated, traversing the path (4) in reverse order on observables, by terms conjugated with a free rotation of arbitrary duration. An operator on $X$ can grow only to $\bigcup_{i\in X}S_i$ under that rotation. All diagonal terms commute so those missing $X$ cancel before any enlargement. The new support has at most $s|X|$ sites. The sum of absolute Pauli coefficients of an operator on $k$ sites is at most $2^k$ times its norm. Thus for $u\le\log2$ the rotated path generator's absolute Pauli coefficients $l_P$ obey
$$
 \sup_i \sum_{P:\,i\in{\rm supp}(P)} |l_P| e^{u|P|}
 \le s N_{s\log4}(W'(z)W(z)^{-1})\le C z^2 .
$$
For a fixed marked site, each original support causing this contribution must contain one of the at most $s$ sites of its star. This explains the factor $s$ and the uniformity in $j$.

A commutator with this generator obeys an upper norm derivative bound $2C z^2\partial_u f_u$ along the observable path: each incoming word contributes at most its size times the marked-site strength and the Pauli product has coefficient of modulus one. Identity inputs do not contribute. Integrating along a decreasing weight from $a+C' T^3$ to $a$ bounds the final $f_a$ by the initial $f_{a+C'T^3}$, uniformly over all free rotation times. For sufficiently small $T$ take $a+C'T^3\le\log2$ and $C'T^3\le\delta p$. Combining with (6),
$$
 f_a(D_{j+1})\le f_{a-\delta p}(D_j)\le e^{-\delta p} f_a(D_j). \tag{7}
$$
Unitarity of the removed free rotation suffices to convert this to expectation differences, whose absolute values are bounded by $2f_a(D_j)$. A finite-dimensional channel has a fixed density matrix by Cesàro averaging. Equation (7) on all finite supports proves uniqueness and relaxation, and propagation through the fractional cycle gives the periodic reduced state. At intermediate phases one uses the same finite-depth contacts or partial contacts and the short isolated evolution. For a fixed initial observable the latter has exponentially summable support weights at small $T$ by the same marked-site derivative inequality with rate bounded by a constant on that short interval. Thus the local convergence also holds at fixed intermediate phases. The Gibbs estimate (2) is at the phase cut.

## 5. Controlling the stationary bias without a global trace-distance expansion

For any one site, the change of the joint Hamiltonian $H_*+H_{\rm bath}$ under $V_i$ is bounded in norm by $2sN_0(H_*-H_0)\le C T^2$. This follows from exact conservation for $H_0$ and cancellation of every correction missing the star. Only the finite bath cell undergoing that contact is needed. For two finite Hamiltonians separated by a bounded perturbation $\Delta$, their normalized Gibbs states have trace distance in trace norm at most $2\beta\|\Delta\|$. Differentiate the normalized exponential along the line segment. The derivative is an integral of $-\beta G^u(\Delta-\langle\Delta\rangle_G)G^{1-u}$ and the bound follows by Schatten Hölder. Unitary covariance of the Gibbs state, the thermal cell input and the mixture defining $K_i$ therefore imply
$$
 |\operatorname{tr}G_* (K_i-I)D|\le C p\beta T^2\|D\|. \tag{8}
$$

For an observable on $k$ sites, a sweep in Heisenberg order touches at most $C k$ relevant gates and increases its support to at most $C k$ sites: each layer has disjoint stars and $q$ is bounded. Telescope the product by applying one gate at a time to the observable and use (8) against the same initial $G_*$ at every term. This costs at most $C k p\beta T^2\|D\|$ by unital contractivity. Next split
$$
 (F-I)D=(\mathcal U-I)K D+(K-I)D .
$$
In the first term the $H_*$ evolution leaves $G_*$ stationary. By (5) the total one-step bias is at most
$$
 |\operatorname{tr} G_* (F-I)D|
 \le C k (p\beta T^2+T e^{-c_1/T})\|D\|. \tag{9}
$$

Apply (9) term by term to $F^j A=\mathcal S^j D_j$. Each nonidentity word $P$ in $D_j$ rotates to an operator of norm one on at most $s |P|$ sites. The scalar part drops out. Since $k\le C_a e^{ak}$, summing (9) over all $j$ costs at most
$$
 C (p\beta T^2+T e^{-c_1/T}) f_a(A)\sum_{j\ge0}e^{-\delta p j}
 \le C'(\beta T^2+(T/p)e^{-c_1/T}) f_a(A).
$$
The sum telescopes to the steady-state difference from $G_*$. Adding the direct relaxation estimate gives (2). The argument does not replace the Gibbs state by that of a volume-wide operator-norm approximation.

There is also a useful local detailed-balance interpretation. For tests $A,B$ supported in a fixed region, compare $\operatorname{tr}G_* A^\dagger K_i B$ with $\operatorname{tr}G_* (K_i A)^\dagger B$. In the full-swap term moving the Hermitian $V_i$ around the joint trace changes the joint Gibbs density by precisely the conjugation estimated for (8). Thus the difference is bounded by $C p\beta T^2\|A\|\|B\|$. The bound is zero when neither test meets the star. This controls each elementary balance defect for the truncated target. A driven period need not itself be reversible.

## 6. Nontrivial regime and scope

On a periodic chain take $H_0=J_z\sum_i Z_i Z_{i+1}$ with $J_z\ne0$. Then $m_i(c)=-\frac12\tanh(2\beta J_z)(c_-+c_+)$, so (1) holds with $\kappa=|\tanh(2\beta J_z)|$ at every fixed finite positive temperature. Take the first half in three pieces of relative lengths $1/4,1/2,1/4$, with Hamiltonians $H_0+V,H_0-V,H_0+V$ respectively. For instance $V=\sum_i(X_i+\tfrac13 Z_i+\tfrac15 X_i X_{i+1})$ is a bounded local perturbation per site and fails to commute with $H_0$. This example includes interactions in the mean, drive and bath coupling. The proof uses no reduction to a quadratic Hamiltonian. In higher dimensions the explicit polynomial test (1) also holds for sufficiently small $\beta$ at bounded degree and bounded local strengths by continuity with uniform finite neighborhood size.

Zero coupling gives $p=0$ and no such relaxation result. Low temperature may require extremely small periods. Detuned bath energies need not preserve the intended Gibbs law. A static reservoir with long memory, unrestricted couplings, a sampling protocol with only boundary contacts, and proof of eventual heating of an isolated interacting system are outside the result. The assumptions here are sufficient conditions on the actual contact mechanism rather than a derivation for arbitrary baths.

For high-frequency and Floquet–Gibbs context see [Kuwahara, Mori and Saito](https://arxiv.org/abs/1508.05797), [Shirai, Mori and Miyashita](https://arxiv.org/abs/1410.0464), [Shirai et al.](https://arxiv.org/abs/1511.06864) and [Mori](https://arxiv.org/abs/2203.16358). For collision thermalization compare [Arısoy, Campbell and Müstecaplıoğlu](https://arxiv.org/abs/1910.09179). For mixing conditions on Gibbs samplers see [Rouzé and França](https://arxiv.org/abs/2610.03578). The estimate concerns a particular resonant, finite-amplitude repeated interaction with explicit frequency dependence.
