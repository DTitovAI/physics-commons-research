# Exponential thermal memory with fixed interactions and identical baths at every site

**PC-12686 | Denis Titov | Partial result**

## 1. Statement and quantifiers

For every fixed finite $\beta>0$ there are finite-range noncommuting spin systems of $n$ sites, local dimension 16, with a single size-independent list of norm-one Hermitian couplings used at **every** site, for which:

* the joint commutant of the couplings and the Hamiltonian is scalar, and all active coupling frequencies are in a fixed compact interval;
* Gibbs correlations of bounded-size local probes and the error on a fixed-size marginal on cutting distant bonds decay exponentially with distance. Global conditional mutual information has exponential buffer decay with the usual boundary factor;
* a primitive exact Davies generator and a primitive exponentially quasilocal KMS-symmetric generator built below both have worst-case trace-distance mixing time at least $c_\beta 4^n$ at threshold $1/4$. A fixed-size probe retains a constant signal on that timescale.

One may take an open chain, or follow a nearest-neighbor Hamiltonian path through a rectangular lattice in any fixed dimension, including $D\ge2$. Take $n\ge2$. All couplings and interactions come from fixed finite lists. There is no size-dependent weak symmetry breaker. The claim concerns the **global** irreducibility in the question. The bath at one site by itself preserves a charge there. The example excludes criteria satisfied by these states, including the stated package of static properties. Finding positive criteria with a more restrictive equilibrium hypothesis or a quantitatively rich bath is a separate problem.

## 2. Model and exact algebra

Label sites in path order. Each has charge bits $L_i,R_i,S_i$ and a neutral qubit $b_i$. Use $n_a=|1\rangle\langle1|_a$, $N_i=n_{L_i}+n_{R_i}+n_{S_i}$. With Pauli operators without subscripts for species acting on the neutral qubits, take
$$
 H_c=X_{L_1}+\sum_{i<n} (|110\rangle\langle001|+|001\rangle\langle110|)_{R_i,S_i,L_{i+1}},
 \qquad H_f=X_1+\frac12\sum_{i<n}(X_i X_{i+1}+Y_i Y_{i+1}),\qquad H=H_c+H_f.
$$
The charge blocks are disjoint. The neutral part is genuinely noncommuting. At order $k-1$ the iterated commutator of $H$ with $Z_1$ reaches site $k$ with nonzero coefficient. At this shortest order the successive edges must be used in order. Starting with the $XX$ term, the next term must use $YY$, then $XX$, and so on. Each step has a nonzero commutator on the last site. The other starting choice leaves a different Pauli on site 1. This also rules out a uniformly local commuting decomposition, which could never propagate a probe beyond the union of terms touching it. Use the endpoints of a long excursion for the same argument on growing boxes.

On three bits let $\mathcal B$ consist of all eight word projectors, and for each unordered pair $s,t$ of different words of equal weight take $|s\rangle\langle t|+|t\rangle\langle s|$ and $i(|s\rangle\langle t|-|t\rangle\langle s|)$. There are $r=20$ operators. Use exactly
$$
 A_{i,B}=B_i\otimes Z_i,\qquad B\in\mathcal B.
$$
The same channel list and spectral data occur at both ends and in the bulk. Although $H$ splits into tracks, the bare noise acts jointly on them. Summing the diagonal operators gives $Z_i$, so products give $B_i$ as well. Their joint commutant consists of diagonal functions of the counts $k_i\in\{0,1,2,3\}$ and the neutral bit values.

Commuting also with $H$ makes such a function constant on its transition graph. The neutral moves are adjacent swaps and a first-bit flip, which connect all words. In the count graph one can remove a unit at site 1, or replace one unit at site $i$ by two at $i-1$ whenever $k_{i-1}\le1$. Indeed representatives with the required bits can always be selected within the weight classes. To clear a prefix, first clear the prefix shorter by one, transfer a unit from the last site to its now empty predecessor, clear the shorter prefix again, and repeat. This induction proves connectivity. None of the relevant off-diagonal matrix elements cancels. Hence the joint commutant is scalar.

**Bandwidth.** Use $[H,A_\omega]=-\omega A_\omega$. The charge operator at one site touches at most two disjoint charge blocks, each of norm one, so its frequencies have modulus at most 4. Write $\gamma_{2j-1}=Z_1\cdots Z_{j-1}X_j$ and $\gamma_{2j}=Z_1\cdots Z_{j-1}Y_j$. The neutral Hamiltonian is $\gamma_1$ plus nearest-site Majorana bilinears with coefficients of modulus $1/2$, at most two per Majorana. The span of linears and distinct bilinears contains every $Z_i$ and is invariant under its commutator with $H_f$. A bilinear term acts only where one index is shared. A linear term takes a distinct linear to a bilinear and a bilinear containing its index to a linear. In the orthonormal normalized-trace monomial basis each column has absolute sum at most $4+2=6$ and the matrix is Hermitian. Thus $|\omega|\le10$ for every channel of the combined model. This statement would not follow merely from the range of $H$.

## 3. A slow direction and uniqueness

Put
$$
 Q=\sum_i2^{i-1}N_i,\qquad F=Q-n_{L_1},\qquad \rho=e^{-\beta H}/\operatorname{Tr} e^{-\beta H}.
$$
A carry preserves $Q$ because $2\cdot 2^{i-1}=2^i$. Removing $n_{L_1}$ makes $[H,F]=0$. Every bare channel preserves $Q$. Thus $[F,A_{i,B}]=0$ for $i>1$ and has norm at most 2 otherwise. In the Gibbs state $R_n$ is an independent fair bit. Consequently
$$
 V=\operatorname{Var}_\rho(F)\ge 4^{n-1}/4,\qquad
 \|F-\langle F\rangle_\rho\|\le 3(2^n-1).
$$

Here is a useful irreducibility check common to both generators. An operator commuting with all $A_{i,B,\omega}$ belongs to a star algebra invariant under the Hamiltonian flow. Each of its frequency components $U$ belongs to that same algebra. Then $U^\dagger U$ and $UU^\dagger$ commute with $H$ and the bare channels, so are scalar. A nonzero $U$ is proportional to a unitary. A unitary cannot translate the spectrum of a finite Hermitian matrix by a nonzero constant, by taking traces. Thus $U$ has frequency zero and is scalar. This proves that the frequency-resolved commutant is trivial, without assuming that the bare noise alone generates the full matrix algebra.

For any stationary faithful state of a Lindblad generator $\mathcal L$ in the observable picture, expansion of $\mathcal L(X^\dagger X)$ gives
$$
 -\operatorname{Re}\operatorname{Tr}\rho X^\dagger\mathcal L(X)
 =\tfrac12\sum_j\|[L_j,X]\|_{2,\rho}^2,\qquad
 \|T\|_{2,\rho}^2=\operatorname{Tr}\rho T^\dagger T.
 \tag{1}
$$
Integrals of jumps are allowed. In particular fixed observables commute with the jumps. For $X$ commuting with $\rho$, the left side is the same with the KMS inner product $\langle X,Y\rangle_K=\operatorname{Tr}\rho^{1/2}X^\dagger\rho^{1/2}Y$.

## 4. Exact Davies dynamics

Use the jumps $\sqrt{g(\omega)} A_{i,B,\omega}$ with $g(\omega)=(1+e^{-\beta\omega})^{-1}$, and zero Lamb shift. The two-sided rate is bounded below on $[-10,10]$ and $g(-\omega)=e^{-\beta\omega}g(\omega)$. Pairing opposite frequencies using $\rho A_\omega=e^{\beta\omega}A_\omega\rho$ gives stationarity and self-adjointness of the dissipator for the $\operatorname{Tr}\rho X^\dagger Y$ inner product. The anticommutator coefficients commute with $\rho$. Equation (1) and the commutant check give primitivity. We work in the interaction picture. Adding $i[H,\cdot]$ preserves trace-distance mixing times by covariance.

Since $[H,F]=0$, the commutators of $F$ with different frequencies are orthogonal in this norm. Therefore
$$
 \mathcal E(F)\le\tfrac12\sum_B\|[F,A_{1,B}]\|_{2,\rho}^2\le 2r .
 \tag{2}
$$
There is no count of distinct Bohr frequencies in this estimate. In particular exponentially dense level spacings cannot cancel the conclusion.

## 5. A quasilocal KMS realization

Here is a concrete filter and drift so the claim does not depend on a choice of secular approximation. Write $\tau_t(A)=e^{itH}Ae^{-itH}$ and integrate in $t$ against a standard normal probability measure $\nu$. For each channel use
$$
 L_t=\sum_\omega e^{-\omega^2+\beta\omega/4}e^{-it\omega} A_\omega,\qquad
 D_A=\int L_t^\dagger L_t\,d\nu(t),\qquad
 G_A=-f(\operatorname{ad}_H)D_A,\qquad f(s)=(1+e^{\beta s/2})^{-1}.
$$
Sum the generators
$$
 \mathcal L_A(X)=\int L_t^\dagger X L_t\,d\nu(t)+G_A^\dagger X+XG_A .
$$
The positive rate matrix for one channel on its distinct frequencies is the Gram matrix of the filtered phases in $L^2(\nu)$. Its diagonal $e^{-2\omega^2+\beta\omega/2}$ has detailed balance and fixed positive lower and upper bounds on the active interval. The filters are independent of system size. This uses a bound on the **rate function** at each frequency, with no lower bound on the smallest eigenvalue of a matrix of translated phases. Equation (2) already gives the obstruction for diagonal Davies rates.

Since $f(s)+f(-s)=1$, $G_A+G_A^\dagger=-D_A$. The generator is unital in Lindblad form with the anti-Hermitian drift included. The identity $L_t\rho^{1/2}=\rho^{1/2}L_t^\dagger$ follows by pairing opposite frequencies. In an energy basis,
$$
 (G_A)_{ab}=-\frac{\sqrt{\rho_a}}{\sqrt{\rho_a}+\sqrt{\rho_b}}(D_A)_{ab}.
$$
Thus $G_A\rho^{1/2}=\rho^{1/2}G_A^\dagger$ as well. By cyclicity both parts are KMS self-adjoint and $\rho$ is stationary. A fixed observable commutes with $L_t$ for almost every $t$ by (1), hence for all $t$ by continuity. Independence of finitely many distinct exponentials gives commutation with every $A_\omega$, proving primitivity.

**Locality details.** At $t=0$ the jump is a real-time integral of $\tau_u(A)$ against the Fourier transform of a shifted Gaussian, with absolute value bounded by $C_\beta e^{-u^2/4}$. In particular $\sup_t\|L_t\|\le C_\beta$. The Lieb-Robinson bound for bounded finite-range interactions gives approximation of an evolved local operator by its ball conditional expectation at radius $d$, with error bounded by a constant times $\min(1,e^{v|u+t|-\mu d})$ (one can decrease $\mu$ to sum the exterior). Integrating gives exponentially localized $D_A$. The same argument applies to $[H,D_A]$ by replacing $A$ in one factor by $[H,A]$, uniformly local and bounded. For a direct check of the drift use $f(s)=(1-\tanh(as))/2$, $a=\beta/4$, and
$$
 \tanh(as)=a^{-1}\int_0^\infty \frac{\sin(ts)}{\sinh(\pi t/(2a))}\,dt .
$$
This identity follows by the geometric expansion of the reciprocal sinh and the partial fractions of tanh. For $0<t<1$ write the sine acting on $D_A$ as the integral of the cosine acting on $[H,D_A]$, gaining a factor $t$. For $t\ge1$ use the LR estimate up to a sufficiently small constant times $d$, then the exponential tail of $1/\sinh$. In applying LR to an exponentially localized operator, truncate it first at $d/2$ and absorb polynomial volumes into the exponential. This proves exponential localization of $G_A$. For the completely positive part the same truncated jumps give exponential error even in completely bounded norm by the two-factor product bound and Gaussian integration. Thus this generator is quasilocal in the ambient lattice.

Again $F$ commutes with all jumps away from site 1. At that site the same integral filter applied to $[F,A]$ bounds $\|[F,L_t]\|\le2C_\beta$ since $[H,F]=0$. By (1) the KMS energy satisfies $\mathcal E_K(F)\le 2r C_\beta^2$ independently of $n$.

## 6. Worst-case mixing, local signal and a finite-reservoir speed limit

For either self-adjoint dissipative evolution the spectral gap is at most $\mathcal E(F)/V\le C'_\beta 4^{-n}$ in its respective inner product. Normalize a Hermitian eigenobservable at the gap to operator norm one. It has Gibbs mean zero. Starting in a state achieving absolute expectation one gives trace distance at least $e^{-\mathrm{gap}\,t}/2$. This gives the claimed lower bound including the factor $\log 2$ in the numerator.

For a direct local witness set $Y=(F-\langle F\rangle_\rho)/2^{n-1}$, $O=n_{R_n}-1/2$, and initialize with $\rho(I+Y/6)$. This is positive and normalized since $\|Y\|\le6$. In either inner product $\langle Y,O\rangle=1/4$ and $\|O\|_2=1/2$. For the observable semigroup $T_t$, spectral calculus gives
$$
 \|(I-T_t)Y\|_2^2\le t\,\mathcal E(Y)\le t\,C''_\beta 4^{-n}.
$$
Both probes commute with $\rho$. Moving $T_t$ across the inner product, the deviation of the expectation of $O$ from its equilibrium value is at least $(1/4-\sqrt{tC''_\beta 4^{-n}}/2)/6$. In particular it is at least $1/48$ up to $4^n/(16C''_\beta)$. This local test is separate from the $1/4$ mixing threshold.

For a joint unitary model with arbitrary bath-only Hamiltonian and bounded interactions $A_{i,B}\otimes V_{i,B}$, $\|V_{1,B}\|\le v$, one also has $|d\langle F\rangle/dt|\le 2rv$. Start at the end of the spectrum farther from the Gibbs mean. The range of $F$ is $3(2^n-1)-1$. Before time $\mathrm{range}(F)/(8rv)$ the reduced state has trace distance greater than $1/4$ from Gibbs, by testing $F$ shifted and divided by its range. This speed limit does not assume that the joint model converges or that its stationary reduced state is exactly Gibbs. It makes no claim for unbounded field couplings.

## 7. Static properties

Here are details for the ordinary two-probe and marginal assertions to specify the strength of the counterexample. Fix a bound $k$ on the number of sites tested. Constants can depend on $k,\beta$. Distance can be taken in the lattice, since path distance is larger. For the neutral chain adjoin site 0 and replace $X_1$ by $X_0 X_1$. The enlarged Hamiltonian is quadratic in Jordan-Wigner Majoranas starting at site 0. It commutes with $X_0$. The two sectors have equal partition functions by the global spin parity, so for any probe $P$ off 0 its original expectation is the enlarged expectation of $(I+X_0)P$.

In the enlarged thermal state, odd Majorana products have zero mean. Even products of distinct Majoranas have mean a phase times the Pfaffian of the compressed antisymmetric covariance. Indeed orthogonally reducing the quadratic form to disjoint two-Majorana blocks gives independent thermal pairs and the Pfaffian rule by multilinearity on orthogonal arguments. In conventions $H=(i/4)\gamma^\top M\gamma$ with real skew $M$, the covariance off the diagonal is, up to sign or phase, the corresponding matrix function $\tanh(\beta iM/2)$. Its norm is at most $\kappa_\beta<1$ since $\|M\|$ is uniformly bounded. Its entries decay exponentially with path distance by uniform geometric polynomial approximation of tanh on a fixed real spectral interval (analytic in a surrounding ellipse) and bandedness. The same argument gives exponentially small change in entries whose endpoints are far from removed bonds, since low powers there agree. These bounds persist with any bonds cut.

For clarity, the following gap estimate handles noncontiguous probes. Separate two Pauli words $P,Q$ on the enlarged chain by an empty interval of $d$ sites with all of $P$ to the left. If both have odd spin-flip parity (number of $X,Y$), their product carries a Jordan-Wigner string of at least $2d$ Majoranas. The Pfaffian is bounded by $\kappa_\beta^d$ by squaring to a determinant. Mixed parity gives zero covariance. If both are even, the Majorana lists are confined to the respective hulls. Interpolate the two cross blocks of the joint covariance from zero to full strength. The norm is at most $\kappa_\beta$ by convexity. Each Pfaffian derivative is a signed minor of modulus at most one. The sum of absolute cross entries is $O_\beta(e^{-c_\beta d})$ by the one-dimensional geometric sum, uniformly in the lengths of the lists. This proves exponential factorization across the gap. For the original chain apply the same estimate to $(I+X_0)P$ and $Q$ and use the gap estimate for $X_0,Q$ with $\langle X_0\rangle=0$ in the enlarged state.

To compare two possibly interlaced probe sets, order their at most $2k$ sites, split into runs at changes of set label, and factor across each gap between runs. Apply the estimate also to each set separately. Pauli expansion costs a constant at fixed $k$. The charge state is a product of disjoint bounded blocks and has exact factorization across such gaps once the separation exceeds one. This proves the correlation assertion for the full system.

For marginal insensitivity, cut path bonds at distance at least $d$ from the probe and retain the original fields on their sites. A product of at most $k$ probe Paulis can first be factored over groups separated by gaps larger than $d/(4k)$ at exponential accuracy for both Hamiltonians. Each group has hull length at most $d/4$. Even words on a group correspond to a Majorana list in its hull and the term with $X_0$ has odd parity. For odd words only the term with $X_0$ contributes. If site 0 is farther than $d/4$ from this group the string bound makes both expectations exponentially small. Otherwise the full list including 0 lies within $d/2+O(1)$ of the probe. In all the short-list cases, interpolate the covariance matrices as above. There are $O((1+d)^2)$ entries, each changed exponentially little, hence the Pfaffian changes exponentially little. Bounded $d$ is absorbed into the constant. Charge factors are unaffected by distant cuts. Pauli duality now gives the trace-norm bound on the fixed marginal. This covers in particular comparing to the isolated open neighborhood with crossing interactions removed. No uniform assertion about arbitrary postselection is intended.

Finally for any full partition $A\sqcup B\sqcup C$ with a separating buffer, Theorem 1 of [Nishikawa and Kuwahara](https://arxiv.org/abs/2612.29166) applies to the fixed-range bounded-strength Hamiltonian and gives exponential decay of $I(A:C\mid B)$ with a boundary prefactor. This last observation uses that preprint separately. The dynamical, correlation and marginal proofs above do not depend on it.
