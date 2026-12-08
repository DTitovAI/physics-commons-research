# A de Sitter obstruction to state-dependent stochastic reduction

Denis Titov (DTitovAI), Independent researcher · 8 December 2026  
[PC-1818](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1818) · [Sources, scope and checks](README.md)

## 1. Statement of the obstruction

This answers the **no-go alternative** under explicit assumptions. Work on four-dimensional global de Sitter space $M$ of any radius, in the interaction picture of the ordinary field dynamics. Let $G=SO_0(1,4)$ act strongly continuously by unitaries $U$ on a separable Hilbert space $\mathcal H$. Assume an invariant unit vector $\Omega$ with $\mathcal H^G=\mathbb C\Omega$. For every sufficiently small lab region used below, $\Omega$ is cyclic for the local algebra of bounded operators. Section 6 gives an ordinary free-field example. No spectrum of an everywhere timelike translation is used.

For a unit vector $\psi$ put $P_\psi=|\psi\rangle\langle\psi|$, $Q_\psi=I-P_\psi$. We study stochastic changes of the **ray**. For a random outgoing ray $\Psi$ the quantity
$$
 \mathbb E\,\operatorname{Tr}(Q_\psi P_\Psi)=
 \mathbb E(1-|\langle\psi,\Psi\rangle|^2)
$$
measures departure from the initial ray. Consider a local infinitesimal law with the following properties.

1. **Positive normal response.** There is a real-linear map of scalar test functions
$$
 B_\psi:C_c^\infty(M,\mathbb R)\longrightarrow
 \mathfrak S_1(Q_\psi\mathcal H)_{\rm sa},\qquad
 f\ge0\ \Longrightarrow\ B_\psi(f)\ge0 .
$$
Here $\mathfrak S_1$ denotes trace class. Write $q_\psi(f)=\operatorname{Tr}B_\psi(f)$. This is the orthogonal block of the mean transition rate at a fixed input, tested with spacetime weight $f$. Only the **test weight** is linear. There is no assumption that $B_\psi$ is linear, affine or given by a fixed operation in $P_\psi$. In particular different input rays can select different collapse operators. There is no trace-class assumption on a pointwise rate or on the coherent drift. Section 2 makes the rate interpretation precise.
2. **Scalar covariance at the vacuum.** For $g\in G$,
$$
 B_\Omega(f\circ g^{-1})=U(g)B_\Omega(f)U(g)^\dagger . \tag{1}
$$
A covariant scalar rate law obeys this since the input is invariant. At the vacuum there is no additional argument such as a specified time direction, a chosen initial surface or a history of marks. This condition concerns the law averaged over any intrinsic marks. Vacuum stability is **not assumed**.
3. **Spacelike selective consistency.** Cover $M$ by small open cells $D$. For each $D$ choose a nonempty open laboratory $O$ spacelike to $D$. For local filter outcomes $K\in\mathcal A(O)$, $\|K\|\le1$, define
$$
 p=\|K\Omega\|^2>0,\qquad \phi=K\Omega/\sqrt p .
$$
Assume the resulting $\phi$ are dense among the admitted rays and that the following order test holds on $f\ge0$ supported in $D$.
$$
 p\,q_\phi(f)=
 \operatorname{Tr}\!\left[Q_\phi K B_\Omega(f) K^\dagger Q_\phi\right]. \tag{2}
$$
This is one joint-probability test to first order, derived below from consistency of the two spacelike orderings with a subsequent readout. It is stronger than equality of unconditioned distant marginals. If all local contractions are available, density follows by cyclicity and rescaling. The rates must be defined on the prepared rays. One may instead specify a smaller dense family of allowed filters.
4. **Regularity in the preparation.** For each such $f$ and each admitted ray $\psi$, there are prepared rays $\phi_n\to\psi$ in projective norm with $q_\psi(f)\le\liminf_n q_{\phi_n}(f)$. In particular, lower semicontinuity suffices. A stronger preparation topology can be used if the filter density also holds in that topology.

**Theorem 1.** Under 1–4, $B_\psi(f)=0$ for every admitted input and every test weight. In particular a Markov jump or diffusion law of the kind in Section 2 cannot have a nonzero stochastic localization rate. The conclusion allows a deterministic drift. It also allows random phases and marks with no change of ray.

The two main steps are different. Covariance of a *smeared positive transition rate* and noncompact isotropy force vanishing vacuum loss. A selective spacelike test transfers that zero to other preparations without a state-independent Kraus family. Neither the stability of a curved-space ground state nor a preparation-independent completely positive map is inserted into the argument.

## 2. Meaning of the rate and of the order test

For a small update of strength or duration $h$, at a fixed input ray, the orthogonal block in question is
$$
 h^{-1}Q_\psi\,\mathbb E_\psi[P_{\Psi_h}]\,Q_\psi .
$$
One can take this limit for a local clock with weight $f$, or integrate the infinitesimal rates over surface elements and then through a foliation, always **holding the test input fixed**. In the latter formulation the integrated response at the vacuum must be independent of the foliation as in (1). It is enough that the positive rates add as measures in the spacetime weight and are locally finite in trace. These are assumptions on a class of dynamics, not consequences of causality alone.

For example a state-dependent jump kernel of intensity $\nu_\psi(dx,d\zeta)$ into rays $\zeta$ has
$$
 B_\psi(f)=\int f(x)\,Q_\psi P_\zeta Q_\psi\,\nu_\psi(dx,d\zeta).
 \tag{3}
$$
For a diffusion of normalized vectors with conditionally independent local Wiener increments and vector noise coefficients $v_j(x,\psi)$, the corresponding contribution is
$$
 \int_M f(x)\sum_j
 |Q_\psi v_j(x,\psi)\rangle\langle Q_\psi v_j(x,\psi)|\,d{\rm vol}(x).
 \tag{4}
$$
The coefficients can depend on the entire state. More generally (4) may be specified by its positive covariance measure. In a surface parameterization use the appropriate lapse and volume factors. Formula (4) follows by the Itô product rule. Terms with one factor of the initial vector, including any norm-restoring drift, drop out on double projection. Formula (3) follows by conditioning on the jump. The two contributions add for jump diffusions. Independent increments in disjoint cells are sufficient for such a local rate description. A spacetime bilinear noise kernel requiring two spacetime arguments need not have it.

To obtain (2), take a bounded filter with success operator $K$ and complete it by $(I-K^\dagger K)^{1/2}$. Use the usual Born probabilities and conditional preparation for this intervention. In the order with the filter first, the joint probability of success and a subsequent yes on $Q_\phi$ has first-order coefficient $p q_\phi$. The update sees the success ray and no additional data about the lab. In the order with the update first, the same unnormalized probability is
$$
 \mathbb E_\Omega\,\operatorname{Tr}
 (Q_\phi K P_{\Psi_h}K^\dagger Q_\phi).
$$
Since $Q_\phi K P_\Omega=0$, inserting $Q_\Omega$ on both sides of $P_{\Psi_h}$ leaves this expression unchanged, **before taking any rate limit**. Thus equality of these joint predictions gives (2), also after linear smearing of local rates. The joint coefficient may use a tomographically complete family of later tests yielding the same normal-state functional. In that formulation assume agreement on the posterior mean densities to first order, or agreement of the finite-update densities before taking rates. Equality on a few local observables alone would not justify the projection test. We do not presume that an exact global ray projector can be implemented inside the spacelike lab.

This only requires the selective consistency condition with the vacuum as input to the two-operation experiment. The prediction rule for a selected branch must be the rule for that prepared state. A model with nonstandard interventions or extra branch memory needs its own analysis.

## 3. Noncompact isotropy kills the vacuum transition measure

We give the argument for smeared rates since a covariant density at a *named* point cannot be assumed for a measure known only up to null sets.

**Boost lemma.** No nonzero positive trace-class operator on $\Omega^\perp$ commutes with every boost of a fixed one-parameter group in the stabilizer $H=SO_0(1,3)$ of $o=(0,0,0,0,R)$, where $R$ is the de Sitter radius. Indeed choose boosts in the $(0,1)$ plane. A nonzero positive compact operator commuting with that group has a nonzero finite-dimensional positive-eigenvalue space invariant under the group. Commuting unitaries there have a common eigenvector $\xi$, with the boosts $a_t$ acting by a phase.

For completeness, if $a_t n a_{-t}\to1$ at either end of the parameter line, then
$$
 \|(U(n)-I)\xi\|=\|(U(a_t n a_{-t})-I)\xi\|\longrightarrow0 .
$$
In the real Lorentz Lie algebra let $K_j=E_{0j}+E_{j0}$ and $R_{1j}=E_{1j}-E_{j1}$, where $E$ are matrix units. For $j=2,3,4$ the two generators $K_j\pm R_{1j}$ have adjoint eigenvalues $\pm1$ under $K_1$. Their exponentials therefore fix $\xi$. These generators span $K_j,R_{1j}$ for $j>1$, and their brackets generate $K_1$ and the other spatial rotations. The closed stabilizer of $\xi$ is consequently all of the connected group $G$. This contradicts $\xi\perp\Omega$. The contracting-subgroup argument is closely related to [Borchers and Buchholz, Lemma 2.2](https://arxiv.org/pdf/gr-qc/9803036#page=3).

**Passage to isotropy.** The positive scalar functional $\mu(f)=\operatorname{Tr} B_\Omega(f)$ is a locally finite measure. Indeed on a compact set a smooth nonnegative cutoff equal to one bounds absolute functional values by a constant times $\|f\|_\infty$. By (1) and uniqueness of invariant measure on $G/H$ it is $a\,d{\rm vol}$ with $a\ge0$. One direct justification of uniqueness is to integrate compactly supported functions on $G$ first along the right $H$ fibers with Haar measure, then against the invariant quotient measure. This gives a left Haar measure on $G$, unique up to scale. Local sections and a partition of unity recover arbitrary compactly supported test functions on the quotient in this way.

Suppose $a>0$. In a countable orthonormal basis of $\Omega^\perp$, the diagonal matrix elements are measures bounded by $\mu$, and polarization gives absolutely continuous off-diagonal elements. Take their Radon–Nikodym densities with respect to $\mu$. Off one null set all finite principal submatrices are positive by testing rational complex vectors. Their diagonal sums increase to one almost everywhere by monotone convergence and the definition of trace. The matrix therefore gives a positive trace-one operator $A(x)$. Indeed the finite forms are bounded by their traces, and the positive bounded limit form has finite trace. Finite compressions converge in trace norm, giving measurability and
$$
 B_\Omega(f)=\int f(x) A(x)\,d\mu(x).
$$
For each fixed $g$, $A(gx)=U(g)A(x)U(g)^\dagger$ almost everywhere. Lift this to $G$ by putting
$$
 C(s)=U(s)^\dagger A(so) U(s).
$$
Quotient null sets pull back to Haar-null sets by the same local integration formula. For every fixed $g$, $C(gs)=C(s)$ for almost every $s$. Fubini on the two group variables followed by $(g,s)\mapsto(gs,s)$ gives $C(t)=C(s)$ for almost every pair $(t,s)$. Thus $C$ equals one operator $C_0$ almost everywhere. For every fixed $h\in H$ the definition gives $C(sh)=U(h)^\dagger C(s)U(h)$. Right translation preserves null sets, so $C_0$ commutes with each $U(h)$. It is a positive trace-one operator on $\Omega^\perp$, contrary to the boost lemma. Therefore $a=0$ and positivity gives $B_\Omega=0$.

## 4. Propagation to preparations and consequences for the law

For $f\ge0$ supported inside one cell, (2) gives $q_\phi(f)=0$ for every successful preparation. There is no division by a limiting success probability. Each success probability is positive individually. Assumption 4 gives $0\le q_\psi(f)\le0$ on every admitted ray. A smooth nonnegative partition of unity subordinate to the cells gives the conclusion for any compactly supported nonnegative $f$. A positive trace-class operator with zero trace vanishes. Finally each real test is a difference of nonnegative tests, by using a sufficiently large compactly supported cutoff. This proves Theorem 1.

In (3) the trace integrand is $1-|\langle\psi,\zeta\rangle|^2$. In (4) it is $\sum_j\|Q_\psi v_j\|^2$. Each is nonnegative, so neither process can cancel loss due to the other. In particular for a bounded self-adjoint noise observable $L(x,\psi)$ with normalized diffusion coefficient
$$
 v(x,\psi)=(L(x,\psi)-\langle\psi,L(x,\psi)\psi\rangle I)\psi ,
$$
the loss is its variance in the selected state. The rate theorem forces this variance to vanish almost everywhere for each fixed preparation. It does **not** force the operator to be a scalar on states at which that particular operator was never selected.

**Corollary for evolving inputs.** To make a statement about samples of a jump diffusion, impose the following regularity of its characteristics. With respect to one locally finite positive deterministic spacetime measure $\lambda$ (for example spacetime volume), suppose the sum of the two scalar losses has a jointly measurable nonnegative density $\ell(x,\psi)$, used also at the predictable input in the dynamics. Assume that for $\lambda$-almost every $x$ this version is lower semicontinuous in the input on the separable metric space of admitted rays. These assumptions are sufficient, not needed for the fixed-preparation theorem. The same conclusion holds directly if the zero rates have a common exceptional set for all inputs.

Choose a countable dense set of rays. Outside the union of their exceptional sets and the exceptional set for lower semicontinuity, $\ell$ vanishes first on this dense set and then everywhere. Thus a varying input cannot follow a state-dependent exceptional set. Without such a provision the fixed-state measure statement alone would not justify this substitution. The expected count of jumps with loss at least $1/n$ is zero locally, by the compensator bound by $n$ times the integrated loss. Taking the countable union excludes any ray-changing jump. The continuous noise on projectors has zero quadratic variation, since the diffusion coefficient on $P_\psi$ is $|v_j\rangle\langle\psi|+|\psi\rangle\langle v_j|$ for real independent drivers and the surviving parallel coefficient is purely imaginary by normalization. Thus, for a law with only these stochastic terms, no hidden random drift, and a well-posed deterministic remaining equation, the ray evolves deterministically given its initial state. This is incompatible with nontrivial stochastic localization.

## 5. Two quantitative checks on the hypotheses

**Selective ordering.** If the two sides of (2) differ by at most $\epsilon$ for a given filter and test, then
$$
 p q_\phi(f)\le q_\Omega(f)+\epsilon
$$
by positivity and contractivity of $Q_\phi K$. Under the vacuum hypotheses a nonzero loss on a prepared ray therefore produces an ordering discrepancy of precisely $p q_\phi(f)$. A small probability of preparation can hide a large conditional rate. The exact argument does not give a uniform approximate bound independent of $p$.

**Boost covariance.** There is also a sharp obstruction for a proposed *pointwise* normal vacuum loss $A\ge0$ on $\Omega^\perp$ with finite trace. For the boosts at that point,
$$
 \sup_{t\ge0}\|U(a_t)A U(a_t)^\dagger-A\|_1=2\operatorname{Tr} A .\tag{5}
$$
This claim is about a specified operator, without assigning a value of the smeared law on a null set.

To prove (5), act by boost conjugation on the Hilbert space of Hilbert–Schmidt operators on $\Omega^\perp$. There is no nonzero invariant $T$, since $T^\dagger T$ would contradict the boost lemma. Denote this strongly continuous unitary action by $V_t$ (continuity follows first on finite rank operators and then by approximation). The span of differences $T-V_sT$ is dense, as the orthogonal complement consists of invariant vectors. On these differences the mean over $[0,L]$ has norm at most $2|s|\|T\|_2/L$, and the means are contractions. Thus the means of $V_t A$ converge to zero in Hilbert–Schmidt norm. For a finite-rank projection $F$ with $\operatorname{Tr}(FA)>\operatorname{Tr} A-\epsilon$, there is a $t$ with $\operatorname{Tr}(F V_tA)<\epsilon$ by nonnegativity and this mean limit. Testing $A-V_tA$ against the contraction $2F-I$ gives at least $2\operatorname{Tr} A-4\epsilon$. The triangle inequality gives the reverse upper bound. This proves (5) in the supremum sense. It gives no uniform rapidity scale for a finite experimental range.

## 6. A standard-field realization of the spacetime hypotheses

Take global $dS_4$ with metric $dt^2-R^2\cosh^2(t/R)d\omega_3^2$, where $d\omega_3^2$ is the round metric. The compact constant-time spheres are Cauchy surfaces. In fact on any bounded time interval the speed of the spatial component of a causal curve parameterized by $t$ is bounded, so an inextendible curve cannot end at finite $t$. Small open cells have spacelike partner labs, by choosing separate points of one such sphere and shrinking their neighborhoods.

Consider the real free Klein–Gordon field of mass $m$ with $mR>3/2$ in its de Sitter invariant Euclidean (Bunch–Davies) Fock representation. This is the principal-series free field of [Bros and Moschella, Section 5](https://arxiv.org/pdf/gr-qc/9511019#page=35). The representation is separable, covariant and vacuum preserving. The local cyclicity used here is [their Proposition 5.4](https://arxiv.org/pdf/gr-qc/9511019#page=40). Equivalently the bounded local Weyl algebra suffices. Products of smeared free fields acting on the vacuum can be approximated in norm by mixed finite differences of products of their local Weyl unitaries acting on the vacuum. These derivatives exist by the coherent-vector expansion for the free field.

For clarity, uniqueness of the fixed vector in this example can also be seen without a timelike spectral condition. An invariant one-particle vector paired with the one-particle vectors $\varphi(f)\Omega$ defines an invariant distribution on test functions. Relative to the invariant volume its scalar distributional derivative along every group generator vanishes, by differentiating the test action and using zero divergence. These generators span each tangent space, so smooth local linear combinations give all coordinate directions. A scalar distribution with all first derivatives zero is locally constant and hence constant here. The Klein–Gordon equation on the tests then forces that constant to vanish since $m^2>0$. The one-particle vectors from smeared fields are total. There is therefore no nonzero invariant one-particle vector.

The contraction argument of Section 3 now excludes any nonzero positive trace-class operator on the one-particle space commuting with the boosts, since that argument only needs the absence of fixed vectors on the space in question. A nonzero invariant vector in any sector of particle number $n\ge1$ would yield just such an operator by tracing its rank-one density over $n-1$ particles in the tensor product realization. Since the Fock action preserves each sector, only the vacuum sector remains. This checks the representation hypotheses for every $R>0$ in the specified mass range. Conditions 1–4 on a *proposed dynamics* are still required. They are not inferred from the choice of field.

## 7. Interpretation and limits

[The source discussion, Section 6.3](https://arxiv.org/html/2608.26474v1#S6.SS3), identifies the problems with applying [Myrvold's flat-space argument](https://arxiv.org/abs/1709.03219) when the operator family changes with the state and when the vacuum and translation spectrum are unavailable. Here a curved spacetime with enough symmetry is chosen. The rate test uses positivity only at each individual state. The link between different states is a specified selective experiment. There is no inference from mere equality of remote marginal statistics to (2). The argument would also apply to some linear models, but it does not first reduce a nonlinear model to one of them.

This resolves the conditional no-go branch **for the stated class**. There is no construction of a stochastic dynamics and no renormalized stress-energy estimate. Finite normal orthogonal loss is a separate hypothesis, neither a claim about ultraviolet renormalization nor a deduction from bounded energy. Models on less symmetric backgrounds, laws using a time direction at the vacuum, history-dependent laws, singular nonnormal transitions, models rejecting the selective preparation rule and models with additional degrees of freedom need not meet these hypotheses. In particular the theorem does not exclude every operationally no-signaling model.

[Sources and finite checks](README.md)
