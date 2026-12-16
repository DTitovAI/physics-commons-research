# A bounded-region collapse obstruction from two-branch preparations

Denis Titov · Independent researcher

## 1. Scope

This is a proposed answer to the **no-go alternative** of [PC-316](https://openrsi.foundation/openrsi-physics/#commons/p/PC-316). The basic test concerns a single bounded spacetime deformation of a Cauchy surface, in the interaction picture relative to the standard field dynamics. The comparison is with ordinary evolution, including ordinary interactions. All outcomes or histories internal to the deformation may be correlated. We never compose two reduced dynamical maps. A claim about collapse requires that some such deformation can actually localize an input. We make no assumption about a law at infinity that cannot be detected in any bounded experiment.

Let $\mathcal H$ be a separable complex vacuum-sector Hilbert space. Use a unit vacuum vector $\Omega$ and an exterior von Neumann algebra $M\subset B(\mathcal H)$ of observables spacelike to the deformation. We need the following kinematic conditions.

* $M\Omega$ is dense.
* $M$ contains a **unital** copy of the two-by-two complex matrices.

For ordinary local relativistic theories the first is the Reeh–Schlieder property in the chosen sector, using any open spacelike separated test region. The second holds, for example, in a properly infinite local factor by the two equal orthogonal halves of its identity. These are explicit hypotheses. A spectrum condition by itself, without the other field or net assumptions, is not asserted to imply them. No factorization of the vacuum into subsystems is used.

Fix a common experimental context, including the preparation of any past memory. Each allowed pure input ray in a dense complex linear domain $\mathcal D$ containing $\Omega$ has a probability distribution of final normalized field states. Write $R_\psi$ for its barycenter for a unit representative. This is a positive trace-class operator of trace one. The distribution can arise from a state-dependent rule or a history-dependent trajectory. For a classical record event $C$, write $R_{\psi,C}$ for the unnormalized contribution of the event. It lies between zero and $R_\psi$. The average-output theorem does not need preparation constraints on individual events.

**Operational hypotheses.**

1. **Binary consistency.** Two preparations of the same density matrix, each mixing at most two pure inputs from $\mathcal D$, give the same averaged output. This includes changing the readout basis of a single purifying qubit when both steering experiments and ordinary branch substitution are available. Equivalently one can simply assume this test on the reduced input-output rule. In a theory with preparation memory it is an additional, testable condition. Equality of the statistics of measurements on the remote qubit alone would not give it.
2. **Exterior marginal.** For every allowed input and every $B\in M$, $\operatorname{Tr}(R_\psi B)=\langle\psi,B\psi\rangle$. There is no condition on a postselected marginal. This compares surfaces agreeing outside the deformed region. It is stronger than a prohibition on using a non-switchable noise source to send messages.
3. **Vacuum return.** $R_\Omega=|\Omega\rangle\langle\Omega|$ for this whole comparison. Section 5 and [tradeoff.md](tradeoff.md) treat nonzero error.

**Theorem 1.** Under these hypotheses every allowed pure input returns on the same ray almost surely. In particular an actual reduction of a macroscopic superposition in the same sector is impossible. If binary consistency also holds for the joint outputs for each record event, each such event has constant probability independent of the input. Even without vacuum return the consistent averaged rule, and each consistent event rule, extend to normal completely positive operations in the Heisenberg picture, with an exterior-intertwining dilation determined by their respective vacuum outputs up to purification.

This does not postulate a positive map on all entangled extensions, a state-independent choice of collapse operators, an infinitesimal rate, divisibility, a semigroup, Gaussian noise or a Markov process. The common context assumption is important. If different preparations necessarily encode different past information which affects the tested binary mixtures, the theorem specifies a failed hypothesis. Another route using only vacuum-first experiments is given in Section 6.

## 2. From two branches to a positive map

For $X\in B(\mathcal H)$ and $u\in\mathcal D$, set
$$
 f_X(u)=\|u\|^2\operatorname{Tr}(R_{u/\|u\|}X),\qquad f_X(0)=0 .
$$
The same sum of two positive operators of rank at most one is obtained from $u,v$ and from $(u+v)/\sqrt2,(u-v)/\sqrt2$. Use their squared norms as weights after division by the common total. By binary consistency
$$
 f_X(u+v)+f_X(u-v)=2 f_X(u)+2 f_X(v).
$$
Also $f_X(zu)=|z|^2 f_X(u)$ and $|f_X(u)|\le\|X\|\|u\|^2$. Polarization for self-adjoint $X$ gives a bounded Hermitian form on the dense domain. For example the real polarization is additive by the parallelogram identity and continuous by local boundedness, and invariance under multiplication by $i$ gives the complex form. Extend by continuity and then by complex linearity in $X$. This defines a positive unital linear map $\Phi$ on $B(\mathcal H)$ with quadratic forms $f_X$. Normality follows by testing bounded increasing nets of positive operators on the dense set and then by uniform boundedness on the whole space. The exterior test gives $\Phi(B)=B$ on $M$. The same construction for a consistent event gives a normal positive map $\Phi_C$ with $0\le\Phi_C\le\Phi$ in the positive-map order.

The mixture argument is in the spirit of [Simon, Bužek and Gisin](https://arxiv.org/abs/quant-ph/0102125). For a direct steering interpretation, purify the rank-two mixture as $u\otimes|0\rangle+v\otimes|1\rangle$, divided by its norm. Two choices of basis of the flag implement the two mixtures above. Deriving their equality by no-signalling requires that the branch law is the same as in the standalone preparation, and that those comparisons of averaged outputs are accessible. We do not infer this in a general memory theory.

## 3. Why one exterior matrix algebra suffices

We prove an estimate which includes the exact case. Suppose a positive unital $\Phi$ has
$$
 \sup_{B\in M,\ \|B\|\le1}\|\Phi(B)-B\|\le\delta,\qquad
 \eta=8(\sqrt{3\delta}+\delta).
$$
Then for all contractions $B\in M,X\in B(\mathcal H)$,
$$
 \|\Phi(BX)-B\Phi(X)\|,\quad\|\Phi(XB)-\Phi(X)B\|\le 10\eta.       \tag{1}
$$
The $\delta$ here is an operator norm test of the whole exterior unit ball. An expectation test over all input vectors and self-adjoint contractions with error $\delta_0$ gives $\delta\le2\delta_0$ by taking real and imaginary parts.

To see this let $J_B(X)=BX+XB$. For a self-adjoint $A$ the defect $D(A)=\Phi(A^2)-\Phi(A)^2$ is positive. Indeed approximate $A$ by a real sum over orthogonal spectral projections. Their images are positive and sum to one, so the image of the sum is a compression by the isometry with components the square roots of those images. Compression of the square dominates the square of the compression. For self-adjoint contractions $B\in M,X\in B(\mathcal H)$ one has $\|D(B)\|\le3\delta$ and $0\le D(X)\le I$. Test $D(B+tX)$ on unit vectors and use the scalar quadratic discriminant. The cross term has norm at most $2\sqrt{3\delta}$. Replacing $\Phi(B)$ by $B$ in the anticommutator adds at most $2\delta$. Splitting both arguments into real and imaginary parts gives
$$
                         \|[\Phi,J_B]\|\le\eta .
$$
For contractions $B,C\in M$, $\bigl[J_B,J_C\bigr] (X)=[B,C]X-X[B,C]$. Commuting this superoperator with $\Phi$ costs at most $8\eta$ since $\|J_B\|,\|J_C\|\le2$. Put $Z=[B,C]/2$. Adding the Jordan identity for $Z$ to the commutator identity and dividing by two gives $\|[\Phi,L_Z]\|\le5\eta/2$, where $L_Z$ means left multiplication.

Split $B$ into its even and odd parts under conjugation by a Pauli symmetry $U$. The odd part is $[U,UB_{\rm odd}]/2$. For the even part choose an anticommuting Pauli symmetry $V$. Split the even part again under $V$. Its $V$-odd component is a half commutator.

For the component $A$ commuting with both, $A=U(UA)$ with both factors odd under $V$. All components and factors are contractions, and commutator bounds for left multiplications add for products of contractions. The right bound follows by adjoints. In particular at $\delta=0$ we have
$$
                \Phi(BXC)=B\Phi(X)C \qquad(B,C\in M).             \tag{2}
$$
A fixed state on the exterior alone would give much less than (2). The point of using the matrix unit is to control arbitrary global observables $X$, including those not commuting with the exterior.

If $0\le\Psi\le\Phi$ and $\delta=0$, put $E=\Psi(I)$. For exterior projections $P$, $\Psi(P)\le P$ and $\Psi(I-P)\le I-P$ imply $\Psi(P)=PE=EP$. Hence $E\in M'$ and $\Psi(B)=BE$ on $M$. The positive unital map
$$
 X\longmapsto\Psi(X)+(I-E)^{1/2}X(I-E)^{1/2}
$$
fixes $M$. Apply (2) and subtract the second, manifestly bimodular term. Thus (2) also holds for every consistent event map.

## 4. Cyclic reconstruction

For any of these maps $\Psi$ write $\sigma=\Psi_*(|\Omega\rangle\langle\Omega|)$ and purify it as $\zeta\in\mathcal H\otimes\mathcal K$, with squared norm $\operatorname{Tr}\sigma$. On the dense linear space $M\Omega$ define
$$
 V B\Omega=(B\otimes I)\zeta .
$$
It is well defined and contractive because the squared norm on the right is $\langle\Omega,\Psi(B^*B)\Omega\rangle\le\|B\Omega\|^2$. Equality holds for the total map. The extension obeys $VB=(B\otimes I)V$. For each $X$, (2) gives
$$
 \langle B\Omega,\Psi(X)C\Omega\rangle
 =\operatorname{Tr}(\sigma B^*XC)
 =\langle VB\Omega,(X\otimes I)VC\Omega\rangle .
$$
Thus $\Psi(X)=V^*(X\otimes I)V$, proving complete positivity on the full vacuum-sector algebra. This argument uses only the cyclic vector and the exterior test. It does not require a tensor product decomposition of the field across spacelike separated regions.

For the total map vacuum return gives $\zeta=\Omega\otimes e$ with a fixed unit vector $e$. Then $V\psi=\psi\otimes e$ for all $\psi$. A positive mixture equal to a rank-one projection is supported on that ray almost surely, as follows by testing its complementary projection. For every consistent event $\sigma_C\le|\Omega\rangle\langle\Omega|$, so it is a scalar multiple of the vacuum state. Reconstruction gives the same multiple of the identity channel. This proves Theorem 1.

## 5. Imperfect exterior agreement

Put $q=1-\langle\Omega,R_\Omega\Omega\rangle$ and $\ell_\psi=1-\langle\psi,R_\psi\psi\rangle$. With the hypotheses of Section 2 and the approximate exterior test of Section 3 one has, for any unit $\psi$ and any $B\in M$ the following bound. Use $X=I-|\psi\rangle\langle\psi|$ in (1) twice to transfer $B$ from the input to the observable, paying $20\eta\|B\|^2$. Replacing the input vector by $B\Omega$ costs at most $\|\psi-B\Omega\|(1+\|B\Omega\|)$. For the vacuum output write its purification as $\Omega\otimes a+b$, with $b$ orthogonal to $\Omega\otimes\mathcal K$ and $\|b\|^2=q$. Bounding the projected norm by the triangle inequality gives
$$
 \ell_\psi\le 20\eta\|B\|^2+
 \|\psi-B\Omega\|(1+\|B\Omega\|)+
 \left(\|\psi-B\Omega\|+\|B\|\sqrt q\right)^2.                  \tag{3}
$$
Take $B$ approximating **one fixed** input first. Thus $\delta_j,q_j\to0$ force $\ell_{\psi,j}\to0$ for that input, even without any rate for remote preparation. The conclusion is uniform on norm-compact sets by a finite net, since the right side is continuous in the input for fixed $B$. Uniformity over all states would be false.

## 6. A route without ensemble consistency for remote preparations

Take a spacelike laboratory able to implement a successful branch $B\in M$ with $\|B\|\le1$ (completed by $(I-B^*B)^{1/2}$), acting by the usual quantum filter on whatever field state it receives. Use only those branches for which this assumption and a later comparison of field output probabilities are valid. Starting from the vacuum, let $p=\|B\Omega\|^2>0$ and $\psi=B\Omega/\sqrt p$. Compare the two possible orders of the laboratory and the bounded deformation. If the **joint** statistics of success and subsequent output tests agree, the final unnormalized field output for the success-first preparation equals
$$
                            p R^{B}= B R_\Omega B^*.
$$
Here $R^B$ denotes the actual output in that preparation history. This identity requires no linear rule for the deformation. It follows by evaluating in the order in which the laboratory is last. With vacuum return it yields $R^B=|\psi\rangle\langle\psi|$. With joint probability mismatch at most $\epsilon$ for the test $I-|\psi\rangle\langle\psi|$, one has
$$
         p(1-\langle\psi,R^B\psi\rangle)\le q\|B\|^2+\epsilon.
$$
Indeed $B^*(I-|\psi\rangle\langle\psi|)B$ kills the vacuum and is at most $\|B\|^2$ on its orthogonal complement. One can use a separating family of final tests for the exact identity. Access to the particular projection, or equivalent probability control, is needed for the quantitative version.

If all such contractions are available, the normalized preparations are dense by cyclicity and rescaling. Exact stability excludes a universal localization rule effective on an open set of rays for **every** such history. To extend to arbitrary histories on a dense set and then all inputs one needs preparation equivalence and continuity, or another transfer assumption. This distinction matters for history-dependent dynamics. Postselection here cannot be controlled at a distance and may have arbitrarily small success probability.
