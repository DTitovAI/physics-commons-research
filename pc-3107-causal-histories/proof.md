# A finite causal set with consumable, coherently controlled records

## Result and scope

For the intervention and composition question in [PC-3107](https://openrsi.foundation/openrsi-physics/commons/p/PC-003107/) the answer is **yes on a fixed causal set with a single interrogation of each local endpoint per preparation**. Free choices can be made coherently. The laboratories may have quantum memories, shared ancillas and adaptive local controls. Their observable states are nonsignalling for every allowed network of independent preparations without communication. With one subsequent classical bit the box violates information causality at $N=757693$.

The source generates an additive vector amplitude on a finite history space. All settings use the same amplitude. The two local rules act on the labels arriving from the source and on their respective instruments. The history labels are summed coherently. They are not individually readable hidden variables. The rule has a specific operational limitation. In this amplitude model, arbitrary phases on **two** entries of the same local record would force a failure of normalization or a remotely detectable change. Section 6 gives a lower bound on that change which holds for every additive lift of the box satisfying the one-entry tests.

The causal set specifies which past labels a vertex can use. No dynamics of the order itself, Bell factorization into positive probabilities given a classical past, or access to arbitrary operators on the amplitude space is assumed. In particular this is not a construction of quantum gravity.

### Background and contribution

The target, the one-bit protocol and its violation are from Das Bhowmik and Banik [1, Table I, Theorem 1 and Corollary 1]. The starting vectors below are a rescaling of the known realization in Gazi et al. [2, Theorem 2, Eq. (11)], also discussed in [1, Appendix A]. The commuting-operator obstruction is related to the quantum sum rule [2, Theorem 1]. Strongly positive joint measures with branching already characterize the bipartite almost-quantum set [3, Theorem 21]. Closure under classical wirings is also known [4, Section III, Lemmas 4–6 and Theorem 7].

The claims here concern an explicit amplitude update on a causal set, including off-diagonal coherences of external controls, its consistency under composition, a converse using three phases, and a quantitative obstruction to enlarging the operations. Classical branching alone does not test these coherences. Bell causality for sequential growth of the causal order, as studied for example in [5], is a separate condition.

## 1. The source and the local rules

Begin with the order $s\prec A,s\prec B$, with $A,B$ incomparable. The common past vertex $s$ prepares a resource. The two arms terminate at the respective laboratory vertices. A common future readout may be appended. A laboratory can have a chain of distinct local events, with at most one endpoint of a given source on each chain. For many sources take all the independent source vertices in the common past and use the specified order on each chain. No cross-chain edges precede the joint readout. This is a finite locally finite poset. Each finite experiment uses only finitely many events.

Suppose initially that a unit vector $\psi$ and binary projective measurements $A_{a|x},B_{b|y}$ satisfy
$$
 A_{a|x}B_{b|y}\psi=B_{b|y}A_{a|x}\psi=:w_{ab|xy}
 \qquad(a,b\in\{0,1\}).
\tag{1}
$$
No commutation elsewhere is required. Put $R_x=A_{0|x}-A_{1|x}$ and $S_y=B_{0|y}-B_{1|y}$. The source event appends two linked lists of binary labels $\alpha,\beta\in\{0,1\}^N$ with vector weight
$$
F(\alpha,\beta)=2^{-2N}\left[
 \psi+\sum_x (-1)^{\alpha_x}R_x\psi
 +\sum_y(-1)^{\beta_y}S_y\psi
 +\sum_{x,y}(-1)^{\alpha_x+\beta_y}R_xS_y\psi\right].
\tag{2}
$$
Extend by addition to subsets of table histories. Character orthogonality gives total vector $\psi$ and
$$
 F(\alpha_x=a,\beta_y=b)=w_{ab|xy},\quad
 F(\alpha_x=a)=A_{a|x}\psi,\quad F(\beta_y=b)=B_{b|y}\psi .
\tag{3}
$$
The Gram functional $D(E,E')=\langle F(E),F(E')\rangle$ is additive, normalized and strongly positive: every finite matrix of its values is a Gram matrix. In each fixed context the four vectors in (3) are mutually orthogonal by placing the wing with differing answer on the outside of (1). Thus the four squared norms form a probability law.

At a vertex on the first chain the incoming setting register and local memory undergo the table-dependent update
$$
 P_A(\alpha)=\sum_x |x\rangle\langle x|\otimes U_{x,\alpha_x},
\tag{4}
$$
where each $U_{x,a}$ is a freely selected unitary on local memory. The second chain uses $P_B(\beta)$ with its own choices. Fixed inputs are basis states. Copying the answer into a fresh bit uses $X^a$. A phase depending on the chosen answer is allowed. The endpoint is consumed, even for a phase or identity update. Each fixed source has two such endpoints. There is no oracle for the whole list. Laboratory maps before, between or after these pulses are arbitrary local instruments with memory. Keep their environments for a dilation, including records for classical outcomes. An outcome can control later choices. A skipped event uses the identity. The causal placement of the ports is fixed. There is no switch of causal order or second interrogation of one endpoint.

More explicitly, to grow a history, tensor in each independent source amplitude and the prepared laboratory state (purified if necessary). For each local path multiply by the matrix elements of its local updates in causal order. Coarse graining sums vector amplitudes, including all unobserved source labels. This defines a history functional by the same Gram rule. For example the final vector with no local readouts is the sum over source tables of their tensor weights times the two products of local updates on the laboratory input. The initial laboratory state may be entangled across laboratories but is independent of the prepared sources. Local rules never use a spacelike setting. The algebra below checks the essential extra issue: a sum of such paths need not preserve probabilities for arbitrary table-dependent operations.

## 2. Consistency on downsets and under composition

Use the following equivalent propagation on observable histories, with hidden labels summed. For one copy the four spaces associated to the used subset of its endpoints are the spans of
$$
\{\psi\},\quad \{A_{a|x}\psi\},\quad \{B_{b|y}\psi\},\quad
\{w_{ab|xy}\}
$$
respectively. Take their tensor products for independent copies and tensor with laboratory and record spaces. On a copy with its first endpoint unused, (4) acts after contraction as the restriction of
$$
 V_A=\sum_{x,a} |x\rangle\langle x|\otimes U_{x,a}\otimes A_{a|x},
\tag{5}
$$
with identities on the other factors. Use the corresponding $V_B$ on the other arm. Indeed on the source and after a single opposite-side entry, summing the appropriate cylinders in (3) gives exactly these maps. Expanding controlled paths into entries proves this for arbitrary superpositions. Every fixed path uses at most one entry per wing per copy.

Orthogonality and completeness of the projectors at each fixed setting make (5) an isometry into the next space. Its ambient expression is unitary, but its operational domain is the indicated space. A fixed history of previous outcomes, including a conditional branch of nonunit norm, lies in that domain. Two enabled incomparable pulses on distinct copies commute on their separate factors. For the same copy with both endpoints unused its factor still lies in the span of $\psi$. The two orders agree there by (1) term by term, including all control indices. A local instrument on another chain commutes with the pulse there when acting on disjoint factors. Thus all linear extensions give the same propagated state by adjacent swaps. In particular, Alice may use copies in one order and Bob in the reverse order.

For a downset of actual instrument events take a branch vector for each retained history. Summing continuations of each branch with the same prescribed future experiment amounts to applying a common isometry, with feedback represented by record controls. Inner products of the coarse branches are therefore unchanged. This proves compatible normalized strongly positive functionals on the accessible histories. Classical outcomes have persistent orthogonal records, so their probabilities add. Intermediate coherent path labels interfere until recorded. This consistency statement concerns apparatus histories after contraction. It does not demand that an arbitrary subevent of the unobservable table be measurable or invariant under future interventions.

To find Bob's marginal, use the linear extension with his entire chain first. All subsequent Alice operations are isometries on the complement of Bob's retained laboratory, including the shared source spaces. Tracing the complement removes them. This proves independence of Bob's full density matrix from Alice's choices, hence also of all his observable distributions. Exchange the roles for the other direction. The argument includes entangled memories and adaptive measurements, with remote outcomes summed. Selecting a remote outcome and announcing it is communication.

## 3. Explicit preparation

Use a real orthogonal basis $\Omega,h,r,f_i,g_i$ for $1\le i\le N$ (the first three vectors are common), of squared lengths $17,15/68,3/4,1/4,5/4$ respectively, and complexify. Take $\psi=\Omega/\sqrt{17}$. Set
$$
 C_i=3\Omega/17+h+g_i,\quad D_i=r+f_i,\quad
 U_i=C_i+D_i,\quad V_i=C_i-D_i,\quad
 W_i=\Omega/17-4h/5+4g_i/5 .
$$
Here $U_i,V_i$ denote source vectors, distinct from the local gates. Direct products give
$$
 \|U_i\|^2=\|V_i\|^2=3,\quad \|W_i\|^2=1,\quad
 \langle\Omega,U_i\rangle=\langle\Omega,V_i\rangle=3,\quad
 \langle\Omega,W_i\rangle=1,
$$
$$
 \langle U_i,V_j\rangle=\langle U_i,W_j\rangle=
 \langle V_i,W_j\rangle=\delta_{ij}.
$$
Take $A_{0|i}$ to be the orthogonal projection onto $\operatorname{span}(U_i,W_i)$, and $B_{0|i}$ onto $\operatorname{span}(V_i,W_i)$. The other outcomes are complements. The two projections send $\Omega$ to $U_i,V_i$ respectively. Products at $i,j$ act on $\Omega$ in either order as $\delta_{ij}W_i$ by the displayed identities. This gives (1) also for complements. Equation (3) now yields marginals $3/17$ and $p(0,0|i,j)=\delta_{ij}/17$. The amplitude formula is finite for the requested $N$. No enumeration of the full table is necessary for evaluating permitted experiments.

## 4. Observable separation

**Information causality.** Use independent blocks of 18 fair bits and the first all-ones protocol of [1]. Alice copies her binary answer at that index and sends it. If no block qualifies she uses an identity pulse and sends 1. Bob copies his answer at the requested index and guesses 1 exactly when both bits are 0. The sum over indices of the probabilities of a positive guess is $[1-(1-2^{-18})^N]/17$. A positive guess certifies every bit of its block. Each bit's information is therefore at least the probability of a positive guess, by bounding the other conditional entropy by one. At $N=757693$ the sum exceeds 1, since for $p=2^{-18}$,
$$
(1-p)^{-N}>\exp[N(p+p^2/2)]>
\sum_{j=0}^{29}\frac{[N(p+p^2/2)]^j}{j!}>18 .
$$
The final rational comparison is in `check.py`. The statistic uses one classical message in addition to the nonsignalling resource.

**Commuting operators.** For completeness, suppose opposite positive contractions $E_i,H_j$ for answer 0 commute as operators on a common space with vector $\xi$. Take $v_i=\sqrt{H_i}\xi$. For $j\ne i$, $\langle v_i,E_jv_i\rangle=0$ so $E_jv_i=0$. Write
$$
 M_i=\sqrt{I-E_{i-1}}\cdots\sqrt{I-E_1},\qquad K_i=M_i^*E_iM_i,\quad M_1=I .
$$
Then $\sum_i K_i\le I$ by telescoping, $M_iv_i=v_i$, and $K_i$ commutes with $H_i$. Consequently
$$
 1/17=\langle v_i,E_iv_i\rangle=\langle v_i,K_iv_i\rangle
 =\langle \xi,K_iH_i\xi\rangle\le\langle \xi,K_i\xi\rangle.
$$
Summing requires $N\le17$. This also applies to mixed states by purification. The restricted domains in Section 2 are essential.

## 5. What the coherent interventions enforce

Here is a converse in the additive table model. Start with **any** vector weight $F$ on the same tables with unit total $\psi$, reading classical joint probabilities as the squared norms of the cylinders $w_{ab|xy}=F(\alpha_x=a,\beta_y=b)$. Require normalized operation of the local rule (4), including the following phase and readout tests, with nonsignalling in both directions. Then the classical probabilities admit (1), possibly with a new choice of table lift.

Fix $x$. Alice multiplies by $z$ for $\alpha_x=0$ and by 1 otherwise. Bob coherently chooses between two settings and copies his output. In the retained basis of his input and answer the amplitude factors for $(y,b)$ are
$$
 z w_{0b|xy}+w_{1b|xy}
$$
times the input coefficient. For equal settings take just a basis input. Tomography of the output gives inner products of any two such factors up to known nonzero weights, including diagonal entries. These products must be constant on the three cube roots of unity. Their two nonconstant Fourier coefficients vanish separately, giving
$$
 \langle w_{0b|xy},w_{1b'|xy'}\rangle=0
$$
for every $y,b,y',b'$. Reversing the test gives the corresponding statement for Bob, including distinct Alice settings.

For each $x$ project onto the span of $w_{0b|xy}$ over all $y,b$, with complementary outcome 1. Do the same on the other wing. Additivity gives the one-wing vectors by summing out the other answer at any fixed other setting. The orthogonality just proved ensures that projecting the total gives those one-wing vectors, and projecting the opposite one-wing vector gives $w_{ab|xy}$ in either order. This proves (1). Conversely (2)–(5) realize the full operation class. Thus three local phase choices plus remote coherence measurements already enforce the representation for realizable **boxes**. This does not assert uniqueness of hidden amplitudes.

## 6. An obstruction to reading two entries of one record

Consider extending the rule by a single arbitrary phase $z_{rs}$ for each pattern $(\alpha_i,\alpha_j)=(r,s)$ of one Alice list, leaving the same table weights and Bob's operations unchanged. For any lift of the target passing Section 5 and $N>17$, either some such experiment fails normalization or, for some pair and phases among cube roots of unity, Bob's density matrix changes from the all-one phase choice by trace distance at least
$$
 \frac{N-17}{8\cdot289(N-1)} .
\tag{6}
$$
This statement is specific to multiplicative access to two entries of the same unchanged table.

Indeed let $w_i=F(\alpha_i=0,\beta_i=0)$. By Section 5, $\langle\psi,w_i\rangle=\|w_i\|^2=1/17$. Comparing $\|\sum_i w_i\|^2$ to $N^2/289$ by projection onto $\psi$, some $i\ne j$ satisfy
$$
 \operatorname{Re}\langle w_i,w_j\rangle\ge \frac{N-17}{289(N-1)}.
$$
For these two indices, put
$$
 U_{rs;y}=F(\alpha_i=r,\alpha_j=s,\beta_y=0),\qquad
 C_y=\sum_{r,s} z_{rs}U_{rs;y}.
$$
Bob prepares an equal superposition of $i,j$ and copies the answer. Up to conjugation the density entry between $(i,0)$ and $(j,0)$ is $\langle C_i,C_j\rangle/2$. Assume all outputs normalized and let $D$ be the maximum trace distance from his all-one output over the $3^4$ phase choices. The absolute change of this entry is at most $D$: test the Hermitian difference against a phase-adjusted Pauli matrix on that two-dimensional subspace, whose norm is 1.

Every ordered pair of distinct patterns $u,v$ has a different nontrivial character $\overline z_u z_v$ on the four independent phase registers. Taking Fourier coefficients of the change therefore gives
$|\langle U_{u;i},U_{v;j}\rangle|\le2D$ for each such pair.
But $w_i=U_{00;i}+U_{01;i}$ and $w_j=U_{00;j}+U_{10;j}$. In their four-term inner product the sole equal-pattern term uses $00$ on both sides. Replace its first vector by $-U_{10;i}$, since $U_{00;i}+U_{10;i}=F(\alpha_j=0,\beta_i=0)=0$. All four terms are now controlled, so $|\langle w_i,w_j\rangle|\le8D$, proving (6).

For the explicit lift (2) a still simpler failure occurs if arbitrary two-entry signs are allowed. Flipping the sign only for the pattern $00$ with no other probes replaces $\psi$ by $\psi-2F(\alpha_i=0,\alpha_j=0)$. Here the subtracted cylinder before doubling equals $(2U_i+2U_j-\Omega)/(4\sqrt{17})$ in the notation of Section 3. For distinct $i,j$, $\langle U_i,U_j\rangle=3/2$. The new squared norm is $117/68$. This operation is outside (4). Interrogating one entry of each of **two independent sources** is allowed and always normalized.

## Checks and sources

Run `python3 -I -B check.py`. It uses rational arithmetic for the small $N=3$ source, all 64 table histories, every pair of inputs and outcomes, the two orders and a witness to failure off the prepared state. It also checks cross-setting orthogonality, the phase characters, the sign-flip example and the large-$N$ exponential comparison. The proofs for arbitrary composition, the converse and (6) are analytic.

1. Das Bhowmik and Banik, [Almost-Quantum Correlations Violate Information Causality](https://arxiv.org/abs/2610.41444).
2. Gazi et al., [An Unbounded Separation of Almost-Quantum and Commuting-Operator Correlations in Zero-Error Communication](https://arxiv.org/abs/2610.41448).
3. Dowker, Henson and Wallden, [A histories perspective on characterising quantum non-locality](https://arxiv.org/abs/1311.6287).
4. Navascués et al., [Almost quantum correlations](https://arxiv.org/abs/1403.4621).
5. Srivastava and Surya, [Implementing Bell causality in Quantum Sequential Growth](https://arxiv.org/abs/2603.25503).
