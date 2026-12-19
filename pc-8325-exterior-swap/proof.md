# An exterior-swap criterion and a local speed limit for the bare thermal encoder

## 1. Setting and conclusions

I use the swap-in encoding of [PC-8325](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8325). Take open finite intervals of a spin chain of fixed site dimension $d\ge2$, bounded incident strength and **finite interaction range**. The inverse temperature $0<\beta<\infty$ is fixed. Take the volume limit at fixed time and fixed block before taking large-time limits. Use the same thermodynamic state throughout. No chaos assumption is needed for the estimates.

Write $U=e^{-itH}$, $\rho=e^{-\beta H}/Z$, $B=[-x,x]$, $C=B^c$ within the chain. The full complement of $RB$ in the pure experiment will be called $E$ and includes the purifiers. The marginal after replacing site zero, without the reference, is
$$
 \sigma=d^{-1}1_0\otimes\mathrm{Tr}_0\rho,\qquad
 \sigma_t=U\sigma U^\dagger.
$$
For an input operator $P$ put $P_t=UPU^\dagger$. This is **negative** Heisenberg time in the convention $P(t)=e^{itH}Pe^{-itH}$. Every local cone used below has this orientation and includes both directions. To use a positive-time speed one must justify equality of the speeds under reversal, or measure the reversed cone.

The main conclusions are as follows.

* Equation (3) below tests $I(R:B)\to0$ exactly by a finite family of weighted **whole exterior** swap measurements. No reconstruction channel has to be optimized.
* Equation (6) gives a sufficient condition for $I(R:B)\to2\log d$ in terms of **one-site** commutators. For exponentially small signals outside a cone it gives $v_I\le v_{\rm loc}$, with any splitting of the thermal square. This gives a finite-temperature version of a speed-limit argument related to [Couch et al., Appendix C](https://arxiv.org/abs/1908.06993). The proof never replaces the dynamics by dynamics on a cut chain.
* Section 5 constrains which of the proposed four-point fronts can differ. Section 6 proves a matching lower bound under a fluctuation condition. The [examples](examples.md) distinguish a one-site test from a joint test. Equality with one local contour in the stated chaotic Hamiltonian class is open.

All logarithms are natural. In finite volume write $\|A\|_{2,\eta}^2=\mathrm{Tr}\,\eta A^\dagger A$. Unsubscripted operator norms are spectral norms.

## 2. Uniform changes of thermal weight

Delete interaction terms crossing the two ends of $B$, obtaining $H_0$. Denote its normalized Gibbs state by $\omega=\omega_B\otimes\omega_C$. Neither factor is required to be a marginal of $\rho$. Constants below may depend on the interaction bounds, $d,\beta$, and a fixed upper bound on the number of cuts, but are uniform in time, volume and the positions of the cuts.

Here are the needed estimates, also for two copies. For any fixed-size local insertion $O$ of norm at most one,
$$
 \sup_{|s|\le b}\|e^{sH}Oe^{-sH}\|\le K_b<\infty
$$
for every finite $b$. For completeness group the chain into cells so each term is on at most two adjacent cells. The two copies can occupy the same cells. Let $J$ bound the incident sum of interaction norms at a cell. Starting from $m$ consecutive cells, bound the sum of nested commutator histories by the size of the enclosing interval. With $j$ enlargements an internal step costs at most $2J(m+j)$, and the two possible outward steps cost at most $4J$ in total. The exponential generating functions of the majorants satisfy
$f'_j=2J(m+j)f_j+4J f_{j-1}$, $f_{-1}=0$, $f_j(0)=\mathbf1_{j=0}$. Substitution gives
$f_j(s)=e^{2Jms}[2(e^{2Js}-1)]^j/j!$ for $s\ge0$. Sum at $s=b$. This is the one-dimensional imaginary-time locality mechanism, cf. [Bouch](https://arxiv.org/abs/1011.1875) and the earlier [PC-14455 analysis](https://github.com/OpenRSI-Foundation/physics-commons/issues/3864). Real evolution of the insertion by the same Hamiltonian leaves the bound unchanged.

If $H'=H+D$ differs in a bounded number of cut neighborhoods by bounded local terms, $L(s)=e^{sH'}e^{-sH}$ satisfies $L'=L e^{sH}D e^{-sH}$. The preceding estimate on each term and integration bound $L$ and its inverse for bounded real $s$. The ratio of partition functions is bounded in both directions by $e^{\beta\|D\|}$ by eigenvalue comparison. Thus for their normalized states $\eta',\eta$ both $\eta'\eta^{-1}$ and $\eta'^{1/2}\eta^{-1/2}$ and their inverses have bounded norm. In particular $c^{-1}\eta\le\eta'\le c\eta$. This reasoning avoids applying operator monotonicity to the exponential.

It applies to $\omega,\rho$ and to the conjugation of two identical Gibbs copies by the swap of an interval or a bounded union of intervals. Only terms at the boundaries of the swapped set change in the doubled Hamiltonian. Finally the site-zero Weyl twirl of $\rho$ is exactly $\sigma$. For each Weyl $Q$,
$Q\rho Q^\dagger\rho^{-1}=Qe^{-\beta H}Q^\dagger e^{\beta H}$ has uniformly bounded norm, and the half-power argument gives domination as well. Time evolution commutes with $\rho$. Consequently, for a common constant $K$,
$$
 \|\sigma_t\omega^{-1}\|\le\|\sigma\rho^{-1}\|\,\|\rho\omega^{-1}\|\le K,
 \qquad \sigma_t\le K\omega,\qquad K^{-1}\rho\le\omega\le K\rho.       \tag{1}
$$

## 3. Exact zero-information test

Let $\mathcal P$ be the $d^2$ unitary Weyl matrices, orthogonal for normalized trace. Set
$$
 Y_P=P_t\sigma_t\omega^{-1},\qquad
 \Pi_B(A)=\mathrm{Tr}_C[A(1_B\otimes\omega_C)],\qquad Z_P=\Pi_B(Y_P).
$$
We identify the output of $\Pi_B$ with its extension by the identity when necessary. This unital completely positive contraction is also the orthogonal projection in the $\omega$ inner product. In particular $\|Y_P\|,\|Z_P\|\le K$ and
$$
 D_P=\mathrm{Tr}_C(P_t\sigma_t)=Z_P\omega_B.
$$
Writing $S_C$ for the unitary exchanging the two exteriors, define
$$
 r_P=\|Y_P\|_{2,\omega}^2-
 \tfrac12\|[Y_P\otimes1,S_C]\|_{2,\omega\otimes\omega}^2
 =\|Z_P\|_{2,\omega_B}^2.                                           \tag{2}
$$
Indeed $S_C$ preserves $\omega\otimes\omega$, and the cross term between $Y_P$ on $B_1 C_1$ and its conjugate on $B_1 C_2$ integrates the two independent exteriors into $Z_P^\dagger Z_P$. The same identity holds for every operator in place of $Y_P$. The order of the two factors $\sigma_t\omega^{-1}$ matters.

Let $\Omega$ denote the encoded state at time $t$, $\Delta=\|\Omega_{RB}-1_R/d\otimes\Omega_B\|_1$ and $r=\max_{P\ne1}r_P$. The Bell projector has expansion $d^{-2}\sum_P\overline P\otimes P$, so the corresponding difference on $RB$ has the expansion $d^{-2}\sum_{P\ne1}\overline P\otimes dD_P$. Extracting each coefficient by tracing with $\overline P^\dagger$ and using the triangle inequality in the reverse direction yields
$$
 \frac{r}{K}\le\max_{P\ne1}\|D_P\|_1
 \le\Delta\le\sum_{P\ne1}\|D_P\|_1\le(d^2-1)\sqrt r.                \tag{3}
$$
For the outside inequalities use $r_P=\mathrm{Tr}\,Z_P^\dagger D_P$ and factor $D_P=(Z_P\omega_B^{1/2})\omega_B^{1/2}$. Relative-entropy Pinsker and conditional entropy continuity with fixed reference dimension imply $I(R:B)\to0$ iff $r\to0$. In detail, for $\delta=\Delta/2$,
$$
 \Delta^2/2\le I(R:B)\le 2\delta\log d+(1+\delta)h_2(\delta/(1+\delta)),
$$
where $h_2$ is binary entropy, by [Winter, Lemma 2](https://arxiv.org/abs/1507.07775). These bounds are uniform in the size of $B$.

Use $\bar r(x,t)=\limsup_{\Lambda\uparrow\mathbb Z}r_\Lambda(x,t)$ if a thermodynamic limit of the swap expression has not been established. Equivalence of vanishing still follows from (3). With the question's threshold-speed assumption for all sufficiently small fixed positive thresholds,
$$
 v_I=\sup\big(\{0\}\cup\{v>0:\bar r(\lfloor vt\rfloor,t)\longrightarrow0\}\big).     \tag{4}
$$
For $0<v<v_I$ the block eventually lies below each fixed small threshold radius. For $v>v_I$ the information eventually exceeds one fixed small threshold. This argument uses monotonicity of information, with no monotonicity required of the weighted swap expression.

## 4. From local commutators to retention in the block

Let $Q_j$ run over the site-$j$ copies of $\mathcal P$. For every operator $A$,
$$
 \|A-\Pi_B A\|_{2,\omega}
 \le K_1\sum_{j\in C}\sum_{Q\in\mathcal P}\|[A,Q_j]\|_{2,\rho}.       \tag{5}
$$
To prove this, use (2) with $A$ and Pythagoras. Order the site swaps from left to right in $C$. In the commutator with their product each term has unitary factors on the left and a suffix of swaps on the right. Left multiplication is isometric. A suffix swaps at most two intervals, hence its conjugation of $\omega\otimes\omega$ costs only a **single uniform factor** by Section 2. Apply the triangle inequality once to the expansion. The individual swap is $d^{-1}\sum_Q Q_j\otimes Q_j^\dagger$, and (1) converts the first norm from $\omega$ to $\rho$. This avoids a cost exponential in the number of sites in a correlated exterior.

Let $T$ be the maximum of the sum on the right of (5), without $K_1$, over $A=P_t$. In the global pure state $|\Psi\rangle$ the operation $\overline P_R\otimes P_t$ fixes the state. Replacing $P_t$ by the contraction $M_P=\Pi_B P_t$ changes this vector by at most $e=K^{1/2}K_1 T$ by (1) and (5). Thus its reduced state on $RE$ changes by at most $2e$ in trace norm, by the rank-one difference estimate. On the other hand the unnormalized output of the contraction on $B$ lies below the original $RE$ marginal after undoing $\overline P_R$. The missing trace is at most $2e$, since the new vector has norm at least $\max(0,1-e)$. Therefore the unmodified marginal differs from its conjugate by $\overline P_R$ by at most $4e$. Averaging gives
$$
 \|\Omega_{RE}-1_R/d\otimes\Omega_E\|_1\le4 K^{1/2}K_1 T.              \tag{6}
$$
For the infinite-volume implication apply the finite-volume entropy inequality to $RE$, then use $I(R:B)+I(R:E)=2\log d$ **before** passing to the limit. No density matrix on the infinite exterior is required.

For a contour formulation, use any finite spanning set of Hermitian single-site contractions on both sides, and write $L=[W(-t),V_j]$ in Heisenberg notation. Put $C_a=\mathrm{Tr}\,\rho^a L^\dagger\rho^{1-a}L$. For $0\le a\le1$, trace Hölder gives $C_a\le C_1$ since $L$ is anti-Hermitian. Cauchy–Schwarz in the energy basis gives $C_1^2\le C_a C_{2-a}$, with $C_{2-a}=\|\rho^{(a-1)/2}L\rho^{(1-a)/2}\|_{2,\rho}^2$ uniformly bounded by Section 2. Hence any exponential exterior bound on one split gives exponential bounds for every split and, by finite-dimensional expansion, on each norm in (5).

Define $v_{\rm loc}$ as the infimum of nonnegative $u$ for which, for every $v>u$, the whole spanning family has $C_a\le C(v)e^{-\gamma(v)t}$ uniformly for $|j|>vt$, with $\gamma(v)>0$, in the thermodynamic limit. Then
$$
                              v_I\le v_{\rm loc}.                    \tag{7}
$$
Indeed up to a larger fixed ray the sum has only $O(t)$ sites, using an intermediate ray to absorb rounding. Beyond that ray the usual finite-range operator-norm [Lieb–Robinson bound](https://arxiv.org/abs/math-ph/0506030) supplies a summable exponential tail, uniformly in volume. This also justifies passage through the sum at fixed $t$. Equation (6) then gives full retention for every ray above $v_{\rm loc}$. Mere pointwise convergence of one squared commutator to zero has no such summability implication.

## 5. Which raw contours can separate?

Fix the same two Hermitian probes and use the question's Heisenberg sign for this section. Define an ahead cone by uniform convergence of the **complex** four-point function $F_q(x,t)$ to its unscrambled value $D_q(x)$ outside each larger ray. Use the separated thermal value
$$
 D_q(x)=\mathrm{Tr}(\rho^{1-p}W\rho^pW)
         \mathrm{Tr}(\rho^{1-h}V_x\rho^h V_x),\quad
 p=q_2+q_3,\quad h=q_3+q_4.
$$
A common time-independent baseline along each orbit below suffices. Fixed-height fits or convergence of just a real part are different hypotheses.

For any real $s$ with $q'=q+(s,-s,s,-s)$ still in the simplex,
$$
 F_q(x,t+i\beta s)=F_{q'}(x,t),\qquad D_q(x)=D_{q'}(x).             \tag{8}
$$
This follows by inserting $\rho^s W(t)\rho^{-s}$ twice. The finite-volume functions of a complex time increment $z$ are locally uniformly bounded, independently of $x,t$ and volume, by trace Hölder and Section 2. These are entire functions, including beyond the closed strip. The same bounds and analyticity hold for thermodynamic functions by normal families and their assumed real-time limits.

Suppose convergence holds for $q$ beyond speed $u$. Along any sequence $t_n\to\infty$, $|x_n|>vt_n$ with $v>u$, the functions $F_q(x_n,t_n+z)-D_q(x_n)$ tend to zero for every fixed real $z$, by choosing an intermediate speed. Every locally uniform subsequential limit is identically zero by the identity theorem. Thus convergence holds at $z=i\beta s$, uniformly in the sequential sense. Reversing the shift proves equality of the two cone speeds.

If $q_2=q_4$ or $q_1=q_3$, a shift reaches a contour with two opposite zeros. In the second case the resulting contour is of type $(0,a,0,1-a)$. For Hermitian insertions it is the complex conjugate of a split contour by trace reversal and cyclicity. Thus, **when the identification of split fronts with the corresponding positive-square fronts in the question holds for vanishing cones**, all these raw fronts coincide. Indeed the $C_a$ all vanish on the same sequences by Section 4. This includes the symmetric four-quarter contour, the unregulated contour and the half split. The adjacent half-half contour is outside this argument. The comparison uses neither a common finite-amplitude contour nor uniform control as $\beta\to\infty$.

## 6. An inner bound from the fluctuations of exterior commutators

There is a converse under a testable additional condition. It uses the **undressed** $P_t$ and does not require independence of local probes. Work on the operator Hilbert space with inner product $\langle A,D\rangle_t=\mathrm{Tr}\,\sigma_t A^\dagger D$. Choose a finite set of probes $V_j$ outside $B$, allowing several per site, and form the positive operator on that space
$$
 \mathcal N=\sum_j L_j^* L_j,\quad L_j A=[V_j,A],\quad
 L_j^* D=V_j^\dagger D-D\sigma_t V_j^\dagger\sigma_t^{-1}.
$$
The star is the adjoint in the specified metric. This follows by cyclic trace. In the unit vector $P_t$ define
$$
 m_P=\sum_j\|[V_j,P_t]\|_{2,\sigma_t}^2,\qquad
 b_P=\|(\mathcal N-m_P)P_t\|_{2,\sigma_t}^2 .
$$
They are the mean and variance of $\mathcal N$. The variance contains the cross terms between distinct probes, and its weighted adjoints may be nonlocal.

Every block operator lies in the kernel. Write $Q$ for the orthogonal projection onto that kernel. Then $m_P^2\le\|(1-Q)P_t\|_{2,\sigma_t}^2(m_P^2+b_P)$ by Cauchy–Schwarz. For every contraction $A_B$, the pairing $\mathrm{Tr}\, A_B^\dagger D_P$ is $\langle A_B,P_t\rangle_t=\langle A_B,QP_t\rangle_t$. Consequently
$$
 \|D_P\|_1^2\le\|QP_t\|_{2,\sigma_t}^2\le\frac{b_P}{m_P^2+b_P}\qquad (m_P>0).     \tag{9}
$$
With a spanning family at every exterior site the kernel is exactly the block algebra. For that choice the projection equals $D_P(\mathrm{Tr}_C\sigma_t)^{-1}$ extended by the identity, by testing against each block operator. Equation (9) only needs inclusion in the kernel, so a finite exterior window suffices.

For example fix a ray $x=\lfloor vt\rfloor$. Suppose that for each nonidentity input Weyl operator there are $O(t)$ bounded exterior probes with
$$
 \sum_j \|[V_j,P_t]\|_{2,\rho}^2\ge c_P t,\qquad b_P=o(t^2).            \tag{10}
$$
Use thermodynamic lower limits for the first bound and upper limits for the second, at each fixed time. The identity term of the initial twirl gives $\sigma_t\ge d^{-2}\rho$, so $m_P$ is at least $d^{-2}$ times that local sum. Equations (9) and (3) force $I(R:B)\to0$ and therefore $v_I\ge v$. One way to test the variance condition is to form $u_j=(L_j^*L_j-\langle P_t,L_j^*L_j P_t\rangle_t)P_t$ and bound $\sum_{j,k}|\langle u_j,u_k\rangle_t|$ by $o(t^2)$. A uniform summable row bound gives $O(t)$. No commutation of the positive summands is used.

In particular (10) on every positive ray below $v_{\rm loc}$, together with (7), **implies equality**. The thermal reference metric is important here. Replacing the weighted adjoint by the tracial one generally changes both the projection and the variance. Ordinary Gibbs clustering alone is not an argument for (10), since the tested time-evolved input and the adjoint in this expression can extend over the chain.

The local bound (7) concerns a complete spanning family and exponential suppression. Equation (8) concerns one pair and vanishing outside a cone. Even if all these local speeds coincide, proving decay of the joint residual (2) on each inner ray is a further dynamical problem. Condition (10) is sufficient and has not been deduced from nonintegrability. The two-copy test gives a precise target for that step.
