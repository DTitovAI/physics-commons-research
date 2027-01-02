# Entangled measurements in a chain with fixed relays, and a sharp calibrated test

Denis Titov · [PC-11630](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11630)

## 1. Result and relation to earlier work

**Fixed devices.** With a single permanent setting at **every** relay, one experiment certifies entangled measurements at $\lfloor(m+1)/3\rfloor$ prescribed centers for every $m\ge2$ and visibility $v>0.88665178$ per link. Every link is used. When $m\equiv 1\pmod{3}$ even the endpoints need no setting choice. See §7 for a self-contained construction using the block estimates of §3. This addresses the fixed-setting question left aside at the end of [#6445](https://github.com/fykuang02/PC-11630/blob/v1/README.md).

**Selectable devices.** For every number $m\ge2$ of independent links we give a finite Bell inequality. It is valid even if just **one** relay uses separable effects for both of its tested joint settings. For independent white-noisy Bell pairs with equal visibility $v$, our specified measurements violate it precisely for

$$
v>v_* \in (0.83260762,0.83260763),\qquad
2v_*^2=v_*+\sqrt{1-v_*^2}.
$$

The bound is sharp for the statistic defined below, including at every chain length. We also give a variant with one joint setting per relay and sufficient visibility above $0.83940827$. Both use additional binary settings. The tests use different triples on different trials. They certify measurement entanglement at every relay, without asserting transmission of a Bell pair across the full chain in one trial.

[Kuang, #6445](https://github.com/OpenRSI-Foundation/physics-commons/issues/6445), [version 1](https://github.com/fykuang02/PC-11630/blob/v1/README.md), already gives a constant-tolerance answer with overlapping triples, using two wing inputs, one joint setting and the sharp separable bound on two scores. Its visibility boundary for that experiment is $2^{-1/4}=0.84089641\ldots$. We retain the triple reduction and the two-reflection block method. For the selectable devices our additions are a second pairing, link scores on the same wings, a sharp independent-angle optimization, and a product bound with one pairing. The performance comparison is between specified protocols with different setting budgets.

For background see [Tavakoli et al.](https://arxiv.org/abs/2104.10700), [Mukherjee, Paul and Sarkar](https://arxiv.org/abs/1411.4188), [Branciard et al.](https://arxiv.org/abs/1112.4502), [Polino et al.](https://arxiv.org/abs/2604.11910) and [Kam, Appendix F](https://arxiv.org/abs/2609.05322). In particular separable relays can display network nonlocality. The separability bound is an essential part of the test.

## 2. Observed quantities

Number the sites $0,\ldots,m$. For each center $j=1,\ldots,m-1$ use sites $j-1,j,j+1$ as Alice, Bob and Charlie. Ignore every other outcome. Inputs are external, independent of the sources. No communication, shared seed external to the sources, or postselection is allowed. Local ancillary systems and private randomness are allowed.

Alice and Charlie have binary sign settings $A_0,A_1$ and $C_0,C_1$ facing the center. Write $A_\pm=(A_0\pm A_1)/2$ and likewise for $C$. This notation means linear combinations of observed correlations. Bob has binary link settings $L_0,L_1,R_0,R_1$ and two four-output settings $b=0,1$, each returning two signs $B^b_0,B^b_1$. Form the normalized link scores
$$
 l=\frac{\langle A_+L_0\rangle+\langle A_- L_1\rangle}{\sqrt2},
\qquad
 r=\frac{\langle R_0 C_+\rangle+\langle R_1 C_-\rangle}{\sqrt2}.
$$
They are CHSH scores divided by $2\sqrt2$. The wing inputs are identical in the link and joint tests. In particular a wing does not receive a flag announcing Bob's test. Use the four correlations
$$
 I=\langle A_+ B^0_0 C_+\rangle,\quad J=\langle A_- B^0_1 C_-\rangle,\quad
 K=\langle A_+ B^1_0 C_-\rangle,\quad H=\langle A_- B^1_1 C_+\rangle .
$$
Define $S=(|I|+|J|+|K|+|H|)/2$. Our inequality is
$$
 \boxed{\quad \min_{1\le j<m}\ \min\{l_j,r_j,\sqrt{S_j}\}\le v_* .\quad} \tag{1}
$$

A node can have separate local inputs for its different roles. Sample inputs independently with full support and estimate the required marginals. All correlations refer to the original normalized trials for the respective inputs. No extra source is required. The left and right tests may use completely general binary measurements at Bob.

## 3. The independent angles

It suffices to prove the inequality at one tested center with separable joint settings. Outside links supply independent local ancillas to the wings. In a network-local model every finite experiment can be approximated by one with finite independent classical variables and local randomization, hence by separable quantum measurements. For instance approximate each response probability vector in $L^1$ on its incident product space by conditional expectations on finite rectangular partitions, refining each source partition at both ends. A telescoping product bounds the table error. Thus the separability proof also gives network-local validity.

Dilate each of a wing's two Hermitian contractions $D$ on the same doubled space to a reflection with block rows $(D,\sqrt{1-D^2})$ and $(\sqrt{1-D^2},-D)$, using the first summand for inputs. Then $A_+,A_-$ anticommute, their squares sum to the identity, and both preserve the eigenspaces of $A_+^2$. On a block write $A_+^2=c^2 I_{\rm op}$, $A_-^2=s^2 I_{\rm op}$ with $c,s\ge0$. In any state on the block the two expectations are $(c x_1,s x_2)$ for a real vector of norm at most one. Indeed the normalized nonzero operators anticommute and square to the identity, so the norm of a linear combination is its Euclidean coefficient norm. Use a zero entry for an absent operator. Write $c',s',y$ at Charlie.

The marginal distribution of the two blocks is a product because the wing state before Bob's measurement is a product. Link scores obey
$$
 l\le {\mathbb E}(c+s)/\sqrt2,\qquad r\le {\mathbb E}(c'+s')/\sqrt2. \tag{2}
$$
This only uses operator norms in each block and the unchanged wing marginal. For the joint tests refine each separable effect into positive product terms. Given the refined label, the wing state is a product, since the sources are independent. Resolving the blocks preserves the scores. Discarding the refined label recovers the **same independent block law** for either setting. No independence conditional on the announced signs is assumed.

Cauchy–Schwarz on $x,y$ now gives, for example, $cc'|x_1 y_1|+ss'|x_2 y_2|\le\max(cc',ss')$. Therefore
$$
 2S\le \mathbb E[\max(cc',ss')+\max(cs',sc')]. \tag{3}
$$

These arguments apply directly in finite dimensions, with arbitrary POVMs. For spatial quantum systems with normal source states in larger dimensions, approximate each source in trace norm by finite local product-space compressions with renormalization. Compress the effects as well. A local product compression preserves separability, including limits of separable effects. The scores converge. This extends the closed inequalities used here.

## 4. Sharp tradeoff

Set $d=1/\sqrt2$. Sorting the two entries on either wing leaves the sum of maxima in (3) unchanged. Write the sorted pairs as $(\cos a,\sin a)$ and $(\cos b,\sin b)$ with angles in $[0,\pi/4]$. Put
$$
 u=\cos(\pi/4-a),\quad t=\cos(\pi/4-b),\qquad g(u)=(u+\sqrt{1-u^2})/\sqrt2.
$$
If $a\le b$, the sum of maxima is $\cos a(\cos b+\sin b)$. Thus $S\le d\,\mathbb E F(u,t)$, where $F(u,t)=g(\min(u,t))\max(u,t)$.

For any $d\le z\le 0.84$, we claim
$$
 F(u,t)\le g(z)+\frac{g'(z)}{1-z}(u-z)(t-z),\qquad d\le u,t\le1. \tag{4}
$$
Assume $u\le t$. Both sides are affine in $t$. At $t=1$ this is the tangent inequality for the concave function $g$. At $t=u$ the left side is at most $(1+d)/2<0.854$ by the cosine product formula. On this range of $z$, $g(z)\ge g(0.84)>0.975$, $-0.4<g'(z)\le0$, and $z-d\le1-z$. Thus $|u-z|\le 1-z$ and the right side at $t=u$ is at least $0.975-0.4(1-d)>0.857$. This proves (4).

If $l,r\ge z$, (2) gives $\mathbb E u,\mathbb E t\ge z$. By independence, the average product in (4) is nonnegative, so
$$
 S\le d g(z)=(z+\sqrt{1-z^2})/2 . \tag{5}
$$
The right side decreases, while $z^2$ increases, and they cross at $v_*$. The signs at the rational endpoints in §1 follow by squaring the positive expression $2z^2-z$ and comparing with $1-z^2$. Taking $z=v_*$ proves (1).

**Attainment.** Use independent pure $\Phi^+=(|00\rangle+|11\rangle)/\sqrt2$ pairs. With Pauli matrices $Z,X$ take $A_{0,1}=\cos a\,Z\pm\sin a\,X$ with $\cos(\pi/4-a)=z$, and $C_{0,1}=d(Z\pm X)$. Read $Z,X$ respectively on the relevant system for the two settings of each link test. This gives $l=z,r=1$. For the joint settings measure $Z$ on the left and respectively $Z$ or $X$ on the right, returning the product as the first sign and a fair independent second sign. These effects are separable. We get $I=K=d\cos a$, $J=H=0$, giving equality in (5). The wing facing right always uses Alice's pair and the wing facing left always uses Charlie's. All choices are consistent across the chain. At $z=v_*$ this saturates (1).

## 5. Noisy realization and the role of independence

On each link use $v|\Phi^+\rangle\langle\Phi^+|+(1-v)I_4/4$. Take both wings at angle $\pi/4$ and keep Bob's link settings. For $b=0$ jointly measure $Z\otimes Z,X\otimes X$. For $b=1$ jointly measure $Z\otimes X,X\otimes Z$. Each pair commutes. These are Bell measurements in two local frames. The scores at each center are $l=r=v$ and $I=J=K=H=v^2/2$, by multiplication of independent edge correlations. Hence (1) is violated exactly as claimed. A violation rules out **both** joint settings being separable at any one relay. It need not identify which setting is entangled there.

Without independent sources a separable simulation can beat (1) already on two links. Introduce a common fair coin choosing which wing uses $a=0$ and which uses $\pi/4$ in the attainment construction. In the interchanged case read the appropriate product for the active pairing term ($C_+$ is now the only nonzero Charlie combination, so return the second sign for the exchanged pairing). Then $l=r=(1+d)/2$, $S=d$, giving the score $2^{-1/4}>v_*$. Here the coin is inherited by the wings and Bob through correlated source flags. Thus the link calibrations alone and a source-independent-of-settings assumption alone would not prove this separability bound.

## 6. One joint setting with a genuinely nonlinear network test

Here use only $b=0$ plus the binary link inputs and the same wings. Put
$$
 h(x)=\max(0,\max(x,0)^2-1/2),\quad w=h(l)h(r),\quad
 D=1/4+\sqrt{1/16-w^2}.
$$
Link scores never exceed one by (2), which holds without a separability assumption. One can clip them to $[-1,1]$ in these definitions. For a separable joint measurement
$$
                 4|I J|\le D. \tag{6}
$$
A chain test takes the minimum over centers of $4|I_jJ_j|-D_j$ and requires that minimum to be positive to certify every single specified joint measurement.

To prove (6), set $A=cc'$, $B=ss'$ on the **unsorted** blocks of §3. By (2) and Jensen, $\mathbb E(cs)\ge h(l)$ and likewise on the other side. Thus $\mathbb E(AB)\ge w$. Write $p=\mathbb E A^2$, $q=\mathbb E B^2$. If either vanishes the claim follows at once. Otherwise take $\lambda=(q/p)^{1/4}$. For $M=\max(\lambda A,B/\lambda)$ and $m_0=\min(\lambda A,B/\lambda)$ the weighted block bound gives
$$
 2\sqrt{|I J|}\le\lambda|I|+|J|/\lambda\le\mathbb E M .
$$
Independence gives $pq=(\mathbb E c^2)(1-\mathbb E c^2)\,(\mathbb E[(c')^2])(1-\mathbb E[(c')^2])\le1/16$, where each second moment is taken before multiplication. Hence
$$
 \mathbb E M^2+\mathbb E m_0^2=2\sqrt{pq}\le1/2,\qquad
 (\mathbb E M^2)(\mathbb E m_0^2)\ge(\mathbb E AB)^2\ge w^2.
$$
Solving the quadratic inequality gives $\mathbb E M^2\le D$. This proves (6).

The noisy realization violates (6) for $v$ above the root in $(0.83940826,0.83940827)$ of
$$
 v^4=1/4+\sqrt{1/16-(v^2-1/2)^4}.
$$
On $[d,1]$ monotonicity and the squared polynomial test suffice. This is a sufficient protocol threshold, with no optimality assertion for one joint setting plus binary inputs. A shared classical coin giving both wings constant $+1$ responses or both the pair $(+1,-1)$ with equal probability, and Bob returning both positive signs, has $I=J=1/2$. It violates (6) despite ordinary Bell locality. This version explicitly separates the independent-source requirement from ordinary Bell locality.

One may use a single inequality that both has the sharp boundary of (1) and can be violated by a classical model with a global seed. With $D_j$ as above it is
$$
 \min_{1\le j<m}\max\left\{\frac{\min(l_j,r_j,\sqrt{S_j})}{v_*},\ \frac{4|I_jJ_j|}{D_j}\right\}\le 1. \tag{7}
$$
At a separable center both terms are at most one. The example attaining (1) gives equality, and on the noisy realization the second term first crosses one at the higher visibility in (6). With a global classical seed the same coin strategy just given works at every center, using role-specific inputs. At each center $l=r=1/\sqrt2$ with positive constant link responses by Bob, so the second term is two. Thus (7) is not a constraint on ordinary Bell-local tables.

The tests so far use a constant number of settings per site. We now remove the external setting choices from the relays.

## 7. A single permanent measurement per relay

This construction uses [Fritz, Theorem 2.9 on the five-vertex path](https://arxiv.org/pdf/1206.5115) and the two-score bound of [Kuang, #6445](https://github.com/fykuang02/PC-11630/blob/v1/README.md). We give the needed directions explicitly. The additional steps are the placement of simultaneous tests sharing label links, their realization on the same noisy two-qubit sources as the target links, and the resulting visibility bounds. The aim is entanglement certification, with no claim of self-testing a particular basis. For comparison see [Bancal, Sangouard and Sekatski](https://arxiv.org/abs/1807.04941).

### Layout and inequality

Index sites $0,\ldots,m$ as before. Take as centers all integers $b$ in $[1,m-1]$ starting at $2$ if $m\equiv1\pmod{3}$ and at $1$ otherwise, in steps of three. Each center uses its neighbors as wings and has one four-outcome measurement with signs $B_0,B_1$. Each wing outputs a primary sign. An internal wing also outputs a control sign. Write $a,c$ for the primary signs at $b-1,b+1$.

* When the left wing is site $0$, use a free random endpoint setting $x\in\{\pm1\}$. Otherwise $x$ is the output control sign at site $b-2$. Define $y$ on the right analogously using $m$ or site $b+2$.
* A terminal site used only for a control sign has one fixed measurement. All external settings are independent of one another and of the sources.
* For each center form the following quantities from marginals. Use every label combination and ignore all irrelevant signs and inputs. In particular do **not** select on the control sign produced at the wing being tested.
$$
 I_b=\tfrac14\sum_{x,y}\mathbb E[a B_0 c\mid x,y],\qquad
 J_b=\tfrac14\sum_{x,y}xy\,\mathbb E[a B_1 c\mid x,y].
$$
If any required label pair has zero probability, set the score at that center to zero. Otherwise set $F_b=|I_b|^{2/3}+|J_b|^{2/3}$. The network inequality is
$$
                       \boxed{\min_b F_b\le1.} \tag{8}
$$

There are $\lfloor(m+1)/3\rfloor$ centers. The central triples occupy consecutive disjoint groups of three vertices with at most one extra terminal vertex on each side. Each edge is either a target link incident on a center, a link joining two wings from adjacent groups, or a terminal control link. The same link joining two groups supplies a label in each direction. No site changes its measurement between these uses.

### Why conditioning is safe

Examine just one center. The outputs retained from outside the triple come from two disjoint exterior pieces. After other outcomes have been summed out, conditioning on the left exterior label prepares a normalized ancillary state on the left wing's outer system. The right label does the same on the right. Neither touches the two central sources. Explicitly, if $\tau_x$ is the left normalized conditional ancilla and $M_a$ the left wing effect after ignoring its own control sign, the effective input-$x$ effect on the target is
$$
 \operatorname{Tr}_{\rm anc}\big[(\sqrt{\tau_x}\otimes 1) M_a
                       (\sqrt{\tau_x}\otimes 1)\big].
$$
It is positive and the effects sum to the identity. This argument still holds if the label-producing site actually uses a joint measurement on its two systems. It uses only the marginal for the chosen center. An external endpoint setting already has the required form. Thus the conditional table has two effective inputs on each wing, independent target sources, and exactly the original center measurement. In the classical model replace the conditional ancilla by conditional private randomness. No assumption that devices report labels honestly, or that those labels are unbiased, enters the bound.

Suppose that center has separable effects. Use the unsorted blocks and conditional expectation vectors in §3. Write $P=|x_1 y_1|$, $Q=|x_2 y_2|$ for the vector entries there, distinct from the label signs. Then $P+Q\le1$. With $\alpha=\mathbb E c_{\rm ang}^2$, $\beta=\mathbb E(c'_{\rm ang})^2$ denoting the mean squared plus coefficients of the blocks ($c,c'$ in §3), the two coefficients of the observed table satisfy
$$
 |I_b|^2\le\alpha\beta\,\mathbb E P,\qquad
 |J_b|^2\le(1-\alpha)(1-\beta)\,\mathbb E Q.
$$
Indeed, take Cauchy–Schwarz in the expectation of the product of the two block coefficients and $P$ or $Q$, use $P^2\le P$, $Q^2\le Q$ and independence for the coefficient squares. Hölder with three exponents equal to three proves $F_b\le1$. This proves (8) for the independent classical model and even with just **one** of the designated centers separable. Shared label links need not generate independent scores for different centers.

### Realization and thresholds

All links supply the same noisy Bell pairs as in §5. A center jointly reads $Z\otimes Z,X\otimes X$. On a control link both ends read $Z$ and output their respective signs. An internal wing uses its own local sign $h$ on that link to measure $tZ+h uX$ on its central system, $t^2+u^2=1$. This is one fixed four-outcome POVM, with effects the products of the control projector and the corresponding primary projector. An endpoint wing uses its free setting in place of $h$. Choices of $t,u$ can depend on the known position.

Each local control sign conditioned on its remote label has mean $v$ times that label. For each wing let $e$ be one for a noisy control and zero for a free input. The effective input-$x$ observable is $tZ+x v^e uX$. The two external pieces for the selected triple are independent. Thus for $k=e_{\rm left}+e_{\rm right}$ and equal wing angles on this triple,
$$
 I_b=v^2 t^2,\qquad J_b=v^{2+k}u^2.
$$
For $k=0,1,2$ let $v_k$ solve $v_k^4+v_k^{4+2k}=1$ in $(0,1)$. Fix $t=v_k^2$, $u=v_k^{2+k}$. At $v=v_k$ the scores are $I_b=v_k^6$, $J_b=v_k^{6+3k}$ so $F_b=1$, and $F_b$ is strictly increasing in visibility. This is optimal over the two wing angles for these axes and control readouts. Indeed with possibly unequal angles, Hölder gives
$$
 F_b\le(v^4+v^{4+2k})^{1/3}
       (t_L^2+u_L^2)^{1/3}(t_R^2+u_R^2)^{1/3}.
$$
The three roots are in the intervals of width $10^{-8}$ starting at $0.84089641,0.86883696,0.88665177$, by rational substitution. Thus visibility above $0.88665178$ suffices at every length. The test uses just one setting at each relay, with at most two choices at either endpoint. The guarantee also holds if the link visibilities are unequal and each exceeds the bound, since each contributing factor is positive and increasing.

By taking a common external classical seed, sites with no free inputs could reproduce any fixed joint table, including the violating four-link one. The independent-source hypothesis in this setting is essential. For $m=4$ the five sites have no external settings at all. For $m=5$ both wings on the middle link report a sign and use it locally, and the **opposite** sign is the label in each marginal. The raw outcome check below contracts all effects before conditioning, for lengths two through seven. The result certifies every designated center in one experiment. Other stations may perform separable measurements, and there is no end-to-end swapping assertion.

[Reproduction script](check.py) · [Output](check.txt) · [Research record](log.md)
