# Three binary events with two protected readouts

## 1. Sharp statement

Following the conventions of [#2818, §§1, 4](https://github.com/DTitovAI/physics-commons-research/blob/020aa70210bc9409c657178e6841f313d9f5fd95/pc-14213-common-histories/proof.md), transport the three projective decompositions $P_i,Q_j,T_k$ to the final frame, and use a unit vector $\psi$. All labels are bits. Let $R_r,S_s$ be projective readouts on different factors. Assume
$$
 [R,Q]=[R,T]=[S,T]=[R,S]=0
$$
componentwise. Write $v_i=P_i\psi$, $w_{ij}=Q_j v_i$, $u_{ijk}=T_k w_{ij}$. Specify mean failure probabilities of the given decoders
$$
 p=\sum_i\|(I-R_i)v_i\|^2,\qquad
 q=\sum_{ij}\|(I-S_j)w_{ij}\|^2 .
$$
The second test is on the **sequential branch ensemble**, even if the first outcome is not reported. It need not have the same error on the family with the first event omitted.

For an event $E$ consisting of any subset of the eight histories put
$$
 D(E)=\left\|\sum_{h\in E}u_h\right\|^2-\sum_{h\in E}\|u_h\|^2 .
$$
**Theorem.** The exact worst case $F(p,q)$ of $|D(E)|$ over events and all finite-dimensional realizations with those errors is
$$
 \boxed{\max_{\max(0,p+q-1)\le z\le\min(p,q)}
 \frac{(\sqrt{1-p-q+z}+\sqrt{p-z}+\sqrt{q-z}+\sqrt z)^2-1}{2}}.       \tag{1}
$$
Three qubits suffice for equality. For interior $p,q$ the maximizing $z$ is the unique interior root of
$$
 (1-p-q+z)^{-1/2}+z^{-1/2}=(p-z)^{-1/2}+(q-z)^{-1/2}.
$$
This follows by strict concavity of the sum of square roots and the opposite infinite endpoint derivatives. At a boundary the interval is a singleton.

## 2. Cancelling the total overlap

Use $a=(i,j)$ and $L_a=\sum_{k:(i,j,k)\in E}T_k$. These projections commute. Since $\sum_a w_a=\psi$ and $\sum_a\|w_a\|^2=1$, the sum over unordered pairs of the real overlaps is zero. Subtract **the sum**, without assuming each pair orthogonal. It gives
$$
 D(E)=\sum_{a<b}\operatorname{Re}\langle w_a,(2L_aL_b-I)w_b\rangle .
$$
Each reflection preserves each sector $R_rS_s$. In that sector relabel the four columns by their two error bits $\alpha=(i\oplus r,j\oplus s)$. Define
$$
 c_{rs,\alpha}=\|R_rS_s w_{r\oplus\alpha_1,s\oplus\alpha_2}\|,\qquad
 \mu_\alpha=\sum_{rs}c_{rs,\alpha}^2 .
$$
Sectorwise Cauchy, followed by Cauchy over sectors for each pair of error labels, gives
$$
 |D(E)|\le\sum_{\alpha<\beta}\sum_{rs}c_{rs,\alpha}c_{rs,\beta}
 \le\sum_{\alpha<\beta}\sqrt{\mu_\alpha\mu_\beta}.
$$
The four masses sum to one. The second marginal error is $q$. For the first, $[R,Q]=0$ implies $\sum_j\|R_rw_{ij}\|^2=\|R_rv_i\|^2$, giving $p$. Thus $(\mu_{00},\mu_{10},\mu_{01},\mu_{11})=(1-p-q+z,p-z,q-z,z)$. This proves the upper bound in (1) without independence. Purification shows the same upper bound for a mixed initial state with the analogous trace definition.

## 3. One common realization saturates all six pairs

Take three qubits in computational coordinates $r,s,k$. Use computational readouts $R,S$ on the first two qubits and $T$ on the third. On the third qubit let $Q$ project onto $|+\rangle,|-\rangle$ in that order. For **any** coupling $\mu$ above set
$$
 w_{ij}=\frac{1}{\sqrt8}\sum_{r,s,k}(-1)^{j(i\oplus k)}
     \sqrt{\mu_{i\oplus r,j\oplus s}}\ |r,s,k\rangle .                 \tag{2}
$$
Each has norm $1/2$. The last qubit is plus for $j=0$ and minus with sign $(-1)^i$ for $j=1$. Thus $v_i=w_{i0}+w_{i1}$ satisfies $Q_jv_i=w_{ij}$ simultaneously. The two inner products $\langle w_{00},w_{10}\rangle,\langle w_{01},w_{11}\rangle$ cancel by interchanging $s$ with $1-s$ in the second sum. Hence $v_0\perp v_1$, and $\psi=v_0+v_1$ has norm one. Choose $P_0$ to project onto $v_0$ and $P_1=I-P_0$. This realizes the required histories with the specified commutations and $c_{rs,\alpha}=\sqrt{\mu_\alpha}/2$.

Take the event $j=0$ or $i=k$. For each $k$ it excludes exactly one parent, the unique negative sign in (2). For distinct parents the sign product equals the eigenvalue of $2L_aL_b-I$ at that $k$. Hence in every sector the reflection aligns each pair and all six contributions have the positive sign. The second Cauchy inequality is an equality as well. This proves (1) using a single final binary PVM shared by all parents.

When $p,q\le1/2$, even optimal decoding from each indicated single-qubit factor separately gives the stated errors on the corresponding ensembles. In fact the differences of the unnormalized local states for the two first labels, and for the two second labels after summing over $i$, are $(1-2p)Z/2$ and $(1-2q)Z/2$ respectively. The diagonals follow by summation and the off-diagonal entries cancel by bit complementation. The trace against a binary effect $0\le M\le I$ is maximized by projecting onto bit zero. No access to the other factors is allowed in this decoding statement. Any number of disjoint copies of either computational readout can be made by appending initialized qubits and controlled bit flips after the events. This is an isometry on the branches, and the copy gates on the first two factors commute with the displayed $Q,T$. The copied errors can be completely correlated.

## 4. Consequences and a distinction about the input data

* On any edge of the square the result is $\sqrt{e(1-e)}$ for the other error $e$. At the center it is $3/2$, whereas summing the two separate binary bounds would give 1. Coherent sums in an inconsistent family need not give probabilities.
* At equal errors $e\downarrow0$, set $z=te$. The objective is $\sqrt e(2\sqrt{1-t}+\sqrt t)+O(e)$ uniformly on $[0,1]$. The coefficient peaks at $t=1/5$. Thus $F(e,e)=\sqrt{5e}+O(e)$, and adding the two binary bounds fails even at arbitrarily low error.
* With only upper error budgets replace each budget by its minimum with $1/2$. Indeed the sum of pairwise geometric means is concave in the masses. Mixing optimizing couplings gives concavity of $F$ in its marginals. Flipping either bit preserves the answer, proving the needed monotonicity.
* In (2) the isolated second error $q_{\rm iso}=\sum_j\|(I-S_j)Q_j\psi\|^2$ also equals $q$. The two cross terms in the erroneous sectors $s=1-j$ cancel between $j=0$ and $j=1$ since the second error bit is then always 1 and the sign products are opposite. Thus (1) remains sharp if both second errors must equal $q$, or under a common upper budget on both.
* With **only** the isolated error, substitution into (1) is invalid. For one active qubit initially in $|0\rangle$ use the $X,Z,X$ sequence and two constant zero readouts on separate auxiliary qubits. Then $p=q=1/2$ but $q_{\rm iso}=0$. The event of §3 has six selected amplitudes $1/(2\sqrt2)$, three per final outcome, giving discrepancy $3/2$. More generally $|q_{\rm iso}-q|\le\sqrt{p(1-p)}$. Indeed $M=\sum_jQ_j(I-S_j)Q_j$ is a positive contraction commuting with $R$. The difference is $\operatorname{Re}\langle v_0,(2M-I)v_1\rangle$ by orthogonality. Splitting by $R$ pairs one correct with one wrong vector in each sector, so Cauchy gives the claim. Maximizing (1) over this clipped interval for $q$ gives a safe upper bound in terms of isolated accuracy, without a claim of universal attainment there.

This is a sharp implication for a specified three-event geometry. It does not identify the discrepancy with the full complex decoherence functional, nor does it solve all interleaving and readout patterns.
