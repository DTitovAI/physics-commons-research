# How accurate must persistent records be as histories grow?

## 1. Setting and answer

[PC-14213](https://openrsi.foundation/openrsi-physics/commons/p/PC-014213/) asks when separately recorded histories can be combined. Consider their chronological refinement, retaining the actual projectors. We quantify uniform approximate additivity over **every subset of its paths**. The size of the grid may grow. See [comparison and limitations](review.md) for the relation to earlier answers.

Use a unit vector $\psi$, transporting all projectors to the same final frame. Mixed inputs follow by purification. There are $m\ge1$ ordered binary projective events $P^i=(P^i_0,P^i_1)$ and a last projective event $T=(T_k)$ with any finite number of alternatives. All times are distinct. Partition the events, including $T$, into original families. A family uses only its events in their time order. When considering a family alone all other events are omitted. Its branches are products of the corresponding projections on $\psi$, latest on the left. Exact decoherence means pairwise orthogonality of these vectors within the family.

For each early event $i$ choose a binary projective readout $R^i$. Require

* the readouts commute with one another,
* $R^i$ commutes componentwise with every **strictly later** event, including $T$, also within its own family.

We call this persistence of prefixes. No commutation with the event being recorded or with earlier events is required. For instance one can select bits of joint projective decoders on disjoint environmental fragments. Each already written bit must be protected even while later bits are written. The upper bound needs no decoder of $T$.

In the original family of $i$, let $u_{xb}=P^i_b u_x$ denote its prefix branches through $i$. Assume, for each $i$,
$$
 e_i=\sum_{x,b}\|(I-R^i_b)u_{xb}\|^2\le\epsilon.                       \tag{1}
$$
This is implied by failure probability $\le\epsilon$ for decoding the **whole label** of each original family on its own branch ensemble. Take the bit marginals of its decoder. Wrong-bit mass is bounded by wrong-label mass. Persistence and the identity $\sum_a\|P_a v\|^2=\|v\|^2$ remove subsequent original events without changing the bit mass. All error statements concern specified decoders.

In the merged experiment put $N=2^m$, $w_h=P^m_{h_m}\cdots P^1_{h_1}\psi$, $v_{hk}=T_k w_h$. For any subset $E$ put
$$
 D(E)=\Big\|\sum_{(h,k)\in E}v_{hk}\Big\|^2-\sum_{(h,k)\in E}\|v_{hk}\|^2,
 \qquad \Delta=\max_E |D(E)|.
$$
A coherent sum in an inconsistent family can have norm greater than one.

**Theorem 1.** For $0\le\epsilon\le1$ the worst possible $\Delta$ under (1), over the above experiments and groupings, has order
$$
 \boxed{\sqrt{2^m\epsilon}+2^m\epsilon}.                            \tag{2}
$$
Both constants are absolute. The upper bound holds without separate decoherence. The same order holds even if we restrict to **two exactly decoherent original families alternating in time**, a binary last event, any prescribed finite number of disjoint copies of each family record, and conditional probability of an erroneous **whole family label** at most $\epsilon$ for *each* label of positive probability. The examples can have all original labels of positive probability. One bank fragment needs at most one bit per recorded event. There is no dimension bound independent of length.

Thus for a sequence of budgets the uniform guarantee $\Delta\to0$ as $m\to\infty$ holds **if and only if** $2^m\epsilon_m\to0$. This is a minimax condition. It need not be necessary for any particular system, ordering or choice of coarse events. The statement also holds for the maximum absolute complex overlap of two disjoint coarse events.

## 2. Upper bound by the position of the first error

For a list of vectors use its Euclidean direct-sum norm. Replacing each entry $v$ by $(P_b v)_b$ is an isometry. For any two complete projective decompositions $P,R$ with matching labels,
$$
 \sum_b\|(P_b-R_b)v\|^2=2\sum_b\|(I-R_b)P_b v\|^2                 \tag{3}
$$
**when the two labels are binary**. Indeed the expression on the left is twice $\|P_0v-R_0v\|^2$. Write $P_0-R_0=(I-R_0)P_0-R_0P_1$ and use orthogonality. We do not apply this identity to larger alphabets.

For a prefix of an original family of length $l$ before $T$, compare its list to the ideal list made with its readouts instead of its events. Replacing the newest action first on the actual preceding list costs at most $\sqrt{2\epsilon}$ by (1),(3). Applying its readout stack to the discrepancy at length $l-1$ preserves the norm. Induction bounds the difference by $l\sqrt{2\epsilon}$.

Next compare the merged list through step $j\le m$ with the ideal list $R^{1}_{h_1}\cdots R^{j}_{h_j}\psi$. At step $j$, suppose its own family has already taken $l$ steps. On the ideal previous list the cost of using $P^j$ instead of $R^j$ is bounded by
$$
 l\sqrt{2\epsilon}+(l+1)\sqrt{2\epsilon}\le(2j-1)\sqrt{2\epsilon}.
$$
Indeed commute the earlier readouts from the other families through both actions. Summing squares over their labels removes them. In the remaining difference insert $P^j$ acting on its actual original-family prefix list. The first error is the preceding prefix discrepancy by isometry, the second is the next prefix discrepancy. Propagating past errors by isometry gives a bound $j^2\sqrt{2\epsilon}$ at depth $j$. More precisely, if $l_f$ denotes the number of steps already taken through $j$ in family $f$, the factor is $\sum_f l_f^2\le j^2$.

For a joint sector $R_r=\prod_i R^i_{r_i}$ define the probability law of the bit error string
$$
 c_{r,\alpha}=\|R_r w_{r\oplus\alpha}\|,\qquad
 \mu_\alpha=\sum_r c_{r,\alpha}^2 .
$$
Its total mass is one by completeness. The mass $d_j$ of strings with first error at position $j$ is at most $2j^4\epsilon$. In fact drop all constraints on later record bits, then sum over later events. Persistence makes this the squared norm of a projection of the actual prefix list at depth $j$. The projection annihilates its ideal counterpart. There are only $2^{m-j}$ possible suffixes in this group, so
$$
 L=\sum_{\alpha\ne0}\sqrt{\mu_\alpha}
 \le\sum_{j=1}^m\sqrt{2^{m-j}d_j}
 \le C\sqrt{N\epsilon},\qquad C=\sqrt2\sum_{j\ge1} j^2\,2^{-j/2}<\infty . \tag{4}
$$
Using a single worst prefix error at depth $m$ would lose uniformity.

For completeness, extend the reflection argument of [#4242](https://github.com/OpenRSI-Foundation/physics-commons/issues/4242). Let $L_h$ be the sum of the terminal projections selected by $E$ at $h$. Since $\sum_h w_h=\psi$ and $\sum_h\|w_h\|^2=1$, the sum of the real overlaps over unordered distinct pairs is zero. Subtract this sum to obtain
$$
 D(E)=\sum_{h<g}\operatorname{Re}\langle w_h,(2L_hL_g-I)w_g\rangle .
$$
Each reflection preserves the joint readout sectors. In each sector relabel the unordered pairs by their error strings. Cauchy first there and then across sectors yields
$$
 |D(E)|\le \sum_{\alpha<\beta}\sum_r c_{r,\alpha}c_{r,\beta}
 \le B(\mu):=\sum_{\alpha<\beta}\sqrt{\mu_\alpha\mu_\beta}
 \le L+L^2/2.                                                       \tag{5}
$$
For disjoint coarse events the terms with the same early label vanish by orthogonality of their terminal choices. The remaining ordered pairs give at most $2B(\mu)$ by the contraction bound in each sector. Equations (4),(5) prove both upper bounds.
## 3. Alternation of two perfectly consistent families

Take a one-dimensional space spanned by $g$ in direct sum with a qubit. Put
$$
 \psi=\sqrt{1-e}\,g+\sqrt e\,|+\rangle,\qquad e=\epsilon/2 .
$$
On the qubit, the early events alternate between the $Z$ basis $(|0\rangle,|1\rangle)$ at odd steps and the $X$ basis $(|+\rangle,|-\rangle)$ at even steps, with the real Hadamard convention. On $g$ all early events have outcome zero. One original family takes the odd times, the other the even times. Let $b_0$ be the first basis vector in the basis *opposite* to the last early one. Give the last event to the family using that opposite basis (for $m=1$, the family containing only the last event). Use
$$
 t=(g+b_0)/\sqrt2,\qquad T_0=|t\rangle\langle t|,\quad T_1=I-T_0 .
$$
Each family alone repeats just one early measurement. Its two nonzero early histories lie respectively in the span of $g$ and the zero basis vector, and on the line of the one basis vector. For the family taking $T$, this line is orthogonal to $t$, so both terminal projections preserve this split. This proves exact decoherence in each family, including the terminal alternatives.

For now give all earlier bits constant zero readouts. Record $T$ perfectly. Each family has **total** label failure at most $e$ since failures require the qubit's one branch in that family. On the merged ensemble each individual early error is at most $e$ as well. To implement the terminal record, append fresh registers and copy the projective label by the isometry $v\mapsto\sum_k T_k v\otimes |k,\ldots,k\rangle$ after the last time. It extends to a unitary with initialized registers. It preserves all inner products, also on paths omitting $T$. Early constant registers are untouched.

For $h\in\{0,1\}^m$ write
$$
 s_h=(-1)^{\sum_{j=1}^{m-1}h_jh_{j+1}}.
$$
On the qubit the amplitude on the last basis state indexed by $h_m$ is $\sqrt{e/N}\,s_h$, by the initial overlaps and the Hadamard transitions. Both overlaps of that last basis with $b_0$ equal $1/\sqrt2$. Hence, before copying,
$$
 T_0 w_h=(a\,1_{h=0}+b\,s_h)t,\qquad
 a=\sqrt{(1-e)/2},\quad b=\frac{\sqrt e}{2\sqrt N}.
$$
Select exactly the paths with terminal label zero and positive sign. Their number $H$ satisfies $H\ge N/2$. Indeed summing the signs over the first bit forces the second bit to zero, and the remaining path has length $m-2$. With the empty and one-bit bases this gives $\sum_h s_h=2^{\lceil m/2\rceil}$. In particular $H-1\ge N/4$, including $m=1$. Direct expansion gives
$$
 D(E)=2ab(H-1)+b^2 H(H-1).                                       \tag{6}
$$
Both terms have the asserted lower orders. For a complex cross overlap, split these $H$ paths into two nearly equal sets, with the all-zero path in the smaller one. The positive real overlap is $(a+b\lfloor H/2\rfloor)b\lceil H/2\rceil$.

### Conditional accuracy, nonzero labels and redundant local copies

It remains to ensure that rare labels also have accurate records. For family $f$, let $p_f(x)$ be its original branch weight and $d_f(x)$ the weight on which its decoder is wrong at label $x$. Thus $\sum_x d_f(x)\le e$. Choose an auxiliary probability law $\pi_f$ which is half uniform on the full family alphabet and half the normalized $d_f$ (use uniform if its sum vanishes). Then $d_f(x)\le2e\pi_f(x)$.

Add an orthogonal classical block of weight $1/2$, rescaling the preceding experiment to weight $1/2$. In the new block use the product of the laws $\pi_f$ on deterministic complete labels. Distinct labels have orthogonal states, events simply read the coordinates, and all records are perfect. Each family now has full support and conditional error
$$
 \frac{d_f(x)}{p_f(x)+\pi_f(x)}\le 2e=\epsilon.
$$
The classical block contributes zero discrepancy and zero cross overlap between disjoint sets. Thus (6) and the split overlap are only halved. For example $\Delta\ge \sqrt{N\epsilon}/(16\sqrt2)+N\epsilon/128$ follows from the displayed estimates.

Concretely the block flag and the label used by the classical event projectors reside in the system. Prepare any number of separate early bit registers, zero on the first block and filled with the corresponding label on the classical block. Events leave them untouched. Append the terminal bit to the appropriate bank by the copy isometry above. The block flag is retained, so contributions add without cross terms. All measurements on the fragments are local projective readouts. The number of copies is arbitrary and their failures can be perfectly correlated. This completes the proof.

## 4. Other error conventions

The same worst-case order holds if one knows only the isolated errors $\sum_b\|(I-R^i_b)P^i_b\psi\|^2\le\epsilon$ for all early events. Use singleton families in §2. If one knows the errors on the sequentially measured merged prefixes, use $d_j\le\epsilon$ directly. There is no inference that these different tests give the same values. The construction of §3 meets all three **mean** budgets simultaneously. Early errors on isolated or merged ensembles are confined to the qubit component, and the classical addition introduces none.

The criterion concerns a chronological refinement and additive probabilities or unnormalized overlaps for arbitrary coarse events. It does not assert exact consistency at positive error, control of normalized overlaps on arbitrarily rare paths, or compatibility under arbitrary unprotected events. In particular it does not resolve PC-14213 in general.
