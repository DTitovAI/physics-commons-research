# Separability in the phase-deformed two-qutrit Bell family

Mathematical note, 23 December 2026. Partial result for [Problem 70](https://openrsi.foundation/openrsi-physics/#task-frontier-appt-separability). The conclusion concerns the state in the indicated basis and a neighbourhood of it. The all-dimensions question about absolute separability is open in this analysis.

## 1. Statement

Use indices modulo three and write $\omega=\exp(2\pi i/3)$. For arbitrary unit complex numbers $u_{ri}$ define
$$
 e_{rk}=3^{-1/2}\sum_i u_{ri}\omega^{ki}|i,i+r\rangle,\qquad
 \rho=\sum_{r,k} p_{rk}|e_{rk}\rangle\langle e_{rk}|.
$$
The nine vectors are orthonormal and maximally entangled. The nonnegative weights sum to one. Their decreasing rearrangement is $p_1,\ldots,p_9$. There is no ordering constraint on the table of weights. This is precisely the basis of [Popp and Hiesmayr, Eq. (16)](https://arxiv.org/abs/2307.10727) in dimension three, with $\alpha_{i+r,r}=u_{ri}$.

**Theorem.** Assume the two linear inequalities $T\cdot p\ge0$ and $U\cdot p\ge0$ for
$$
 T=(-2,0,0,0,0,0,1,2,4),\qquad
 U=(-30,-12,-10,4,10,12,25,30,36).
$$
Then $\rho-\frac{17}{342}p_9 I_9$ lies in the cone of separable positive operators. In particular every absolutely PPT (APPT) state of this form is separable. For any Hermitian $E$ with Frobenius norm at most $\frac{17}{342}p_9$, the operator $\rho+E$ is also in this cone. It is normalized if $\operatorname{tr}E=0$.

Indeed the partial transpose of an unnormalized pure projector with Schmidt amplitudes $a,b,c$ has three eigenvalues $a^2,b^2,c^2$ and the pairs $\pm ab,\pm ac,\pm bc$. APPT forces nonnegative trace against this test after any global change of eigenbasis. Aligning the largest weight with the smallest test eigenvalue and continuing in that order gives the two inequalities at $(2,1,0)$ and $(6,5,2)$. This is the elementary necessity argument underlying [Hildebrand's spectral criterion](https://arxiv.org/abs/quant-ph/0502170). Sufficiency of these two tests for APPT is neither assumed nor required. For the perturbation claim, use the [Gurvits–Barnum ball](https://arxiv.org/abs/quant-ph/0204159) for $I+H$ with $\|H\|_F\le1$, scaled by the removed identity coefficient. For $p_9=0$ take $E=0$.

## 2. The data to reproduce

Work with $3\rho$. Write $F(f)=ff^*-I_3$ for any flat column with entries of modulus one. In row $r$ let $a_r\ge b_r\ge c_r$ be its three weights. Denote the unnormalized phase columns of the largest and smallest weights by $f_r,g_r$, respectively. Ties can be resolved arbitrarily. Put
$$
 s_r=a_r-b_r,\quad t_r=b_r-c_r,\quad d_r=a_r+b_r+c_r .
$$
The block on the span of the three $|i,i+r\rangle$ is
$$
 d_r I_3+s_r F(f_r)-t_r F(g_r).
$$
This follows by summing the three unnormalized phase projectors to $3I_3$. Call one unit of $F(f_r)$ a positive request and one unit of $-F(g_r)$ a negative request. Each construction below supplies certain requests and uses a constant diagonal in each block. Any unused diagonal can be filled separately by nonnegative multiples of $|i,i+r\rangle\langle i,i+r|$.

## 3. Products supplying the requests

Average a product projector with local factors $x,y$ over $Z^h\otimes Z^{-h}$, $h=0,1,2$, $Z_{ii}=\omega^i$. All inter-block terms vanish. Block $r$ becomes the projector (without trace normalization) on $(x_i y_{i+r})_i$. All averages and positive multiples used here are separable by construction.

* **One request.** For a positive request in block $r$, draw the $y_j$ independently and uniformly from the cube roots of unity and set $x_i=f_{r,i}/y_{i+r}$. All three diagonal costs are 1. In a different block the ratio products $y_{i+r'}/y_{i+r}$ have zero cross moments at distinct indices. For a negative request add two such constructions with $g_{r,i}\omega^{ki}$ for $k=1,2$. The costs are then all 2.
* **Two requests in distinct blocks.** A negative and a positive, or two negatives, can be supplied together with costs 2 in all three blocks. Two positives can simply be supplied separately. We give the joint construction below.
* **A tilted rectangle.** Either sign in block $r$ can be supplied with cost 2 there, cost $1/2$ in one other block and cost 2 in the remaining block, with either choice of the cheaper block. For each $j=i+1$ choose a product on rows $i,j$ and columns $i+r,j+r$. Prescribe its two main amplitudes to be $h_i,\epsilon h_j$ where $\epsilon=\pm1$ and $h$ is the desired phase column. Its crossed amplitudes can be $L,\epsilon h_i h_j/L$ with $L>0$, since the determinant is zero. The two crossed cells belong to different blocks $r+1,r-1$. Twirling retains just the main off-diagonal pair and all four diagonal entries. Sum over the three oriented edges. Each main cell occurs twice, each crossed cell once. Take $L^2=1/2$ or $2$.

For the joint construction we can relabel two blocks as 1 and 2. Local permutations $i\mapsto\alpha i$, $j\mapsto\alpha j+\beta$ induce all affine permutations of the offsets, hence all their permutations. The two desired phase columns $f,g$ below are arbitrary, irrespective of the signs. Prescribe
$$
 x_i y_{i+1}=A_i=f_i\omega^{ki},\qquad
 x_i y_{i+2}=B_i=\lambda g_i\omega^{li},
 \qquad \lambda^3=\prod_i f_i/\prod_i g_i .
$$
The ratios $y_{i+2}/y_{i+1}=B_i/A_i$ multiply to one, so flat factors exist. In block zero one gets
$$
 x_i y_i=A_i A_{i-1}/B_{i-1}
   =\omega^{l-k}\lambda^{-1} f_i f_{i-1}\overline{g_{i-1}}\,\omega^{-(k+l)i}.
$$
The front scalar drops out of the projector. In each line of the following table choose a pair uniformly from the six entries, including repetitions, and multiply the resulting average by 2.

| Requests in blocks 1,2 | Frequency pairs |
|---|---|
| negative, negative | $(1,1),(1,1),(2,2),(2,2),(1,2),(2,1)$ |
| positive, negative | $(0,1),(0,1),(0,2),(0,2),(2,1),(1,2)$ |

In each line $k+l$ is uniform modulo three. This removes the off-diagonal entries of the third block exactly for every choice of phases. The negative marginal is $(0,1/2,1/2)$ and the positive one is $(2/3,1/6,1/6)$. Doubling their frequency-one Fourier coefficients gives $-1$ and $1$ respectively, as required. Two independent uniform choices from $\{1,2\}$ would leave a nonzero coefficient in the third block.

**Worked example.** Use unnormalized rows $(13,13,5),(13,13,5),(13,5,5)$, totaling 85. The three requests have sizes $8,8,8$ and signs $-,-,+$. Using only the flat constructions above needs at least 24 units of diagonal in every block. Indeed their cost dominates the sum of the supplied request sizes. The third budget is just 23. Pair 6 units of each negative request. Supply the remaining 2 in each by the rectangle construction with the third block cheaper. Use 8 single positive units. The three costs are now $28,28,22$ against budgets $31,31,23$. Fill with the remaining product diagonals and divide by $3\cdot85$. The construction works even if the phases cannot be removed by local unitaries.

## 4. Why the diagonal budget suffices

Let $\eta=17/114$. We supply $s_i,t_i$ with the three costs bounded by $d_i-\eta p_9$, using nonnegative combinations of Section 3. The indices $i$ here label blocks. By the finite-dimensional Farkas lemma it suffices to show
$$
 \sum_i\bigl(x_i d_i-y_i s_i-z_i t_i\bigr)\ge\eta p_9
 \qquad (1)
$$
for every system of prices with $x_i\ge0$, $\sum_i x_i=1$ under which the value of each supplied request or pair does not exceed its diagonal cost. Indeed the primal vector has six demand and three cost coordinates, with three separate diagonal fillers. Each dual functional acts by the left side of (1), with $d$ replaced by the cost vector. The fillers require $x_i\ge0$. When $x$ is identically zero, the single requests force $y_i,z_i\le0$ and the inequality with zero right side is immediate. All other dual functionals can be normalized as above.

The single and paired products and rectangles give
$$
 y_i\le1,\qquad z_i\le2,\qquad
 h_i+h'_j\le2\quad(i\ne j,\ h,h'\in\{y,z\}),\qquad
 y_i,z_i\le 2-\tfrac32\max_{j\ne i}x_j .
$$
For example, the cheaper crossed block receives the larger of the two other diagonal prices.

If some $z_i>1$, choose this block first and set $q=2-z_i$. Otherwise choose a block with maximal diagonal price first and set $q=1$. Order the other two prices as $v\ge w$. Write $x=1-v-w$ for the first price. In both cases
$$
 0\le q\le1,\qquad 0\le w\le v\le 2q/3,\qquad v+w\le1 .
 \qquad (2)
$$
In the first case the bound on $v$ is the rectangle constraint on $z_i$. In the second case $v\le1/2$. In block one we may upper bound $(y_i,z_i)$ by $(1,2-q)$. In both remaining blocks we may upper bound both request prices by
$$
 h=\min(q,2-\tfrac32 x).
$$
This uses the paired products with block one if $q<1$, the single positive bound and choice of the case if $q=1$, and rectangles with block one as the cheaper block. Using upper bounds is valid since all requests are nonnegative.

Inserting these bounds in (1) gives the following coefficients on the three triples of weights in descending order within each block,
$$
 C=(x-1,x+q-1,x+2-q,\ v-h,v,v+h,\ w-h,w,w+h).
$$
For **fixed** weights and fixed block ordering the resulting expression is affine on each side of $2q-3v-3w=1$ in (2). Minimize there before sorting any coefficients. The original region has lower face $q=3v/2$, upper face $q=1$, and projects onto the quadrilateral with corners $(0,0),(2/3,0),(2/3,1/3),(1/2,1/2)$. The cutting plane lies above the lower face and cuts the upper face at $v+w=1/3$. Thus the split regions have just the nine vertices in the table below. At each vertex opposite sorting gives a further lower bound $C^\uparrow\cdot p$ for every assignment.

For each row the last column lists all nine successive partial sums of $228 C^\uparrow-m V$, with $V$ and $m$ in the middle columns.

| $(q,v,w)$ | $V$ | $m$ | Prefix sums |
|---|---|---:|---|
| $(0,0,0)$ | $T$ | 0 | 0,0,0,0,0,0,0,0,684 |
| $(1/2,0,0)$ | $T$ | 114 | 114,0,0,0,0,114,114,0,114 |
| $(3/4,1/2,1/2)$ | $U$ | 10 | 72,135,178,81,95,89,124,109,34 |
| $(1,0,0)$ | $T$ | 114 | 114,0,0,0,0,114,114,114,114 |
| $(1,1/6,1/6)$ | $U$ | 10 | 110,40,64,62,0,32,48,14,34 |
| $(1,1/3,0)$ | $U$ | 10 | 72,40,64,24,0,32,10,14,34 |
| $(1,1/2,1/2)$ | $U$ | 10 | 72,78,64,24,38,32,10,52,34 |
| $(1,2/3,0)$ | $U$ | 10 | 72,40,64,24,0,32,10,14,34 |
| $(1,2/3,1/3)$ | $U$ | 10 | 72,40,64,24,0,32,10,14,34 |

Each prefix is nonnegative and each last prefix is at least 34. Multiply the first eight by $p_j-p_{j+1}$ and the last by $p_9$ and sum. Since $m V\cdot p\ge0$, this gives $228 C^\uparrow\cdot p\ge34p_9$ at every vertex. This proves (1). The resulting costs apply to $3\rho$. Dividing by three gives the claimed coefficient $17/342$.

## 5. Scope and a genuine deformation

The same proof applies after local unitary changes of basis. In particular it covers every two-qutrit maximally entangled basis whose nine coefficient matrices can simultaneously be made monomial by local unitary changes. Two of the underlying permutations cannot agree at exactly one cell, since their Hilbert–Schmidt inner product would have exactly one nonzero term. Thus different supports are disjoint. Each support accommodates at most three orthogonal matrices, so there are exactly three disjoint permutations, each supporting three columns. Relabel them to the identity and the two 3-cycles. In a block remove the phases of a first column and normalize the phase of the first entry of the second. Three unit numbers with sum zero and first entry 1 are $1,\omega,\omega^2$ in one of two orders. The remaining orthogonal column is fixed up to a scalar. This gives precisely the stated form.

For a concrete test, choose $u_{0i}=u_{2i}=1$ and $(u_{10},u_{11},u_{12})=(1,1,-1)$. Regard coefficient matrices as unitaries mapping $|i\rangle$ to $u_{ri}\omega^{ki}|i+r\rangle$. A necessary invariant for equivalence to the standard Weyl basis is closure of the nine matrices up to phases under $A B^\dagger C$. It survives simultaneous left and right unitaries, phases and permutations. Here take $A=C$ equal to the signed shift, $B=I$. The square is the shift by two with signs $(1,-1,-1)$, outside its three allowed Fourier columns. This fails closure.

Choose distinct weights in decreasing unnormalized units
$$
 p^{\rm raw}=(1304,1303,1302,1301,1300,504,503,502,501)
$$
and divide by $8520$. Both Hildebrand matrices from [Eq. (5), Corollary 4](https://arxiv.org/abs/quant-ph/0502170) are positive definite. Before normalization, the triples of leading principal minors are $(1002,366812,306754416)$ and $(1002,364808,304431810)$. The purity exceeds $1/8$ since $8\sum_i (p_i^{\rm raw})^2-8520^2=3298080$. Thus the usual global purity ball alone does not certify the example. The simple spectrum fixes the eigenbasis up to phases and permutations. Hence in the signed basis the state is outside the local-unitary orbit of standard Weyl-diagonal states. It also cannot be made invariant under all conjugate diagonal unitaries as in [Problem 70, #428](https://github.com/OpenRSI-Foundation/physics-commons/issues/428), since that invariance would force the six off-diagonal product rays to be eigenvectors. The state has only maximally entangled eigenvectors. The noisy rank-four projector family has a different spectrum. Even the trace-four contraction extension at the fixed threshold in [#788](https://github.com/OpenRSI-Foundation/physics-commons/issues/788) requires smallest eigenvalue at least $1/(10+\sqrt{17})$, whereas $501/8520<1/15$.

In contrast, the motivating spectrum $(3,2,2,2,2,2,1,1,1)/16$ has purity exactly $1/8$. Its separability for every orientation follows already from the global purity ball. Its role here is to test the explicit phase cancellation. The decomposition plus the diagonal reserve holds for the entire family, including cases outside that ball.

The standard Weyl case is covered by [Patra and Hiesmayr, Theorem 1](https://arxiv.org/abs/2610.12000). Their sufficient outer condition $p_1\le p_7+p_8+p_9$ and the two tests here are different. In decreasing unnormalized units $(29,10,10,10,10,10,10,10,8)$ passes both tests but violates that condition. Conversely $(3,3,1,1,1,1,1,1,1)$ passes that condition but violates the second test. The result proved here concerns separability of the displayed state. It implies no general reduction of APPT to this class of eigenbases. For instance, every exact centre here has both reductions equal to $I_3/3$. Even mixtures of the stated neighbourhoods cannot account for every APPT state. For any such mixture the Frobenius distance of the first reduction to $I_3/3$ is at most $\sqrt3\cdot17/(342\cdot 9)$ by Cauchy–Schwarz for partial trace and $p_9\le1/9$. Assigning the nine distinct weights above to the ordinary product basis in decreasing row order gives an APPT state with first marginal entry $3909/8520$. Its excess over $1/3$ alone is larger than this distance bound. That state is separable by construction. The example only rules out a convex coverage argument from these neighbourhoods alone.
