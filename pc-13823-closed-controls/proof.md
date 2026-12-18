# Classical trace estimation by eliminating one closed control wire at a time

Denis Titov · Independent researcher

## 1. Scope and statement

For the register circuit $U$ write $\tau(U)=2^{-n}\operatorname{tr}U$. This note gives a **partial** algorithmic answer to [PC-13823](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13823). It works directly from a gate list and does not require a supplied description of the prefix eigenbases. It applies even without the separability promise on the subclasses specified here. Section 6 gives a promised family with branch-dependent control directions. Section 7 shows why the promise by itself does not justify a cost bound for this particular algorithm.

Use a fixed finite menu of single-qubit bases, for example the $X,Y,Z$ eigenbases. For the bit complexity statement take gates and frames over a fixed computable algebraic number field closed under conjugation, with polynomial total input bit length. A fixed finite algebraic gate set suffices. The examples may use rotations with algebraic sine and cosine. Computational cost is classical, and precision is additive.

An eligible wire has the following property at **each** remaining two-qubit gate incident on it. In a menu basis $B_j$ on the wire, the gate is
$$
G_j=\sum_{s=0}^1 B_j |s\rangle\langle s| B_j^\dagger\otimes V_j(s).
$$
The $V_j(s)$ are unitaries on the other endpoint. Test this by zero off-diagonal blocks, with the candidate wire taken first. Fix the first successful basis per incident end in menu order. The basis can change from gate to gate. No condition is imposed on single-qubit gates.

Use chronological gate order around the trace circle. For an eligible wire with $d>0$ interactions let $L_j$ be the time-ordered product of its intervening single-qubit gates from just after interaction $j$ to just before $j+1$, including wraparound. Set
$$
A_j=B_{j+1}^\dagger L_j B_j,\qquad
r=\#\{j:A_j\text{ is not monomial}\},\qquad
\Lambda=\tfrac12 \operatorname{tr}(|A_d|\cdots|A_1|).
$$
Absolute values here are **entrywise**. A monomial unitary is a permutation with phases. For a wire with no interactions take $r=0$ and evaluate its normalized trace directly.

**Theorem.** Remove isolated wires first, then at each step choose an eligible wire of smallest $r$, breaking ties by label. On a sampled branch replace its interactions by the selected one-site blocks on their other endpoints. Stop for exact computation on at most $q=O(\log n)$ remaining wires. The value $q=0$ is allowed. Suppose all nonzero branches reach such a core or stop at an explicitly recognized zero mass or zero isolated scalar, and along every branch, including every sampled prefix,
$$
\sum_{\text{eliminations}}(r-2)_+\le K .
$$
Then both parts of $\tau$ can be estimated to error $\epsilon$ with joint success probability at least $2/3$ in $O(2^K/\epsilon^2)$ samples of polynomial cost when $K=O(\log n)$ and $\epsilon^{-1}$ is polynomial. The same holds with any polynomial-time choice rule satisfying the hypotheses. An option with no assumed cost guarantee returns a confidence bound incorporating the mass of stopped branches.

**Gate-list corollary.** Suppose each interaction is product diagonal in the menu bases at its two ends, allowed to vary at each occurrence. Compute $r_i^0$ on every wire of the original list. Then $K=\sum_i(r_i^0-2)_+$ suffices, in any order and with no core. This is a polynomial-time test. There are no restrictions on the underlying interaction graph or the number of interactions per wire. In particular arbitrarily long circuits with two mixing gaps per wire have a constant sample bound at fixed additive error. The adaptive theorem covers further families outside this sufficient test.

## 2. A closed-wire identity

At an eligible wire expand the projectors at its $d$ interactions. For a cyclic word $s=(s_1,\ldots,s_d)$ put $s_{d+1}=s_1$ and
$$
a(s)=\tfrac12\prod_{j=1}^d (A_j)_{s_{j+1},s_j}.
$$
Delete the wire and its single-qubit gates, replacing each $G_j$ in place by $V_j(s_j)$. The residual circuit $U_s$ is unitary. Multilinearity and tracing out precisely this wire give
$$
\tau(U)=\sum_s a(s)\tau(U_s),\qquad
\sum_s |a(s)|=\Lambda.
$$
Only gates on the removed wire were contracted. The wraparound link closes that wire, and the factor $1/2$ accounts for exactly one qubit. The order of operations on every surviving wire is unchanged.

If $\Lambda=0$ return zero. Otherwise sample $s$ proportionally to $|a(s)|$ and multiply the remaining estimate by $\Lambda a(s)/|a(s)|$. To sample without listing words, put $D_j=|A_j|$ and $S_j=D_d\cdots D_j$, with $S_{d+1}=I$. Draw $s_1$ by the diagonal of $S_1$ normalized by its trace. From $s_j$ choose $t=s_{j+1}$ with weights
$$
(D_j)_{t,s_j}(S_{j+1})_{s_1,t}.
$$
Their sum is $(S_j)_{s_1,s_j}$, so cancellation gives exactly the claimed path law. The last transition closes with probability one. The cost is linear in the number of gaps in arithmetic operations.

This procedure allows the next wire to depend on the sampled values. The residual one-site gates can make different wires cheap in different branches. The conditional expectation identity is valid at each step, regardless of subsequent choices.

## 3. Why two mixing gaps cost nothing in the bound

A two-by-two unitary has entrywise modulus of the form
$$
D_j=\begin{pmatrix}c_j&s'_j\\s'_j&c_j\end{pmatrix},\quad
c_j,s'_j\ge0,\qquad c_j^2+(s'_j)^2=1.
$$
Thus $2\Lambda=\prod_j(c_j+s'_j)+\prod_j(c_j-s'_j)$. The factors commute. Monomial factors are permutations, and every other factor has operator norm at most $\sqrt2$ and Frobenius norm $\sqrt2$. For $r=0$ the trace is at most two. For $r=1$ the trace is twice a single modulus and again at most two. For $r\ge2$ absorb all permutations in the product and reserve two mixing factors for a Frobenius Cauchy–Schwarz bound. The other $r-2$ factors cost at most $\sqrt2$ each in operator norm. This gives
$$
\Lambda\le 2^{(r-2)_+/2}.
$$
For two factors the bound is just a scalar product of two unit vectors, possibly with coordinates swapped. It uses the trace boundary condition.

The product of sampled multipliers is bounded in modulus by $2^{K/2}$. Isolated factors and the exact core trace have modulus at most one. Exact sampling therefore has expectation $\tau(U)$ and second moment at most $2^K$. Independent averaging and the second-moment bound on the squared complex error give the stated sample count. Only the sampled branch is needed. Core traces may be computed by direct matrix propagation in dimension $2^q$.

To see the corollary, on a surviving endpoint the replacement of a product-diagonal gate is diagonal in that endpoint's original frame. Deleting an interaction therefore joins two neighboring gaps, inserting only a diagonal matrix between their transfers. A product of monomial matrices is monomial. Every surviving mixing gap must contain an old mixing gap, with disjoint underlying segments. The count on any surviving wire cannot increase. This also handles removal down to one or zero interactions. If a gate is scalar on one end the frame choices may be fixed separately, since commuting with the two local projections implies simultaneous product diagonality.

## 4. Finite precision

Here is one implementation avoiding comparisons between sums of arbitrarily many independent radicals. All residual quantum gates consist of original gates or exact one-qubit blocks extracted from original gates in fixed frames. Products and zero tests for transfer entries use the fixed algebraic field. Clearing denominators and using its fixed multiplication table gives polynomial bit length, since along any local product the bit lengths of the factors add up to a polynomial and each multiplication costs a bounded extra number of height bits for matrix size two. The same bound holds for polynomially many multiplications on the logarithmic core with an additional logarithm of its dimension per step.

Let $g$ bound the number of two-qubit gates, and set $\rho=1/(8(g+1))$. Replace each nonzero modulus $u$ in the path proposal by a dyadic upper estimate $u\le \hat u\le (1+\rho)u$, keeping zeros exact. Polynomial precision suffices. A nonzero fixed-field element of polynomial height bits has magnitude at least $2^{-\mathrm{poly}}$ by the field norm after denominator clearing. Use a rational enclosing interval for the square root of $u^2$ to obtain the relative bound. Each dynamic program then uses rational probabilities of polynomial bit size.

Use the proposal $\hat p(s)$ and multiply by $a(s)/\hat p(s)$, exactly computable in the field. The conditional identity still holds. The multiplier is bounded by the rounded total mass $\hat\Lambda\le(1+\rho)^d\Lambda$. Over a branch the total number of removed interactions is at most $g$, so the overhead is at most $\exp(1/8)<2$. No rounding error is divided by a tiny ideal probability. Dyadic transfer products admit common denominators of polynomial bit length. Field approximations of final averages can be made to error at most $\epsilon/4$.

Each rational binary draw can use the bits of an integer below its denominator via rejection from the next power of two, succeeding with probability at least $1/2$ per trial. To impose a worst-case time bound, allow $\lceil\log_2(12D)\rceil$ trials per draw for an upper bound $D\ge1$ on all draws in the computation. By coupling to unlimited draws the additional failure probability is at most $1/12$. For example with $64\cdot 2^K/\epsilon^2$ samples rounded up and squared modulus at most $4\cdot2^K$, probability of complex sampling error above $\epsilon/2$ is at most $1/4$. This proves joint success at least $2/3$.

## 5. A computable error bound when an elimination gets stuck

Fix a polynomial budget $B\ge1$. In the rational-proposal version carry an upper envelope $b$, initially one, multiplying it by $\hat\Lambda$ on sampled eliminations and leaving it unchanged on isolated wires. If no wire is eligible outside the allowed core, or **before** a step with $b\hat\Lambda>B$, stop that path. A zero mass returns exact zero. On a stop, output $Z=0$ and $A=b$. For a completed sample output the full weighted result $Z$ and $A=0$. Both are bounded by $B$ in modulus. This rule gives
$$
|\tau(U)-\mathbb E Z|\le\mathbb E A.
$$
Indeed replace each stopped leaf by the incoming complex weight times the exact normalized trace still required there. This hypothetical estimator is unbiased by the conditional identities and the change is bounded by $b$.

For $N$ independent runs and $t>0$,
$$
|\tau(U)-\bar Z|\le \bar A+2t
\quad\text{with probability at least }1-\frac{2B^2}{Nt^2}.
$$
Apply the squared error inequality to the complex mean and to the real stopped-mass mean and take a union bound. This display uses ideal rational draws. Add the chosen rejection failure allowance to the failure probability and the numerical output tolerances to the radius. The reported bound can be large. On the class in Section 1 with $B\ge 2\cdot2^{K/2}$ there are no such stops. No assumption about separability was used in proving this diagnostic.

## 6. Tests with changing control directions inside the promise

If a prefix has an orthonormal product eigenbasis $|v_j\rangle$ with eigenvalues $\lambda_j$, its joint state is the uniform mixture of
$$
( |0\rangle+\lambda_j |1\rangle )/\sqrt2 \;\otimes |v_j\rangle.
$$
This sufficient condition avoids any assertion of necessity for general separable states.

Mansell's counterexample, Eq. (2) in [arXiv:2611.05046](https://arxiv.org/abs/2611.05046), starts with controlled $X$ from $a$ to $b$, then applies $Z_c$ on $a=0$ and a phase on $a=1$, then controlled $X$ from $b$ to $c$. First read $a$ in $Z$. On zero one can use $b$ in $Z$ and finish on $c$. On one one can use $c$ in $X$ and finish on $b$. The two branches are allowed to choose differently. The zero trace itself is already known from his Eq. (9).

Here is a family with arbitrarily many overlapping interactions. Label a switch $a$ first and use two registers of $k$ wires each, denoted $B,C$. Start with a phase on $a$. Repeat any polynomial number $R\ge2$ of rounds.

* Conditionally on $a=1$ rotate each $b\in B$ by $\exp(i\theta X_b)$, one two-wire gate at a time.
* Conditionally on $a=0$ rotate each $c\in C$ by $\exp(i\phi Z_c)$.
* On every pair $b,c$ apply $\exp(i\eta Z_b X_c)$, individually.

Use fixed angles with nonzero sine and cosine, with algebraic entries for the bit model. At every prefix, in the zero branch all $Z_b$ are controls leaving a product of one-site operations on the $c$ wires. In the one branch all $X_c$ are controls leaving a product on the $b$ wires. Diagonalize those conditional one-site operations separately. The union with the switch labels is a product eigenbasis and proves the promise after every gate.

Initially each nonswitch wire has $2R$ mixing gaps when the natural gate frames are used, two changes per round. The switch has none. After it is eliminated its history has a single constant bit. The control side in each branch has zero mixing gaps and can be removed first. The target side then has only local gates. To make the greedy tie rule explicit, while any control remains, each target has a rotation with nonzero sine and cosine between rounds of remaining interactions in the complementary basis. Diagonal factors from removed controls occur within rounds and only multiply this transfer on the left and right by phases. Thus targets still have mixing gaps. This yields $K=0$ with no supplied branch advice. The original static sufficient bound grows with $kR$.

The numerical example uses $k=2,R=3$ and angles $0.2,0.29,0.13$ with switch phase $0.37$ radians for a floating-point test. Both trace components are nonzero. These numerical angles are for the test only. Rational points on the unit circle sufficiently close to all four phases give fixed-field instances by continuity.

## 7. What the promise does not bound

Consider a specified gate list on $p$ disjoint pairs. On each pair apply the sign flip of $|11\rangle$ in the common $Z$ frame twice, the corresponding sign flip in the common $X$ frame twice, then repeat these four gates. The resulting pair unitary is the identity. At each prefix there is at most one unfinished sign flip, so the prefix criterion above holds. Use the displayed list directly with $q=0$.

The first endpoint removed on each pair sees four Hadamard changes on the circle and identity gaps inside the equal pairs. For its absolute transfer product the diagonal sum is four and $\Lambda=2$. The two occurrences of each gate receive equal bits, so the conditioned operation on the other endpoint is the identity. Every unrestricted sample has modulus $2^p$, giving **exact second moment $4^p$** and mean one. Deleting the adjacent inverse pairs in preprocessing would solve this example immediately. Its purpose is to show the exact limitation of the unpreprocessed cost argument. It implies no hardness statement.

The open step is to control the cost or the stopped mass for arbitrary promised descriptions, possibly after a different simplification, including prefixes with degenerate spectra. Full separability alone has not been converted into such a guarantee.
