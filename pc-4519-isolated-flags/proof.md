# Isolated sectors after stabilizer sparsification

## 1. Result and quantifiers

The conjecture in PC-4519 fails. There is a depth-one family of disjoint four-qubit gates for which, for **every** fixed integer radius $R\ge1$ and every fixed $\delta>0$, the output at
$$
 k=\left\lceil \|c\|_1^2/\delta^2\right\rceil
$$
has disconnected support with probability tending to one. This holds for every minimum-one-norm Clifford expansion of the gates. It even holds if one uses any minimum-one-norm stabilizer expansion of the entire output. The exact output has connected support by single-bit flips.

In fact the failure persists up to any subexponential multiplicative overhead in the number of blocks. The main argument takes Sections 2–4. Section 5 distinguishes the exact output and large budgets. Section 6 locates a high-budget connectivity window. The assertion concerns the prescribed independent sampling procedure and worst-case starts. It does not assert failure at arbitrarily large $k$ or for all alternative representations.

## 2. A unitary and its flags

Take $m$ blocks, $n=4m$. Write $H$ for the Hadamard gate and $X$ for Pauli $X$. In each block set
$$
 V=X\otimes H^{\otimes3},\qquad U=(3I+iV)/\sqrt{10},\qquad
 a=|0,000\rangle,\quad b=|1,+++\rangle .
$$
$V$ is both a Clifford and a Hermitian involution, so $U$ is unitary and $U|0000\rangle=(3a+i b)/\sqrt{10}$. This is a non-Clifford gate since that output is nonuniform on its support, unlike any stabilizer state. No gate depends on $m$. The two displayed Clifford terms produce orthogonal stabilizer states with disjoint computational supports.

For a flag string $y\in\{0,1\}^m$, write $\phi_y$ for the tensor with $b$ in the one blocks and $a$ elsewhere. Its support $B_y$ fixes the flags to $y$, fixes the three payload bits in each zero block to zero and leaves all other payload bits free. Distinct sectors are disjoint, each is connected by one-bit moves, and the minimum Hamming distance between $B_y$ and $B_z$ is exactly $d_H(y,z)$, attained with all payload bits zero. The exact output has expansion
$$
 u=\sum_y c_y\phi_y,\qquad c_y=3^{m-|y|}i^{|y|}10^{-m/2},
 \quad L=\|c\|_1=(4/\sqrt{10})^m .
$$
A sample selects label $y$ with probability $p_y=3^{m-|y|}/4^m$ and contributes $i^{|y|}\phi_y$. Thus the flags are independent Bernoulli variables with parameter $1/4$.

## 3. The expansion is optimal and forced

A pure stabilizer state has constant amplitude modulus on a binary affine subspace and vanishes elsewhere. To recall why, use its $n$ independent commuting Pauli stabilizers. If their bit-flip parts span a subspace of dimension $d$, the diagonal subgroup has $n-d$ independent linear parity conditions, leaving an affine space of dimension $d$. The flips act transitively there and preserve amplitude modulus.

Take the unnormalized witness $w=a+i b$. For any binary affine subspace $A$ of a single block,
$$
 \sum_{x\in A}|w_x|\le\sqrt{|A|}. \tag{1}
$$
If the flag is constant this follows by counting. Equality requires the singleton $\{0000\}$ or the entire flag-one half. If both flags occur and $\dim A=d$, the left side divided by $\sqrt{|A|}$ is at most
$$
 2^{-d/2}(1+2^{d-1}/\sqrt8)<1\quad (1\le d\le4).
$$
The four-case strict inequality also follows by convexity in $d$ and checking 1 and 4.

For any affine support across $m$ blocks, project onto one block and sum first over fibers. Each fiber is affine with the same size, say $s$. Induction bounds its weighted absolute sum on the other blocks by $\sqrt{s}$. Applying (1) to the projection gives (1) for $w^{\otimes m}$. Equality forces equality on the projection since the number and size of the fibers give the full support size. Any block may be projected first, so each flag is fixed, and a zero flag forces zero payload. The support lies in some $B_y$. The absolute values of the witness there are $|B_y|^{-1/2}$, hence equality requires the whole $B_y$.

It follows that $|\langle w^{\otimes m}|\phi\rangle|\le1$ for every normalized stabilizer state $\phi$, with equality only for $\phi_y$ up to phase by the triangle inequality. But $\langle w^{\otimes m}|u\rangle=L$. Thus any stabilizer decomposition has coefficient one-norm at least $L$. In every minimizing decomposition all nonzero terms saturate and their phases align in this inner product. Grouping terms by flag gives exactly the same distribution of signed samples, even if terms are split. This proof does not assume multiplicativity of stabilizer extent in general. Any gate decomposition into Clifford unitaries gives a state decomposition on applying it to the zero input. The displayed expansion attains the resulting gate lower bound, including on one block.

## 4. Disconnection at the prescribed accuracy

Let $C_y$ be the counts in $k$ independent draws. No cancellation is possible within a flag. The sparsified vector and its sector masses are
$$
 v=\frac Lk\sum_y C_y i^{|y|}\phi_y,\qquad
 P_v(B_y)=\frac{C_y^2}{\sum_z C_z^2}.
$$
In particular $v\ne0$. Its support graph for radius $R$ contracts to the graph joining distinct occupied labels of Hamming distance at most $R$. The equivalence of connectivity follows from Section 2 and positive acceptance for every proposed supported neighbor. Also $E[v]=u$ and $E\|v-u\|^2=(L^2-1)/k\le\delta^2$ for the specified budget.

Condition on the first label $y$, with weight $w_1=|y|$. The probability of any other draw in its closed radius-$R$ ball, including a repeat, is bounded above by
$$
 (k-1)p_y\sum_{j=0}^R {m\choose j}3^j,\qquad p_y=(3/4)^m3^{-w_1}. \tag{2}
$$
Here and below out-of-range binomial coefficients are zero. By the law of large numbers $w_1/m\to1/4$ in probability. For $\log k=m\log(8/5)+o(m)$ the exponential rate of (2) at that typical weight is
$$
 \log(6/5)-(\log3)/4<0,
$$
since $(6/5)^4<3$. With a sufficiently small fixed slack on the weight the bound still tends to zero. The exceptional weight event also has probability tending to zero. Thus the first draw is a singleton isolated flag with probability tending to one. Since $k\ge2$ eventually, this implies disconnection. Moreover, multiplying the ceiling budget by $m$ makes $E\|v-u\|^2\le\delta^2/m$ while preserving the same exponential rate. Thus the actual error tends to zero in probability jointly with failure of connectivity. The same argument works for all $k\ge2$ with $\limsup m^{-1}\log k$ below the Bernoulli entropy $-\tfrac14\log(1/4)-\tfrac34\log(3/4)$.

A chain started in a singleton isolated flag remains in its sector forever. That sector has mass at most $1/k$, so the total variation distance is at least $1-1/k$ at every time. This refutes both requested guarantees. The subsequence $n=4m$ suffices. To make the natural budget polynomial in the circuit size one may instead use $m=\lfloor\log_2 n\rfloor$ active blocks for large $n$ and pad by idle zero qubits. The same proof applies, including (1) by restricting to the slice of zero padding. At fixed accuracy the budget then has order $n^{\log_2(8/5)}$.

### Probability mass lost to isolated flags

Let $S$ count draws having no other draw in the closed ball. By exchangeability and (2), $S/k\to1$ in probability. Put $Q=\sum_y C_y^2$. Then
$$
 E Q=k+k(k-1)(5/8)^m,\qquad
 \operatorname{Var}Q\le 2k^2(5/8)^m+4k^3(7/16)^m .
$$
Indeed $Q=k+2\sum_{i<j}1_{\{Y_i=Y_j\}}$, where $Y_i$ is the label of draw $i$. Disjoint pairs are independent and pairs sharing one index have joint collision probability $\sum_y p_y^3=(7/16)^m$. The bound follows by counting pairs and triples of indices. At the ceiling budget $\operatorname{Var}(Q/k)\to0$ since $(8/5)(7/16)<1$. Hence the total target mass of singleton isolated flags converges to $\delta^2/(1+\delta^2)$. A single isolated flag suffices for the worst-start obstruction, even when that fraction is small.

## 5. Exact comparison and other budgets

For the exact output every flag is present. The exact distribution is a product of identical fixed block laws. Its lazy single-bit Metropolis chain is a random scan of the irreducible finite one-block chain and has gap equal to the one-block gap divided by $m$ (diagonalize the commuting block operators). The log inverse of the minimum supported probability grows linearly in $m$. Thus $O(m^2)$ steps suffice at fixed accuracy. For fixed larger radii comparison of the one-bit Dirichlet forms loses only a polynomial.

For any fixed rate $\log(8/5)\le c<\log4$ and $\log k=cm+o(m)$, there are isolated flags with high probability. Choose $r\in(0,1)$ with
$$
 h(r)-H(r)<c<h(r),\qquad
 h(r)=\log(4/3)+r\log 3,\quad H(r)=-r\log r-(1-r)\log(1-r).
$$
Indeed $h(r)=c$ has an interior solution, and increasing $r$ slightly works. The number of draws in the weight layer $\lfloor rm\rfloor$ is binomial with exponentially growing mean by the binomial coefficient asymptotic. Conditioned on a draw in that layer, (2) is exponentially small. Markov's inequality on contaminated draws and concentration of the layer count prove the assertion. Conversely for fixed rate $c>\log4$ a union bound $2^m\exp(-k4^{-m})$ shows all flags appear with high probability. The conjecture's permitted budget includes the ceiling, so taking vastly more samples does not restore the universal claim for the allowed budgets.

## 6. A finite-size scaling window for connectivity

For fixed integer $R\ge1$ and fixed real $x$, take the nearest integer to
$$
 k=\frac{R!}{3^{2R+1}}\frac{4^m}{m^R}L_m,\qquad
 L_m=\log m+\log\log m+x .
$$
Then the probability of connected support tends to
$$
 \boxed{\exp\left[-\frac{e^{-x}}{(R+1)3^R}\right].}
$$
This concerns connectivity alone. No assertion of monotone connectivity under added samples is needed.

Index layers now by the number $s$ of **zero** flags. Each vertex has mass $p_s=3^s4^{-m}$. For $s\le m/2$ call a vertex bad if it is occupied and none of the vertices obtained by changing exactly $R$ ones to zeros is occupied. For $m-s\ge R$ their combined probability is $D_s={m-s\choose R}3^R p_s$. The expected bad count in that layer is bounded by
$$
 {m\choose s} k p_s (1-D_s)^{k-1} . \tag{3}
$$
This uses a union bound over the draw at the given vertex. For fixed $s$, $(k-1)D_s=3^{s-R-1}L_m+o(1)$. Thus (3) tends to zero except at $s_*=R+1$, since $s-R-3^{s-R-1}<0$ for every other integer $s$. For $s_*$ its limit is $\lambda=e^{-x}/((R+1)3^R)$.

For uniformity, on $s\le m/2$ we have $(k-1)D_s\ge c_R 3^s\log m$ for large $m$, with $c_R>0$. The prefactor is at most $m^{2s+2}$ there. Beyond a fixed large $s$ choose $c_R3^s\ge 2s+5$ and sum. For $s>m/2$ all vertices are occupied with high probability by the bound $2^m e^{-k3^{m/2}/4^m}$. These form a connected core via one-bit moves. Outside it, in the absence of bad vertices one can step repeatedly toward the core.

On layer $s_*$ count vertices hit exactly once with no other sample in their closed radius-$R$ ball. Write $Z$ for this count. A closed ball there has mass $B=D_{s_*}+O_R(m^{R-1}p_{s_*})$, by counting the moves that flip fewer than $R$ ones. In particular $k(B-D_{s_*})=o(1)$. Consequently
$$
 E Z={m\choose s_*}k p_{s_*}(1-B)^{k-1}\to\lambda .
$$
These vertices are bad. Comparing with (3) shows that the probability of any other bad vertex in that layer vanishes.

For each fixed $j$, consider ordered tuples of $j$ distinct centers in layer $s_*$. A fraction $1-o(1)$ have pairwise disjoint zero sets, hence pairwise disjoint balls since their distances are $2(R+1)$. For these tuples the joint probability is
$$
 (k)_j p_{s_*}^j(1-jB)^{k-j}
 \sim (k p_{s_*})^j e^{-jkB},
$$
where $(k)_j$ is the falling factorial. For distinct centers the ball intersection has at most $O_R(m^{R-1})$ vertices. A common vertex at distance $R$ from the first must flip some differing coordinate, and smaller distances already satisfy the count. All vertices in a ball have mass at most $3^R p_{s_*}$. Thus the union has mass at least $jB-O_{R,j}(m^{R-1}p_{s_*})$. This gives the same asymptotic upper bound on the exceptional tuples, including those for which simultaneous isolation is impossible. Since their fraction tends to zero, $E[(Z)_j]\to\lambda^j$. The factorial moment criterion (or inclusion-exclusion with successive Bonferroni bounds for zero) gives $\Pr(Z=0)\to e^{-\lambda}$. With high probability every bad vertex outside the connected core is one of these isolates. A nonempty core and an isolate imply disconnection. With no such vertex all other occupied flags can reach the core. This proves the formula.
