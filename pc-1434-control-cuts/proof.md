# Short quantum control descriptions for tree libraries and bounded active width

Denis Titov · [PC-1434](https://openrsi.foundation/openrsi-physics/commons/p/PC-001434/)

## 1. Scope and conventions

**Partial result.** The structural classification is for commuting diagonal projectors on nested or disjoint tree blocks, including transfer from a prescribed input. The comparison uses a common time cap $T=4$, with $2N-1$ channels for a full binary tree. A separate sufficient compression theorem applies at bounded active width, including nonconvex control sets. We do not classify general noncommuting libraries or settle the suggested polynomial dynamical Lie algebra dimension question.

Theorem 1 sums over admissible lists with Kraft weights and takes a limit as $p$ grows to recover the mass at a closed tolerance. Theorem 2 uses continuous small-ball probabilities. The tensor matrices can have side length $N^{2p}$ for states and up to $N^{2Np}$ for gates. Neither test supplies a general structural property of targets and Hamiltonians that resolves the question. Theorems 3 and 4 classify only the tree model. Theorem 5 gives a sufficient regime under simultaneous width and resource bounds.

Put $n=\max(2,\lceil\log_2 N\rceil)$. Charge all bits of an explicit pulse list, including durations, amplitudes and addresses. Ease means existence of descriptions of length polynomial in $n$ eventually in the family. This is a nonuniform question. A program generating an exponentially long list would be a different model.

* For any specified tolerance, including a closed threshold, a scalar computed from **one-pulse** linear operators gives the optimal description length within a factor two and an additive constant. The operators have no length cutoff.
* With slack there is a criterion using continuous controls independent of binary discretization. At inverse polynomial accuracy it needs only polynomial moment order for pure-state transfer. A determinant handles gate errors confined to a single direction.
* For simultaneous controls on nested or disjoint blocks we compute the entire comparison order by tree cuts. One directed cut count suffices for gates and for all input-output pairs. A weighted variant applies to a fixed input family. Even identical balanced tree shapes with constant time cap, unit amplitude bounds and the same real reachable group can have incomparable easy classes.

A pulse of duration $t$ acts by $U=\exp(-it\sum c_jH_j)$ with fixed Hermitian generators. Total time is at most $T$. Use **normalized** error $\|U-V\|_{\rm op}/2$ for gates (phase included), and $\sqrt{1-|\langle y,Ux\rangle|^2}$ for unit vectors $x,y$. The latter equals half the trace norm of the difference of the output and target projectors. A change in operator norm of at most $\eta$ changes either error by at most $\eta$.

## 2. One-pulse criterion at the specified threshold

Given a positive measure $\nu$ of mass at most $1/2$ on individual allowed pulses, let $R_{ab}(U)=U^{\otimes a}\otimes\bar U^{\otimes b}$ for integers $a,b\ge0$. On bounded Borel matrix functions of remaining time $s\in[0,T]$ form
$$
 (\mathcal L_{ab}F)(s)=\int_{t\le s} F(s-t)R_{ab}(U)\,d\nu(t,c),
 \qquad G_{ab}=[(1-\mathcal L_{ab})^{-1}{\bf 1}]\!(T),
$$
where $\mathbf 1$ is the constant identity matrix. These inverses exist by uniform contraction. Use linear combinations of entries of $G_{ab}$ to evaluate a functional $\mathcal E$ on polynomials in $U,\bar U$. Indeed the Neumann series integrates against a positive measure $\mu$ of mass at most two on the unitary group. Its term of order $m$ is the pushforward of $\nu^{\otimes m}$ restricted by $\sum t_j\le T$, in physical order $U_m\cdots U_1$, including the empty list for $m=0$. This proves independence of the polynomial representation and treats the time boundary exactly.

For $z\in[0,1]$ define
$$
 f_{p,u}(z)=\sum_{j=0}^{\lfloor pu\rfloor}{p\choose j} z^j(1-z)^{p-j}
$$
with value one for $u\ge1$. Take $X=(U-V)^*(U-V)/4$ for gates, and the scalar $X=1-|\langle y,Ux\rangle|^2$ for states. Its spectrum lies in $[0,1]$. For tolerance $0\le e\le1$ set
$$
 M(e)=\lim_{p\to\infty}\mathcal E\det f_{p,e^2+p^{-1/4}}(X).
$$
This is exactly the mass with error at most $e$. At every eigenvalue up to and including $e^2$, the binomial acceptance probability tends to one by the variance bound. At every larger eigenvalue it tends to zero. Multiply over eigenvalues and use bounded convergence in each fixed dimension. This order of limits matters.

**Theorem 1.** Fix any prefix-free pulse code of nonempty finite bit strings. Concatenations are admissible subject only to the time cap, with pointwise amplitude and precision rules in the code. Give each word of length $l$ mass $4^{-l}$. For optimal successful bit length $b$,
$$
 4^{-b}\le M(e)\le 2^{1-b}.
$$
Indeed Kraft's inequality gives total single-pulse mass at most $1/2$. Every list of cost $j$ contributes weight $4^{-j}$ and there are at most $2^j$ such lists by unique parsing. Sum the resulting geometric tail from $b$. Zero mass means infeasibility. Thus ease is equivalent to $-\log_2 M(e)$ being polynomially bounded. This literal-threshold test can require infinite moment orders. It implies no efficient decision procedure. Section 3 gives a different reformulation. The structural classification in Sections 4 and 5 is restricted to tree libraries.

## 3. Continuous control criterion

Give a label to each allowed set of simultaneously active channels. Suppose there are $J\le2^{\operatorname{poly}(n)}$ labels encodable in polynomial bits, each with at most $h=\operatorname{poly}(n)$ amplitudes independently in $[-1,1]$. Absorb physical scales into the operators. This includes dense polynomial-channel box control and individual addressing. Put $D=\max_{\rm label}\sum\|H_j\|_{\rm op}$ over the active set and require $\log(2+T+D)$ polynomial in $n$. Ordinary signed dyadic amplitudes and nonnegative dyadic durations cost polynomial in bit depth, address length and integer length. For sparse records with variable support out of exponentially many channels, take the union over polynomial support caps, since short lists have such a cap.

At $T=0$ test the identity. Otherwise take $\nu$ of mass $1/2$ with a uniform label, independent uniform duration in $[0,T]$ and uniform amplitudes on the box. For $0<e\le1$ put
$$
 F_p(e)=\mathcal E\det f_{p,5e^2/8}(X).
$$

**Theorem 2.** For schedules with $\log(1/e)$ polynomial, ease at error $e/4$ implies that for some polynomially bounded positive integer $q=q(n)$, eventually
$$
 F_p(e)\ge2^{-q},\qquad p=\lceil8(q+n+4)e^{-4}\rceil .
$$
Passing the test implies ease at error $2e$. Thus ease at every inverse polynomial tolerance is equivalent to passing the test for each $e=n^{-a}$ with positive integer $a$, allowing $q$ to depend on $a$. For states the required orders in $G_{ij}$ have $i,j\le p$. For gates they are at most $Np$, since $U^*U=V^*V=1$ and each factor of $X$ has bidegree at most $(1,1)$. Order does not bound matrix size by a polynomial.

**Proof.** The kernel is at least $1-N\exp(-9pe^4/32)$ inside error $e/2$, and at most $\exp(-9pe^4/32)$ outside $e$. The gap of the binomial mean from the threshold is at least $3e^2/8$. The centered Bernoulli log moment generating function vanishes to first order at zero and has second derivative at most $1/4$ (variance under exponential tilt). Exponential Markov and optimization give the two tail bounds. A single bad eigenvalue suffices for the upper bound.

For a successful $m$-pulse list reaching $e/4$, keep its labels. In normalized durations $u_j=t_j/T$ take a cube of side $\delta/(2m)$ with lower corner $(1-\delta)u$, and restrict each amplitude to within $\delta$ of its original value. The duration sum remains at most one. The operator change is at most $3TD\delta$, by telescoping and $\|\exp(-iA)-\exp(-iB)\|\le\|A-B\|$ for Hermitian arguments (integrate the mixed product). Take $\delta=e/[16(1+TD)]$. This gives mass at least
$$
 (2J)^{-m}(\delta/(2m))^m(\delta/2)^{mh}.
$$
Its negative logarithm is polynomial for polynomial $m$. The empty list already has mass one. Choose $q$ to absorb the factor two in the kernel lower bound.

Conversely the contribution beyond $q+3$ intervals is at most $2^{-q-3}$. The contribution from outside error $e$ is at most $2\exp(-9pe^4/32)<2^{-q-2}$. Some real list of at most $q+3$ intervals reaches that error. Round amplitudes toward zero and durations down at mesh $2^{-b}$. The operator error is at most $D(q+3+T)2^{-b}$, at most $e$ with polynomial bit depth. The time cap is preserved. This proves the theorem and explains why no random mixing or lower bound on the rank of an error is assumed.

## 4. A structural classification by cuts

Here there is a much smaller test. Use a rooted tree with $N$ labelled leaves and no unary branches. For each vertex $v$ include $H_v=(\pi/4)P_v$ with $P_v$ the diagonal projector on its descendant leaves, including the root and singletons. Each channel has amplitude bounded by one. A simultaneous pulse lists its nonzero entries (address and signed dyadic amplitude), and a dyadic duration. Addresses use $O(n)$ bits. The time cap is **four**. The combined operator norm is at most the maximum number of vertices on a root-leaf path. Throughout this section "robustly easy" means easy at every inverse polynomial error. Polynomial counts are in $n$.

All these libraries have exactly the entire diagonal torus as capped reachable evolutions with real controls. Set singleton phases in one interval of duration four by choosing the signed amplitudes in $[-1,1]$. No other evolution is possible. Even the exact sets from finite dyadic lists agree. Each angle is $\pi$ times a dyadic, and every such angle admits this form with multiplier in $[-1,1]$ by reduction modulo two. This is why we use the same factor $\pi/4$ everywhere.

Attach a dummy parent of phase one above the root. Cutting edges partitions the tree into components. Give each component one free unit phase except that the dummy component must have phase one. Write $z_i$ for the resulting phase on leaf $i$.

**Theorem 3 (all targets within the commuting tree model).** A family is robustly easy exactly when, at every inverse polynomial tolerance, polynomially many cuts suffice as follows.

* For a general target gate $V$, the operator norm of $\operatorname{diag}(z)-V$ must be within twice the tolerance for some component phases. Equivalently for robust ease, the off-diagonal part of $V$ must have norm smaller than every inverse polynomial eventually, and the leafwise phases $V_{ii}/|V_{ii}|$ (choose one at zero) must admit such componentwise uniform approximation.
* For a transfer $x\to y$, use the following cost of the cut partition, over its leaf components $C$:
$$
 \sqrt{1-\left(\sum_C\left|\sum_{i\in C}\bar y_i x_i\right|\right)^2}.
$$
It must be within the tolerance. This formula also covers zero input weights.

Indeed the product of all records is diagonal. Delete the incoming edge of every addressed vertex, taking the union over the whole list. Only leaves in different components can acquire different phases. Conversely prescribe each cut by the phase ratio to its parent component, and set all these ratios in **one** duration-four pulse. Round the corresponding amplitudes toward zero at mesh $2^{-b}$. With $s$ cuts, error is at most $\pi s 2^{-b}$, so one may start at half the tolerance and use polynomial bits. The gate equivalence follows since diagonal extraction contracts operator norm, hence the off-diagonal remainder of a gate within $\eta$ of a diagonal unitary has norm at most $2\eta$, and radial normalization of its diagonal costs at most $\eta$ more. For states the displayed sum is the largest possible overlap magnitude by aligning component contributions. A component attached to the dummy merely fixes the common phase.

## 5. Comparing two tree libraries by cuts

For a leaf set $S$, write $c_B(S)$ for the fewest edges of tree $B$ whose deletion separates every leaf of $S$ from every leaf of its complement, ignoring the dummy. This is the minimum number of changes of a binary vertex label extending the specified leaf colors. Indeed take components of a separating cut and color each, choosing empty component colors arbitrarily. It is computable bottom up by two numbers per vertex. At a leaf use zero for its prescribed color and infinity for the other. At each internal vertex and parent color $i$ sum over children the lesser of their costs for $i$ and one plus their costs for $1-i$. Take the cheaper root color.

For two libraries let
$$
 W(A,B)=\max_{v\in A} c_B(S_v^A),
$$
where $S_v^A$ is the descendant set. This polynomial-size-in-$N$ comparison uses no target lists.

**Theorem 4.** Inclusion of robustly easy families of $A$ in those of $B$ is equivalent to $W(A,B)=\operatorname{poly}(n)$. This holds separately for gates and for transfers with arbitrary input-output pairs.

For sufficiency each phase on an $A$ block needs at most $W+1$ changes on $B$ including a possible root correction. For a product take the union of all such cuts and apply Theorem 3. The same argument gives an exact finite-bit simulation with polynomial overhead for dyadic lists. Add the integrated dyadic multipliers, reduce modulo two and take successive differences modulo two. Multiplication and addition of polynomially many polynomial-bit dyadics preserve polynomial bit length.

For necessity choose a maximizing block at each size. The phase flip on it takes one entry in $A$. Opposite signs have distance two, so an approximation of operator error strictly below one forces every opposite pair into different components. Hence at least $W$ changes are necessary.

For states, $c_B(S)=k$ also equals the largest number of edge-disjoint paths between opposite-colored leaves. One proof joins the two color classes to a source and a sink by large-capacity arcs, with both directions of each tree edge of capacity one. A minimum cut has capacity $k$. Augment along residual paths until none remain. Integrality and the cut of reachable vertices give an integral flow of that value. Cancel opposite flows and extract the paths, whose leaf endpoints are distinct. For $k>0$ choose $x$ uniform in amplitude on those $2k$ endpoints and zero elsewhere, and ask for the same phase flip. A list with $s$ nonzero entries can break at most $s$ of the paths. The two endpoints on each unbroken path cancel exactly in the overlap, so the overlap magnitude is at most $\min(1,s/k)$. At $k=0$ use the identity task. This proves necessity even with a constant state error bound below one.

**Fixed input refinement.** If the initial vector is prescribed at each size, set $p_i=|x_i|^2$ and replace $c_B(S)$ by the minimum $c_B(S')$ over sets with $p(S\triangle S')\le\delta$. Take the maximum over $A$ blocks as before. Inclusion of all robustly easy transfers from this input holds exactly when this quantity is polynomial for every inverse polynomial $\delta$.

For sufficiency start with $s\ge1$ addressed blocks of a short list reaching half the desired error $\eta$. Replace each block with a surrogate using $\delta\le\eta^2/(16s)$, choosing an inverse polynomial using a polynomial upper bound on $s$. The union of the discrepancies has weight at most $s\delta$, costing vector norm at most $2\sqrt{s\delta}$. For necessity choose a worst block for the given $\delta$ and its phase-flipped target. State error $\epsilon$ gives vector distance at most $\sqrt 2\epsilon$ after one common phase change. Classifying each constant-phase component by its nearer sign gives a wrong weight at most $2\epsilon^2$, since assigning the wrong sign costs at least one in pointwise squared error. Take $2\epsilon^2\le\delta$. This argument permits adversarially chosen targets as befits nonuniform families.

## 6. Strict separations and limits

For $N=2^n$ index leaves by bit strings. Use complete binary trees testing bits in ordinary and reverse order. The first split of either tree alternates across every sibling pair of the other. Thus $W\ge N/2$ in both directions by disjoint paths. With the uniform input the overlap bound applies to all leaves. Both libraries have $2N-1$ norm-$\pi/4$ generators, combined norm at most $n+1$, logarithmic addressing, identical tree shape, identical amplitude and time caps, and identical capped reachable sets even for finite records. They exhibit incomparable easy classes. Extend by equal libraries on other dimensions if desired.

Instead reverse the last $\lfloor n/2\rfloor$ levels only within one fixed subtree of that height. The same path test gives superpolynomial gate cost in both directions. For a uniform fixed input, the entire modified subtree has weight at most $2^{-n/2}$. Every changed block may be replaced by the empty set and every other block is available. Thus the fixed-input classes now agree.

These are comparisons of **description** cost. The hard side can use one long vector of amplitudes in one interval. Enabling exponentially many addressable controls is material. In a dense polynomial-channel box with polynomial time and polynomial sum of generator norms, averaging over short intervals makes every reachable gate robustly easy, as shown in [issue 3011](https://github.com/OpenRSI-Foundation/physics-commons/issues/3011). The constant-time separation here uses a different common architecture for both members of the comparison. See [source and scope notes](review.md).

## 7. Why simultaneous width matters even with many addresses

**Theorem 5.** In the bounded-active-width model of §3, suppose $T$ and the bound $K$ on the norm of any allowed instantaneous Hamiltonian are polynomial in $n$. Every endpoint in the closure of real capped reachability is robustly easy, **even with exponentially many labels and a nonconvex set of allowed instantaneous Hamiltonians**, meaning any label is allowed at each step but averaging two labels need not be allowed. No transition rules between successive pulses are imposed. In particular equal reachability then gives equal robust easy classes.

Pad any real finite schedule with zeros. The trivial cases $K=0$ or $T=0$ are immediate. On one of $m$ equal time windows of length $a=T/m$, let $H$ be its Hamiltonian sampled at a uniform time. Write $\bar H$ for its mean. For $q$ independent samples let $Y_j=H_j-\bar H$, with norm at most $2K$. For integer $r=n$,
$$
 \mathbb E\left\|q^{-1}\sum_j Y_j\right\|^{2r}
 \le q^{-2r}\mathbb E\operatorname{tr}\left(\sum_jY_j\right)^{2r}
 \le N(2Kr)^{2r}q^{-r}.
$$
In the noncommuting expansion any index occurring once gives zero by conditioning. All remaining words use at most $r$ indices. They can be encoded by $r$ labels with repetition and a word of length $2r$ on $r$ letters. Bound each absolute trace by $N(2K)^{2r}$. Since $N^{1/(2r)}\le\sqrt2$, some sample has mean error at most $3Kr/\sqrt q$.

Play those actual labels and amplitudes sequentially for $a/q$ each. Each window propagator differs from its first-order integral approximation by at most $K^2a^2/2$, by integrating the unitary evolution twice. Telescoping gives total operator error at most
$$
 K^2 T^2/m+3TKr/\sqrt q .
$$
Both counts can be polynomial at inverse polynomial tolerance. Round this list as in §3 with the remaining error allowance and pass to closure by approximating the target first. Any robustly easy family must approach the reachable sets to every inverse polynomial accuracy, and the converse now follows by this uniform compression. The same holds for transfers by continuity.

In §6 a broad real pulse can have exponentially many active coefficients even though its norm is polynomial. The norm bound alone therefore cannot replace the width hypothesis.
