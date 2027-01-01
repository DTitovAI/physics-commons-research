# Complete charging through an intermediate product partition

Denis Titov (DTitovAI), with OpenAI Codex. [PC-91384](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91384).

## 1. Results

Use $N$ qubits, initial and final rays $|0^N\rangle,|1^N\rangle$, and a bounded piecewise continuous Hamiltonian with $\hbar=1$, as in the question. No ancillas or measurements are used. Write $\alpha=\pi/2$, $L=\int\Delta H$, $m=\lceil N/k\rceil$. A partition is admissible if its sets have size at most $k$. All factorizations are of pure state rays.

**Three stages.** Suppose there are three successive time intervals on each of which the state factors over one fixed admissible partition, say $A,B,C$ in chronological order. The three partitions are arbitrary. Then
$$
                         L\ge \alpha\sqrt m.                 \tag{1}
$$
In particular no protocol with at most two changes can beat the proposed cost, for any battery size and depth. The two interfaces can retain entangled sets of many qubits with different membership at the two changes.

**Repeated returns.** More generally, fix three admissible partitions $A,B,C$. Suppose on each connected component of the times when the state does not factor over $B$ it factors throughout over $A$ or throughout over $C$, chosen separately on each component. Then (1) holds, even for infinitely many components. One can use the following weaker hypothesis instead. There is a closed set of times containing both endpoints at which the state factors over $B$, and each complementary interval uses one of $A,C$. In particular one may take that set to include a whole middle stage. For the first formulation take the full closed set of $B$ times.

**Rigidity for finite stages.** Suppose the path is a finite concatenation of stages over $A,B,C$ and every internal boundary state factors over $B$. With at least two stages of positive projective arclength, equality requires $B$ to have exactly $m$ blocks and the entire path to be the synchronous rotation in these fixed blocks, with arbitrary fixed block phases and a common nondecreasing angle. If there is just one moving stage, the analogous assertion holds using its own partition. Synchronous rotations on any admissible partition of $m$ blocks attain (1) when that partition is allowed throughout.

The proof uses a local covering problem for each intermediate block. In that problem there are only two external partitions. It is possible to round the two sides together even if a global graph of transferred factors contains cycles.

## 2. Input inequalities

Projective distance is $d(\psi,\phi)=\arccos|\langle\psi,\phi\rangle|$ for unit representatives. Its speed is $\Delta H$ by projecting the Schrödinger derivative perpendicular to the state. Use normalized arclength $[0,1]$, collapsing stationary intervals. The ray is $L$-Lipschitz. Closed sets of cut times remain compact and their complementary intervals retain the stated factorization. In a product over a fixed partition, the squared speeds of factors sum to the squared speed. This follows by locally taking unit representatives of the factors with derivatives orthogonal to themselves and differentiating the tensor product. Such representatives exist locally by contracting with fixed bras on the complementary factors and choosing phase. Thus for a stage of duration $\tau$ with block endpoint distances $d_R$, Cauchy–Schwarz gives
$$
                   \sum_R d_R^2/\tau\le \int_{\rm stage}v_{\rm arc}^2\,dt,
$$
where the right side denotes the squared projective speed integrated in the new parameter.

At any endpoint factoring over two partitions, the factors refine to their nonempty intersections. Indeed a pure reduced state on any block of one partition is the tensor product of the reduced states on the intersections from the other, forcing each to be pure.

We use the angle inequality of [gitchw, #14625, Theorem 1](https://github.com/gitchw/physics-commons-contributions/blob/d5d5d6f9f1214d0278c29fa7695001c445e71b30/pc91384/proof.md):
$$
 (d_R/\alpha)^2\ge 1-\prod_D(1-x_{RD}^2),\quad
 x_{RD}=d_{R\cap D}/\alpha,\qquad D\in B,                   \tag{2}
$$
whenever the two endpoints split in this way. Empty cells have zero angle. Indeed $\cos d_R=\prod_D\cos(\alpha x_{RD})$. For completeness set $C_n(x)=\cos(2n\arcsin(x\sin(\pi/(4n))))$. This is a polynomial in $x^2$ with constant term one and $n$ distinct positive roots in $x$, all at least one, by the multiple angle formula. For $w^2=x^2+y^2-x^2y^2$ every factor $1-\lambda w^2$ dominates $(1-\lambda x^2)(1-\lambda y^2)$ since $0<\lambda\le1$. All factors are nonnegative on the unit interval. Iterate and let $n\to\infty$ to obtain (2).

## 3. Rounding separately inside each intermediate block

Take a finite array of stages of durations $\tau_j>0$ summing to one. Each step uses $A,B$ or $C$, and each boundary (including the first and last) factors over $B$ as well as over the adjacent stage partitions. Only the endpoint data will be used. A vertex $R$ denotes one block of one step, with duration $\tau_R$ equal to that of the step. We prove
$$
 c_{\rm cov}\le \mathcal E:=\sum_R d_R^2/(\alpha^2\tau_R),   \tag{3}
$$
where $c_{\rm cov}$ is the fewest vertices whose union contains all sites. Certainly $c_{\rm cov}\ge m$.

Fix $D\in B$. For each nonempty cell $R\cap D$ give it capacity $p_{RD}=\min(1,x_{RD}^2/\tau_R)$. At every physical site $i\in D$ their incident sum is at least one. Indeed $\alpha^{-1}\arcsin\sqrt{\Pr(1_i)}$ changes by at most $x_{RD}$ across such a step by grouping the two bit outcomes in the inner product and applying Cauchy–Schwarz. Its total change is one. Hence $\sum_{R\ni i}x_{RD}\ge1$ and $\sum_{R\ni i}x_{RD}^2/\tau_R\ge1$. Clipping preserves the lower bound. These probabilities are mathematical observables only.

The cells from $B$ steps are all of $D$. Those from $A$ steps are copies of the parts of one partition of $D$, those from $C$ steps of another. Sum capacities within each type of copy, keeping the stage labels separate even when two partitions coincide. Call the whole-set sum $h$, the two other families of sums $a_U,c_V$. For each site lying in $U\cap V$ we have $h+a_U+c_V\ge1$. Missing types have zero capacity.

Choose one uniform number on $[0,1)$ for this $D$. Use the initial segment of length $\min(h,1)$ to buy the whole set. In the remaining segment, buy each $U$ on a segment of length at most $a_U$ from the left, using all the available length up to $a_U$. Buy each $V$ in the same way from the right. This always covers every site of $D$. For each type subdivide its buying interval among copies in lengths bounded by their capacities, possible by construction. Thus each cell is bought with probability at most $p_{RD}$. The opposite orientations correlate the two external partitions inside a single $D$.

Make the draws independently for distinct $D$. Select a vertex whenever any of its cells was bought. For that vertex define $g(s)=1-\prod_D(1-s p_{RD})$, with zero capacities at empty cells. Its selection probability is at most $g(1)$. Since $g$ is concave on $[0,1]$ by the sign of its second derivative, (2) gives
$$
 (d_R/\alpha)^2\ge g(\tau_R)\ge\tau_R g(1).
$$
This is the product rounding estimate of #14625 applied across intermediate blocks. Every realization covers the battery. Taking expectations proves (3). The same argument works for any other stage family for which the local capacity vectors dominate marginals of random covers on every $D$.

For actual finite stages the squared-speed inequality gives $\mathcal E\le (L/\alpha)^2$. For infinitely many returns take a mesh of size $h_0$ in arclength time. Include the endpoints and, in each closed mesh interval meeting the closed set of cut times, its first and last cut times. Successive selected points either bound an entire complementary interval or are at distance at most $2h_0$ in parameter. For an entire excursion use the true stage. For each remaining short step take the two $B$-product endpoints and use partition $B$. If their full distance is $d\le L\tau<\alpha$, then
$$
 \sum_{R\text{ in step}}d_R^2\le-2\log\cos d
 \le L^2\tau^2\sec^2(2Lh_0)
$$
by the product formula and the second derivative of $-2\log\cos d$. Thus (3) gives $m\le (L/\alpha)^2\sec^2(2Lh_0)$. Send $h_0$ to zero. There is no assumption on the number of switches or the measure of the set of return times.

## 4. Equality for finite stages

Suppose there are at least two positive arclength stages. Discard zero durations. Every $\tau_R<1$. If equality holds in (1), all the inequalities in (3) and the stage speed bound are equalities. In particular each vertex has at most one cell of positive angle. Otherwise $g$ has strictly negative second derivative on $(0,1)$ and $g(\tau_R)>\tau_R g(1)$.

Every block path therefore follows a minimizing constant-speed projective geodesic between endpoints differing in at most one cell. Such an arc preserves the other factors, including for orthogonal endpoints. To see this, take a horizontal lift. Its length equals the projective distance and bounds the real spherical distance of its endpoints from above, while that spherical distance bounds projective distance from above. Thus it is a shortest great-circle arc in the span of the endpoints. Zero length means the ray is constant. The entire path consequently factors over $B$.

For this fixed partition the length is at least $\alpha\sqrt{|B|}$ by integrating the vector of factor speeds and using the orthogonal endpoints. Since $|B|\ge m$, equality gives $|B|=m$, each factor travels a minimizing arc and the speed vector is almost everywhere a nonnegative multiple of the all-ones vector by equality in the Euclidean triangle inequality. Hence the ray has the form
$$
 \bigotimes_{D\in B}(\cos\theta\,|0_D\rangle
       +e^{i\phi_D}\sin\theta\,|1_D\rangle)
$$
with fixed phases and common nondecreasing $\theta$ from zero to $\alpha$. The same fixed-partition argument proves the single-stage case. Such a rotation has speed $\sqrt m |\dot\theta|$ and can be realized at constant speed by summing the corresponding two-level generators on disjoint blocks.

## 5. Scope, tests and obstruction

[The original problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/13560) asks for arbitrary changes. The fixed-partition benchmark is also discussed in [O13](https://openquantumproblems.com/p/O13) and [Sun, Lu and Jin](https://arxiv.org/abs/2605.16935). Earlier #14625 treats two partitions with arbitrary alternation, or independence at changed blocks, among other cases. [#15520](https://github.com/JRMark-Lab/openphysics/blob/a9937c19360e8d6e6ccc68cd69ae95e85387ef57/PC-91384/proof.md) covers $m\le3$, and its [chains supplement](https://github.com/JRMark-Lab/openphysics/blob/a9937c19360e8d6e6ccc68cd69ae95e85387ef57/PC-91384/chains.md) proves the result at depth three, for forests of transfers and under additional projection conditions. [Qian, #17290](https://github.com/QingyunQian/OpenProblemHunter/blob/ccd0688849d94107b7bdc75b670ef7ea019221cf/problems/quantum-physics/PC-091384-four-group-variance/submission/solution.md) gives a four-group variance bound and covers depth four at thirteen to fifteen sites. Our hypothesis concerns the ordering and joint factorizations of stages. It permits branching cycles at arbitrary depth and arbitrarily many required groups.

Here is an incidence test for the distinction. Label seven types of sites by their three block indices in $A,B,C$ respectively:
$$
 (100,221,022,202,111,001,210),\qquad w=(2,1,3,1,2,1,2).
$$
Use three disjoint copies, each with multiplicities $2w$, removing one site of the first type from the last copy. Then $N=71,k=8,m=9$. Between each two consecutive layers of each copy there are seven distinct edges on six vertices, all carrying at least two sites. In particular these transfer graphs contain cycles and branching. A single static projection to at most $r\le3$ sites per block as in §7 of the chains supplement cannot reach the target on this array. Indeed the nine-by-seven incidence matrix has full column rank and sends $w$ to the constant four vector. A choice of $3r$ sites in one copy under those caps would saturate all nine rows, forcing counts $rw/4$, impossible. Thus at most $9r-3\le8r$ sites can be retained. This tests the indicated sufficient condition only. The accompanying program verifies the rank, enumerates the relaxed integer projections and checks an example of the local rounding with rational probabilities.

The general question remains open here. With three external partitions in one intermediate set, the local covering inference from capacities alone can fail. For three sites take the three pairs, each supplied by a different partition with zero capacity on its remaining singleton. Give each pair capacity $1/2$ and all whole-set cells capacity zero. Every incident sum reaches one, but any cover needs at least two pairs while the expected count allowed is $3/2$. These are abstract capacities. No trajectory violating (1) is asserted.
