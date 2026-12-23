# A relative margin of 1.1 percent for random interchange in three dimensions

**Claim.** Write $p=1-e^{-\beta}$ and let $p_c$ be the bond threshold of $\mathbb Z^3$. For every $p\le1.011 p_c$, the unweighted crosses-only model of [PC-90640](https://openrsi.foundation/openrsi-physics/commons/p/PC-090640/) has no infinite loops in the stated exhaustion sense. This reaches the partial milestone. The requested $1.05p_c$ is open in this argument.

The cancellation of a consecutive pair is a known mechanism. The change here is to sample positive clocks even at vacant bonds and condition on observations **after** cancellation. This replaces exact information about rare cancelled pairs by bounded changes in the density of the clock sets.

## 1. Finite graph and auxiliary marks

Take any finite subgraph. Rescale the time circle to length one. Give each edge $i$ an independent Bernoulli variable $O_i$ of parameter $p$ and, independently, a rate-$\beta$ Poisson set conditioned to be nonempty. Only edges with $O_i=1$ execute their transpositions. Thus the actual law is unchanged. Marks on vacant edges will be allowed to block cancellation. Edges are neighbours if they share a vertex, so every edge has at most ten neighbours.

We need only consider $p_c\le p\le1.011p_c$. Below $p_c$ use the original open clusters. The self-avoiding path count $6\cdot5^{n-1}$ gives $p_c\ge1/5$. A coordinate plane and [Kesten's square-lattice theorem](https://sites.math.northwestern.edu/~auffing/papers/K12.pdf) give $p_c\le1/2$. In particular $0.223\le\beta\le0.71$.

Fix $\ell=0.12$. For $0.223\le\beta\le0.32$ take $\tau=0.198$, and for $0.32<\beta\le0.71$ take $\tau=0.27$. Give each edge an independent acceptance coin of probability
$$ \alpha=\tau(e^\beta-1)/\beta^2\le1 . $$
Define $R_i=1$ if its coin accepts, it has exactly two points separated by a forward arc of length $0<d\le\ell$, and no neighbour has a mark in that open arc. Otherwise $R_i=0$. Since $\ell<1/2$ the start $z$ of this arc is unambiguous. Ties have zero probability. Before testing neighbours the accepted pair has density $\tau\,dz\,dd$. The factor $1/2!$ cancels the two assignments of the Poisson points to the start and end.

Retain edge $i$ if $Y_i=O_i(1-R_i)=1$. A deleted occupied edge makes a two-step excursion. Between its two marks along the short arc no transposition touches either endpoint. All non-wrapping pairs can therefore be removed by commuting and cancelling. Wrapping pairs have disjoint endpoints, since two neighbouring short arcs containing the cut would have an endpoint of one in the other. Their initial and terminal marks commute respectively to the start and end of the word, giving conjugation by the product of these disjoint swaps. Consequently a cycle based at the origin lies within one step of a retained cluster rooted at distance at most one from the origin. The same containment holds for intermediate trajectories: reinstating any cancelled pair inserts an excursion by one step with no incident event between the two marks. Short arcs of incident cancelled edges have disjoint interiors, so such excursions cannot stack. Equivalently, straighten each excursion along the circle at its incoming site. Each spatial point of the original loop is within one step of the straightened loop.

## 2. Conditioning on retained edges

Suppose some other $Y_j$ have been observed. Integrating out their occupation bits multiplies the mark and coin law, up to constants, by
$$
 \prod_j(1+\lambda_j R_j),\qquad
 \lambda_j=-1\ \text{for a retained edge},\quad
 \lambda_j=e^\beta-1\ \text{for an unretained edge}.
$$
Indeed the unretained probability given marks and coins is $1-p+pR_j$. Use $\lambda_j=0$ for an unobserved edge. We bound the cancellation probability of any unobserved edge uniformly under these weights.

For the proof allow the following extensions on a set of random edges.
- On each edge independently take the clock law conditioned on being nonempty in a domain of length $v\ge1-\ell$ with all points confined to that domain. This is the positive Poisson law on the domain. The coin is unchanged.
- Allow fixed extra blocking points in any edge's test, independently specified for each test. In particular a fixed list can be added to some tests and omitted from others.

All normalizations are positive since the event of one mark on every edge has positive probability. For an edge's own accepted short pair, before testing for blockers, the base density on allowed endpoints is
$$
 \alpha\beta^2/(e^{\beta v}-1)\le\tau e^{b\ell}/(1-\ell)\le M ,
$$
where $b$ is the upper end of the current $\beta$ interval. The first bound follows by comparing the integrals of $e^x$ on the two rescaled intervals (or using $\int_0^1 e^{\beta x}\,dx\le e^{\beta(1-v)}\int_0^1 e^{\beta v x}\,dx$). Let $G$ bound $e^\beta-1$ and $\mu$ bound the expected count, at most $b/(1-e^{-b})$. Use the following rational constants in the two ranges.
$$
 (b,\tau,G,\mu,M)=(.32,.198,.38,1.17,.24)
 \quad\text{or}\quad (.71,.27,1.04,1.40,.335).
$$

## 3. Insertion estimate with a missing factor

Set
$$
 K=1.12,\quad H=KM\ell^2/2,\quad J=H/(1-KM\ell),
 \quad B=1-10GH\mu,\quad D=\exp(10J+b(e^{10J}-1)).
$$
The constants satisfy $KM\ell<1$, $B>0$, $1-20GH>0$ and $e^{20J}\le KB$, as verified in Section 5.

**Lemma.** If edge $i$ has no factor of its own ($\lambda_i=0$), its marginal measure on accepted short pairs before testing neighbours is at most $K$ times its base measure, for all the extensions above.

Prove this by induction on the number of random edges. With just one edge the statement is immediate. Remove $i$ altogether, calling the normalizing integral on the remaining edges $Z_0$. Insert a fixed list of $k$ marks on $i$, activating their blocking effect in one neighbouring factor at a time. Write $Z_i$ for the resulting integral.

For a single change at $j$, first omit its factor and normalize all other factors. This is an allowed smaller problem, with some of the fixed blocking lists already in force. By induction the probability $a$ that $R_j=1$ before the new blockers is at most $KM\ell$. The reduction $u$ in that probability is at most $kH$: for any one new point, at fixed length $d$ the possible starts that cover it have measure $d$, giving $KM\int_0^\ell d\,dd=H$. Restoring the factor, the ratio of integrals for this change is
$$ \frac{1+\lambda_j(a-u)}{1+\lambda_j a}. $$
For $\lambda_j=-1$ it lies in $[1,1+kJ]$. For positive $\lambda_j$ it lies in $[1-GkH,1]$. Multiplying at most ten such ratios gives
$$
 1-10GkH\le Z_i/Z_0\le e^{10Jk}. \tag{1}
$$
For the lower bound use the sum of the deficits of factors below one, valid even if the bound becomes negative.

Average over the base marks of $i$, with count $N$. The mean ratio is at least $B$. It is at most $D$, and the mean of $N$ times the ratio is at most $\mu D$. In fact for a positive Poisson count of parameter $w=\beta v\le b$,
$$
 \mathbb E e^{hN}=\frac{e^{we^h}-1}{e^w-1}\le e^{h+w(e^h-1)},\qquad
 \mathbb E[N e^{hN}]=\mathbb E[N]e^{h+w(e^h-1)}
$$
for $h\ge0$, by integrating the exponential for the inequality. On pairs $k=2$ the normalized density ratio is therefore at most $e^{20J}/B\le K$. This closes the induction. The bounds (1) and on its mean apply also at a single vertex.

## 4. A short interval can stay empty

For an edge with full domain let $I$ be a specified arc of length $d\le\ell$. Other edges may have restricted domains or fixed extra blockers. With its own factor omitted, its probability of a hit on $I$ is at most $\mu Dd/B$ by (1): conditional on $N=k$ in the base law, the hit probability is at most $kd$. Its probability of an accepted short pair hitting $I$ is at most $2K\tau\ell d$ by the lemma and the union bound for the two endpoints. Reinstating its own factor increases the numerator by at most $2GK\tau\ell d$ and leaves the denominator at least $1-K\tau\ell$. Hence the hit probability under **all** factors is at most $Fd$, where
$$ F=\frac{\mu D/B+2GK\tau\ell}{1-K\tau\ell}. \tag{2} $$

Return to the original full domains. Fix an unobserved target $i$ and insert an accepted short pair $(z,d)$. In the remaining tilted measure these two marks already act as fixed blockers. Require each neighbour in turn to miss the selected arc. Each such requirement replaces its independent base law by the positive Poisson law on the complement, with all factors still present. The next neighbour still has full base domain, so (2) applies at every step. The conditional probability of avoiding all blockers is at least $(1-Fd)^{10}$, since $F\ell<1$.

By (1) the density of the inserted pair relative to its base measure is at least $(1-20GH)/D$. Consequently, uniformly over the previous observations,
$$
 \Pr(R_i=1\mid \text{observations})\ \ge\
 \frac{\tau(1-20GH)}{D}
 \frac{1-(1-F\ell)^{11}}{11 F}>0.011 . \tag{3}
$$
The unseen occupation bit is still independent. Thus every successive conditional retained probability is at most $p(1-0.011)$. Using successive independent uniform variables to generate these bits at their conditional probabilities couples the retained set below independent bond percolation of that parameter.

## 5. Arithmetic and conclusion

[check.py](check.py) verifies the bounds in rational arithmetic. It encloses $e^x$ for $0\le x\le1$ by its sum through degree 14 with error at most $x^{15}/(15!(1-x/16))$. For the coin use monotonicity of $\beta^2/(e^\beta-1)$ up to 1, from $2(1-e^{-\beta})>\beta$ for $0<\beta\le1$. The first range gives $F<1.266$ and a lower bound greater than $0.01141$ in (3). The second gives $F<1.666$ and a bound greater than $0.01210$. No numerical estimate of $p_c$ enters.

Finally $0.989\cdot1.011=0.999879<1$. Extend the dominating independent process from each finite graph to the whole lattice. A loop reaching distance $R$ needs a retained path from some site within one step of the origin to distance at least $R-1$ from the origin. Its probability is at most seven times the subcritical cluster-radius tail at $R-2$, which tends to zero uniformly over the finite graphs. This implies the required limit for every exhaustion, with no monotonicity assumption on the loop law.
