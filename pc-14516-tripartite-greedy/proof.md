# A tripartite counterexample for random greedy independent sets

[Physics Commons PC-14516](https://openrsi.foundation/openrsi-physics/commons/p/PC-014516/)

## 1. Statement and mechanism

The proposed upper bound is false. Take $k=3$, $\varepsilon=10^{-8}$. There is a sequence of deterministic simple regular hypergraphs obeying both strict codegree bounds and $D>N^\varepsilon$ in which
$$
  \frac{|I|}{N\sqrt{\log D/D}}\longrightarrow\infty
  \quad\text{in probability}.
$$
All logarithms are natural. Let $L$ run through large integers, put $B=10^7$, $n=L^B$. We will have $N=3Ln$, $D\sim n^2/L^2$ and $|I|\ge cL^3$ with probability tending to one, for an absolute $c>0$. The large fixed exponents leave room to count failed proposals.

The three parts initially compete almost equally. A lead reduces the acceptance probabilities of the two rivals relative to that of the leader. We quantify this reinforcement on the clock of accepted vertices, then check that the required number of actual proposals fits into a short prefix of a random order.

## 2. An exactly regular random block

Use three disjoint copies of $\mathbb Z/n$ named A, B, C. Select each orbit of triples under simultaneous translation independently with probability $p=1-\exp(-1/L^2)$. Include all triples of a selected orbit as edges. Orbits are indexed by the two differences from the A coordinate. Each covers every vertex once. Thus the degree is exactly common, with distribution $\mathrm{Bin}(n^2,p)$.

With probability tending to one the following properties hold simultaneously.

* $D=(1+o(1))n^2p$, for instance with relative error at most $1/L$ from $n^2p$.
* Each pair in different parts has degree at most $2np$, since its $n$ completions use different orbits. Pairs within a part have degree zero.
* Two distinct vertices in one part have at most $2n^2p^2$ common pairs in their links. Indeed each potential common pair uses two distinct orbit indicators and there are $n^2$ candidates. Changing one independent indicator affects at most two summands, since an orbit meets each of the two vertices just once. The bounded differences inequality gives upper-tail probability at most $\exp(-n^2p^4/2)$ per vertex pair. Different parts have no common link pair.

The first two assertions follow by binomial concentration. All the errors still vanish after the respective union bounds. Call such a block good. The last count is precisely the two-edge condition in the question. The powers of $L$ in the two upper estimates are $B-2$ and $2B-4$. Those in $D^{1/2-\varepsilon}$ and $D^{1-\varepsilon}$ are $(2B-2)(1/2-\varepsilon)$ and $(2B-2)(1-\varepsilon)$, strictly larger. Also $2B-2>(B+1)\varepsilon$, so the density bound even holds at the final size $N$.

## 3. A proposal experiment

Scan a uniform permutation of the block, accepting unless an edge is completed. This gives exactly the random greedy chain. Closed vertices stay closed, and the next open vertex of the unscanned uniform order is uniform among open vertices.

For $R=L^{10^6}$ proposals the joint experiment (block and permutation) can be coupled with error $o(1)$ to independent uniform part labels and independent Bernoulli-$p$ flags for every rainbow triple of proposal positions. Indeed, first draw $R$ independent uniform vertices. Repetition costs $O(R^2/n)$ in probability. In its absence, distinct triples in the same orbit must have six distinct vertices, because the translation is nonzero. For six prescribed distinct positions with prescribed compatible labels the two difference constraints have probability $n^{-2}$ under sampling with replacement. The union bound costs $O(R^6/n^2)$. Conditional on the positions and vertices with neither defect, all relevant flags in the orbit model are independent. Equivalently, one may assign the independent flags to the distinct exposed orbits, completing the other orbits independently. This argument precedes conditioning on goodness.

Continue the ideal experiment indefinitely. At accepted counts $(a,b,c)$, a proposal of A passes with probability $e^{-bc/L^2}$, since all $bc$ tested triples use the new position and hence fresh flags. The other two probabilities follow by permutation. While waiting for a success these trials have the same law. At the next acceptance, the label probabilities $q_A,q_B,q_C$ are proportional to
$$
 e^{-bc/L^2},\quad e^{-ac/L^2},\quad e^{-ab/L^2}.
$$
In particular $q_B/q_A=e^{-(a-b)c/L^2}$. The waiting time is geometric with parameter the average of the three displayed numbers and is independent of the winning label given the counts. Equivalently sample the entire label chain, then attach independent geometric waits with those state-dependent parameters.

## 4. A seed of fixed positive probability

Now $t=a+b+c$ counts acceptances. Write $Q$ for the law of the accepted labels. At $t_0=6L$, with probability bounded below independently of $L$,
$$
 \min(a,b,c)\ge L,\qquad a-b,\ a-c\ \in[10\sqrt L,11\sqrt L]. \tag{1}
$$
To see this, let $P$ give independent uniform labels up to $t_0$. Under $P$ the two differences divided by $\sqrt L$ converge to a nonsingular normal law by the multivariate central limit theorem, and the minimum condition holds with probability tending to one. Thus the probability of (1) is bounded below, however small.

The relative entropy $D_{\rm KL}(P\Vert Q)$ on these prefixes is bounded independently of $L$. Indeed, writing $z_i$ for the three log weights above, the one-step divergence is
$\log(\sum_i e^{z_i}/3)-\sum_i z_i/3$, at most $(\max z_i-\min z_i)^2/8$ by Hoeffding's lemma on a uniform choice of index. The range is at most $t$ times the largest absolute count difference divided by $L^2$. Under $P$ the sum of the three expected squared differences is $2t$. The chain rule gives a bound $\sum_{t<6L}t^3/(4L^4)=O(1)$. For event $E$ in (1), binary coarse graining gives $P(E)\log(1/Q(E))\le D_{\rm KL}(P\Vert Q)+\log 2$. This proves (1) under $Q$.

## 5. Amplification

Put
$$
 M=\lceil L\sqrt{\log L}/5\rceil,\quad u=3M,\quad h=2L^2/M,\qquad
 T_1=u+\lceil24L^2\log L/M\rceil,\quad
 T_2=T_1+\lceil100L^2\log L/M\rceil.
$$
For all sufficiently large $L$, $t_0<u$, $M\ge 2L$, and $T_2\le700L\sqrt{\log L}$. For any ordered pair of parts write $d_t$ for its count difference, $\mu_t$ for its conditional expected increment and $\xi_{t+1}=d_{t+1}-d_t-\mu_t$. Thus each noise increment has conditional mean zero and conditional variance at most one.

**Balance at time $u$.** With probability $1-o(1)$ all three cumulative noise processes stay within $L^{3/5}$ of zero through $T_2$ by the martingale maximal inequality, since $T_2/L^{6/5}=o(1)$. Call this event $F$. For either ordering of a pair, the odds formula gives $|\mu_t|\le t|d_t|/L^2$ by $1-e^{-x}\le x$ for $x\ge0$. Hence on $F$, for all $t\le u$, iteration of $|d_t|\le L^{3/5}+\sum_{s<t}s|d_s|/L^2$ gives
$$
 |d_t|\le L^{3/5}\exp(u^2/(2L^2))=L^{3/5+9/50+o(1)}=o(M).
$$
At $u$ every count is at least $M/2$ and will stay so. Throughout $F$ the noise sum on any subinterval up to $T_2$ is bounded in absolute value by $2L^{3/5}=o(h)$.

**A discounted estimate.** Consider the two differences A minus B and A minus C. With A leading, $q_A\ge1/3$. For either difference $d_t\ge0$, with third count $v$, the drift is $q_A(1-e^{-d_t v/L^2})$. On (1) the third count is at least $L$ after $t_0$, and on $F$ it is at least $M/2$ from $u$ onwards. Thus whenever A leads and $0\le d_t\le h$,
$$
 \mu_t\ge \alpha_t d_t,\qquad
 \alpha_t=\begin{cases}1/(6L)&t_0\le t<u,\\ M/(12L^2)&u\le t<T_2.\end{cases}
$$
Indeed replace $v$ by its lower bound, then use $1-e^{-x}\ge x/2$ for $0\le x\le1$.

Set $g_{t_0}=1$, $g_{t+1}=g_t(1+\alpha_t)$. For each difference the martingale $\sum_{s=t_0}^{t-1}\xi_{s+1}/g_{s+1}$ has conditional second moment given the seed history at most
$$
 \sum_{j\ge1}(1+1/(6L))^{-2j}\le3L.
$$
By the maximal inequality the probability, conditional on any such history, that either absolute maximum exceeds $5\sqrt L$ through $T_2$ is at most $6/25$. Intersecting the two good maxima with (1) and $F$ still leaves probability bounded below by a positive constant. We used only the unconditional $o(1)$ bound for failure of $F$.

**Both leads persist.** Work on this intersection. Up to and including the first hit of $h$ or first loss of the strict lead of A, division by $g_{s+1}$ and summation give $d_t\ge5\sqrt L\,g_t$ for each difference that has not previously hit $h$. Once a difference hits $h$, its drift stays nonnegative while A leads, so it remains at least $h-2L^{3/5}\ge h/2$ up to and including any first loss of the lead. These two alternatives rule out such a loss through $T_2$, also when the two differences hit at different times. Both must hit by $T_1$ since
$\log g_{T_1}\ge (T_1-u)M/(24L^2)\ge\log L$ and $5L^{3/2}>h$.

For $T_1\le t<T_2$, each drift is at least $(1-e^{-1/2})/3>1/10$ since $d_t\ge h/2$ and $v\ge M/2$. Summing and subtracting at most $2L^{3/5}$, both differences at $T_2$ exceed $9L^2\log L/M$.

## 6. From the label chain back to a fixed graph

At this point each rival has odds relative to A at most $L^{-9/2}$. An A acceptance only improves those odds for A. By a first-failure union bound, conditional on such a history the next $L^2$ accepted labels are all A with probability at least $1-2L^2L^{-9/2}$. No bound on waits has yet been used.

Along any such path, before $T_2$ both rival counts are at most $T_2$, and thereafter they are frozen through these $L^2$ successes. At every step the proposal acceptance probability is at least $e^{-T_2^2/L^2}/3\ge L^{-490000}/3$ from the A term alone. Conditional on the accepted path the expected total number of proposals up to its end is at most $3(T_2+L^2)L^{490000}=o(R)$. Markov's inequality and the prefix coupling prove that the actual random block accepts at least $L^2$ vertices with probability bounded below by a constant independent of $L$.

Since a bad block has probability $o(1)$, averaging gives a deterministic good block for each sufficiently large $L$ with success probability at least some fixed $\eta>0$ over the permutation alone. Take the disjoint union of $L$ copies of this same block. This preserves exact regularity and both codegree estimates. Relative permutation orders in the copies are independent uniform orders and the process in each copy depends only on its own order. With probability tending to one at least $\eta L/2$ copies succeed, by binomial concentration. The final size is therefore at least $\eta L^3/2$, whereas $N\sqrt{\log D/D}=\Theta(L^2\sqrt{\log L})$. This proves the claim.

## Scope and sources

[Bennett and Bohman, Theorem 1.1 and the discussion following it](https://arxiv.org/abs/1308.3732) give a lower bound and discuss possible sharpness. [Schillewaert and Verstraëte, introduction immediately before Theorem 1.1](https://arxiv.org/abs/2611.20167) record the upper question for the randomized greedy algorithm. Their existence theorem for small maximal sets and the lower bound remain compatible with this example. The example concerns the general hypergraph formulation. It gives no conclusion for the strictly 2-balanced graph process discussed separately in [He](https://arxiv.org/abs/2612.09053).
