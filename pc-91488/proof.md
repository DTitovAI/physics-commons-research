# An exponential obstruction to scanning a square torus with finite memory

Denis Titov · PC-91488

## Statement

For the [problem of Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/14413) I obtain, for every integer $d\ge1$,

$$
 \boxed{\displaystyle \Delta_d\ \ge\ \frac{4^{-4d}}{51200}.}
$$

In particular one may use $C=24\log 2$ in the question. The estimate is uniform in the transition table once $L$ is sufficiently large depending on $d$. Quarter-turn symmetry can be dropped.

The proof uses two unrelated return times. Returns to the target measure the excess in the objective. Returns to a frequent **word** give blocks of paths whose order can be interchanged. A transverse displacement of even very small probability is useful because we can lengthen the other block in inverse proportion. A separate argument prevents concentration of such displacements on short orbits.

## 1. The cost of a return

Write $G=(\mathbb Z/L)^2$, $N=L^2$, $k=4^d$. Subtract the independent uniform target, so the start is uniform on $G$ and the target is zero. The unrestricted chain $(X_i,S_i)$ of position and word has stationary law $U_G\otimes\pi$ with $\pi$ the stationary word law. It is irreducible since we can prescribe a prefix reaching any position needed before the desired last $d$ moves. The word chain is irreducible as well. All return times below have finite second moments for each fixed table and size. We need no uniform tail estimate or aperiodicity.

For the positive return time $\tau$ to $X=0$, start at zero with $S_0\sim\pi$. Then for any function $g$,

$$
 E\sum_{i<\tau}g(X_i,S_i)=\sum_{x,s}\pi_s g(x,s).
 \tag{1}
$$

Here and throughout, a sum before a return includes time zero. To see (1), use a two-sided stationary trajectory. Split the expectation of $g$ at time zero by the last visit to the target at or before zero, then translate that visit to time zero. The probability of starting at the target is $1/N$. The same proof works for a singleton in the word chain.

Put $h_s(x)=E_{x,s}[\inf\{i\ge0:X_i=0\}]/N$, $a_s=E_{0,s}\tau/N$ and $\delta=\operatorname{Var}(\tau)/N^2$. We have $E\tau=N$, $\sum_s\pi_s a_s=1$ and $\sum_s\pi_s(a_s-1)^2\le\delta$. By (1) and conditioning at each $i=1,\ldots,\tau-1$, the mean search time from the specified initial law, divided by $N$, equals

$$
 \frac{E[\tau(\tau-1)]}{2N^2}=\frac{1-1/N+\delta}{2}.
 \tag{2}
$$

For a move $e$ taking word $s$ to $s'$ define a vector on $G$ by

$$
 D(s,e)(x)=h_{s'}(x+e)-h_s(x)+1/N-a_s{\bf1}_{x=0}.
$$

Its conditional mean at every coordinate is zero by first-step analysis, including at zero. Along the target return path its values at the successive positions sum to $\tau/N-a_{S_0}$. The martingale isometry and (1) give, with the unnormalized Euclidean norm,

$$
 \sum_s\pi_s E_s\|D(s,e)\|_2^2=E(\tau/N-a_{S_0})^2\le\delta .
 \tag{3}
$$

Stopping here and below can first be done at bounded times and then in $L^2$ since the increments are bounded at fixed size and the mean stopping times are finite.

## 2. Word excursions

Assume $\delta<1/(4k)$ since otherwise the required estimate already holds. Choose a word $o$ with $\pi_o\ge1/k$. Then $a_o\ge1/2$. Take independent excursions from $o$ up to the next return of the word to $o$. For one or more concatenated excursions let $\ell$ be the length, $z_i$ the cumulative displacement up to time $i$, $z_0=0$, $u=z_\ell$, and $T_z f(x)=f(x+z)$. Set

$$
 R(x)=\sum_{0\le i<\ell} a_{S_i}{\bf1}_{x+z_i=0},
 \qquad D=\sum_{0\le i<\ell} T_{z_i} D(S_i,e_{i+1})
       =T_u h_o-h_o+\ell/N-R.
 \tag{4}
$$

Both arrays concatenate by adding the second translated by the first displacement. For $b$ unconditioned excursions,

$$
 E\ell\le bk,\qquad E\|R\|_1\le bk,\qquad E\|D\|_2^2\le bk\delta.
 \tag{5}
$$

The first two expectations equal $b/\pi_o$ by the word-chain version of (1). For the last apply the vector martingale isometry, since pre-step translation is predictable and preserves norm, then use (3) and word occupancy. No independence between displacement and length is needed.

## 3. A transverse coordinate and its rare exits

With probability at least $1/2$ an excursion has length at most $2k$. The possible lifted displacements on this event number at most $(4k+1)^2$. Fix one $v$ with joint probability at least $1/(50 k^2)$. Choose a primitive integral normal $n$ to $v$ by dividing the rotated vector by the gcd, using $(1,0)$ when $v=0$. Thus $\|n\|_\infty\le 2k$. Write $q(z)=n\cdot z\bmod L$. This homomorphism is onto. For one word excursion let $Y=q(u)$ and $p=\Pr(Y\ne0)$. Then $0<p<1$. If $p=0$, paths from $(0,o)$ to $(z,o)$ with $q(z)\ne0$ would be impossible, contradicting irreducibility.

**Claim.** For $M=200k^3$ and all sufficiently large $L$ depending only on $k$,

$$
 \Pr(\operatorname{ord}(Y)\ge M)\ge p/2.
 \tag{6}
$$

Here order is additive order in $\mathbb Z/L$. Any nonzero residue of order less than $M$ has circular distance at least $L/M$ from zero. Their number is at most $M^2$.

For each nonterminal word $s\ne o$, let $Q_s$ be the law of the transverse displacement from $s$ until first hitting $o$. There is at most one position $z$ for this word with $Q_s(-z)>1/2$. Form disjoint bands of circular distances

$$
 \{2kj+1,\ldots,2k(j+1)\},\quad j\ge 0,\quad 2k(j+1)\le L/M-2k.
$$

Discard every band containing the distance of one of those exceptional positions. At most $k$ bands are discarded. The remaining number $m$ tends to infinity uniformly for fixed $k$. Each remaining band is visited strictly before the excursion ends if the endpoint has distance at least $L/M$, since a step changes distance by at most $2k$. The probability of visiting such a band before return is at most $2p$ by conditioning on the word and position at its first visit. Indeed the conditional probability of ending at transverse zero is at most $1/2$.

For a fixed distant endpoint $y$, decompose $\Pr(Y=y)$ at each of these first visits. Bound each entrance probability for a specified state and position by $2p$. Summing over bands gives

$$
 m\Pr(Y=y)\le 2p\sum_{s\ne o}\sum_{z\in\mathbb Z/L}Q_s(y-z)\le 2pk .
$$

The positions in the different bands are disjoint. Taking $m\ge4kM^2$ proves (6), regardless of how small $p$ is.

## 4. Exchange two paths

Set $b=\lfloor1/p\rfloor$, so $1/p\le 2b$. Choose independent paths $A,B$ as follows.

* If $p\le1/2$, condition $b$ excursions on every one ending at transverse displacement zero. This gives $A$. The event has probability $(1-p)^b\ge1/4$ by concavity of $\log(1-p)$ on $[0,1/2]$.
* If $p>1/2$, then $b=1$. Take $A$ conditioned on the short displacement event defining $v$ above.
* For $B$ use one excursion conditioned on the event in (6).

By (5) and the probability costs, in either case

$$
 E\ell_A\le4bk,\quad E\|R_A\|_1\le50bk^3,\quad E\|D_A\|_2^2\le50bk^3\delta,
 \qquad E\ell_B\le4bk,\quad E\|D_B\|_2^2\le4bk\delta .
$$

In the second case use the deterministic length bound on $A$. These estimates only condition nonnegative quantities.

As displacements commute, (4) gives

$$
 W=R_{AB}-R_{BA}=(I-T_{u_B})R_A-(I-T_{u_A})R_B=D_{BA}-D_{AB}.
$$

The triangle inequality in the joint $L^2$ norm gives $E\|W\|_2^2\le 4(\sqrt{50}+2)^2 bk^3\delta\le400bk^3\delta$. Also $|\operatorname{supp}W|\le2(\ell_A+\ell_B)$. Hence

$$
 E\|W\|_1\le \sqrt{16bk\cdot400bk^3\delta}=80bk^2\sqrt{\delta}.
 \tag{7}
$$

Sum coordinates over each fiber of $q$. This contracts the 1-norm. The whole $B$ term cancels because $q(u_A)=0$. Let $r$ be the fiber sums of $R_A$. Each of the $b$ excursion starts contributes $a_o$ to $r(0)$, so $r(0)\ge b/2$. Other visits can lie on **any** fiber. Around the orbit of zero under addition of $q(u_B)$ the total absolute change of $r$ is at least twice its range. The minimum on that orbit is at most $\|R_A\|_1/M$ by nonnegativity and (6). Thus

$$
 E\|W\|_1\ge 2E[r(0)-\|R_A\|_1/M]\ge b/2 .
$$

Together with (7) this yields $\delta\ge 1/(25600 k^4)$. Taking the infimum at each $L$ in (2) and then the lower limit proves the claim.

## Scope and comparison

The [background construction](https://github.com/DelicateNorman/memory-limited-search/blob/b75ae2106d3a3c28590381cf7a4d5e652d096475/proof.pdf) gives the opposite, upper bound on the achievable excess. The present argument uses no estimate from that construction. It answers the lower-bound question without identifying the optimal exponent. For the physical history model see [Meyer and Rieger](https://arxiv.org/abs/2105.10207) and their [review](https://arxiv.org/abs/2311.05403). The lower bound here does not require the optimizing tables to converge as the torus grows.
